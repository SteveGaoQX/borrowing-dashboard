"""Per-method execution tools (Yao Zhao's checklist task 5; design in docs/design/AGENT_DESIGN.md §2).

A method tool runs ONE validated engine for ONE (method, endpoint) on one dataset and returns the standard result. It
is a deterministic function with a JSON input schema and no LLM inside, so the same arguments and seed give the same
output and saved runs can be replayed against it. The input schema is assembled from existing contracts only: `params`
is the method's params_schema in the register, `dataset` is dataset.schema.json, and `estimand` / `execution` /
`decision_rules` are the blocks of plan.schema.json. Execution takes the runner's single-configuration path
(register.validate_params -> runner._envelope -> runner.run_one -> engines/exec/run.R), so a tool call and a
configuration of a confirmed plan run the same code.

Prototype scope (2026-10-20): one tool, `rmap_binary`; inline datasets only (no dataset_ref yet); parameter sources are
`caller` or `register_default` (the plan layer would refine them into analyst / paper_default / agent_tuned).
"""
from __future__ import annotations

import copy
import datetime as dt
import os
import uuid
from dataclasses import dataclass, field
from functools import cached_property
from pathlib import Path

from jsonschema import Draft202012Validator

from .. import RUNS_DIR
from ..engine.runner import _envelope, run_one
from ..provenance import dataset_hash
from ..register import MethodRegister, ParamError
from ..schemas import SchemaError, check_dataset, load_schema

TOOL_VERSION = "0.1"

# the (method, endpoint) pairs exposed as tools; RMAP binary first (validated row A5 with a ready engine)
PROTOTYPE_TOOLS = (("RMAP", "binary"),)

# used when the caller omits the block; the same values as PlanningToolbox._fill_plan_defaults
DEFAULT_ESTIMAND = {"quantities": ["p_control", "p_treatment", "risk_difference"],
                    "treatment_prior": {"dist": "beta", "a": 1, "b": 1},
                    "control_vague_prior": {"dist": "beta", "a": 1, "b": 1}}
DEFAULT_EXECUTION = {"seed": 20261020, "n_draws": 20000, "credible_level": 0.95}

DESCRIPTIONS = {
    "RMAP": ("Robust meta-analytic-predictive (MAP) prior for the control response rate of a two-arm binary trial: "
             "logit-normal random-effects meta-analysis of the historical control studies (RBesT gMAP), Beta-mixture "
             "approximation (automixfit), a vague Beta component with weight robust_weight, then the update with the "
             "current controls (postmix). Needs >= 1 historical control study (>= 3 recommended: with fewer, the tau prior "
             "decides the amount of borrowing). Deterministic given execution.seed. Returns posterior summaries, decision "
             "probabilities, the prespecified and posterior informative weights, ESS (elir, moment, morita; never averaged) "
             "and the cross-method comparison block (ELIR ESS, borrowed fraction, prior-predictive tail)."),
}


def _input_schema(params_schema: dict) -> dict:
    """Self-contained JSON Schema of the tool input (no external $ref, so MCP clients can validate it as is)."""
    ds = copy.deepcopy(load_schema("dataset"))
    plan = load_schema("plan")
    ds_defs, plan_defs = ds.pop("$defs", {}), copy.deepcopy(plan.get("$defs", {}))
    clash = set(ds_defs) & set(plan_defs)
    if clash:
        raise ValueError(f"$defs names used by both dataset and plan schemas: {sorted(clash)}")
    for k in ("$schema", "$id", "title"):
        ds.pop(k, None)
    ds["description"] = "the dataset under analysis (dataset.schema.json), inline"
    props = plan["properties"]
    return {
        "type": "object",
        "additionalProperties": False,
        "required": ["dataset"],
        "properties": {
            "dataset": ds,
            "params": copy.deepcopy(params_schema),
            "estimand": copy.deepcopy(props["estimand"]),
            "execution": copy.deepcopy(props["execution"]),
            "decision_rules": copy.deepcopy(props["decision_rules"]),
        },
        "$defs": {**ds_defs, **plan_defs},
    }


@dataclass
class MethodTool:
    name: str
    method_id: str
    endpoint: str
    description: str
    input_schema: dict
    register: MethodRegister = field(repr=False)

    @cached_property
    def _validator(self) -> Draft202012Validator:
        return Draft202012Validator(self.input_schema)

    def spec(self) -> dict:
        """What an MCP client lists for this tool."""
        return {"name": self.name, "description": self.description, "input_schema": self.input_schema}

    def _meta(self) -> dict:
        m = self.register.get(self.method_id)
        return {"name": self.name, "version": TOOL_VERSION, "method_id": self.method_id, "method_version": m.version,
                "endpoint": self.endpoint, "register_version": self.register.version}

    def _refused(self, gate: str, problems: list[str]) -> dict:
        return {"tool": self._meta(), "status": "refused", "gate": gate, "problems": problems}

    def prepare(self, arguments: dict) -> dict:
        """Every deterministic gate before execution; returns the envelope to run, or a refusal naming the gate."""
        args = copy.deepcopy(arguments or {})
        errs = sorted(self._validator.iter_errors(args), key=lambda e: list(e.absolute_path))
        if errs:
            return self._refused("input schema", [f"{'/'.join(map(str, e.absolute_path)) or '<root>'}: {e.message}" for e in errs])
        dataset = args["dataset"]
        try:
            ds_warnings = check_dataset(dataset)
        except SchemaError as e:
            return self._refused("dataset", [str(e)])
        comp = next(r for r in self.register.compatibility(dataset) if r["method_id"] == self.method_id)
        if not comp["compatible"]:
            return self._refused("compatibility", comp["reasons"])
        given = args.get("params") or {}
        try:
            params = self.register.validate_params(self.method_id, given, self.endpoint)
        except ParamError as e:
            return self._refused("params", [str(e)])
        plan_part = {"estimand": args.get("estimand") or copy.deepcopy(DEFAULT_ESTIMAND),
                     "execution": dict(DEFAULT_EXECUTION, **(args.get("execution") or {})),
                     "decision_rules": args.get("decision_rules") or []}
        cfg = {"config_id": self.name, "method_id": self.method_id, "role": "primary", "params": params, "label": self.name}
        return {"tool": self._meta(), "status": "prepared", "dataset": dataset, "dataset_warnings": ds_warnings,
                "params_resolved": params,
                "param_sources": {k: "caller" if k in given else "register_default" for k in params},
                "envelope": _envelope(cfg, plan_part, self.register, dataset_hash(dataset), self.endpoint)}

    def call(self, arguments: dict, run_root: Path | None = None) -> dict:
        """Run the tool. Returns {tool, params_resolved, param_sources, dataset_warnings, run_dir, result} where `result` is
        the engine's result object exactly as result.schema.json defines it, or a refusal {status: refused, gate, problems}."""
        prep = self.prepare(arguments)
        if prep["status"] != "prepared":
            return prep
        envelope = prep["envelope"]
        site = os.environ.get("DYNBORROW_FORCE_SITE") or self.register.get(self.method_id).site_for(envelope["config"]["params"].get("engine"))
        run_id = f"{dt.datetime.now():%Y%m%dT%H%M%S}-{uuid.uuid4().hex[:6]}-{self.name}"
        run_dir = (run_root or RUNS_DIR) / run_id
        run_dir.mkdir(parents=True, exist_ok=False)
        result = run_one(envelope, prep["dataset"], run_dir, site=site, run_id=run_id)
        return {"tool": prep["tool"], "params_resolved": prep["params_resolved"], "param_sources": prep["param_sources"],
                "dataset_warnings": prep["dataset_warnings"], "run_dir": str(run_dir), "result": result}


def build_method_tool(method_id: str, endpoint: str = "binary", register: MethodRegister | None = None) -> MethodTool:
    reg = register or MethodRegister()
    m = reg.get(method_id)
    if m.status != "ready":
        raise ValueError(f"{method_id} has status {m.status}; only ready methods get a tool")
    if endpoint not in m.endpoints:
        raise ValueError(f"{method_id} has no {endpoint} engine (endpoints: {m.endpoints})")
    description = DESCRIPTIONS.get(method_id) or f"{m.name} ({method_id}), {endpoint} endpoint. Weight: {m.weight_definition}. ESS: {m.ess_definition}."
    return MethodTool(name=f"{method_id.lower()}_{endpoint}", method_id=method_id, endpoint=endpoint, description=description,
                      input_schema=_input_schema(m.params_schema or {"type": "object", "additionalProperties": False, "properties": {}}),
                      register=reg)


def method_tools(register: MethodRegister | None = None) -> dict[str, MethodTool]:
    reg = register or MethodRegister()
    tools = [build_method_tool(mid, ep, reg) for mid, ep in PROTOTYPE_TOOLS]
    return {t.name: t for t in tools}
