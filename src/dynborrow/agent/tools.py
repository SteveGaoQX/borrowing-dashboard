"""Read-only tools exposed to the planning agent. They are plain functions taking and returning JSON-serialisable
dicts so that the LangGraph workflow calls the same code with either subscription adapter. Nothing here computes a
posterior; nothing here reads the benchmark answers."""
from __future__ import annotations

import copy
import datetime as dt
import json
import math
import uuid
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any, Callable

from ..engine.runner import sensitivity_changes
from ..provenance import dataset_hash
from ..register import MethodRegister, ParamError, UnknownMethod
from ..screening import assess_covariates, uses_covariates
from ..schemas import SchemaError, check_dataset, estimand_endpoint_issues, plan_semantic_issues, schema_errors, dataset_semantic_issues

PROMPT_VERSION = "planning-v0.27"  # 0.27: NO_BORROW, FULL_POOL, PP_FIXED, NPP, COMMENSURATE, COMMENSURATE_SURV choose their engine from the data (records engine on participant-level records, the direct calculation on summaries; no rebuilt rows), engine not set by the agent, settings the chosen engine does not read refused; 0.26: ELASTIC_PRIOR on survival (PH model, log-rank T, historical records required); 0.25: TEST_THEN_POOL 2.0 (binary Fisher exact in both steps, only the paper's comparison; continuous by patients); 0.24: EB_PP ready, continuous only (no binary or survival version); 0.23: SAM 2.0 binary/continuous informative prior by study count (MAP with two or more), pooled only when asked for; 0.22: binary NPP default engine hdbayes (per-study a0, covariates), quadrature reference; NO_BORROW / FULL_POOL default engine hdbayes (PP_FIXED's model at a0 = 0 / 1, covariates); continuous EB_PP pools several historical studies; 0.21: PP_FIXED binary/continuous and continuous NPP default engine hdbayes (covariates, estimated sd, per-study a0), analytic / quadrature references; 0.20: survival PP_FIXED / NPP default engine hdbayes (PH, covariates, conditional log HR), NPP on survival listed; 0.19: survival method COMMENSURATE_SURV (ready); 0.18: new method PS_PP; rule 3 exception for the PSKM / PS_PP total_borrow example value; 0.17: new survival method PSKM (tau required with no default and equal to t_star, total_borrow example from list_methods example_values, test_sides); 0.16: continuous RMAP beta_prior.mean required, no default (historical_mean or a number; ask when not given), sd default unit_information; 0.15: PS-SAM delta required on a continuous endpoint, continuous vague component SAMprior's unit-information (PS_SAM 1.2); 0.14: RMAP binary tau_prior default 1 (was 0.5) and n_components default 4 (was 3); 0.13: continuous COMMENSURATE default engine psborrow2 (covariates, estimated sd), quadrature / rstan references; 0.12: continuous EB_PP scope; 0.11 (2026-11-18): the agent edits a code-recommended starting draft; 0.10: new tool assess_covariates; 0.9: same prompt file, now run through the LangGraph harness and a subscription CLI


def round_outcome(x: Any) -> Any:
    """A number on a continuous outcome's scale, rounded for the agents: 4 decimals, or more where needed to keep 6
    significant digits, so that an outcome measured in small units is not rounded to zero."""
    if isinstance(x, bool) or not isinstance(x, (int, float)) or not math.isfinite(float(x)):
        return x
    x = float(x)
    return round(x, 4 if x == 0 else max(4, 5 - math.floor(math.log10(abs(x)))))


@dataclass
class ToolSpec:
    name: str
    description: str
    input_schema: dict


@dataclass
class ToolCall:
    name: str
    arguments: dict
    result: dict
    at: str = field(default_factory=lambda: dt.datetime.now().isoformat(timespec="seconds"))


class PlanningToolbox:
    """Holds the dataset under analysis and the register; records every tool call; captures the submitted plan."""

    def __init__(self, dataset: dict, register: MethodRegister | None = None, backend_name: str = "unknown", model: str = "unknown",
                 dataset_dir: Path | None = None):
        self.dataset = dataset
        self.dataset_dir = dataset_dir
        self.register = register or MethodRegister()
        self.backend_name = backend_name
        self.model = model
        self.calls: list[ToolCall] = []
        self.submitted_plan: dict | None = None
        self.data_hash = dataset_hash(dataset, dataset_dir)
        self._srec_earliest: dict = {}      # srEC survival: the records' earliest follow-up time, read once per toolbox
        self._compat_rows: list[dict] | None = None   # the register's compatibility for this dataset, worked out once

    def _compatibility(self) -> list[dict]:
        """The register's compatibility rows for this toolbox's dataset. The dataset and its folder are fixed for the
        toolbox (data_hash is taken once), so the scan, which reads the participant-level records for LEAP, runs once;
        each caller gets its own copy."""
        if self._compat_rows is None:
            self._compat_rows = self.register.compatibility(self.dataset, dataset_dir=self.dataset_dir)
        return copy.deepcopy(self._compat_rows)

    # ---- tool implementations -------------------------------------------------------------------------------
    def describe_dataset(self) -> dict:
        ds = self.dataset
        try:
            warnings = check_dataset(ds, self.dataset_dir)
            errors: list[str] = []
        except SchemaError as e:
            errors, warnings = [str(e)], []
        cur = ds["current"]
        hist = ds.get("historical", [])
        if ds["endpoint"]["type"] == "survival":
            from ..survival import default_t_star
            arm = lambda a: {"n": a["n"], "events": a["events"], "max_followup": a["max_followup"], "interval_events": a["interval_events"],
                             "interval_exposure": [round_outcome(x) for x in a["interval_exposure"]]}
            r0 = sum(sum(h["interval_events"]) for h in hist); e0 = sum(sum(h["interval_exposure"]) for h in hist)
            ts, src = default_t_star(ds) if not errors else (None, None)
            return {
                "dataset_id": ds["dataset_id"], "title": ds.get("title", ""), "data_hash": self.data_hash,
                "endpoint": ds["endpoint"], "design": ds["design"],
                "current": {"treatment": arm(cur["treatment"]), "control": arm(cur["control"])},
                "historical": [dict(study_id=h["study_id"], format=h["format"], n=h.get("n"), events=sum(h["interval_events"]),
                                    exposure=round_outcome(sum(h["interval_exposure"])), interval_events=h["interval_events"],
                                    endpoint_definition_matches=h.get("endpoint_definition_matches")) for h in hist],
                "historical_pooled": {"events": r0, "exposure": round_outcome(e0), "crude_hazard": round_outcome(r0 / e0) if e0 else None},
                "default_t_star": {"value": ts, "rule": src},
                "participant_level_available": True,
                "validation": {"ok": not errors, "errors": errors, "warnings": warnings},
                "note": ("survival endpoint: piecewise-exponential hazards on endpoint.time_breaks (time unit endpoint.time_unit); events and "
                         "exposure per interval as given; estimand quantities rmst_control, rmst_treatment, rmst_difference, survival_control, "
                         "survival_treatment (at t*) and log_hr, with gamma priors {dist: gamma, shape, rate} on every interval hazard; "
                         "estimand.t_star null = the default above; engines compute all estimates"),
            }
        pooled_n = sum(h["n"] for h in hist)
        if ds["endpoint"]["type"] == "continuous":
            return {
                "dataset_id": ds["dataset_id"], "title": ds.get("title", ""), "data_hash": self.data_hash,
                "endpoint": ds["endpoint"], "design": ds["design"],
                "current": {"treatment": dict(cur["treatment"]), "control": dict(cur["control"])},
                "historical": [dict(study_id=h["study_id"], n=h["n"], mean=h["mean"], sd=h["sd"],
                                    endpoint_definition_matches=h.get("endpoint_definition_matches")) for h in hist],
                "historical_pooled": {"n": pooled_n, "mean": round_outcome(sum(h["n"] / h["sd"] ** 2 * h["mean"] for h in hist) / sum(h["n"] / h["sd"] ** 2 for h in hist)) if hist else None},
                "participant_level_available": ds.get("participant_level") is not None,
                "validation": {"ok": not errors, "errors": errors, "warnings": warnings},
                "note": ("continuous endpoint: arm n, mean and sd as given (the engines treat each sd as known); the pooled mean is "
                         "precision-weighted (n / sd^2), the full-pooling mean of the historical arms; estimand quantities are mean_control, mean_treatment, mean_difference with normal "
                         "priors {dist: normal, mean, sd}; engines compute all estimates"),
            }
        pooled_x = sum(h["x"] for h in hist)
        return {
            "dataset_id": ds["dataset_id"], "title": ds.get("title", ""), "data_hash": self.data_hash,
            "endpoint": ds["endpoint"], "design": ds["design"],
            "current": {"treatment": dict(cur["treatment"], rate=round(cur["treatment"]["x"] / cur["treatment"]["n"], 4)),
                        "control": dict(cur["control"], rate=round(cur["control"]["x"] / cur["control"]["n"], 4))},
            "historical": [dict(study_id=h["study_id"], n=h["n"], x=h["x"], rate=round(h["x"] / h["n"], 4),
                                endpoint_definition_matches=h.get("endpoint_definition_matches")) for h in hist],
            "historical_pooled": {"n": pooled_n, "x": pooled_x, "rate": round(pooled_x / pooled_n, 4) if pooled_n else None},
            "participant_level_available": ds.get("participant_level") is not None,
            "validation": {"ok": not errors, "errors": errors, "warnings": warnings},
            "note": "rates are descriptive summaries of the inputs, not estimates; engines compute all estimates",
        }

    def list_methods(self) -> dict:
        rows = self._compatibility()
        from ..screening import example_values    # the platform's example values for this dataset (e.g. PSKM total_borrow)
        return {"register_version": self.register.version,
                "executable_and_compatible": [dict(r, example_values=ex) if (ex := example_values(r["method_id"], self.dataset)) else r
                                              for r in rows if r["compatible"]],
                "excluded": [{"method_id": r["method_id"], "name": r["name"], "status": r["status"], "reasons": r["reasons"]} for r in rows if not r["compatible"]],
                "status_definitions": self.register.status_definitions}

    def assess_covariates(self) -> dict:
        out = assess_covariates(self.dataset, self.dataset_dir)
        out["covariate_aware_methods"] = [r["method_id"] for r in self._compatibility()
                                          if r["compatible"] and uses_covariates(self.register, r["method_id"], None, self.dataset)]
        return out

    def get_method_doc(self, method_id: str) -> dict:
        try:
            return self.register.get(method_id).doc()
        except UnknownMethod:
            return {"error": f"unknown method_id {method_id!r}", "known": self.register.ids()}

    def validate_plan(self, plan: dict) -> dict:
        """Dry-run of the deterministic gates for a *draft* plan. Returns all problems at once."""
        problems: list[str] = []
        plan = self._fill_plan_defaults(plan)
        problems += schema_errors(plan, "plan")
        if not problems:
            problems += plan_semantic_issues(plan)
            problems += estimand_endpoint_issues(plan, self.dataset["endpoint"]["type"], self.dataset)
            if plan["dataset_ref"]["data_hash"] != self.data_hash:
                problems.append("dataset_ref.data_hash does not match the dataset under analysis")
            seen = set()
            earliest = self._srec_earliest
            compat = {r["method_id"]: r for r in self._compatibility()}
            for c in plan["configurations"]:
                try:
                    m = self.register.get(c["method_id"])
                except UnknownMethod:
                    problems.append(f"{c['config_id']}: unknown method_id {c['method_id']!r}")
                    continue
                if m.status != "ready":
                    problems.append(f"{c['config_id']}: {m.method_id} has status {m.status} and is not executable; list it under unsupported_requests instead")
                try:
                    from ..data_route import with_engine     # the engine pin_plan will record (it follows the data)
                    full = self.register.validate_params(m.method_id, with_engine(m.method_id, c.get("params"), self.dataset),
                                                         self.dataset["endpoint"]["type"])
                    from ..register import endpoint_param_issues
                    problems += [f"{c['config_id']}: {x}" for x in endpoint_param_issues(m.method_id, full, self.dataset["endpoint"]["type"])]
                    from ..data_route import engine_data_issues
                    problems += [f"{c['config_id']}: {x}" for x in engine_data_issues(m.method_id, c.get("params"), self.dataset)]
                    if m.method_id == "CWPP" and self.dataset["endpoint"]["type"] == "continuous":
                        other = sorted({r.get("quantity") for r in plan.get("decision_rules", [])} - {"mean_difference"})
                        if other:
                            problems.append(f"{c['config_id']}: CWPP on a continuous endpoint reports mean_difference only; "
                                            "decision rule quantity not available: " + ", ".join(map(str, other)))
                    if self.dataset["endpoint"]["type"] == "survival":
                        from ..survival import survival_param_issues
                        problems += [f"{c['config_id']}: {x}" for x in survival_param_issues(m.method_id, full, self.dataset, plan["execution"]["n_draws"])]
                        if m.method_id == "SREC":
                            from ..survival import srec_survival_issues
                            problems += [f"{c['config_id']}: {x}" for x in srec_survival_issues(self.dataset, plan["estimand"], full, self.dataset_dir, earliest)]
                        if m.method_id in ("TAN_TWO_STEP", "CWPP"):
                            from ..survival import external_control_issues
                            problems += [f"{c['config_id']}: {x}" for x in external_control_issues(
                                m.method_id, self.dataset, plan["estimand"], self.dataset_dir, earliest, data=False, params=full)]
                except ParamError as e:
                    problems.append(f"{c['config_id']}: {e}")
                comp = compat.get(m.method_id)
                if comp and not comp["compatible"]:
                    problems.append(f"{c['config_id']}: {m.method_id} is not compatible with this dataset: {'; '.join(comp['reasons'])}")
                seen.add(m.method_id)
            for s in plan.get("sensitivity", []):
                base = next((c for c in plan["configurations"] if c["config_id"] == s["base_config_id"]), None)
                if base:
                    for change in sensitivity_changes(s):
                        try:
                            # a grid value runs with the engine pinned on its base configuration (expand_configurations)
                            from ..data_route import with_engine
                            pv = dict(with_engine(base["method_id"], base.get("params"), self.dataset), **change)
                            full = self.register.validate_params(base["method_id"], pv, self.dataset["endpoint"]["type"])
                            from ..register import endpoint_param_issues
                            problems += [f"sensitivity on {s['base_config_id']}: {x}"
                                         for x in endpoint_param_issues(base["method_id"], full, self.dataset["endpoint"]["type"])]
                            from ..data_route import engine_data_issues
                            problems += [f"sensitivity on {s['base_config_id']}: {x}" for x in engine_data_issues(
                                base["method_id"], pv, self.dataset)]
                            if self.dataset["endpoint"]["type"] == "survival":
                                from ..survival import survival_param_issues
                                problems += [f"sensitivity on {s['base_config_id']}: {x}"
                                             for x in survival_param_issues(base["method_id"], full, self.dataset, plan["execution"]["n_draws"])]
                                if base["method_id"] == "SREC":
                                    from ..survival import srec_survival_issues
                                    problems += [f"sensitivity on {s['base_config_id']}: {x}"
                                                 for x in srec_survival_issues(self.dataset, plan["estimand"], full, self.dataset_dir, earliest)]
                                if base["method_id"] in ("TAN_TWO_STEP", "CWPP"):
                                    from ..survival import external_control_issues
                                    problems += [f"sensitivity on {s['base_config_id']} ({', '.join(f'{k} = {x2}' for k, x2 in change.items())}): {x}"
                                                 for x in external_control_issues(base["method_id"], self.dataset, plan["estimand"],
                                                                                  self.dataset_dir, earliest, data=False, params=full)]
                        except ParamError as e:
                            problems.append(f"sensitivity on {s['base_config_id']}: {e}")
            if plan["configurations"] and self.dataset.get("historical") and "NO_BORROW" not in seen:
                problems.append("advice: include a NO_BORROW anchor so borrowing can be read against the current data alone (omit only if the analyst declined it)")
        return {"ok": not [p for p in problems if not p.startswith("advice:")], "problems": problems, "normalised_plan": plan}

    def submit_plan(self, plan: dict) -> dict:
        check = self.validate_plan(plan)
        if not check["ok"]:
            return {"accepted": False, "problems": check["problems"]}
        plan = check["normalised_plan"]
        plan["status"] = "draft"
        plan["agent"] = {"backend": self.backend_name, "model": self.model, "prompt_version": PROMPT_VERSION,
                         "trace_id": None, "created_at": dt.datetime.now().isoformat(timespec="seconds")}
        self.submitted_plan = plan
        return {"accepted": True, "plan_id": plan["plan_id"], "advice": [p for p in check["problems"] if p.startswith("advice:")]}

    # ---- helpers --------------------------------------------------------------------------------------------
    def _fill_plan_defaults(self, plan: dict) -> dict:
        plan = json.loads(json.dumps(plan))  # deep copy, JSON-clean
        plan.setdefault("schema_version", "0.1")
        plan.setdefault("plan_id", f"plan-{uuid.uuid4().hex[:8]}")
        plan.setdefault("dataset_ref", {"dataset_id": self.dataset["dataset_id"], "data_hash": self.data_hash})
        est = plan.setdefault("estimand", {})
        if self.dataset["endpoint"]["type"] == "survival":
            from ..plans import SURVIVAL_VAGUE_PRIOR   # same convention as plans.example_plan
            est.setdefault("quantities", ["rmst_control", "rmst_treatment", "rmst_difference", "survival_control", "survival_treatment"])
            est.setdefault("treatment_prior", dict(SURVIVAL_VAGUE_PRIOR))
            est.setdefault("control_vague_prior", dict(SURVIVAL_VAGUE_PRIOR))
            from ..survival import align_pskm_t_star   # PSKM's tau is every method's t* unless the plan sets t*
            align_pskm_t_star(plan)
        elif self.dataset["endpoint"]["type"] == "continuous":
            # same convention as plans.example_plan: flat normal priors N(0, (100 sigma_ref)^2), sigma_ref = current-control sd
            flat = {"dist": "normal", "mean": 0, "sd": float(f"{100 * float(self.dataset['current']['control']['sd']):.6g}")}
            est.setdefault("quantities", ["mean_control", "mean_treatment", "mean_difference"])
            est.setdefault("treatment_prior", dict(flat))
            est.setdefault("control_vague_prior", dict(flat))
        else:
            est.setdefault("quantities", ["p_control", "p_treatment", "risk_difference"])
            est.setdefault("treatment_prior", {"dist": "beta", "a": 1, "b": 1})
            est.setdefault("control_vague_prior", {"dist": "beta", "a": 1, "b": 1})
        plan.setdefault("execution", {"seed": 20261020, "n_draws": 20000, "credible_level": 0.95})
        plan.setdefault("status", "draft")
        plan.setdefault("missing_specifications", [])
        plan.setdefault("unsupported_requests", [])
        plan.setdefault("agent", {"backend": self.backend_name, "model": self.model, "prompt_version": PROMPT_VERSION})
        for c in plan.get("configurations", []):
            c.setdefault("params", {})
            c.setdefault("label", c.get("config_id", ""))
        return plan

    # ---- registry of tool specs + dispatch -------------------------------------------------------------------
    def specs(self) -> list[ToolSpec]:
        plan_schema = {"type": "object", "description": "an AnalysisPlan object (see system prompt); defaults are filled for schema_version, plan_id, dataset_ref, estimand, execution"}
        return [
            ToolSpec("describe_dataset", "Validated summary of the dataset under analysis: arms, counts, historical studies, descriptive rates, warnings. Call this first.",
                     {"type": "object", "properties": {}, "additionalProperties": False}),
            ToolSpec("list_methods", "Methods in the register with their status, and for this dataset which are executable and compatible; excluded methods come with the reasons (catalogue evidence).",
                     {"type": "object", "properties": {}, "additionalProperties": False}),
            ToolSpec("assess_covariates", "Covariate balance between the current trial and the external controls (standardized mean differences, propensity-score overlap) and whether the borrowing needs covariate adjustment, with the covariate-aware methods that can run. Computed deterministically; call it after describe_dataset when the dataset has participant-level records.",
                     {"type": "object", "properties": {}, "additionalProperties": False}),
            ToolSpec("get_method_doc", "Documentation of one method: model, assumptions, parameter schema with defaults, weight and ESS definitions, validation evidence, support boundaries.",
                     {"type": "object", "properties": {"method_id": {"type": "string"}}, "required": ["method_id"], "additionalProperties": False}),
            ToolSpec("validate_plan", "Dry-run the deterministic gates on a draft plan and return every problem (schema, unknown methods, bad parameters, incompatibilities, missing anchors). Use it before submit_plan.",
                     {"type": "object", "properties": {"plan": plan_schema}, "required": ["plan"], "additionalProperties": False}),
            ToolSpec("submit_plan", "Submit the final draft plan for analyst preview. Rejected plans come back with problems; fix them and submit again. You must end by calling this tool.",
                     {"type": "object", "properties": {"plan": plan_schema}, "required": ["plan"], "additionalProperties": False}),
        ]

    def dispatch(self, name: str, arguments: dict) -> dict:
        fn: Callable[..., dict] = {
            "describe_dataset": lambda: self.describe_dataset(),
            "list_methods": lambda: self.list_methods(),
            "assess_covariates": lambda: self.assess_covariates(),
            "get_method_doc": lambda: self.get_method_doc(str(arguments.get("method_id", ""))),
            "validate_plan": lambda: self.validate_plan(_as_dict(arguments.get("plan"))),
            "submit_plan": lambda: self.submit_plan(_as_dict(arguments.get("plan"))),
        }.get(name)
        if fn is None:
            result = {"error": f"unknown tool {name}"}
        else:
            try:
                result = fn()
            except Exception as e:  # tools must never crash the loop; the agent sees the error
                result = {"error": f"{type(e).__name__}: {e}"}
        self.calls.append(ToolCall(name=name, arguments=arguments, result=result))
        return result


def _as_dict(x: Any) -> dict:
    if isinstance(x, dict):
        return x
    if isinstance(x, str):
        try:
            return json.loads(x)
        except json.JSONDecodeError:
            return {"_parse_error": "plan must be a JSON object"}
    return {}
