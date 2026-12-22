"""LangChain agents inside a LangGraph analysis lifecycle; engines own statistics.

Checkpoints are in memory: resume the same graph and thread with Command(resume=...).
The method register defines the available endpoints and engines. The example builder
retains its smaller scope for inexpensive subscription smoke tests.
"""
from __future__ import annotations

import copy
import datetime as dt
import json
import uuid
from pathlib import Path
from typing import Any, Protocol, TypedDict

from langgraph.checkpoint.memory import InMemorySaver
from langgraph.graph import END, START, StateGraph
from langgraph.types import interrupt

from .. import REPO_ROOT, RUNS_DIR
from ..engine.runner import ExecutionRefused, run_plan
from ..plans import example_plan
from ..provenance import plan_hash
from ..register import MethodRegister
from ..schemas import check_dataset, load_schema
from ..screening import (
    assess_covariates,
    comparison_plan,
    comparison_table,
    decision_rule_questions,
    method_overview,
)
from .explain import EXPLAIN_PROMPT_PATH, ExplanationToolbox
from .harness import run_agent
from .mcp_tools import load_mcp_config
from .tools import PlanningToolbox
from .workspace import WorkspaceTools

EXAMPLE_METHODS = ("NO_BORROW", "FULL_POOL", "PP_FIXED")
EXAMPLE_REQUEST = (
    "Compare NO_BORROW, FULL_POOL, and PP_FIXED with a0=0.5 on the supplied binary "
    "dataset. Report p_control, p_treatment and risk_difference, using Beta(1,1) "
    "priors for treatment and vague control, 95% credible intervals, seed 20261020 "
    "and 20000 draws. Use a clinical margin of 0.15 and a superiority rule for "
    "risk_difference > 0 with probability threshold 0.975. No sensitivity runs. "
    "Explain the anchors, fixed borrowing, conflict diagnostics and any warnings."
)
COMPARE_ALL_REQUEST = (
    "Check whether the external controls need covariate adjustment, run every borrowing method that is available for "
    "this dataset against the no-borrowing and full-pooling anchors, and compare the results. Explain which methods "
    "agree, which differ and why, and what the covariate assessment means for them."
)


class GenerationAdapter(Protocol):
    provider: str
    model: str | None

    def generate(self, instructions: str, context: Any, output_schema: dict): ...


class WorkflowState(TypedDict, total=False):
    request: str                 # the analyst's request, verbatim
    received_at: str
    corrections: list[dict]      # [{"text", "at"}], in order, as plan.request.corrections records them
    status: str
    error: str | None
    warning: str | None          # partial engine failure, or a failed revision that kept the previous plan
    revision_failed: bool
    plan: dict
    approved_hash: str
    plan_attempts: int
    explanation_attempts: int
    feedback: Any
    explain_context: Any       # extra keys for the explanation's context (the Studio's primary analysis and rule)
    previous_output: Any
    record: dict
    explanation: dict | None
    trace: list[dict]
    workspace: str
    compare_all: bool            # start with the deterministic screen instead of the planning agent
    screen_options: dict         # {"clinical_margin", "overrides": {method_id: params}, "exclude": [method_id],
                                 #  "grids": True | {method_id: {"param", "values" | "factors"} | None}}
    screening: dict              # {"covariates": assess_covariates, "methods": method_overview}
    comparison: list[dict]       # screening.comparison_table, one row per configuration


def _now() -> str:
    return dt.datetime.now().isoformat(timespec="seconds")


def _drafting_model(records: list[dict]) -> str | None:
    """The model that answered most of a stage, when the CLI reports it (Claude Code's modelUsage; Codex reports none)."""
    tokens: dict[str, float] = {}
    for record in records:
        for model, usage in (record.get("model_usage") or {}).items():
            out = usage.get("outputTokens", 0) if isinstance(usage, dict) else 0
            tokens[model] = tokens.get(model, 0) + (out if isinstance(out, (int, float)) else 0)
    return max(tokens, key=tokens.get) if tokens else None


def matches_example(plan: dict, template: dict) -> bool:
    """A draft equals the documented example's statistical specifications (used by the smoke task's --confirm)."""
    def specifications(value):
        return {key: value.get(key) for key in
                ("dataset_ref", "estimand", "execution", "decision_rules", "sensitivity")}

    def configs(value):
        register = MethodRegister()
        return sorted((c["method_id"], c["role"], json.dumps(
            register.validate_params(c["method_id"], c["params"], "binary"), sort_keys=True))
                      for c in value["configurations"])

    return (specifications(plan) == specifications(template) and configs(plan) == configs(template)
            and not plan.get("missing_specifications") and not plan.get("unsupported_requests"))


def example_template(dataset: dict, *, dataset_dir: Path | None = None) -> dict:
    """Reuse the established builder, keeping only the inexpensive example engines: PP_FIXED and the anchors with
    their closed-form engine (analytic), named, since their default (hdbayes) needs CmdStan."""
    plan = example_plan(dataset, request_text=EXAMPLE_REQUEST, include_sensitivity=False,
                        dataset_dir=dataset_dir)
    plan["configurations"] = [c for c in plan["configurations"]
                              if c["method_id"] in EXAMPLE_METHODS]
    for c in plan["configurations"]:
        if c["method_id"] in ("PP_FIXED", "NO_BORROW", "FULL_POOL"):
            c["params"] = {**c.get("params", {}), "engine": "analytic"}
    return plan


# what the explanation's context is built from; extra context (explain_context) adds keys but never replaces these
EXPLAIN_BASE_KEYS = frozenset({"request", "corrections", "covariate_assessment", "covariate_aware_methods_available",
                               "failed_configurations", "note"})


def build_workflow(adapter: GenerationAdapter, dataset: dict, *,
                   dataset_dir: Path | None = None, out_root: Path | None = None,
                   register: MethodRegister | None = None, workers: int = 1,
                   on_status=None, max_attempts: int = 3, example_only: bool = False,
                   workspace_dir: Path | None = None, mcp_config: dict | None = None,
                   external_tools=(), max_model_calls: int = 24):
    """Build draft -> review -> execute -> explain, with bounded validation retries.

    Start with {"request": EXAMPLE_REQUEST} and a unique configurable.thread_id.
    Review resumes with {"approved": True, "confirmed_by": "name", "plan_hash":
    <hash from interrupt>}, {"correction": "..."}, or {"approved": False}.
    Only the caller can approve; model-supplied confirmation is discarded.

    Compare-all mode: start with {"compare_all": True, "request": COMPARE_ALL_REQUEST} (optionally "screen_options").
    A deterministic screen (dynborrow.screening) assesses the covariates, lists every method with its availability and
    drafts a plan with every available method; that plan goes through the same validation, review and execution. At
    review the analyst can also answer {"screen_options": {...}} to change margins, parameters, the method set or the
    parameter grids ("grids": True adds each method's main parameter at two more values), which
    reruns the screen. After execution a comparison table is built; with adapter=None the run ends there, otherwise the
    explanation agent explains it.
    """
    if not 1 <= max_attempts <= 5:
        raise ValueError("max_attempts must be between 1 and 5")
    dataset = copy.deepcopy(dataset)
    check_dataset(dataset, dataset_dir)
    register = register or MethodRegister()
    if example_only and (dataset["endpoint"]["type"] != "binary" or not dataset.get("historical")):
        raise ValueError("this example requires a binary dataset with historical controls")
    template = example_template(dataset, dataset_dir=dataset_dir) if example_only else None
    planning_prompt = (Path(__file__).parent / "prompts" / "planning_system.md").read_text(encoding="utf-8")
    filesystem = WorkspaceTools(REPO_ROOT, workspace_dir or
                                (out_root or RUNS_DIR) / "agent-workspaces" / uuid.uuid4().hex)
    connections = load_mcp_config() if mcp_config is None else mcp_config

    def _starting_draft(request: str) -> dict | None:
        """The code's recommendation, which the planning agent edits: every method that can run on this dataset, the
        anchors, register defaults or the platform's example values, and the choices left to the analyst as review
        questions (screening.comparison_plan). None when it cannot be built; the agent then drafts from scratch.
        The platform's example decision rule is left out: whether to decide and at which cut-off is the analyst's
        (planning prompt, rule 9). With the example rule in the draft the agent kept its 0.975 cut-off for a request
        that named a decision without one, instead of asking (benchmark M03, 2026-11-18)."""
        try:
            plan = comparison_plan(dataset, register, dataset_dir, request_text=request)
        except (ValueError, KeyError, TypeError):
            return None
        # the draft drops the example rule, and with it the question about that rule's cut-off
        plan["review_questions"] = [q for q in plan["review_questions"] if q not in decision_rule_questions(plan)]
        plan["decision_rules"] = []
        # A choice the draft leaves unset runs at the method's documented default for this endpoint; the screen's
        # question names that default (screening.UNSET_DEFAULTS, empty since PS_SAM 1.2 made the continuous delta
        # required), and the prompt (rule 3) lets the agent use it.
        return plan

    def draft(state: WorkflowState) -> dict:
        box = PlanningToolbox(dataset, register, backend_name=adapter.provider,
                              model=adapter.model or "CLI default", dataset_dir=dataset_dir)
        received_at = state.get("received_at") or _now()
        corrections = state.get("corrections", [])
        context = {
            "request": state["request"], "corrections": [c["text"] for c in corrections],
            "plan_schema": load_schema("plan"), "example_template": template,
            "starting_draft": template if example_only else _starting_draft(state["request"]),
            "previous_output": state.get("previous_output"), "feedback": state.get("feedback"),
        }
        instructions = planning_prompt
        if example_only:
            instructions += " This example supports only NO_BORROW, FULL_POOL and analytic PP_FIXED, without sensitivity runs."

        def prepare(plan):
            if isinstance(plan, str):
                plan = json.loads(plan)
            if not isinstance(plan, dict):
                raise TypeError("plan must be an object")
            plan["status"] = "draft"
            plan.pop("confirmation", None)
            # host-owned: the request verbatim, when it arrived, and each analyst correction with its time
            plan["request"] = {"text": state["request"], "received_at": received_at}
            if corrections:
                plan["request"]["corrections"] = copy.deepcopy(corrections)
            if example_only and (any(c["method_id"] not in EXAMPLE_METHODS or
                    c.get("params", {}).get("engine", "analytic") != "analytic"
                    for c in plan.get("configurations", [])) or plan.get("sensitivity")):
                raise ValueError("example supports only the three analytic methods, without sensitivity runs")
            return plan

        result = run_agent(adapter, box, stage="draft", prompt=instructions, context=context,
                           filesystem=filesystem, mcp_config=connections, max_attempts=max_attempts,
                           max_model_calls=max_model_calls, prepare_plan=prepare, external_tools=external_tools)
        common = {"plan_attempts": result.attempts, "trace": state.get("trace", []) + [result.trace("draft")],
                  "received_at": received_at, "workspace": str(filesystem.workspace),
                  "feedback": None, "previous_output": None}
        if result.accepted:
            plan = register.pin_plan(box.submitted_plan, dataset["endpoint"]["type"], dataset)   # what the analyst approves runs
            plan["agent"]["model"] = _drafting_model(result.records) or adapter.model or "CLI default"
            if getattr(adapter, "effort", None):
                plan["agent"]["effort"] = adapter.effort
            return {**common, "plan": plan, "status": "needs_review", "error": None, "warning": None,
                    "revision_failed": False}
        if state.get("previous_output") and state.get("plan"):
            # A failed revision keeps the plan under review: it can still be confirmed, or corrected again.
            return {**common, "plan": state["plan"], "status": "needs_review", "error": None, "revision_failed": True,
                    "corrections": corrections[:-1],
                    "warning": f"The revision failed ({result.error}); the previous plan is unchanged and can still be confirmed."}
        return {**common, "plan": None, "status": "failed", "error": result.error}

    def screen(state: WorkflowState) -> dict:
        """Deterministic: covariate assessment, every method's availability, and a plan with all available methods."""
        options = state.get("screen_options") or {}
        covariates = assess_covariates(dataset, dataset_dir)
        methods = method_overview(dataset, register, dataset_dir, covariates)
        try:
            plan = comparison_plan(dataset, register, dataset_dir, clinical_margin=options.get("clinical_margin"),
                                   overrides=options.get("overrides"), exclude=tuple(options.get("exclude", ())),
                                   grids=options.get("grids"), decision_probability=options.get("decision_probability"),
                                   request_text=state.get("request") or COMPARE_ALL_REQUEST)
        except (ValueError, KeyError, TypeError) as exc:
            return {"status": "failed", "error": f"screening failed: {exc}",
                    "screening": {"covariates": covariates, "methods": methods}}
        return {"screening": {"covariates": covariates, "methods": methods}, "plan": plan, "status": "screened"}

    def load_plan(state: WorkflowState) -> dict:
        """Deterministic example plans pass the same validation and review boundary."""
        box = PlanningToolbox(dataset, register, dataset_dir=dataset_dir)
        plan = copy.deepcopy(state["plan"])
        plan["status"] = "draft"
        plan.pop("confirmation", None)
        check = box.validate_plan(plan)
        if not check["ok"]:
            return {"status": "failed", "error": "; ".join(check["problems"])}
        request = plan["request"]
        return {"plan": register.pin_plan(check["normalised_plan"], dataset["endpoint"]["type"], dataset), "request": request["text"],
                "received_at": request.get("received_at"), "corrections": copy.deepcopy(request.get("corrections", [])),
                "status": "needs_review", "error": None, "warning": None, "workspace": str(filesystem.workspace)}

    def review(state: WorkflowState) -> dict:
        plan = copy.deepcopy(state["plan"])
        blocking = [m for m in plan.get("missing_specifications", []) if m.get("blocking", True)]
        digest = plan_hash(plan)
        question = {"kind": "clarification" if blocking else "confirmation",
                    "plan": plan, "plan_hash": digest, "blocking": blocking}
        if state.get("screening"):
            question["screening"] = state["screening"]
        answer = interrupt(question)
        if not isinstance(answer, dict):
            return {"status": "failed", "error": "Review response must be an object"}
        if state.get("compare_all") and isinstance(answer.get("screen_options"), dict):
            return {"status": "rescreen", "screen_options": answer["screen_options"]}
        if isinstance(answer.get("correction"), str) and answer["correction"].strip():
            if adapter is None:
                return {"status": "failed", "error": "A text correction needs the planning agent (no model configured); "
                        "answer with screen_options to change the compare-all plan"}
            return {"status": "retry_plan", "corrections": state.get("corrections", []) +
                    [{"text": answer["correction"].strip(), "at": _now()}], "plan_attempts": 0,
                    "previous_output": {"plan_json": json.dumps(plan)}, "feedback": None}
        if answer.get("approved") is not True:
            return {"status": "cancelled"}
        if blocking or answer.get("plan_hash") != digest or not answer.get("confirmed_by"):
            return {"status": "failed", "error": "Confirmation requires a matching plan hash, "
                    "an analyst name, and no blocking missing specifications"}
        plan["status"] = "confirmed"
        plan["confirmation"] = {"confirmed_by": str(answer["confirmed_by"]),
                                "confirmed_at": dt.datetime.now().isoformat(timespec="seconds"),
                                "plan_hash": digest}
        return {"plan": plan, "approved_hash": digest, "status": "confirmed"}

    def execute(state: WorkflowState) -> dict:
        plan = state["plan"]
        try:
            if (plan_hash(plan) != state.get("approved_hash") or
                    (plan.get("confirmation") or {}).get("plan_hash") != state.get("approved_hash")):
                raise ExecutionRefused("plan changed after confirmation")
            record = run_plan(plan, dataset, register=register, out_root=out_root,
                              dataset_dir=dataset_dir, workers=workers, on_status=on_status).to_dict()
        except (ExecutionRefused, ValueError, OSError) as exc:
            return {"status": "failed", "error": str(exc)}
        failed = [r for r in record["results"] if r.get("status") != "ok"]
        reasons = "; ".join(f"{r['config_id']}: {r.get('error', r.get('status'))}" for r in failed)
        if len(failed) == len(record["results"]):
            return {"record": record, "status": "failed",
                    "error": "Engine execution failed: " + (reasons or "the run returned no configurations")}
        # Some configurations ran: explain those (explain.py marks the failed ones) and say which failed.
        warning = (f"{len(failed)} of {len(record['results'])} configurations failed and are not explained: {reasons}"
                   if failed else None)
        return {"record": record, "status": "executed", "warning": warning, "feedback": None, "previous_output": None}

    def explain(state: WorkflowState) -> dict:
        # A failed configuration enters the explanation by its identity and error only: a result that failed the
        # result-schema check keeps its rejected estimates, which must never become quotable references.
        results = [r if r.get("status") == "ok" else
                   {k: r[k] for k in ("schema_version", "config_id", "method_id", "method_version", "status", "error") if k in r}
                   for r in state["record"]["results"]]
        box = ExplanationToolbox(state["plan"], results, dataset, register, max_attempts=max_attempts)
        failed = [{"config_id": r["config_id"], "method_id": r.get("method_id")} for r in results if r.get("status") != "ok"]
        request = state["plan"]["request"]
        context = {"request": request["text"]}
        if request.get("corrections"):     # accepted corrections bind the explanation too (e.g. "explain in Chinese")
            context["corrections"] = [c["text"] for c in request["corrections"]]
        if state.get("screening"):
            cov = state["screening"]["covariates"]
            context["covariate_assessment"] = {"verdict": cov["verdict"], "summary": cov["summary"], "flags": cov.get("flags", [])}
            context["covariate_aware_methods_available"] = [m["method_id"] for m in state["screening"]["methods"]
                                                            if m["uses_covariates"] and m["available"]]
        if failed:
            context["failed_configurations"] = failed
            context["note"] = ("These configurations failed and have no results: name them in one sentence, "
                               "without numbers, and explain the others.")
        if state.get("explain_context"):     # e.g. the primary analysis fixed before the run and the rule's conclusion
            clash = sorted(set(state["explain_context"]) & set(context))
            if clash:                         # extra context adds keys; it never replaces the request or the failures
                raise ValueError(f"explain_context may not replace {', '.join(clash)}")
            context.update(state["explain_context"])
        result = run_agent(adapter, box, stage="explain",
                           prompt=EXPLAIN_PROMPT_PATH.read_text(encoding="utf-8"),
                           context=context,
                           filesystem=filesystem, mcp_config=connections, max_attempts=max_attempts,
                           max_model_calls=max_model_calls, external_tools=external_tools)
        return {"explanation_attempts": result.attempts,
                "trace": state.get("trace", []) + [result.trace("explain")],
                "status": "complete" if result.accepted else "failed", "error": result.error,
                "explanation": box.explanation, "feedback": None, "previous_output": None,
                "workspace": str(filesystem.workspace)}

    def compare(state: WorkflowState) -> dict:
        """Deterministic: one row per configuration, numbers copied from the engine results."""
        table = comparison_table(state["record"]["results"], state["plan"], dataset, register)
        return {"comparison": table, "status": "executed" if adapter is not None else "complete"}

    graph = StateGraph(WorkflowState)
    for name, node in (("draft", draft), ("review", review), ("execute", execute), ("explain", explain)):
        graph.add_node(name, node)
    graph.add_node("load_plan", load_plan)
    graph.add_node("screen", screen)
    graph.add_node("compare", compare)
    graph.add_conditional_edges(START, lambda s: "screen" if s.get("compare_all") else ("load_plan" if s.get("plan") else "draft"))
    graph.add_conditional_edges("screen", lambda s: "load_plan" if s["status"] == "screened" else END)
    graph.add_conditional_edges("load_plan", lambda s: "review" if s["status"] == "needs_review" else END)
    graph.add_conditional_edges("draft", lambda s: {"needs_review": "review", "retry_plan": "draft"}.get(s["status"], END))
    graph.add_conditional_edges("review", lambda s: {"confirmed": "execute", "retry_plan": "draft",
                                                     "rescreen": "screen"}.get(s["status"], END))
    graph.add_conditional_edges("execute", lambda s: END if s["status"] != "executed" else
                                ("compare" if s.get("compare_all") else "explain"))
    graph.add_conditional_edges("compare", lambda s: "explain" if s["status"] == "executed" else END)
    graph.add_conditional_edges("explain", lambda s: "explain" if s["status"] == "retry_explanation" else END)
    return graph.compile(checkpointer=InMemorySaver())


def build_comparison_workflow(adapter: GenerationAdapter | None, dataset: dict, **kwargs):
    """The compare-all workflow; start it with comparison_start(...). adapter=None stops after the comparison table."""
    return build_workflow(adapter, dataset, **kwargs)


def comparison_start(screen_options: dict | None = None, request: str | None = None) -> WorkflowState:
    """Initial state of the compare-all workflow."""
    return {"compare_all": True, "request": request or COMPARE_ALL_REQUEST, "screen_options": screen_options or {}}


def build_example_workflow(adapter: GenerationAdapter, dataset: dict, **kwargs):
    """Keep the bundled smoke task restricted to its three analytic binary methods."""
    return build_workflow(adapter, dataset, example_only=True, **kwargs)
