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


class GenerationAdapter(Protocol):
    provider: str
    model: str | None

    def generate(self, instructions: str, context: Any, output_schema: dict): ...


class WorkflowState(TypedDict, total=False):
    request: str
    corrections: list[str]
    status: str
    error: str | None
    plan: dict
    approved_hash: str
    plan_attempts: int
    explanation_attempts: int
    feedback: Any
    previous_output: Any
    record: dict
    explanation: dict | None
    trace: list[dict]
    workspace: str


def example_template(dataset: dict, *, dataset_dir: Path | None = None) -> dict:
    """Reuse the established builder, keeping only the inexpensive example engines."""
    plan = example_plan(dataset, request_text=EXAMPLE_REQUEST, include_sensitivity=False,
                        dataset_dir=dataset_dir)
    plan["configurations"] = [c for c in plan["configurations"]
                              if c["method_id"] in EXAMPLE_METHODS]
    return plan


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

    def draft(state: WorkflowState) -> dict:
        box = PlanningToolbox(dataset, register, backend_name=adapter.provider,
                              model=adapter.model or "CLI default", dataset_dir=dataset_dir)
        context = {
            "request": state["request"], "corrections": state.get("corrections", []),
            "plan_schema": load_schema("plan"), "example_template": template,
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
            plan["request"] = {"text": state["request"] + "".join(
                "\nAnalyst correction: " + c for c in state.get("corrections", []))}
            if example_only and (any(c["method_id"] not in EXAMPLE_METHODS or
                    c.get("params", {}).get("engine", "analytic") != "analytic"
                    for c in plan.get("configurations", [])) or plan.get("sensitivity")):
                raise ValueError("example supports only the three analytic methods, without sensitivity runs")
            return plan

        result = run_agent(adapter, box, stage="draft", prompt=instructions, context=context,
                           filesystem=filesystem, mcp_config=connections, max_attempts=max_attempts,
                           max_model_calls=max_model_calls, prepare_plan=prepare, external_tools=external_tools)
        return {"plan_attempts": result.attempts, "error": result.error,
                "trace": state.get("trace", []) + [result.trace("draft")],
                "plan": box.submitted_plan, "status": "needs_review" if result.accepted else "failed",
                "workspace": str(filesystem.workspace), "feedback": None, "previous_output": None}

    def load_plan(state: WorkflowState) -> dict:
        """Deterministic example plans pass the same validation and review boundary."""
        box = PlanningToolbox(dataset, register, dataset_dir=dataset_dir)
        plan = copy.deepcopy(state["plan"])
        plan["status"] = "draft"
        plan.pop("confirmation", None)
        check = box.validate_plan(plan)
        if not check["ok"]:
            return {"status": "failed", "error": "; ".join(check["problems"])}
        return {"plan": check["normalised_plan"], "request": plan["request"]["text"],
                "status": "needs_review", "error": None, "workspace": str(filesystem.workspace)}

    def review(state: WorkflowState) -> dict:
        plan = copy.deepcopy(state["plan"])
        blocking = [m for m in plan.get("missing_specifications", []) if m.get("blocking", True)]
        digest = plan_hash(plan)
        answer = interrupt({"kind": "clarification" if blocking else "confirmation",
                            "plan": plan, "plan_hash": digest, "blocking": blocking})
        if not isinstance(answer, dict):
            return {"status": "failed", "error": "Review response must be an object"}
        if isinstance(answer.get("correction"), str) and answer["correction"].strip():
            return {"status": "retry_plan", "corrections": state.get("corrections", []) +
                    [answer["correction"].strip()], "plan_attempts": 0,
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
        if failed or not record["results"]:
            return {"record": record, "status": "failed", "error": "Engine execution failed: " +
                    "; ".join(f"{r['config_id']}: {r.get('error', r.get('status'))}" for r in failed)}
        return {"record": record, "status": "executed", "feedback": None, "previous_output": None}

    def explain(state: WorkflowState) -> dict:
        box = ExplanationToolbox(state["plan"], state["record"]["results"], dataset, register,
                                 max_attempts=max_attempts)
        result = run_agent(adapter, box, stage="explain",
                           prompt=EXPLAIN_PROMPT_PATH.read_text(encoding="utf-8"),
                           context={"request": state.get("request", state["plan"]["request"]["text"])},
                           filesystem=filesystem, mcp_config=connections, max_attempts=max_attempts,
                           max_model_calls=max_model_calls, external_tools=external_tools)
        return {"explanation_attempts": result.attempts,
                "trace": state.get("trace", []) + [result.trace("explain")],
                "status": "complete" if result.accepted else "failed", "error": result.error,
                "explanation": box.explanation, "feedback": None, "previous_output": None,
                "workspace": str(filesystem.workspace)}

    graph = StateGraph(WorkflowState)
    for name, node in (("draft", draft), ("review", review), ("execute", execute), ("explain", explain)):
        graph.add_node(name, node)
    graph.add_node("load_plan", load_plan)
    graph.add_conditional_edges(START, lambda s: "load_plan" if s.get("plan") else "draft")
    graph.add_conditional_edges("load_plan", lambda s: "review" if s["status"] == "needs_review" else END)
    graph.add_conditional_edges("draft", lambda s: {"needs_review": "review", "retry_plan": "draft"}.get(s["status"], END))
    graph.add_conditional_edges("review", lambda s: {"confirmed": "execute", "retry_plan": "draft"}.get(s["status"], END))
    graph.add_conditional_edges("execute", lambda s: "explain" if s["status"] == "executed" else END)
    graph.add_conditional_edges("explain", lambda s: "explain" if s["status"] == "retry_explanation" else END)
    return graph.compile(checkpointer=InMemorySaver())


def build_example_workflow(adapter: GenerationAdapter, dataset: dict, **kwargs):
    """Keep the bundled smoke task restricted to its three analytic binary methods."""
    return build_workflow(adapter, dataset, example_only=True, **kwargs)
