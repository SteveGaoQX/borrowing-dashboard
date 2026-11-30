"""Session bridge from Shiny/CLI to the subscription-backed LangGraph workflow."""
from __future__ import annotations

import copy
import datetime as dt
import json
import threading
import uuid
from dataclasses import dataclass, field
from pathlib import Path

from langgraph.types import Command

from .. import RUNS_DIR
from ..engine.runner import RunRecord, expand_configurations, gate_plan
from ..provenance import plan_hash
from ..register import MethodRegister
from .workflow import GenerationAdapter, build_workflow, comparison_start


@dataclass
class AgentTrace:
    backend: str
    model: str
    turns: int = 0
    tool_calls: list[dict] = field(default_factory=list)
    usage: dict = field(default_factory=dict)
    duration_s: float = 0
    error: str | None = None
    raw: dict = field(default_factory=dict)


@dataclass
class DraftResult:
    plan: dict | None
    trace: AgentTrace
    accepted: bool

    def summary(self) -> str:
        if not self.accepted:
            return f"no plan submitted ({self.trace.error or 'plan validation failed'})"
        return f"Plan ready for review: {len(self.plan['configurations'])} configurations; {self.trace.turns} model calls."


@dataclass
class ExplainResult:
    text: str | None
    check: dict | None
    trace: AgentTrace
    verified: bool
    attempts: int
    run_id: str
    template: str | None = None


class WorkflowSession:
    """One browser session owns one graph. Only Shiny's main thread touches reactives.

    A lock reserves each operation before its worker starts, so duplicate clicks cannot
    execute twice. Streamed graph updates publish the run before explanation finishes.
    """

    def __init__(self, dataset: dict, adapter: GenerationAdapter, register=None, *,
                 dataset_dir: Path | None = None, out_root: Path | None = None, workers: int = 4):
        self.dataset = copy.deepcopy(dataset)
        self.adapter = adapter
        self.register = register or MethodRegister()
        self.dataset_dir, self.out_root, self.workers = dataset_dir, out_root or RUNS_DIR, workers
        self._lock = threading.Lock()
        self.busy = False
        self._reset()

    def _reset(self):
        self.state = {}
        self.plan = self.record = self.explanation = None
        self.exec_state = self.explain_state = None
        self.traces = []
        self.error = self.warning = None
        self.graph = build_workflow(self.adapter, self.dataset, register=self.register,
                                    dataset_dir=self.dataset_dir, out_root=self.out_root,
                                    workers=self.workers, on_status=self._engine_status)
        self.config = {"configurable": {"thread_id": uuid.uuid4().hex}}

    def _launch(self, operation, *, background=False, activity="Running engines"):
        if not self._lock.acquire(blocking=False):
            raise RuntimeError("A task is already running in this session")
        self.busy = True
        self.activity = activity

        def run():
            try:
                return operation()
            except Exception as exc:
                self.error = f"{type(exc).__name__}: {exc}"
                for status in (self.exec_state, self.explain_state):
                    if status and status["status"] == "running":
                        status.update(status="failed", error=self.error)
                if not background:
                    raise
            finally:
                self.busy = False
                self._lock.release()

        if background:
            thread = threading.Thread(target=run, daemon=True)
            thread.start()
            return thread
        return run()

    def _trace(self, stage=None):
        records = [t for t in self.state.get("trace", []) if stage is None or t["stage"] == stage]
        return AgentTrace(self.adapter.provider, self.adapter.model or "CLI default",
                          sum(t.get("model_calls", 1) for t in records),
                          [c for t in records for c in t.get("tool_calls", [])],
                          records[-1].get("usage", {}) if records else {},
                          round(sum(t.get("duration_s", 0) for t in records), 3),
                          self.error, {"calls": records})

    def _drive(self, value):
        self.state = dict(self.graph.get_state(self.config).values)
        for update in self.graph.stream(value, self.config, stream_mode="updates"):
            for node, fields in update.items():
                if node == "__interrupt__":
                    continue
                self.state.update(fields)
                self.error = self.state.get("error")
                self.warning = self.state.get("warning")
                self.plan = self.state.get("plan")
                self.traces = [self._trace()]
                if "record" in fields:
                    self.record = RunRecord(**fields["record"])
                if node == "execute":
                    self.exec_state.update(status="done" if fields["status"] == "executed" else "failed",
                                           error=self.error)
                    if fields["status"] == "executed":
                        self.activity = "Explaining results"
                        self.explain_state = {"status": "running", "error": None}
                if node == "explain":
                    exp = self.state.get("explanation") or {}
                    self.explanation = ExplainResult(exp.get("text"), exp.get("check"), self._trace("explain"),
                        bool(exp.get("check", {}).get("verified")), self.state.get("explanation_attempts", 0),
                        self.record.run_id, exp.get("template"))
                    self.explain_state = {"status": "running" if fields["status"] == "retry_explanation"
                                          else "done" if fields["status"] == "complete" else "failed",
                                          "error": self.error}
        self.state = dict(self.graph.get_state(self.config).values)
        if self.record:
            (self.out_root / self.record.run_id).mkdir(parents=True, exist_ok=True)
            (self.out_root / self.record.run_id / "workflow.json").write_text(
                json.dumps(self.state, indent=2), encoding="utf-8")
        return self.state

    def _draft_result(self):
        # a failed revision leaves the previous plan under review, but the revision itself was not accepted
        accepted = self.state.get("status") == "needs_review" and not self.state.get("revision_failed")
        trace = self._trace("draft")
        if self.state.get("revision_failed"):
            trace.error = self.warning
        return DraftResult(self.plan if accepted else None, trace, accepted)

    def draft(self, request: str, *, background=False):
        def run():
            if not request.strip():
                raise ValueError("Enter an analyst request")
            self._reset()
            self._drive({"request": request})
            return self._draft_result()
        return self._launch(run, background=background, activity="Drafting plan")

    def load_plan(self, plan: dict, *, background=False):
        def run():
            self._reset()
            self._drive({"plan": copy.deepcopy(plan)})
            return self._draft_result()
        return self._launch(run, background=background, activity="Loading example plan")

    def compare_all(self, screen_options: dict | None = None, *, background=False):
        """Compare-all route: the deterministic screen drafts a plan with every available method (no model call) and
        stops at the same review as any other plan. Calling it again with other options screens again from scratch."""
        def run():
            self._reset()
            self._drive(comparison_start(screen_options))
            return self._draft_result()
        return self._launch(run, background=background, activity="Screening methods")

    def revise(self, correction: str, *, background=False):
        def run():
            if not self.plan or not correction.strip():
                raise ValueError("A plan and correction are required")
            if not self.graph.get_state(self.config).interrupts:
                previous = copy.deepcopy(self.plan)
                self._reset()
                self._drive({"plan": previous})
            self.record = self.explanation = self.exec_state = self.explain_state = None
            self._drive(Command(resume={"correction": correction}))
            return self._draft_result()
        return self._launch(run, background=background, activity="Revising plan")

    def blocking_issues(self) -> list[str]:
        if not self.plan:
            return ["no plan"]
        return [f"{m['field']}: {m['question']}" for m in self.plan.get("missing_specifications", [])
                if m.get("blocking", True)]

    def _approval(self, analyst: str) -> dict:
        if self.busy:
            raise RuntimeError("A task is already running in this session")
        interrupts = self.graph.get_state(self.config).interrupts
        if not interrupts:
            raise RuntimeError("Draft or revise a plan before confirming; this task has already run")
        review = interrupts[0].value
        if self.blocking_issues():
            raise ValueError("Cannot run: " + "; ".join(self.blocking_issues()))
        if plan_hash(self.plan) != review["plan_hash"]:
            raise ValueError("The plan changed; revise and review it again")
        if not analyst.strip():
            raise ValueError("Enter your name for the confirmation record")
        return {"approved": True, "confirmed_by": analyst.strip(), "plan_hash": review["plan_hash"]}

    def confirm_and_run(self, analyst: str, *, background=False):
        answer = self._approval(analyst)

        def run():
            self.exec_state = {"status": "running", "started_at": dt.datetime.now().isoformat(timespec="seconds"),
                               "latest": {}, "events": [], "error": None}
            self._drive(Command(resume=answer))
            if self.error and self.exec_state["status"] == "running":
                self.exec_state.update(status="failed", error=self.error)
            return self.record
        return self._launch(run, background=background)

    def _engine_status(self, config_id, status):
        if self.exec_state:
            self.exec_state["latest"][config_id] = status
            self.exec_state["events"].append((dt.datetime.now().strftime("%H:%M:%S"), config_id, status))

    def load_run(self, plan: dict, record: RunRecord):
        """Read an existing run for explanation; never execute it again."""
        def run():
            gate_plan(plan, self.dataset, self.register, dataset_dir=self.dataset_dir)
            if plan_hash(plan) != record.plan_hash or plan["dataset_ref"]["data_hash"] != record.data_hash:
                raise ValueError("Saved run does not match its plan and dataset")
            if not any(r["status"] == "ok" for r in record.results):
                raise ValueError("Explain requires at least one successful configuration")
            self._reset()
            self.plan, self.record = copy.deepcopy(plan), copy.deepcopy(record)
            failed = [r["config_id"] for r in record.results if r["status"] != "ok"]
            self.warning = (f"{len(failed)} of {len(record.results)} configurations failed and are not explained: "
                            + ", ".join(failed)) if failed else None
            self.state = {"plan": self.plan, "record": self.record.to_dict(), "status": "executed", "warning": self.warning}
            self.graph.update_state(self.config, self.state, as_node="execute")
        self._launch(run)

    def explain(self, *, background=False, extra_context: dict | None = None):
        """Retry explanation on an existing run without repeating the engines. `extra_context` adds keys to what the
        explanation reads (the Studio passes the primary analysis fixed before the run and the rule's conclusion); it may
        not replace the keys the explanation is built from (the request, corrections, failures ...)."""
        from .workflow import EXPLAIN_BASE_KEYS
        clash = sorted(set(extra_context or {}) & EXPLAIN_BASE_KEYS)
        if clash:
            raise ValueError(f"extra_context may not replace {', '.join(clash)}")

        def run():
            if not self.plan or not self.record or not any(r["status"] == "ok" for r in self.record.results):
                raise RuntimeError("Nothing to explain: at least one configuration must have run successfully")
            self.error = None
            self.explain_state = {"status": "running", "error": None}
            self.graph.update_state(self.config, {"status": "executed", "error": None,
                "explanation": None, "explanation_attempts": 0, "feedback": None,
                "previous_output": None, "explain_context": extra_context}, as_node="execute")
            self._drive(None)
            return self.explanation
        return self._launch(run, background=background, activity="Explaining results")

    def correspondence(self) -> dict:
        if not self.plan or not self.record:
            return {"checked": False}
        ep = self.dataset["endpoint"]["type"]
        planned = {c["config_id"]: (c["method_id"], self.register.validate_params(c["method_id"], c.get("params"), ep))
                   for c in expand_configurations(self.plan)}
        executed = {c["config_id"]: (c["method_id"], c["params"]) for c in self.record.executed_calls}
        mismatches = [cid for cid in set(planned) | set(executed) if planned.get(cid) != executed.get(cid)]
        if plan_hash(self.plan) != self.record.plan_hash:
            mismatches.append("plan hash")
        return {"checked": True, "mismatches": sorted(mismatches), "n_planned": len(planned),
                "n_executed": len(executed), "plan_hash_executed": self.record.plan_hash,
                "plan_hash_confirmed": (self.plan.get("confirmation") or {}).get("plan_hash")}
