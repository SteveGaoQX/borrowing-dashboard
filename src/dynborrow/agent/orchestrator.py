"""Planning session: request -> draft plan (agent) -> analyst confirmation -> deterministic execution -> correspondence check."""
from __future__ import annotations

import datetime as dt
import json
from dataclasses import dataclass, field, asdict
from pathlib import Path

from ..engine.runner import RunRecord, run_plan
from ..provenance import plan_hash
from ..register import MethodRegister
from .backends.base import AgentTrace, LLMBackend
from .explain import EXPLAIN_PROMPT_PATH, ExplanationToolbox
from .tools import PlanningToolbox

PROMPT_PATH = Path(__file__).resolve().parent / "prompts" / "planning_system.md"


def system_prompt() -> str:
    return PROMPT_PATH.read_text()


@dataclass
class ExplainResult:
    text: str | None
    check: dict | None
    trace: AgentTrace
    verified: bool
    attempts: int
    run_id: str
    template: str | None = None   # what the agent wrote: the text with {{reference}} in place of every number


@dataclass
class DraftResult:
    plan: dict | None
    trace: AgentTrace
    accepted: bool

    def summary(self) -> str:
        if not self.plan:
            return f"no plan submitted ({self.trace.error or 'agent stopped without submit_plan'})"
        cfgs = ", ".join(f"{c['config_id']}={c['method_id']}{json.dumps(c.get('params', {})) if c.get('params') else ''}" for c in self.plan["configurations"])
        return (f"plan {self.plan['plan_id']}: {len(self.plan['configurations'])} configurations [{cfgs}]; "
                f"missing={len(self.plan.get('missing_specifications', []))} unsupported={len(self.plan.get('unsupported_requests', []))} "
                f"review={len(self.plan.get('review_questions', []))}; {self.trace.turns} turns, {len(self.trace.tool_calls)} tool calls, {self.trace.duration_s}s")


@dataclass
class PlanningSession:
    dataset: dict
    backend: LLMBackend
    register: MethodRegister = field(default_factory=MethodRegister)
    dataset_dir: Path | None = None
    plan: dict | None = None
    traces: list[AgentTrace] = field(default_factory=list)
    record: RunRecord | None = None
    history: list[dict] = field(default_factory=list)

    def _user_message(self, request_text: str, prior_plan: dict | None, correction: str | None) -> str:
        parts = [f"Analyst request:\n{request_text}", f"\nDataset under analysis: {self.dataset['dataset_id']} — call describe_dataset for details."]
        if prior_plan:
            parts.append("\nA previous draft exists (JSON below). The analyst asked for a correction; revise the plan accordingly and resubmit. "
                         "Keep request.text verbatim and append the correction to request.corrections.\n" + json.dumps(prior_plan))
        if correction:
            parts.append(f"\nAnalyst correction:\n{correction}")
        return "\n".join(parts)

    def draft(self, request_text: str, max_turns: int = 16) -> DraftResult:
        toolbox = PlanningToolbox(self.dataset, self.register, dataset_dir=self.dataset_dir)
        trace = self._run_backend(self._user_message(request_text, None, None), toolbox, max_turns)
        return self._finish(toolbox, trace, request_text, None)

    def revise(self, correction: str, max_turns: int = 16) -> DraftResult:
        if not self.plan:
            raise RuntimeError("no plan to revise")
        toolbox = PlanningToolbox(self.dataset, self.register, dataset_dir=self.dataset_dir)
        trace = self._run_backend(self._user_message(self.plan["request"]["text"], self.plan, correction), toolbox, max_turns)
        return self._finish(toolbox, trace, self.plan["request"]["text"], correction)


    def _run_backend(self, user_message: str, toolbox, max_turns: int, system: str | None = None) -> AgentTrace:
        """The backends catch their own errors; this guard covers anything that still escapes (network, SDK, bugs), so a
        failing LLM backend yields a trace with an error instead of an exception in the dashboard."""
        try:
            return self.backend.run(system or system_prompt(), user_message, toolbox, max_turns=max_turns)
        except Exception as e:
            return AgentTrace(backend=getattr(self.backend, "name", "unknown"), model=getattr(self.backend, "model", ""),
                              tool_calls=[{"name": c.name, "arguments": c.arguments, "ok": not (isinstance(c.result, dict) and "error" in c.result)}
                                          for c in getattr(toolbox, "calls", [])],
                              error=f"{type(e).__name__}: {e}")

    def _finish(self, toolbox: PlanningToolbox, trace: AgentTrace, request_text: str, correction: str | None) -> DraftResult:
        self.traces.append(trace)
        plan = toolbox.submitted_plan
        if plan:
            plan["request"]["text"] = request_text  # verbatim, whatever the agent wrote
            plan["request"].setdefault("received_at", dt.datetime.now().isoformat(timespec="seconds"))
            if correction:
                plan["request"].setdefault("corrections", []).append({"text": correction, "at": dt.datetime.now().isoformat(timespec="seconds")})
            plan["agent"]["trace_id"] = trace.raw.get("session_id")
            plan["status"] = "draft"
            self.plan = plan
            self.record = None
        self.history.append({"request": request_text, "correction": correction, "accepted": plan is not None, "trace": asdict(trace)})
        return DraftResult(plan=plan, trace=trace, accepted=plan is not None)

    def blocking_issues(self) -> list[str]:
        if not self.plan:
            return ["no plan"]
        return [f"{m['field']}: {m['question']}" for m in self.plan.get("missing_specifications", []) if m.get("blocking", True)]

    def confirm(self, confirmed_by: str) -> dict:
        if not self.plan:
            raise RuntimeError("no plan to confirm")
        issues = self.blocking_issues()
        if issues:
            raise RuntimeError("plan has blocking missing specifications: " + "; ".join(issues))
        self.plan["status"] = "confirmed"
        self.plan["confirmation"] = {"confirmed_by": confirmed_by, "confirmed_at": dt.datetime.now().isoformat(timespec="seconds"), "plan_hash": plan_hash(self.plan)}
        return self.plan

    def execute(self, out_root: Path | None = None, workers: int = 1, on_status=None) -> RunRecord:
        if not self.plan or self.plan.get("status") != "confirmed":
            raise RuntimeError("plan must be confirmed before execution")
        self.record = run_plan(self.plan, self.dataset, self.register, out_root=out_root, workers=workers, dataset_dir=self.dataset_dir, on_status=on_status)
        return self.record

    def execute_async(self, out_root: Path | None = None, workers: int = 1) -> dict:
        """Start execution in a background thread; progress is readable from `exec_state` (events per configuration)."""
        import threading
        if not self.plan or self.plan.get("status") != "confirmed":
            raise RuntimeError("plan must be confirmed before execution")
        state = {"status": "running", "started_at": dt.datetime.now().isoformat(timespec="seconds"), "events": [], "latest": {}, "error": None}
        self.exec_state = state

        def cb(config_id: str, st: str) -> None:
            state["events"].append((dt.datetime.now().strftime("%H:%M:%S"), config_id, st))
            state["latest"][config_id] = st

        def target() -> None:
            try:
                self.execute(out_root=out_root, workers=workers, on_status=cb)
                state["status"] = "done"
            except Exception as e:  # surfaced in the UI
                state["status"] = "failed"; state["error"] = f"{type(e).__name__}: {e}"
            state["finished_at"] = dt.datetime.now().isoformat(timespec="seconds")

        threading.Thread(target=target, daemon=True).start()
        return state

    def explain(self, max_turns: int = 16) -> "ExplainResult":
        """Agent explanation of the executed run; the agent writes references and the program fills in every number (task 4.9)."""
        if not self.plan or not self.record:
            raise RuntimeError("nothing to explain: execute a confirmed plan first")
        toolbox = ExplanationToolbox(self.plan, self.record.results, self.dataset, self.register)
        msg = (f"Explain the executed results of plan {self.plan['plan_id']} (run {self.record.run_id}) to the analyst. "
               f"The original request was: {self.plan['request']['text']!r}. Call get_results first, then submit_explanation.")
        trace = self._run_backend(msg, toolbox, max_turns, system=EXPLAIN_PROMPT_PATH.read_text())
        self.traces.append(trace)
        exp = toolbox.explanation
        self.explanation = ExplainResult(text=exp["text"] if exp else None, check=exp["check"] if exp else None, trace=trace,
                                         verified=bool(exp and exp["check"]["verified"]), attempts=toolbox.attempts, run_id=self.record.run_id,
                                         template=exp.get("template") if exp else None)
        return self.explanation

    def explain_async(self, max_turns: int = 16) -> dict:
        """Run explain() in a background thread; progress in `explain_state` (running / done / failed)."""
        import threading
        if not self.plan or not self.record:
            raise RuntimeError("nothing to explain: execute a confirmed plan first")
        state = {"status": "running", "started_at": dt.datetime.now().isoformat(timespec="seconds"), "error": None}
        self.explain_state = state

        def target() -> None:
            try:
                self.explain(max_turns=max_turns)
                state["status"] = "done"
            except Exception as e:  # surfaced in the UI
                state["status"] = "failed"; state["error"] = f"{type(e).__name__}: {e}"
            state["finished_at"] = dt.datetime.now().isoformat(timespec="seconds")

        threading.Thread(target=target, daemon=True).start()
        return state

    def correspondence(self) -> dict:
        """Does what ran equal what was confirmed? (configuration ids, methods, parameters after defaults)."""
        if not self.plan or not self.record:
            return {"checked": False}
        from ..engine.runner import expand_configurations
        ep = self.dataset["endpoint"]["type"]
        planned = {c["config_id"]: (c["method_id"], self.register.validate_params(c["method_id"], c.get("params"), ep)) for c in expand_configurations(self.plan)}
        executed = {c["config_id"]: (c["method_id"], c["params"]) for c in self.record.executed_calls}
        mismatches = [cid for cid in set(planned) | set(executed) if planned.get(cid) != executed.get(cid)]
        return {"checked": True, "n_planned": len(planned), "n_executed": len(executed), "mismatches": sorted(mismatches),
                "plan_hash_confirmed": self.plan.get("confirmation", {}).get("plan_hash"), "plan_hash_executed": self.record.plan_hash}
