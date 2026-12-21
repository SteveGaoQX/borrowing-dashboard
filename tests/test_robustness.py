"""Robustness (task 4.8): failures stay local to one configuration or one tool call and are reported, never raised
through the run or the dashboard thread."""
import json
import subprocess

import pytest

from dynborrow.agent.adapters import AdapterResult
from dynborrow.agent.orchestrator import WorkflowSession
from dynborrow.agent.tools import PlanningToolbox
from dynborrow.engine import runner as R
from dynborrow.engine.remote import RemoteExecutionError
from dynborrow.register import MethodRegister


def _cfg(cid, method, params, role="comparator"):
    return {"config_id": cid, "method_id": method, "role": role, "params": params, "label": cid}


def _two_config_plan(dataset, plan_factory):
    return plan_factory(dataset, [_cfg("nb", "NO_BORROW", {"engine": "analytic"}, "anchor_no_borrowing"), _cfg("pp50", "PP_FIXED", {"a0": 0.5}, "primary")])


def _patched_run(monkeypatch, failing_cid, behaviour):
    """Replace subprocess.run inside the runner: the configuration whose envelope path names failing_cid misbehaves."""
    real = R.subprocess.run

    def fake(args, **kw):
        if any(str(a).endswith(f"{failing_cid}.envelope.json") for a in args):
            return behaviour(args, kw)
        return real(args, **kw)

    monkeypatch.setattr(R.subprocess, "run", fake)


def test_engine_crash_fails_only_that_configuration(dataset, plan_factory, tmp_path, monkeypatch):
    _patched_run(monkeypatch, "pp50", lambda args, kw: subprocess.CompletedProcess(args, 1, stdout="", stderr="Error: simulated engine crash"))
    rec = R.run_plan(_two_config_plan(dataset, plan_factory), dataset, MethodRegister(), out_root=tmp_path)
    by = {r["config_id"]: r for r in rec.results}
    assert by["nb"]["status"] == "ok"
    assert by["pp50"]["status"] == "failed" and "simulated engine crash" in by["pp50"]["error"]
    assert {c["config_id"] for c in rec.executed_calls} == {"nb", "pp50"}
    assert (tmp_path / rec.run_id / "record.json").exists()


def test_engine_timeout_is_reported_not_raised(dataset, plan_factory, tmp_path, monkeypatch):
    def hang(args, kw):
        raise subprocess.TimeoutExpired(cmd=args, timeout=kw.get("timeout"))

    _patched_run(monkeypatch, "pp50", hang)
    rec = R.run_plan(_two_config_plan(dataset, plan_factory), dataset, MethodRegister(), out_root=tmp_path, workers=2)
    by = {r["config_id"]: r for r in rec.results}
    assert by["nb"]["status"] == "ok"
    assert by["pp50"]["status"] == "failed" and "timed out" in by["pp50"]["error"]


def test_missing_r_runtime_is_reported(dataset, plan_factory, tmp_path, monkeypatch):
    monkeypatch.setattr(R, "RSCRIPT", "/nonexistent/Rscript")
    rec = R.run_plan(plan_factory(dataset, [_cfg("nb", "NO_BORROW", {"engine": "analytic"}, "anchor_no_borrowing")]), dataset, MethodRegister(), out_root=tmp_path)
    assert rec.results[0]["status"] == "failed" and "could not start the R engine" in rec.results[0]["error"]


def test_remote_failure_is_reported_per_configuration(dataset, plan_factory, tmp_path, monkeypatch):
    monkeypatch.setenv("DYNBORROW_FORCE_SITE", "rockfish")
    monkeypatch.setattr(R.RockfishRunner, "check", lambda self: {"host": "login03", "project_ok": True, "library_ok": True, "queued_jobs": 0})

    def boom(self, *a, **k):
        raise RemoteExecutionError("sbatch: error: Batch job submission failed: Invalid account")

    monkeypatch.setattr(R.RockfishRunner, "run_one", boom)
    rec = R.run_plan(_two_config_plan(dataset, plan_factory), dataset, MethodRegister(), out_root=tmp_path)
    assert all(r["status"] == "failed" and "remote execution failed" in r["error"] for r in rec.results)
    assert all(r["provenance"]["executed_on"] == "rockfish" for r in rec.results)
    assert any("site check: rockfish reachable" in n for n in rec.gate_notes)


def test_cluster_fits_keep_their_envelope_in_the_run_folder(dataset, plan_factory, tmp_path, monkeypatch):
    """reproduce.R and the Studio's analysis package read <config>.envelope.json and dataset.json from the run folder,
    for the configurations run on the cluster too; with parallel workers, dataset.json is complete before any starts."""
    monkeypatch.setenv("DYNBORROW_FORCE_SITE", "rockfish")
    monkeypatch.setattr(R.RockfishRunner, "check", lambda self: {"host": "login03", "project_ok": True, "library_ok": True, "queued_jobs": 0})
    sent, seen = {}, {}

    def submit(self, envelope, dataset, run_id, local_dir, on_status=None, extra_files=None):
        cid = envelope["config"]["config_id"]
        sent[cid] = envelope
        seen[cid] = json.loads((local_dir.parent / "dataset.json").read_text())   # what a worker finds when it starts
        raise RemoteExecutionError("not submitted in this test")

    monkeypatch.setattr(R.RockfishRunner, "run_one", submit)
    real_run_one, ready = R.run_one, []

    def probe(envelope, ds, run_dir, **kw):   # did run_plan finish dataset.json before this worker started?
        ready.append((run_dir / "dataset.json").exists())
        return real_run_one(envelope, ds, run_dir, **kw)

    monkeypatch.setattr(R, "run_one", probe)
    rec = R.run_plan(_two_config_plan(dataset, plan_factory), dataset, MethodRegister(), out_root=tmp_path, workers=2)
    run_dir = tmp_path / rec.run_id
    assert ready == [True, True]
    assert set(sent) == {"nb", "pp50"}
    for cid, envelope in sent.items():
        assert json.loads((run_dir / f"{cid}.envelope.json").read_text()) == envelope
        assert seen[cid] == json.loads((run_dir / "dataset.json").read_text())
    assert json.loads((run_dir / "dataset.json").read_text())["endpoint"] == dataset["endpoint"]


def test_tool_exception_is_returned_to_the_agent(dataset, monkeypatch):
    tb = PlanningToolbox(dataset, MethodRegister())
    monkeypatch.setattr(tb, "list_methods", lambda: (_ for _ in ()).throw(RuntimeError("register unavailable")))
    out = tb.dispatch("list_methods", {})
    assert "error" in out and "register unavailable" in out["error"]
    assert tb.dispatch("no_such_tool", {})["error"].startswith("unknown tool")
    assert [c.name for c in tb.calls] == ["list_methods", "no_such_tool"]
    assert tb.plan is None if hasattr(tb, "plan") else True


class _OfflineAdapter:
    """Reads the dataset on its first turn, then the endpoint goes away (the trace must keep that tool call)."""
    provider = "offline"
    model = "none"

    def __init__(self):
        self.calls = 0

    def generate(self, instructions, context, output_schema):
        self.calls += 1
        if self.calls == 1:
            return AdapterResult(self.provider, status="ok", data={"content": "", "tool_calls": [
                {"name": "describe_dataset", "arguments_json": "{}"}]})
        raise ConnectionError("LLM endpoint unreachable")


def test_backend_failure_yields_error_trace(dataset):
    s = WorkflowSession(dataset, _OfflineAdapter())
    res = s.draft("Compare no borrowing with full pooling.")
    assert res.plan is None and res.accepted is False
    assert "LLM endpoint unreachable" in res.trace.error
    assert res.trace.tool_calls and res.trace.tool_calls[0]["name"] == "describe_dataset" and res.trace.tool_calls[0]["ok"]
    assert "no plan submitted" in res.summary()
