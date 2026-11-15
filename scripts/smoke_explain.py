"""Live smoke of the explanation step: run the example plan locally (analytic methods), then let the agent explain it.
Usage: python scripts/smoke_explain.py [dataset_name] [--backend claude] [--all-configs] [--no-explain] [--out summary.json]
       python scripts/smoke_explain.py --run-dir <run folder> [--backend claude] [--out summary.json]
--all-configs keeps every configuration of the example plan (default: the analytic ones). --run-dir explains a run executed
elsewhere, from its folder (plan.json, record.json, dataset.json): the R engines run on Rockfish with --no-explain, the LLM
step runs where the backend is logged in (the laptop; Rockfish has no Claude login, 2026-10-27)."""
import json, os, sys, time
from pathlib import Path
os.environ.setdefault("DYNBORROW_FORCE_SITE", "local")
from dynborrow import EXAMPLES_DIR, RUNS_DIR
from dynborrow.agent.backends import make_backend
from dynborrow.agent.orchestrator import PlanningSession
from dynborrow.engine.runner import RunRecord
from dynborrow.plans import example_plan
from dynborrow.register import MethodRegister


def opt(flag):
    return sys.argv[sys.argv.index(flag) + 1] if flag in sys.argv else None


backend, run_dir = opt("--backend") or "claude", opt("--run-dir")
if run_dir:
    run_dir = Path(run_dir); ds = json.loads((run_dir / "dataset.json").read_text())
    s = PlanningSession(ds, make_backend(backend), MethodRegister(), dataset_dir=run_dir)
    s.plan = json.loads((run_dir / "plan.json").read_text())
    s.record = rec = RunRecord(**json.loads((run_dir / "record.json").read_text()))
else:
    name = sys.argv[1] if len(sys.argv) > 1 and not sys.argv[1].startswith("--") else "synthetic_conflict_v1"
    ds_path = EXAMPLES_DIR / "datasets" / f"{name}.json"; ds = json.loads(ds_path.read_text())
    s = PlanningSession(ds, make_backend(backend), MethodRegister(), dataset_dir=ds_path.parent)
    s.plan = example_plan(ds, status="confirmed", include_sensitivity=False, dataset_dir=ds_path.parent)  # data hash covers a participant file
    if "--all-configs" not in sys.argv:
        s.plan["configurations"] = [c for c in s.plan["configurations"] if c["method_id"] in ("NO_BORROW", "FULL_POOL", "PP_FIXED", "SAM", "NPP")]
    s.plan["confirmation"] = {"confirmed_by": "smoke_explain", "confirmed_at": time.strftime("%Y-%m-%dT%H:%M:%S"), "plan_hash": "smoke"}
    rec = s.execute(out_root=RUNS_DIR, workers=2)
print(f"run {rec.run_id}: {sum(r['status']=='ok' for r in rec.results)}/{len(rec.results)} ok" + ("" if run_dir else f" ({RUNS_DIR / rec.run_id})"))
if "--no-explain" in sys.argv:
    sys.exit(0)
t0 = time.time(); res = s.explain(); seconds = round(time.time() - t0, 1)
print(f"\n=== explanation ({'verified' if res.verified else 'UNVERIFIED'}; {res.attempts} attempt(s); {res.trace.turns} turns, {seconds:.0f}s; error={res.trace.error})\n")
print(res.text)
print("\n--- as the agent wrote it ---\n" + str(res.template))
print("\ncheck:", json.dumps(res.check))
print("tool calls:", [c["name"] for c in res.trace.tool_calls])
if opt("--out"):
    Path(opt("--out")).write_text(json.dumps({
        "dataset_id": ds.get("dataset_id"), "run_id": rec.run_id, "verified": res.verified, "attempts": res.attempts, "seconds": seconds,
        "turns": res.trace.turns, "model": res.trace.model, "error": res.trace.error, "check": res.check, "text": res.text, "template": res.template,
        "tool_calls": [c["name"] for c in res.trace.tool_calls]}, indent=1, ensure_ascii=False, default=str))
