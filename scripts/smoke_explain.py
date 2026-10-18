"""Live smoke of the explanation step: run the example plan locally (analytic methods), then let the agent explain it.
Usage: python scripts/smoke_explain.py [dataset_name] [--backend claude]"""
import json, os, sys, time
os.environ.setdefault("DYNBORROW_FORCE_SITE", "local")
from dynborrow import EXAMPLES_DIR, RUNS_DIR
from dynborrow.agent.backends import make_backend
from dynborrow.agent.orchestrator import PlanningSession
from dynborrow.plans import example_plan
from dynborrow.register import MethodRegister

name = sys.argv[1] if len(sys.argv) > 1 and not sys.argv[1].startswith("--") else "synthetic_conflict_v1"
backend = sys.argv[sys.argv.index("--backend") + 1] if "--backend" in sys.argv else "claude"
ds_path = EXAMPLES_DIR / "datasets" / f"{name}.json"; ds = json.loads(ds_path.read_text())
s = PlanningSession(ds, make_backend(backend), MethodRegister(), dataset_dir=ds_path.parent)
s.plan = example_plan(ds, status="confirmed", include_sensitivity=False)
s.plan["configurations"] = [c for c in s.plan["configurations"] if c["method_id"] in ("NO_BORROW", "FULL_POOL", "PP_FIXED", "SAM", "NPP")]
s.plan["confirmation"] = {"confirmed_by": "smoke_explain", "confirmed_at": time.strftime("%Y-%m-%dT%H:%M:%S"), "plan_hash": "smoke"}
rec = s.execute(out_root=RUNS_DIR, workers=2)
print(f"run {rec.run_id}: {sum(r['status']=='ok' for r in rec.results)}/{len(rec.results)} ok")
t0 = time.time(); res = s.explain()
print(f"\n=== explanation ({'verified' if res.verified else 'UNVERIFIED'}; {res.attempts} attempt(s); {res.trace.turns} turns, {time.time()-t0:.0f}s; error={res.trace.error})\n")
print(res.text)
print("\ncheck:", json.dumps(res.check))
print("tool calls:", [c["name"] for c in res.trace.tool_calls])
