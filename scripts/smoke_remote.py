"""Remote plumbing check: run a small confirmed plan on Rockfish (forced) and print provenance per configuration.
Usage: python scripts/smoke_remote.py [dataset_name] [method_ids comma-separated]"""
import json, os, sys, time
from pathlib import Path

os.environ["DYNBORROW_FORCE_SITE"] = "rockfish"
from dynborrow import EXAMPLES_DIR, RUNS_DIR
from dynborrow.engine.remote import RockfishRunner
from dynborrow.engine.runner import run_plan
from dynborrow.plans import example_plan
from dynborrow.register import MethodRegister

name = sys.argv[1] if len(sys.argv) > 1 else "synthetic_concordant_v1"
methods = (sys.argv[2].split(",") if len(sys.argv) > 2 else ["NO_BORROW", "PP_FIXED"])
ds_path = EXAMPLES_DIR / "datasets" / f"{name}.json"; ds = json.loads(ds_path.read_text())
print("cluster check:", RockfishRunner().check())
plan = example_plan(ds, status="confirmed", include_sensitivity=False)
plan["configurations"] = [c for c in plan["configurations"] if c["method_id"] in methods]
plan["plan_id"] = f"remote-smoke-{name}"
plan["confirmation"] = {"confirmed_by": "smoke_remote", "confirmed_at": time.strftime("%Y-%m-%dT%H:%M:%S"), "plan_hash": "smoke"}
t0 = time.time()
rec = run_plan(plan, ds, MethodRegister(), out_root=RUNS_DIR, workers=len(plan["configurations"]), dataset_dir=ds_path.parent)
print(f"run {rec.run_id}: {sum(r['status']=='ok' for r in rec.results)}/{len(rec.results)} ok in {time.time()-t0:.0f}s")
for r in rec.results:
    p = r.get("provenance", {})
    if r["status"] == "ok":
        rd = r["estimates"]["risk_difference"]; pt = rd.get("mean", rd.get("estimate"))
        print(f"  {r['config_id']:<12} {r['method_id']:<10} RD {pt:+.4f}  executed_on={p.get('executed_on')} job={p.get('slurm_job_id')} node={p.get('node')} R={p.get('r_version','')[:16]} runtime={p.get('runtime_s', 0):.1f}s")
    else:
        print(f"  {r['config_id']:<12} FAILED: {r['error'][:300]}")
print("executed_calls sites:", [(c["config_id"], c["site"]) for c in rec.executed_calls])
