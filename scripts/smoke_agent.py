"""Smoke test: draft a plan with a live backend, confirm, execute, check plan/execution correspondence."""
import json, sys, time
from pathlib import Path

from dynborrow import EXAMPLES_DIR, RUNS_DIR
from dynborrow.agent.backends import make_backend
from dynborrow.agent.orchestrator import PlanningSession

backend = sys.argv[1] if len(sys.argv) > 1 else "claude"
dataset_name = sys.argv[2] if len(sys.argv) > 2 else "synthetic_concordant_v1"
request = sys.argv[3] if len(sys.argv) > 3 else ("Compare no borrowing, full pooling, a fixed power prior with a0 = 0.5, and a robust MAP prior "
                                                 "with a 20% robust weight for the control response rate and the risk difference. 95% credible intervals.")
ds_path = EXAMPLES_DIR / "datasets" / f"{dataset_name}.json"
ds = json.loads(ds_path.read_text())
s = PlanningSession(ds, make_backend(backend), dataset_dir=ds_path.parent)
t0 = time.time()
res = s.draft(request)
print("DRAFT:", res.summary())
print("tool calls:", [c["name"] for c in res.trace.tool_calls])
if res.trace.error: print("ERROR:", res.trace.error)
print("assistant text:", (res.trace.assistant_text or "")[:800])
if not res.plan: sys.exit(2)
print(json.dumps({k: res.plan[k] for k in ("configurations", "missing_specifications", "unsupported_requests", "review_questions", "decision_rules", "sensitivity") if k in res.plan}, indent=1))
if s.blocking_issues():
    print("blocking issues; not executing:", s.blocking_issues()); sys.exit(0)
s.confirm("smoke-test")
rec = s.execute(out_root=RUNS_DIR)
print(f"RUN {rec.run_id}: {sum(r['status']=='ok' for r in rec.results)}/{len(rec.results)} ok")
for r in rec.results:
    if r["status"] == "ok":
        rd = r["estimates"]["risk_difference"]; w = r["borrowing"]["weight"]
        print(f"  {r['config_id']:<22} {r['method_id']:<10} RD {rd['mean']:+.4f} [{rd['interval']['lower']:+.4f}, {rd['interval']['upper']:+.4f}]  weight={w['value'] if w else None} ({w['definition'] if w else ''})")
    else:
        print(f"  {r['config_id']:<22} FAILED {r['error'][:300]}")
print("correspondence:", s.correspondence())
print(f"total {time.time()-t0:.1f}s; usage={res.trace.usage}; cost={res.trace.cost_usd}")
