"""Re-score the saved plans of a benchmark run with the current scorer and annotations (no agent calls).
Usage: python scripts/rescore_benchmark.py benchmark/runs/<run_dir>"""
import json, sys
from pathlib import Path
import yaml
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from benchmark.score import score_plan  # noqa: E402
from dynborrow import REPO_ROOT  # noqa: E402

run_dir = Path(sys.argv[1]); spec = yaml.safe_load((REPO_ROOT / "benchmark" / "requests.yaml").read_text())
expect = {r["id"]: r for r in spec["requests"]}
rows = []
for f in sorted(run_dir.glob("*.json")):
    if f.name.startswith("summary"): continue
    d = json.loads(f.read_text()); rid = d["request"]["id"]
    sc = score_plan(d.get("plan"), expect[rid]["expect"])
    rows.append({"id": rid, "family": expect[rid]["family"], "score": round(sc["score"], 3), "n_checks": sc["n_checks"], "failed": [k for k, v in sc["checks"].items() if not v]})
    print(f"{rid:<4} {expect[rid]['family']:<11} score {sc['score']:.2f} ({sc['n_checks']} checks) failed={rows[-1]['failed']}")
summary = {"rescored_from": run_dir.name, "n": len(rows), "mean_score": round(sum(r["score"] for r in rows) / max(1, len(rows)), 3), "by_family": {}}
for fam in sorted({r["family"] for r in rows}):
    fr = [r for r in rows if r["family"] == fam]; summary["by_family"][fam] = {"n": len(fr), "mean_score": round(sum(r["score"] for r in fr) / len(fr), 3)}
(run_dir / "summary_rescored.json").write_text(json.dumps({"summary": summary, "rows": rows}, indent=1))
print(json.dumps(summary, indent=1))
