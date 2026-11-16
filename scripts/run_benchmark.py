"""Run the agent benchmark with a backend and score the submitted plans.
Usage: python scripts/run_benchmark.py --provider codex [--ids V01,M01] [--out benchmark/runs]"""
from __future__ import annotations

import argparse
import datetime as dt
import json
import sys
from dataclasses import asdict
from pathlib import Path

import yaml

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from benchmark.score import score_plan
from dynborrow import REPO_ROOT
from dynborrow.agent.adapters import make_adapter
from dynborrow.agent.orchestrator import WorkflowSession

ap = argparse.ArgumentParser()
ap.add_argument("--provider", "--backend", dest="provider", choices=("codex", "claude_code"), default="codex")
ap.add_argument("--ids", default="")
ap.add_argument("--file", default="benchmark/requests.yaml")
ap.add_argument("--out", default="benchmark/runs")
args = ap.parse_args()

spec = yaml.safe_load((REPO_ROOT / args.file).read_text())
wanted = set(filter(None, args.ids.split(",")))
out_dir = REPO_ROOT / args.out / (dt.datetime.now().strftime("%Y%m%dT%H%M%S") + f"-{args.provider}")
out_dir.mkdir(parents=True)
adapter = make_adapter(args.provider)
rows = []
for req in spec["requests"]:
    if wanted and req["id"] not in wanted:
        continue
    ds_path = REPO_ROOT / spec["datasets"][req["dataset"]]
    ds = json.loads(ds_path.read_text())
    s = WorkflowSession(ds, adapter, dataset_dir=ds_path.parent)
    res = s.draft(req["text"])
    sc = score_plan(res.plan, req["expect"])
    (out_dir / f"{req['id']}.json").write_text(json.dumps({"request": req, "plan": res.plan, "trace": asdict(res.trace), "score": sc}, indent=1, default=str))
    rows.append({"id": req["id"], "family": req["family"], "submitted": sc["submitted"], "score": round(sc["score"], 3), "n_checks": sc["n_checks"],
                 "failed": [k for k, v in sc["checks"].items() if not v], "turns": res.trace.turns, "seconds": res.trace.duration_s, "error": res.trace.error})
    print(f"{req['id']:<4} {req['family']:<11} score {sc['score']:.2f} ({sc['n_checks']} checks) {res.trace.turns} turns {res.trace.duration_s}s  failed={rows[-1]['failed']}")
summary = {"backend": args.provider, "model": adapter.model, "n": len(rows), "mean_score": round(sum(r["score"] for r in rows) / max(1, len(rows)), 3),
           "by_family": {}}
for fam in sorted({r["family"] for r in rows}):
    fr = [r for r in rows if r["family"] == fam]
    summary["by_family"][fam] = {"n": len(fr), "mean_score": round(sum(r["score"] for r in fr) / len(fr), 3)}
(out_dir / "summary.json").write_text(json.dumps({"summary": summary, "rows": rows}, indent=1))
print(json.dumps(summary, indent=1)); print("saved to", out_dir)
