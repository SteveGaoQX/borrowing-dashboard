"""Live smoke of the explanation step through a subscription CLI (Codex or Claude Code); no API key.

Usage:
  python scripts/smoke_explain.py [dataset_name] [--provider claude_code|codex] [--model M] [--effort E]
                                  [--all-configs] [--no-explain] [--out summary.json]
  python scripts/smoke_explain.py --run-dir <run folder> [--provider ...] [--out summary.json]

Without --run-dir the example plan of the dataset (default synthetic_conflict_v1) runs on the local engines, the analytic
configurations only unless --all-configs, and the agent then explains it. --no-explain stops after the engines, e.g. on
Rockfish, which has no subscription login; explain the saved run folder later with --run-dir where a CLI is logged in.
--run-dir explains a finished run from its folder (plan.json, record.json, dataset.json) without running engines again.
--backend is accepted for --provider, and "claude" for claude_code.
"""
from __future__ import annotations

import argparse
import datetime as dt
import json
import os
import sys
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
os.environ.setdefault("DYNBORROW_FORCE_SITE", "local")

from dynborrow import EXAMPLES_DIR, RUNS_DIR
from dynborrow.engine.runner import RunRecord, run_plan
from dynborrow.plans import example_plan
from dynborrow.provenance import plan_hash

ANALYTIC = ("NO_BORROW", "FULL_POOL", "PP_FIXED", "SAM", "NPP")


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("dataset", nargs="?", default="synthetic_conflict_v1")
    ap.add_argument("--provider", "--backend", dest="provider", default="claude_code",
                    choices=("claude_code", "claude", "codex"))
    ap.add_argument("--model")
    ap.add_argument("--effort")
    ap.add_argument("--run-dir", type=Path)
    ap.add_argument("--all-configs", action="store_true")
    ap.add_argument("--no-explain", action="store_true")
    ap.add_argument("--out", type=Path)
    args = ap.parse_args()

    if args.run_dir:
        if args.no_explain:
            ap.error("--no-explain does nothing with --run-dir")
        read = lambda name: json.loads((args.run_dir / name).read_text(encoding="utf-8"))
        ds, plan, rec = read("dataset.json"), read("plan.json"), RunRecord(**read("record.json"))
        dataset_dir = args.run_dir
    else:
        ds_path = EXAMPLES_DIR / "datasets" / f"{args.dataset}.json"
        ds, dataset_dir = json.loads(ds_path.read_text(encoding="utf-8")), ds_path.parent
        plan = example_plan(ds, include_sensitivity=False, dataset_dir=dataset_dir)
        if not args.all_configs:
            plan["configurations"] = [c for c in plan["configurations"] if c["method_id"] in ANALYTIC]
        plan["status"] = "confirmed"
        plan["confirmation"] = {"confirmed_by": "smoke_explain", "confirmed_at": dt.datetime.now().isoformat(timespec="seconds")}
        plan["confirmation"]["plan_hash"] = plan_hash(plan)
        rec = run_plan(plan, ds, out_root=RUNS_DIR, workers=2, dataset_dir=dataset_dir)
        args.run_dir = RUNS_DIR / rec.run_id   # where the saved run lives, for a later --run-dir
    n_ok = sum(r["status"] == "ok" for r in rec.results)
    print(f"run {rec.run_id}: {n_ok}/{len(rec.results)} ok ({args.run_dir})")
    if args.no_explain:
        return 0 if n_ok else 1

    from dynborrow.agent.adapters import make_adapter
    from dynborrow.agent.orchestrator import WorkflowSession
    provider = "claude_code" if args.provider == "claude" else args.provider
    session = WorkflowSession(ds, make_adapter(provider, model=args.model, effort=args.effort), dataset_dir=dataset_dir)
    session.load_run(plan, rec)
    t0 = time.time()
    res = session.explain()
    seconds = round(time.time() - t0, 1)
    print(f"\n=== explanation ({'verified' if res.verified else 'UNVERIFIED'}; {res.attempts} submission(s); "
          f"{res.trace.turns} model calls, {seconds:.0f}s; error={res.trace.error})\n")
    print(res.text)
    print("\n--- as the agent wrote it ---\n" + str(res.template))
    print("\ncheck:", json.dumps(res.check))
    print("tool calls:", [c["name"] for c in res.trace.tool_calls])
    if args.out:
        args.out.write_text(json.dumps({
            "dataset_id": ds.get("dataset_id"), "run_id": rec.run_id, "verified": res.verified, "attempts": res.attempts,
            "seconds": seconds, "model_calls": res.trace.turns, "provider": provider, "model": res.trace.model,
            "error": res.trace.error, "check": res.check, "text": res.text, "template": res.template,
            "tool_calls": [c["name"] for c in res.trace.tool_calls]}, indent=1, ensure_ascii=False, default=str), encoding="utf-8")
    return 0 if res.verified else 1


if __name__ == "__main__":
    raise SystemExit(main())
