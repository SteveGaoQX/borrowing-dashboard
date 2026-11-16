"""Explain an existing successful run with a subscription adapter; no engines are rerun."""
import argparse
import json
from pathlib import Path

from dynborrow.agent.adapters import make_adapter
from dynborrow.agent.orchestrator import WorkflowSession
from dynborrow.engine.runner import RunRecord

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("--run-dir", type=Path, required=True)
parser.add_argument("--provider", choices=("codex", "claude_code"), default="codex")
parser.add_argument("--model")
args = parser.parse_args()

def read(name):
    return json.loads((args.run_dir / name).read_text(encoding="utf-8"))

session = WorkflowSession(read("dataset.json"), make_adapter(args.provider, model=args.model),
                          dataset_dir=args.run_dir)
session.load_run(read("plan.json"), RunRecord(**read("record.json")))
result = session.explain()
print(result.text or result.trace.error)
raise SystemExit(0 if result.verified else 1)
