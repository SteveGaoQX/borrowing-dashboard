"""Opt-in, small subscription smoke tests. Does not run R or change the dashboard.

Usage: python scripts/smoke_adapters.py --provider all
"""
from __future__ import annotations

import argparse
from dataclasses import asdict
from datetime import datetime, timezone
import json
from pathlib import Path
import platform
import sys
import uuid

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from dynborrow.agent.adapters import make_adapter  # noqa: E402


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--provider", choices=("codex", "claude_code", "all"), default="all")
    parser.add_argument("--model", help="Optional model override; select a single provider.")
    parser.add_argument("--timeout", type=float, default=180)
    parser.add_argument("--out", type=Path, help="Report JSON (default: runs/adapter_smoke/<id>.json)")
    args = parser.parse_args()
    if args.model and args.provider == "all":
        parser.error("--model requires a single --provider")
    expected = {"marker": uuid.uuid4().hex, "endpoint": "binary", "methods": ["NO_BORROW", "PP_FIXED"]}
    schema = {
        "type": "object", "additionalProperties": False,
        "properties": {"marker": {"type": "string"}, "endpoint": {"type": "string"},
                       "methods": {"type": "array", "items": {"type": "string"}}},
        "required": ["marker", "endpoint", "methods"],
    }
    report = {"started_at": datetime.now(timezone.utc).isoformat(), "platform": platform.system(), "results": []}
    providers = ("codex", "claude_code") if args.provider == "all" else (args.provider,)
    for provider in providers:
        print(f"Testing {provider} with its subscription login...", flush=True)
        result = make_adapter(provider, model=args.model, timeout=args.timeout).generate(
            "Copy marker, endpoint, and methods exactly from the supplied context. Do not compute statistics.",
            expected, schema,
        )
        row = asdict(result)
        row["passed"] = result.status == "ok" and result.data == expected
        report["results"].append(row)
        print(json.dumps({"provider": provider, "passed": row["passed"], "auth_mode": result.auth_mode,
                          "duration_s": result.duration_s, "error": result.error}, ensure_ascii=True), flush=True)
    report["passed"] = all(r["passed"] for r in report["results"])
    stamp = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%S")
    dest = args.out or Path(__file__).resolve().parents[1] / "runs" / "adapter_smoke" / f"{stamp}-{uuid.uuid4().hex[:6]}.json"
    dest.parent.mkdir(parents=True, exist_ok=True)
    dest.write_text(json.dumps(report, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    print(f"Report: {dest.resolve()}", flush=True)
    return 0 if report["passed"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
