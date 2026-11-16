"""Run a small LangGraph task with a subscription adapter and the real R engines."""
from __future__ import annotations

import argparse
import json
import os
import sys
import uuid
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from langgraph.types import Command

from dynborrow import EXAMPLES_DIR, RUNS_DIR
from dynborrow.agent.adapters import make_adapter
from dynborrow.agent.workflow import EXAMPLE_REQUEST, build_example_workflow, example_template
from dynborrow.engine import runner
from dynborrow.register import MethodRegister


def matches_example(plan: dict, template: dict) -> bool:
    """--confirm approves only the documented example's statistical specifications."""
    def specifications(value):
        return {key: value.get(key) for key in
                ("dataset_ref", "estimand", "execution", "decision_rules", "sensitivity")}

    def configs(value):
        register = MethodRegister()
        return sorted((c["method_id"], c["role"], json.dumps(
            register.validate_params(c["method_id"], c["params"], "binary"), sort_keys=True))
                      for c in value["configurations"])

    return (specifications(plan) == specifications(template) and configs(plan) == configs(template)
            and not plan.get("missing_specifications") and not plan.get("unsupported_requests"))


def check_harness(state: dict) -> dict:
    """Check successful calls and the requested edit, allowing additional Markdown notes."""
    calls = {t["name"] for stage in state["trace"] for t in stage["tool_calls"] if t["ok"]}
    required = {"read_file", "write_file", "edit_file", "mcp__statistics__get_statistical_method"}
    path = Path(state["workspace"]) / "analysis-note.md"
    content = path.read_text(encoding="utf-8") if path.is_file() else ""
    edited = "Reviewed analysis" in content and "Draft analysis" not in content
    return {"ok": not (required - calls) and edited,
            "missing_tools": sorted(required - calls), "edit_verified": edited}


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--provider", choices=("codex", "claude_code"), required=True)
    parser.add_argument("--model", help="Omit to use the subscription client's default model")
    parser.add_argument("--timeout", type=float, default=180, help="Seconds per adapter call")
    parser.add_argument("--confirm", action="store_true", help="Confirm only the exact bundled example")
    parser.add_argument("--rscript", type=Path, help="Rscript executable when it is not on PATH")
    parser.add_argument("--exercise-harness", action="store_true",
                        help="Also exercise workspace read/write/edit and our local statistics MCP server")
    args = parser.parse_args()
    if args.rscript:
        runner.RSCRIPT = str(args.rscript.resolve(strict=True))
    # This example always uses the local analytic engines, regardless of dashboard routing.
    os.environ["DYNBORROW_FORCE_SITE"] = "local"
    dataset_path = EXAMPLES_DIR / "datasets" / "synthetic_conflict_v1.json"
    dataset = json.loads(dataset_path.read_text(encoding="utf-8"))
    output = RUNS_DIR / "workflow_smoke" / f"{args.provider}-{uuid.uuid4().hex[:8]}"
    output.mkdir(parents=True)
    request = EXAMPLE_REQUEST
    if args.exercise_harness:
        os.environ["DYNBORROW_MCP_CONFIG"] = str(Path(__file__).resolve().parents[1] / "config/mcp.example.json")
        request += (
            " Before submitting the plan, read project/README.md (first 10 lines), "
            "call mcp__statistics__get_statistical_method for PP_FIXED, "
            "write workspace/analysis-note.md containing 'Draft analysis', read it for its hash, "
            "then edit that phrase to 'Reviewed analysis'. Keep the example statistical specifications."
        )
    graph = build_example_workflow(make_adapter(args.provider, model=args.model, timeout=args.timeout),
                                   dataset, dataset_dir=dataset_path.parent, out_root=output)
    config = {"configurable": {"thread_id": output.name}}

    def run(value):
        for update in graph.stream(value, config, stream_mode="updates"):
            for node, fields in update.items():
                if node != "__interrupt__":
                    print(f"{node}: {fields.get('status', '')}", flush=True)
        state = dict(graph.get_state(config).values)
        (output / "workflow.json").write_text(json.dumps(state, indent=2), encoding="utf-8")
        return state

    state = run({"request": request})
    while graph.get_state(config).interrupts:
        review = graph.get_state(config).interrupts[0].value
        print(json.dumps(review["plan"], indent=2), flush=True)
        if args.confirm:
            if review["kind"] != "confirmation" or not matches_example(
                    review["plan"], example_template(dataset, dataset_dir=dataset_path.parent)):
                print("Draft differs from the documented example; rerun without --confirm to review it.")
                print(f"Report: {output / 'workflow.json'}")
                return 1
            response = {"approved": True, "confirmed_by": "smoke_workflow --confirm",
                        "plan_hash": review["plan_hash"]}
        else:
            answer = input("Enter 'yes' to confirm, 'no' to cancel, or a correction: ").strip()
            response = ({"approved": answer.lower() == "yes", "confirmed_by": "interactive analyst",
                         "plan_hash": review["plan_hash"]} if answer.lower() in ("yes", "no", "")
                        else {"correction": answer})
        state = run(Command(resume=response))
    if (state.get("explanation") or {}).get("check", {}).get("verified"):
        print(state["explanation"]["text"])
    if state.get("error"):
        print(state["error"])
    print(f"Report: {output / 'workflow.json'}")
    if args.exercise_harness and state["status"] == "complete":
        check = check_harness(state)
        print(f"Harness check: {json.dumps(check)}")
        if not check["ok"]:
            return 1
    return 0 if state["status"] == "complete" else 1


if __name__ == "__main__":
    raise SystemExit(main())
