"""Compare every available borrowing method on one dataset, through the LangGraph workflow's compare-all mode.

    python scripts/demo_compare_all.py                                   # imbalanced example, no model, asks to confirm
    python scripts/demo_compare_all.py --dataset examples/datasets/synthetic_conflict_v1.json --yes
    python scripts/demo_compare_all.py --provider claude_code --yes       # adds the explanation agent (subscription)

Steps: covariate assessment -> every method's availability -> a plan with all available methods -> analyst confirmation
(the LangGraph review interrupt) -> R engines -> comparison table -> (with --provider) the explanation agent.
Writes report.md and workflow.json under runs/compare_all/<run>/. Every number in the tables comes from the screening
code or an engine result; with --provider the explanation's numbers are filled in and checked by the program.
"""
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
from dynborrow.agent.workflow import build_comparison_workflow, comparison_start
from dynborrow.screening import prior_ess_note, prior_ess_unit


def fmt(x, digits=3):
    if x is None:
        return "–"
    if isinstance(x, bool):
        return "yes" if x else "no"
    if isinstance(x, float):
        return f"{x:.{digits}f}"
    return str(x)


def interval(s: dict | None) -> str:
    if not s or s.get("point") is None:
        return "–"
    lo, hi = s.get("lower"), s.get("upper")
    return f"{s['point']:.3f} [{lo:.3f}, {hi:.3f}]" if lo is not None and hi is not None else f"{s['point']:.3f}"


def table(header: list[str], rows: list[list[str]]) -> str:
    out = ["| " + " | ".join(header) + " |", "|" + "|".join("---" for _ in header) + "|"]
    out += ["| " + " | ".join(r) + " |" for r in rows]
    return "\n".join(out)


def screening_md(screening: dict) -> str:
    cov = screening["covariates"]
    parts = ["## 1. Covariate assessment", "", f"**Verdict: {cov['verdict']}.** {cov['summary']}", ""]
    if cov.get("balance"):
        parts += [table(["covariate", "type", "mean (current)", "mean (external)", "SMD", "imbalance"],
                        [[r["covariate"], r["type"], fmt(r["mean_current"]), fmt(r["mean_external"]), fmt(r["smd"], 2), r["imbalance"]]
                         for r in cov["balance"]]), ""]
        ps = cov["propensity"]
        parts += [f"Propensity score of trial membership: c-statistic {ps['c_statistic']:.2f}; "
                  f"{ps['external_outside_current_range']:.0%} of the external controls outside the current trial's range.", ""]
    for f in cov.get("flags", []):
        parts.append(f"- ⚠ {f}")
    parts += ["", "## 2. Methods", "",
              table(["method", "status", "uses covariates", "available", "why not / note"],
                    [[m["method_id"], m["status"], fmt(m["uses_covariates"]), fmt(m["available"]),
                      "; ".join(m["reasons"]) or m["covariate_note"]] for m in screening["methods"]]), ""]
    return "\n".join(parts)


def decision_heading(rows: list[dict]) -> str:
    """The decision rule as it was evaluated, e.g. P(risk_difference > 0); lower-is-better endpoints give '<'."""
    r = next((r for r in rows if r.get("decision_direction")), None)
    if r is None:
        return "P(decision rule)"
    return f"P({r['decision_quantity']} {'>' if r['decision_direction'] == 'greater' else '<'} {r['decision_threshold']:g})"


def grid_cell(r: dict) -> str:
    """The grid parameter's value of a row, the plan's own value marked as the base."""
    if not r.get("grid_param"):
        return "–"
    v = r["grid_value"]
    return (f"{r['grid_param']} = {v:g}" if isinstance(v, (int, float)) else f"{r['grid_param']} = {v}") + ("" if r.get("base_config_id") else " (base)")


def own_weights_md(rows: list[dict]) -> str:
    """Each method's own weight with its definition, apart from the comparison table: the definitions differ by method."""
    own = [r for r in rows if r.get("weight") is not None and r.get("weight_definition") not in (None, "none")]
    if not own:
        return ""
    return "\n".join(["Each method's own weight (a different quantity in each method; not comparable across methods):", "",
                      table(["method", "parameter", "own weight", "what it is"],
                            [[r["label"], grid_cell(r), fmt(float(r["weight"]), 2), str(r["weight_definition"])] for r in own])])


def results_md(rows: list[dict]) -> str:
    q = rows[0]
    return "\n".join(["## 3. Results", "", table(
        ["method", "parameter", "covariates", "status", q["control_quantity"] + " [95% interval]", q["effect_quantity"] + " [95% interval]",
         decision_heading(rows), f"prior ESS ({prior_ess_unit(rows)})"],
        [[r["label"], grid_cell(r), fmt(r["uses_covariates"]), r["status"] if r["status"] == "ok" else f"{r['status']}: {r.get('error') or ''}"[:60],
          interval(r["control"]), interval(r["effect"]), fmt(r["decision_probability"]),
          fmt(None if r.get("prior_ess_elir") is None else float(r["prior_ess_elir"]), 1)] for r in rows]),
        "", prior_ess_note(rows), "", own_weights_md(rows), ""])


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--dataset", type=Path, default=EXAMPLES_DIR / "datasets" / "synthetic_pscl_imbalanced_v1.json")
    parser.add_argument("--provider", choices=("none", "codex", "claude_code"), default="none",
                        help="model for the explanation (subscription CLI); none = stop at the comparison table")
    parser.add_argument("--exclude", nargs="*", default=[], help="method ids to leave out (e.g. COMMENSURATE without Stan)")
    parser.add_argument("--margin", type=float, help="clinical margin (default: the platform example value)")
    parser.add_argument("--grids", action="store_true",
                        help="also run each method's main parameter at two more values (screening.DEFAULT_GRIDS)")
    parser.add_argument("--yes", action="store_true", help="confirm the plan without asking")
    parser.add_argument("--analyst", default=os.environ.get("USER", "analyst"), help="name recorded with the confirmation")
    parser.add_argument("--workers", type=int, default=4)
    args = parser.parse_args()

    dataset = json.loads(args.dataset.read_text(encoding="utf-8"))
    out = RUNS_DIR / "compare_all" / f"{dataset['dataset_id']}-{uuid.uuid4().hex[:6]}"
    out.mkdir(parents=True, exist_ok=True)
    adapter = None if args.provider == "none" else make_adapter(args.provider)
    graph = build_comparison_workflow(adapter, dataset, dataset_dir=args.dataset.parent, out_root=out, workers=args.workers)
    config = {"configurable": {"thread_id": out.name}}
    options = {"exclude": args.exclude, **({"clinical_margin": args.margin} if args.margin is not None else {}),
               **({"grids": True} if args.grids else {})}

    def step(value):
        for update in graph.stream(value, config, stream_mode="updates"):
            for node, fields in update.items():
                if node != "__interrupt__":
                    print(f"  [{node}] {fields.get('status', '')}", flush=True)
        return dict(graph.get_state(config).values)

    print(f"Dataset {dataset['dataset_id']} ({dataset['endpoint']['type']})")
    state = step(comparison_start(options))
    report = [f"# Compare-all report: {dataset['dataset_id']}", ""]
    if graph.get_state(config).interrupts:
        review = graph.get_state(config).interrupts[0].value
        md = screening_md(review["screening"])
        report.append(md)
        print("\n" + md)
        print("Plan:", ", ".join(c["method_id"] for c in review["plan"]["configurations"]))
        for q in review["plan"]["review_questions"]:
            print("  ?", q)
        ok = args.yes or input("\nConfirm and run every method? [yes/no] ").strip().lower() == "yes"
        state = step(Command(resume={"approved": ok, "confirmed_by": args.analyst, "plan_hash": review["plan_hash"]}))
    if state.get("comparison"):
        md = results_md(state["comparison"])
        report.append(md)
        print("\n" + md)
    expl = state.get("explanation") or {}
    if expl.get("text"):
        report += ["## 4. Explanation (agent; numbers filled in by the program)", "", expl["text"], ""]
        print(("Explanation (verified):\n" if expl.get("check", {}).get("verified") else "Explanation (NOT verified):\n") + expl["text"])
    if state.get("warning"):
        print("Warning:", state["warning"])
    if state.get("error"):
        print("Error:", state["error"])
    (out / "report.md").write_text("\n".join(report), encoding="utf-8")
    (out / "workflow.json").write_text(json.dumps(state, indent=2, default=str), encoding="utf-8")
    print(f"\nStatus: {state.get('status')}. Report: {out / 'report.md'}")
    return 0 if state.get("status") == "complete" else 1


if __name__ == "__main__":
    raise SystemExit(main())
