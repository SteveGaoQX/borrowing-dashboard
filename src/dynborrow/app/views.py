"""Pure functions that turn plans / results into tables and plots (no Shiny dependency, testable)."""
from __future__ import annotations

import json

import pandas as pd
import plotly.graph_objects as go


def point(summary: dict) -> float:
    """Point estimate of a posterior summary (mean) or a frequentist summary (estimate)."""
    return summary["mean"] if "mean" in summary else summary["estimate"]


def point_label(results: list[dict]) -> str:
    kinds = {"posterior mean" if "mean" in r["estimates"][q] else "frequentist estimate"
             for r in results if r["status"] == "ok" for q in r["estimates"]}
    return " / ".join(sorted(kinds)) or "estimate"


# Weights on the [0, 1] scale; ps_borrow_total is a number of patients and is shown in the table only.
FRACTION_WEIGHTS = {"a0_fixed", "a0_posterior_mean", "a0_posterior_median", "rmap_prespecified_informative_weight",
                    "rmap_posterior_informative_weight", "sam_data_dependent_weight"}


def dataset_tables(ds: dict) -> tuple[pd.DataFrame, pd.DataFrame]:
    cur = ds["current"]
    current = pd.DataFrame([
        {"arm": "treatment", "n": cur["treatment"]["n"], "responders": cur["treatment"]["x"], "rate": round(cur["treatment"]["x"] / cur["treatment"]["n"], 3)},
        {"arm": "control", "n": cur["control"]["n"], "responders": cur["control"]["x"], "rate": round(cur["control"]["x"] / cur["control"]["n"], 3)},
    ])
    hist = pd.DataFrame([{"study": h["study_id"], "n": h["n"], "responders": h["x"], "rate": round(h["x"] / h["n"], 3),
                          "endpoint match": h.get("endpoint_definition_matches")} for h in ds.get("historical", [])])
    return current, hist


def plan_tables(plan: dict) -> dict[str, pd.DataFrame]:
    cfg = pd.DataFrame([{"config_id": c["config_id"], "method": c["method_id"], "role": c["role"], "params": json.dumps(c.get("params", {})),
                         "label": c.get("label", ""), "rationale": c.get("rationale", "")} for c in plan.get("configurations", [])])
    missing = pd.DataFrame(plan.get("missing_specifications", []))
    unsupported = pd.DataFrame(plan.get("unsupported_requests", []))
    rules = pd.DataFrame(plan.get("decision_rules", []))
    sens = pd.DataFrame([{"base_config_id": s["base_config_id"], "param": s["param"], "values": json.dumps(s["values"])} for s in plan.get("sensitivity", [])])
    return {"configurations": cfg, "missing": missing, "unsupported": unsupported, "rules": rules, "sensitivity": sens}


def results_table(results: list[dict]) -> pd.DataFrame:
    rows = []
    for r in results:
        if r["status"] != "ok":
            rows.append({"config_id": r["config_id"], "method": r["method_id"], "status": "FAILED", "error": (r.get("error") or "")[:120]})
            continue
        e = r["estimates"]; b = r.get("borrowing", {})
        pc, rd = e["p_control"], e["risk_difference"]
        w = b.get("weight") or {}
        ess = {x["definition"]: round(x["value"], 1) for x in b.get("prior_ess", []) if x.get("value") is not None}
        rows.append({"config_id": r["config_id"], "method": r["method_id"], "engine": r["engine"]["name"],
                     "p_control point": round(point(pc), 4), f"p_control {int(pc['interval']['level']*100)}% {pc['interval']['type']}": f"[{pc['interval']['lower']:.4f}, {pc['interval']['upper']:.4f}]",
                     "risk diff point": round(point(rd), 4), "point type": "posterior mean" if "mean" in rd else "frequentist estimate", "risk diff interval": f"[{rd['interval']['lower']:.4f}, {rd['interval']['upper']:.4f}]",
                     "RD basis": rd.get("basis", ""),
                     "weight": None if not w else round(w["value"], 4), "weight definition": w.get("definition", ""),
                     "prior ESS": json.dumps(ess), "P(rules)": "; ".join(f"{d['name']}={d['posterior_probability']:.3f}" for d in r.get("decision_probabilities", [])),
                     "site": (r.get("provenance", {}).get("executed_on") or "local") + (f" (job {r['provenance'].get('slurm_job_id')})" if r.get("provenance", {}).get("slurm_job_id") else ""),
                     "warnings": " | ".join(r.get("warnings", []))[:160], "status": "ok", "error": ""})
    return pd.DataFrame(rows)


def forest_plot(results: list[dict], quantity: str = "risk_difference", title: str | None = None) -> go.Figure:
    ok = [r for r in results if r["status"] == "ok"]
    labels = [f"{r['config_id']} ({r['method_id']})" for r in ok]
    means = [point(r["estimates"][quantity]) for r in ok]
    lo = [r["estimates"][quantity]["interval"]["lower"] for r in ok]
    hi = [r["estimates"][quantity]["interval"]["upper"] for r in ok]
    itypes = {r["estimates"][quantity]["interval"]["type"] for r in ok}
    fig = go.Figure()
    fig.add_trace(go.Scatter(x=means, y=labels, mode="markers", marker=dict(size=10, color="#1f5fa8"),
                             error_x=dict(type="data", symmetric=False, array=[h - m for h, m in zip(hi, means)], arrayminus=[m - l for l, m in zip(lo, means)], thickness=1.5),
                             hovertemplate="%{y}<br>point %{x:.4f}<extra></extra>"))
    if quantity == "risk_difference":
        fig.add_vline(x=0, line=dict(color="#888", dash="dot"))
    fig.update_layout(title=title or f"{quantity.replace('_', ' ')} — {point_label(ok)} and {', '.join(sorted(itypes)) or 'interval'}",
                      yaxis=dict(autorange="reversed"), height=max(300, 60 * len(ok) + 120), margin=dict(l=20, r=20, t=60, b=40), template="plotly_white")
    return fig


def weights_plot(results: list[dict]) -> go.Figure:
    ok = [r for r in results if r["status"] == "ok" and (r.get("borrowing", {}).get("weight") or {}).get("definition") in FRACTION_WEIGHTS]
    fig = go.Figure(go.Bar(x=[f"{r['config_id']}" for r in ok], y=[r["borrowing"]["weight"]["value"] for r in ok],
                           text=[r["borrowing"]["weight"]["definition"] for r in ok], textposition="outside", marker_color="#6a994e"))
    fig.update_layout(title="Borrowing weight by configuration (definitions differ — read the labels)", yaxis=dict(range=[0, 1.15]),
                      height=380, template="plotly_white", margin=dict(l=20, r=20, t=60, b=40))
    return fig


def reproduce_r_script(run_dir: str, config_ids: list[str]) -> str:
    lines = ["# Re-run the executed configurations with the pinned R engines (renv) from the saved envelopes.",
             "# Usage: Rscript reproduce.R   (run from the engines/ directory of the repository)",
             'root <- Sys.getenv("BORROWENGINES_ROOT", unset = getwd())',
             'Sys.setenv(RENV_PATHS_LIBRARY = file.path(root, "renv", "library")); source(file.path(root, "renv", "activate.R"))',
             'for (f in sort(list.files(file.path(root, "R"), pattern = "\\\\.R$", full.names = TRUE))) source(f)',
             f'run_dir <- "{run_dir}"',
             'dataset <- read_json_file(file.path(run_dir, "dataset.json")); attr(dataset, "base_dir") <- normalizePath(run_dir)',
             "configs <- c(" + ", ".join(json.dumps(c) for c in config_ids) + ")",
             "for (cid in configs) {",
             '  env <- read_json_file(file.path(run_dir, paste0(cid, ".envelope.json")))',
             "  res <- run_configuration(env, dataset)",
             '  cat(sprintf("%s: %s  RD %.4f\\n", cid, res$status, with(res$estimates$risk_difference, if (is.null(mean)) estimate else mean)))',
             "}"]
    return "\n".join(lines) + "\n"


# ---- static figures (matplotlib) — robust inside Shiny and identical to the exported figures ----
def _png_data_uri(fig) -> str:
    import base64, io
    buf = io.BytesIO(); fig.savefig(buf, format="png", dpi=150, bbox_inches="tight"); import matplotlib.pyplot as plt; plt.close(fig)
    return "data:image/png;base64," + base64.b64encode(buf.getvalue()).decode("ascii")


def forest_png_uri(results: list[dict], quantity: str, title: str, truth: float | None = None) -> str:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    ok = [r for r in results if r["status"] == "ok"][::-1]
    labels = [f"{r['config_id']} ({r['method_id']})" for r in ok]
    means = [point(r["estimates"][quantity]) for r in ok]
    lo = [r["estimates"][quantity]["interval"]["lower"] for r in ok]
    hi = [r["estimates"][quantity]["interval"]["upper"] for r in ok]
    itypes = sorted({r["estimates"][quantity]["interval"]["type"] for r in ok})
    fig, ax = plt.subplots(figsize=(8.5, 0.42 * max(len(ok), 2) + 1.5))
    ax.errorbar(means, range(len(ok)), xerr=[[m - l for m, l in zip(means, lo)], [h - m for h, m in zip(hi, means)]], fmt="o", color="#1f5fa8", capsize=3)
    for i, (m, h) in enumerate(zip(means, hi)):
        w = (ok[i]["borrowing"].get("weight") or {})
        ax.annotate(f"{m:.3f}" + (f"   w={w['value']:.2f} ({w['definition']})" if w and w.get("definition") not in (None, "none") else ""), (h, i), xytext=(6, -3), textcoords="offset points", fontsize=7, color="#444")
    if quantity == "risk_difference":
        ax.axvline(0, color="#888", ls=":")
    if truth is not None:
        ax.axvline(truth, color="#c0392b", ls="--", lw=1, label="truth (synthetic data)"); ax.legend(loc="lower right", fontsize=7)
    ax.set_yticks(range(len(ok))); ax.set_yticklabels(labels, fontsize=8)
    ax.set_xlabel(f"{quantity.replace('_', ' ')} — {point_label(ok)} and {', '.join(itypes)} interval", fontsize=8)
    ax.set_title(title, fontsize=9); ax.grid(axis="x", alpha=0.3)
    return _png_data_uri(fig)


def weights_png_uri(results: list[dict]) -> str:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    ok = [r for r in results if r["status"] == "ok" and (r.get("borrowing", {}).get("weight") or {}).get("definition") in FRACTION_WEIGHTS]
    fig, ax = plt.subplots(figsize=(8.5, 3.4))
    xs = range(len(ok))
    ax.bar(xs, [r["borrowing"]["weight"]["value"] for r in ok], color="#6a994e")
    for i, r in enumerate(ok):
        ax.annotate(r["borrowing"]["weight"]["definition"], (i, r["borrowing"]["weight"]["value"]), xytext=(0, 4), textcoords="offset points", ha="center", fontsize=6.5, rotation=0)
    ax.set_xticks(list(xs)); ax.set_xticklabels([r["config_id"] for r in ok], fontsize=8, rotation=15, ha="right")
    ax.set_ylim(0, 1.18); ax.set_ylabel("weight", fontsize=8); ax.grid(axis="y", alpha=0.3)
    ax.set_title("Borrowing weight by configuration — the definitions differ; read the labels, do not compare values across definitions", fontsize=9)
    return _png_data_uri(fig)
