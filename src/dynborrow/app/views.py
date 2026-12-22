"""Pure functions that turn plans / results into tables and plots (no Shiny dependency, testable)."""
from __future__ import annotations

import json

import pandas as pd
import plotly.graph_objects as go

from ..engine.runner import sensitivity_name
from ..screening import prior_ess_unit


def point(summary: dict) -> float:
    """Point estimate of a posterior summary (mean) or a frequentist summary (estimate)."""
    return summary["mean"] if "mean" in summary else summary["estimate"]


def point_label(results: list[dict]) -> str:
    kinds = {"posterior mean" if "mean" in r["estimates"][q] else "frequentist estimate"
             for r in results if r["status"] == "ok" for q in r["estimates"]}
    return " / ".join(sorted(kinds)) or "estimate"


# Binary results carry p_control / p_treatment / risk_difference, continuous ones mean_control / mean_treatment /
# mean_difference (docs/design/CONTINUOUS_ENDPOINT.md), survival ones rmst_* / survival_* at t* and log_hr
# (docs/design/SURVIVAL_ENDPOINT.md); the views read the pair off the results themselves.
QUANTITY_LABELS = {"p_control": "control response rate", "risk_difference": "risk difference (treatment − control)",
                   "mean_control": "control mean", "mean_difference": "mean difference (treatment − control)",
                   "rmst_control": "control RMST at t*", "rmst_difference": "RMST difference at t* (treatment − control)",
                   "survival_control": "control survival at t*", "log_hr": "log hazard ratio (PH model; marginal or conditional, per result)"}
EFFECT_QUANTITIES = ("risk_difference", "mean_difference", "rmst_difference", "log_hr")


def log_hr_label(result: dict) -> str:
    """'marginal' or 'conditional' (CWPP: adjusted for the covariates), as the engine labels its log HR."""
    return ((result.get("survival") or {}).get("log_hr") or {}).get("label") or ""


def quantity_keys(results: list[dict], endpoint: str | None = None) -> tuple[str, str]:
    """(control quantity, effect quantity) of a run: ("p_control", "risk_difference") or ("mean_control", "mean_difference").
    The estimates decide; when there are none (every configuration failed), the dataset's endpoint type does."""
    for r in results:
        e = r.get("estimates") or {}
        if "rmst_difference" in e or "rmst_control" in e or "log_hr" in e or "survival_control" in e:
            return "rmst_control", "rmst_difference"
        if "mean_difference" in e or "mean_control" in e:
            return "mean_control", "mean_difference"
        if e:
            return "p_control", "risk_difference"
    return {"continuous": ("mean_control", "mean_difference"), "survival": ("rmst_control", "rmst_difference")}.get(endpoint, ("p_control", "risk_difference"))


def _decimals(width: float) -> int:
    """Decimals that show an interval of this width with about three significant digits (continuous outcomes, in any
    units: an interval 4.7e-06 wide gets 8 decimals; at most 15, float precision)."""
    import math
    if not width or not math.isfinite(width) or width <= 0:
        return 2
    return max(0, min(15, 2 - math.floor(math.log10(width))))


def fmt_estimate(s: dict, continuous: bool, signed: bool = False) -> str:
    """'point  [lower, upper]': rates and risk differences to 3 decimals, continuous outcomes to the interval's precision."""
    lo, hi = s["interval"]["lower"], s["interval"]["upper"]
    d = _decimals(hi - lo) if continuous else 3
    f = (lambda v: f"{v:+.{d}f}") if signed else (lambda v: f"{v:.{d}f}")
    return f"{f(point(s))}  [{f(lo)}, {f(hi)}]"


# Weights on the [0, 1] scale; ps_borrow_total is a number of patients and is shown in the table only.
FRACTION_WEIGHTS = {"a0_fixed", "a0_posterior_mean", "a0_posterior_median", "rmap_prespecified_informative_weight",
                    "rmap_posterior_informative_weight", "sam_data_dependent_weight", "exnex_prior_ex_probability",
                    "eb_rmap_informative_weight", "leap_exchangeability_posterior_mean"}


def dataset_tables(ds: dict) -> tuple[pd.DataFrame, pd.DataFrame]:
    cur = ds["current"]
    if ds["endpoint"]["type"] == "survival":
        current = pd.DataFrame([{"arm": a, "n": cur[a]["n"], "events": cur[a]["events"], "exposure": round(sum(cur[a]["interval_exposure"]), 4),
                                 "max follow-up": cur[a]["max_followup"]} for a in ("treatment", "control")])
        hist = pd.DataFrame([{"study": h["study_id"], "format": h["format"], "n": h.get("n"), "events": sum(h["interval_events"]),
                              "exposure": round(sum(h["interval_exposure"]), 4),
                              "hazard": (sum(h["interval_events"]) / sum(h["interval_exposure"])) if sum(h["interval_exposure"]) > 0 else None,
                              "endpoint match": h.get("endpoint_definition_matches")} for h in ds.get("historical", [])])
        return current, hist
    if ds["endpoint"]["type"] == "continuous":
        current = pd.DataFrame([{"arm": a, "n": cur[a]["n"], "mean": cur[a]["mean"], "sd": cur[a]["sd"]} for a in ("treatment", "control")])
        hist = pd.DataFrame([{"study": h["study_id"], "n": h["n"], "mean": h["mean"], "sd": h["sd"],
                              "endpoint match": h.get("endpoint_definition_matches")} for h in ds.get("historical", [])])
        return current, hist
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
    sens = pd.DataFrame([{"base_config_id": s["base_config_id"], "param": sensitivity_name(s), "values": json.dumps(s["sets"] if "sets" in s else s["values"])} for s in plan.get("sensitivity", [])])
    return {"configurations": cfg, "missing": missing, "unsupported": unsupported, "rules": rules, "sensitivity": sens}


def results_table(results: list[dict], endpoint: str | None = None) -> pd.DataFrame:
    """The full table behind the CSV export: rates and risk differences to 4 decimals, continuous outcomes to 10 significant
    digits whatever their units (an outcome measured in 1e-6 units must not be exported as 0)."""
    ctrl, eff = quantity_keys(results, endpoint)
    el, eb = {"risk_difference": ("risk diff", "RD"), "mean_difference": ("mean diff", "MD")}.get(eff, ("RMST diff", "RMSTD"))
    if eff == "risk_difference":
        num, iv = (lambda v: round(v, 4)), (lambda s: f"[{s['interval']['lower']:.4f}, {s['interval']['upper']:.4f}]")
    else:
        num, iv = (lambda v: float(f"{v:.10g}")), (lambda s: f"[{s['interval']['lower']:.10g}, {s['interval']['upper']:.10g}]")
    with_hr = ctrl == "rmst_control" and any(r["status"] == "ok" and "log_hr" in (r.get("estimates") or {}) for r in results)
    rows = []
    for r in results:
        if r["status"] != "ok":
            rows.append({"config_id": r["config_id"], "method": r["method_id"], "status": "FAILED", "error": (r.get("error") or "")[:120]})
            continue
        e = r["estimates"]; b = r.get("borrowing", {})
        pc, rd = e.get(ctrl), e.get(eff)    # SREC reports only the effect; a fit whose effect has no SE has none
        hr = e.get("log_hr") if with_hr else None
        w = b.get("weight") or {}
        ess = {x["definition"]: round(x["value"], 1) for x in b.get("prior_ess", []) if x.get("value") is not None}
        rows.append({"config_id": r["config_id"], "method": r["method_id"], "engine": r["engine"]["name"],
                     f"{ctrl} point": num(point(pc)) if pc else "—",
                     **({f"{ctrl} {int(pc['interval']['level']*100)}% {pc['interval']['type']}": iv(pc)} if pc else {}),   # each row its own interval type
                     f"{el} point": num(point(rd)) if rd else "—",
                     "point type": ("posterior mean" if "mean" in rd else "frequentist estimate") if rd else "", f"{el} interval": iv(rd) if rd else "—",
                     f"{eb} basis": rd.get("basis", "") if rd else "",
                     **({"log HR point": num(point(hr)) if hr else "—", "log HR interval": iv(hr) if hr else "—",
                         "log HR label": log_hr_label(r) if hr else ""} if with_hr else {}),
                     "weight": None if not w else round(w["value"], 4), "weight definition": w.get("definition", ""),
                     "prior ESS": json.dumps(ess), "P(rules)": "; ".join(f"{d['name']}={d['posterior_probability']:.3f}" for d in r.get("decision_probabilities", [])),
                     "site": (r.get("provenance", {}).get("executed_on") or "local") + (f" (job {r['provenance'].get('slurm_job_id')})" if r.get("provenance", {}).get("slurm_job_id") else ""),
                     "warnings": " | ".join(r.get("warnings", []))[:160], "status": "ok", "error": ""})
    return pd.DataFrame(rows)


def forest_plot(results: list[dict], quantity: str = "risk_difference", title: str | None = None) -> go.Figure:
    ok = [r for r in results if r["status"] == "ok" and quantity in r["estimates"]]   # no row for a method without this quantity
    labels = [f"{r['config_id']} ({r['method_id']})" for r in ok]
    means = [point(r["estimates"][quantity]) for r in ok]
    lo = [r["estimates"][quantity]["interval"]["lower"] for r in ok]
    hi = [r["estimates"][quantity]["interval"]["upper"] for r in ok]
    itypes = {r["estimates"][quantity]["interval"]["type"] for r in ok}
    fig = go.Figure()
    fig.add_trace(go.Scatter(x=means, y=labels, mode="markers", marker=dict(size=10, color="#1f5fa8"),
                             error_x=dict(type="data", symmetric=False, array=[h - m for h, m in zip(hi, means)], arrayminus=[m - l for l, m in zip(lo, means)], thickness=1.5),
                             hovertemplate="%{y}<br>point %{x:.4f}<extra></extra>"))
    if quantity in EFFECT_QUANTITIES:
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
             '  d <- res$estimates$risk_difference %||% res$estimates$mean_difference %||% res$estimates$rmst_difference   # binary, continuous or survival effect',
             '  cat(sprintf("%s: %s  effect %.4f\\n", cid, res$status, if (is.null(d)) NA_real_ else if (is.null(d$mean)) d$estimate else d$mean))',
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
    ok = [r for r in results if r["status"] == "ok" and quantity in r["estimates"]][::-1]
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
    if quantity in EFFECT_QUANTITIES:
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


# ---- interactive figures (plotly, rendered through shinywidgets) ---------------------------------------------------
_FONT = dict(family="IBM Plex Sans, system-ui, sans-serif", size=12, color="#15213B")
_METHOD_COLORS = {"NO_BORROW": "#6B7280", "FULL_POOL": "#111827", "PP_FIXED": "#9CA3AF", "NPP": "#1F5FA8", "RMAP": "#C7612B", "SAM": "#2F855A",
                  "TEST_THEN_POOL": "#B7791F", "COMMENSURATE": "#7C3AED", "DISCOUNT_PRIOR": "#DB2777", "ELASTIC_PRIOR": "#9D174D", "PSCL": "#0E7490", "PS_PP": "#0369A1", "PS_SAM": "#4D7C0F",
                  "SURV_EXNEX": "#C7612B", "PSKM": "#155E75", "SREC": "#854D0E", "TAN_TWO_STEP": "#9F1239", "CWPP": "#6D28D9"}


def _style(fig: go.Figure, height: int, title: str | None = None) -> go.Figure:
    fig.update_layout(template="plotly_white", font=_FONT, height=height, margin=dict(l=16, r=16, t=48 if title else 16, b=40),
                      title=dict(text=title, x=0, xanchor="left", font=dict(size=13, color="#334155")) if title else None,
                      paper_bgcolor="rgba(0,0,0,0)", plot_bgcolor="rgba(0,0,0,0)", hoverlabel=dict(bgcolor="#15213B", font=dict(color="#F6F4EE", size=12)),
                      legend=dict(orientation="h", y=-0.18, x=0, font=dict(size=11)))
    fig.update_xaxes(gridcolor="#ECE9E0", zeroline=False, tickfont=dict(size=11)); fig.update_yaxes(gridcolor="#ECE9E0", zeroline=False, tickfont=dict(size=11))
    return fig


def wilson(x: int, n: int, z: float = 1.959964) -> tuple[float, float]:
    if n == 0:
        return (float("nan"), float("nan"))
    p = x / n; d = 1 + z * z / n; c = (p + z * z / (2 * n)) / d; h = z * ((p * (1 - p) / n + z * z / (4 * n * n)) ** 0.5) / d
    return (max(0.0, c - h), min(1.0, c + h))


def rates_fig(ds: dict) -> go.Figure:
    """Observed response rates with 95% Wilson intervals: current arms, each historical study, pooled history."""
    cur = ds["current"]; hist = ds.get("historical", [])
    rows = [("current treatment", cur["treatment"]["x"], cur["treatment"]["n"], "#1F5FA8"), ("current control", cur["control"]["x"], cur["control"]["n"], "#15213B")]
    rows += [(f"historical {h['study_id']}", h["x"], h["n"], "#9CA3AF") for h in hist]
    if hist:
        rows.append(("historical pooled", sum(h["x"] for h in hist), sum(h["n"] for h in hist), "#C7612B"))
    labels = [r[0] for r in rows][::-1]; rates = [r[1] / r[2] for r in rows][::-1]; cols = [r[3] for r in rows][::-1]
    ci = [wilson(r[1], r[2]) for r in rows][::-1]
    fig = go.Figure(go.Scatter(x=rates, y=labels, mode="markers", marker=dict(size=11, color=cols, line=dict(width=1, color="#fff")),
                               error_x=dict(type="data", symmetric=False, array=[hi - r for (lo, hi), r in zip(ci, rates)], arrayminus=[r - lo for (lo, hi), r in zip(ci, rates)], thickness=1.6, color="#9CA3AF"),
                               customdata=[[r[1], r[2]] for r in rows][::-1],
                               hovertemplate="%{y}<br>%{customdata[0]} / %{customdata[1]} = %{x:.3f}<br>95% Wilson %{error_x.arrayminus:.3f}/%{error_x.array:.3f}<extra></extra>"))
    fig.update_xaxes(title="observed response rate", range=[0, 1], tickformat=".0%")
    return _style(fig, 60 * len(rows) + 90)


def means_fig(ds: dict) -> go.Figure:
    """Observed arm means with 95% intervals mean ± 1.96 sd / sqrt(n), the arm sd treated as known as in the engines:
    current arms, each historical study and the pooled history (precision-weighted, the full-pooling mean)."""
    cur = ds["current"]; hist = ds.get("historical", [])
    pts = [(label, a["mean"], a["sd"] / a["n"] ** 0.5, a["n"], f"{a['sd']:.4g}", col)
           for label, a, col in [("current treatment", cur["treatment"], "#1F5FA8"), ("current control", cur["control"], "#15213B")]
           + [(f"historical {h['study_id']}", h, "#9CA3AF") for h in hist]]
    if hist:
        w = [h["n"] / h["sd"] ** 2 for h in hist]
        pts.append(("historical pooled", sum(wi * h["mean"] for wi, h in zip(w, hist)) / sum(w), sum(w) ** -0.5, sum(h["n"] for h in hist), "precision-weighted", "#C7612B"))
    pts = pts[::-1]
    z = 1.959964
    fig = go.Figure(go.Scatter(x=[p[1] for p in pts], y=[p[0] for p in pts], mode="markers",
                               marker=dict(size=11, color=[p[5] for p in pts], line=dict(width=1, color="#fff")),
                               error_x=dict(type="data", array=[z * p[2] for p in pts], thickness=1.6, color="#9CA3AF"),
                               customdata=[[p[3], p[4], p[2]] for p in pts],
                               hovertemplate="%{y}<br>mean %{x:.4g} · n %{customdata[0]} · sd %{customdata[1]}<br>SE %{customdata[2]:.3g}<extra></extra>"))
    fig.update_xaxes(title=f"observed mean of {ds['endpoint'].get('name', 'the outcome')} (95% interval)")
    return _style(fig, 60 * len(pts) + 90)


def log_hr_kind(r: dict) -> str | None:
    """'marginal' or 'conditional' (on the covariates the result fitted): each result's own label for its log HR."""
    return ((r.get("survival") or {}).get("log_hr") or {}).get("label")


def log_hr_note(results: list[dict]) -> str | None:
    """What the log HRs of these results estimate, from each result's own label and definition; when the results
    estimate different quantities (marginal and conditional), says so and which result is which."""
    ok = [r for r in results if r.get("status") == "ok" and ((r.get("survival") or {}).get("log_hr") or {}).get("computed")]
    if not ok:
        return None
    kinds: dict[str, list[dict]] = {}
    for r in ok:
        kinds.setdefault(log_hr_kind(r) or "marginal", []).append(r)
    if len(kinds) == 1:
        (k, rs), = kinds.items()
        defs = list(dict.fromkeys(r["survival"]["log_hr"].get("definition") for r in rs if r["survival"]["log_hr"].get("definition")))
        return f"log HR: {k} — " + " / ".join(defs) if defs else f"log HR: {k}"
    parts = [f"{k}: {', '.join(r['config_id'] for r in rs)}" for k, rs in sorted(kinds.items())]
    return ("log HR: these results estimate different quantities and are not directly comparable — " + "; ".join(parts)
            + ". A conditional log HR is the treatment effect given the covariates a method fitted; a marginal one is not adjusted for them.")


def forest_fig(results: list[dict], quantity: str, truth: float | None = None) -> go.Figure:
    ok = [r for r in results if r["status"] == "ok" and quantity in r["estimates"]][::-1]
    labels = [f"{r['config_id']}  ·  {r['method_id']}" + (f"  ·  {log_hr_kind(r) or 'marginal'}" if quantity == "log_hr" else "") for r in ok]
    means = [point(r["estimates"][quantity]) for r in ok]
    lo = [r["estimates"][quantity]["interval"]["lower"] for r in ok]; hi = [r["estimates"][quantity]["interval"]["upper"] for r in ok]
    itypes = [r["estimates"][quantity]["interval"]["type"].replace("_", " ") for r in ok]
    weights = [((r.get("borrowing") or {}).get("weight") or {}) for r in ok]
    custom = [[lo[i], hi[i], itypes[i], ("posterior mean" if "mean" in ok[i]["estimates"][quantity] else "estimate"),
               (f"{w.get('value'):.3f} ({w.get('definition')})" if w and w.get("value") is not None and w.get("definition") not in (None, "none") else "—")] for i, w in enumerate(weights)]
    nf = ".4f" if quantity in ("p_control", "risk_difference", "survival_control", "log_hr") else ".4g"   # hover: rates to 4 decimals, continuous outcomes and RMST to 4 significant digits
    fig = go.Figure(go.Scatter(x=means, y=labels, mode="markers", marker=dict(size=11, color=[_METHOD_COLORS.get(r["method_id"], "#1F5FA8") for r in ok], line=dict(width=1, color="#fff")),
                               error_x=dict(type="data", symmetric=False, array=[h - m for h, m in zip(hi, means)], arrayminus=[m - l for l, m in zip(lo, means)], thickness=1.8, color="#8A94A6"),
                               customdata=custom, hovertemplate=f"<b>%{{y}}</b><br>%{{customdata[3]}} %{{x:{nf}}}<br>%{{customdata[2]}} [%{{customdata[0]:{nf}}}, %{{customdata[1]:{nf}}}]<br>weight %{{customdata[4]}}<extra></extra>"))
    if quantity in EFFECT_QUANTITIES:
        fig.add_vline(x=0, line=dict(color="#9CA3AF", dash="dot", width=1))
    if truth is not None:
        fig.add_vline(x=truth, line=dict(color="#B42318", dash="dash", width=1), annotation_text="truth (synthetic)", annotation_position="top", annotation_font=dict(size=10, color="#B42318"))
    xt = QUANTITY_LABELS.get(quantity, quantity.replace("_", " "))
    if quantity == "log_hr":
        kinds = sorted({log_hr_kind(r) or "marginal" for r in ok})
        xt = f"log hazard ratio ({kinds[0]})" if len(kinds) == 1 else "log hazard ratio (marginal and conditional: different quantities)"
    fig.update_xaxes(title=f"{xt} — {point_label(ok)}; {', '.join(sorted(set(itypes)))} interval")
    return _style(fig, 46 * max(len(ok), 2) + 110)


def weights_fig(results: list[dict]) -> go.Figure:
    ok = [r for r in results if r["status"] == "ok" and (r.get("borrowing", {}).get("weight") or {}).get("definition") in FRACTION_WEIGHTS]
    fig = go.Figure(go.Bar(x=[r["config_id"] for r in ok], y=[r["borrowing"]["weight"]["value"] for r in ok],
                           marker_color=[_METHOD_COLORS.get(r["method_id"], "#1F5FA8") for r in ok], marker_line_width=0,
                           text=[f"{r['borrowing']['weight']['value']:.2f}" for r in ok], textposition="outside", textfont=dict(size=11),
                           customdata=[[r["method_id"], r["borrowing"]["weight"]["definition"]] for r in ok],
                           hovertemplate="<b>%{x}</b> (%{customdata[0]})<br>weight %{y:.4f}<br>definition: %{customdata[1]}<extra></extra>"))
    fig.update_yaxes(range=[0, 1.15], title="weight on the [0, 1] scale")
    fig.update_xaxes(title="definitions differ by method — hover to read them; values are not comparable across definitions")
    return _style(fig, 340)


def results_display(results: list[dict], endpoint: str | None = None) -> pd.DataFrame:
    """Human-readable version of results_table for the dashboard grid (the CSV export keeps the full table).

    The three right-hand columns are the cross-method currency (same definition for every row): ELIR ESS of the effective
    control prior with the borrowed part, Box's two-sided prior-predictive tail of the current control count (binary),
    mean (continuous) or total events (survival), and the position of the control estimate between the no-borrowing (0) and
    full-pooling (1) anchors. Survival: the ESS is the effective number of events (ENE), and a fourth column gives the
    borrowed events, the posterior ENE minus that of the method's no-borrowing reference.
    """
    from ..compare import anchor_positions, comparison_summary
    positions = {p["config_id"]: p for p in anchor_positions(results)}
    ctrl, eff = quantity_keys(results, endpoint); cont = ctrl in ("mean_control", "rmst_control"); surv = ctrl == "rmst_control"
    cn, en = ("control RMST", "RMST difference") if surv else (("control mean", "mean difference") if cont else ("p_control", "risk difference"))
    en_ess = "prior ENE (borrowed)" if surv else "ELIR ESS (borrowed)"   # survival: effective number of events
    with_hr = surv and any(r["status"] == "ok" and "log_hr" in (r.get("estimates") or {}) for r in results)
    rows = []
    for r in results:
        if r["status"] != "ok":
            rows.append({"configuration": r["config_id"], "method": r["method_id"], cn: "failed", en: (r.get("error") or "")[:80],
                         "interval": "", **({"log HR": ""} if with_hr else {}), "weight": "", "prior ESS": "", "P(rule)": "", en_ess: "", **({"borrowed events": ""} if surv else {}),
                         "PP tail": "", "anchor position": "", "site": "", "warnings": ""})
            continue
        e = r["estimates"]; b = r.get("borrowing", {}) or {}
        pc, rd = e.get(ctrl), e.get(eff)    # no control estimate: SREC reports only the effect; no effect: no SE for it
        hr = e.get("log_hr") if with_hr else None
        w = b.get("weight") or {}
        cmp = comparison_summary(r); pos = positions.get(r["config_id"], {})
        elir = (f"{cmp['prior_ess_elir']:.1f}  (+{cmp['borrowed_ess']:.1f})" if cmp.get("prior_ess_elir") is not None and cmp.get("borrowed_ess") is not None else "—")
        pp_tail = f"{cmp['prior_predictive_two_sided']:.3f}" if cmp.get("prior_predictive_two_sided") is not None else "—"
        anchor_pos = f"{pos['position_control_estimate']:.2f}" if pos.get("position_control_estimate") is not None else "—"
        ess = " · ".join(f"{x['definition'].replace('_', ' ')} {x['value']:.1f}" for x in b.get("prior_ess", []) if x.get("value") is not None)
        prob = "; ".join(f"{d['name']} {d['posterior_probability']:.3f}" for d in r.get("decision_probabilities", []) or [])
        prob = prob or "; ".join(f"{d['name']} p={d['p_value']:.3f}" for d in r.get("frequentist_decisions", []) or [])
        prov = r.get("provenance", {}) or {}
        site = (prov.get("executed_on") or "local") + (f" · job {prov.get('slurm_job_id')}" if prov.get("slurm_job_id") else "")
        rows.append({"configuration": r["config_id"], "method": r["method_id"],
                     cn: fmt_estimate(pc, cont) if pc else "—", en: fmt_estimate(rd, cont, signed=True) if rd else "—",
                     "interval": (f"{int(rd['interval']['level'] * 100)}% {rd['interval']['type'].replace('_', ' ')}" + ("" if "mean" in rd else " (frequentist)")) if rd else "—",
                     **({"log HR": (fmt_estimate(hr, True, signed=True) + (f"  {log_hr_label(r)}" if log_hr_label(r) else "")) if hr else "—"} if with_hr else {}),
                     "weight": (f"{w['value']:.3f}  {w['definition'].replace('_', ' ')}" if w and w.get("value") is not None and w.get("definition") not in (None, "none") else "—"),
                     "prior ESS": ess or "—", "P(rule)": prob or "—", en_ess: elir,
                     **({"borrowed events": f"{cmp['borrowed_events']:.1f}" if cmp.get("borrowed_events") is not None else "—"} if surv else {}),
                     "PP tail": pp_tail, "anchor position": anchor_pos,
                     "site": site, "warnings": " | ".join(r.get("warnings", []))[:120] or ""})
    return pd.DataFrame(rows)


def decision_heading(rows: list[dict]) -> str:
    """The decision rule as the engines evaluated it, e.g. P(risk_difference > 0); '<' for a lower-is-better endpoint."""
    r = next((r for r in rows if r.get("decision_direction")), None)
    if r is None:
        return "P(decision rule)"
    return f"P({r['decision_quantity']} {'>' if r['decision_direction'] == 'greater' else '<'} {r['decision_threshold']:g})"


def comparison_display(rows: list[dict]) -> pd.DataFrame:
    """The compare-all table (screening.comparison_table) for the Results page: one line per executed configuration, a
    method's grid values under its name with the grid parameter in its own column. Numbers are the engines'. How much
    each method borrows is shown as its prior ESS (screening.prior_ess_note says what it counts); the methods' own weights
    have different definitions and stay in the per-configuration results table."""
    if not rows:
        return pd.DataFrame()
    cq, eq = rows[0]["control_quantity"], rows[0]["effect_quantity"]
    cont = cq in ("mean_control", "rmst_control")
    ess_col = f"prior ESS ({prior_ess_unit(rows)})"
    names = {r["config_id"]: r["label"] for r in rows}

    def est(s, signed=False):
        if not s or s.get("point") is None:
            return "—"
        lo, hi = s.get("lower"), s.get("upper")
        d = _decimals(hi - lo) if cont and lo is not None and hi is not None else 3
        f = (lambda v: f"{v:+.{d}f}") if signed else (lambda v: f"{v:.{d}f}")
        return f"{f(s['point'])}  [{f(lo)}, {f(hi)}]" if lo is not None and hi is not None else f(s["point"])

    def parameter(r):
        if not r.get("grid_param"):
            return "—"
        v = r["grid_value"]
        return (f"{r['grid_param']} = {v:g}" if isinstance(v, (int, float)) and not isinstance(v, bool) else f"{r['grid_param']} = {v}") \
            + ("" if r.get("base_config_id") else "  (plan value)")

    out = []
    for r in rows:
        ok = r["status"] == "ok"
        out.append({
            "method": names.get(r.get("base_config_id") or r["config_id"], r["label"]), "parameter": parameter(r),
            QUANTITY_LABELS.get(cq, cq): est(r["control"]) if ok else (r["status"] or "not run"),
            QUANTITY_LABELS.get(eq, eq): est(r["effect"], signed=True) if ok else (r.get("error") or "")[:80],
            decision_heading(rows): f"{r['decision_probability']:.3f}" if r.get("decision_probability") is not None else "—",
            ess_col: f"{r['prior_ess_elir']:.1f}" if r.get("prior_ess_elir") is not None else "—",
            "uses covariates": "yes" if r.get("uses_covariates") else "no",
        })
    return pd.DataFrame(out)


def screening_tables(screening: dict) -> dict[str, pd.DataFrame]:
    """The deterministic screen of the compare-all route as two tables: covariate balance (empty without participant-level
    covariates) and every register method with its availability on this dataset."""
    cov = screening.get("covariates") or {}
    balance = pd.DataFrame([{"covariate": b["covariate"], "type": b["type"], "current trial": f"{b['mean_current']:.3f}",
                             "external controls": f"{b['mean_external']:.3f}", "SMD": f"{b['smd']:+.2f}", "imbalance": b["imbalance"]}
                            for b in cov.get("balance", [])])
    methods = pd.DataFrame([{"method": m["method_id"], "status": m["status"], "uses covariates": "yes" if m["uses_covariates"] else "no",
                             "this dataset": "runs" if m["available"] else "not available",
                             "note": "; ".join(m["reasons"]) or m["covariate_note"] or "—"} for m in screening.get("methods", [])])
    return {"balance": balance, "methods": methods}


from plotly.subplots import make_subplots


def sens_fig(rows: list[tuple[float, dict]], param: str, base_value: float | None = None) -> go.Figure:
    """rows: (parameter value, result) for one method; the effect (risk or mean difference) and the control estimate against
    the parameter, with intervals."""
    rows = sorted(rows, key=lambda t: t[0])
    ctrl, eff = quantity_keys([r for _, r in rows])
    fig = make_subplots(rows=1, cols=2, subplot_titles=(QUANTITY_LABELS[eff], QUANTITY_LABELS[ctrl]), horizontal_spacing=0.1)
    for col, q in ((1, eff), (2, ctrl)):
        nf = ".4f" if q in ("p_control", "risk_difference") else ".4g"
        have = [(x, r) for x, r in rows if q in r["estimates"]]   # a method without a control estimate leaves that panel empty
        xs = [x for x, _ in have]; m = [point(r["estimates"][q]) for _, r in have]
        lo = [r["estimates"][q]["interval"]["lower"] for _, r in have]; hi = [r["estimates"][q]["interval"]["upper"] for _, r in have]
        fig.add_trace(go.Scatter(x=xs, y=hi, mode="lines", line=dict(width=0), showlegend=False, hoverinfo="skip"), row=1, col=col)
        fig.add_trace(go.Scatter(x=xs, y=lo, mode="lines", line=dict(width=0), fill="tonexty", fillcolor="rgba(31,95,168,0.12)", showlegend=False, hoverinfo="skip"), row=1, col=col)
        fig.add_trace(go.Scatter(x=xs, y=m, mode="lines+markers", line=dict(color="#1F5FA8", width=2), marker=dict(size=8, color="#1F5FA8"), name=q.replace("_", " "),
                                 customdata=list(zip(lo, hi)), hovertemplate=f"{param} = %{{x}}<br>point %{{y:{nf}}}<br>interval [%{{customdata[0]:{nf}}}, %{{customdata[1]:{nf}}}]<extra></extra>", showlegend=False), row=1, col=col)
        if base_value is not None:
            fig.add_vline(x=base_value, line=dict(color="#C7612B", dash="dot", width=1), row=1, col=col)
        fig.update_xaxes(title_text=param, row=1, col=col)
    if any(point(r["estimates"][eff]) is not None for _, r in rows):
        fig.add_hline(y=0, line=dict(color="#9CA3AF", dash="dot", width=1), row=1, col=1)
    fig.update_annotations(font=dict(size=12, color="#334155"))
    return _style(fig, 380)


def ps_hist_fig(diag: dict) -> go.Figure:
    h = diag.get("ps_histogram") or {}
    br = h.get("breaks") or []
    if len(br) < 2:
        return _style(go.Figure(), 260)
    centers = [(a + b) / 2 for a, b in zip(br[:-1], br[1:])]; width = [(b - a) for a, b in zip(br[:-1], br[1:])]
    groups = [("current control", "current_control", "#15213B"), ("current treatment", "current_treatment", "#1F5FA8"),
              ("external, retained", "external_retained", "#C7612B"), ("external, trimmed", "external_trimmed", "#D8D4C8")]
    fig = go.Figure()
    for name, key, col in groups:
        if key in h:
            fig.add_trace(go.Bar(x=centers, y=h[key], width=width, name=name, marker_color=col, opacity=0.55, hovertemplate=f"{name}<br>PS %{{x:.2f}}: %{{y}}<extra></extra>"))
    edges = [st.get("ps_lower") for st in diag.get("strata") or []] + [(diag.get("strata") or [{}])[-1].get("ps_upper")]
    for x in edges:        # stratum boundaries, when the engine reports them
        if isinstance(x, (int, float)):
            fig.add_vline(x=x, line=dict(color="#9CA3AF", dash="dot", width=1))
    for x in h.get("trim") or []:   # PS-SAM: the trimming range of the external controls
        fig.add_vline(x=x, line=dict(color="#B42318", dash="dash", width=1))
    fig.update_layout(barmode="overlay", bargap=0.02)
    fig.update_xaxes(title="propensity score P(current control | x); dashed lines = trimming range" if h.get("trim")
                     else "propensity score (probability of being in the current trial); dotted lines = stratum boundaries")
    fig.update_yaxes(title="patients")
    return _style(fig, 330)


def smd_fig(diag: dict) -> go.Figure:
    rows = (diag.get("smd") or {}).get("rows") or []
    thr = (diag.get("thresholds") or {}).get("abs_smd", 0.1)
    fig = go.Figure()
    # PSCL rows carry within_strata, PS-SAM rows after_weighting; a missing SMD (constant covariate) is left out
    for key, name, col, sym in (("before", "before trimming", "#9CA3AF", "circle"), ("after_trimming", "after trimming", "#C7612B", "diamond"),
                                ("within_strata", "within strata (pooled)", "#2F855A", "square"),
                                ("after_weighting", (diag.get("smd") or {}).get("after_label", "after PS weighting"), "#2F855A", "triangle-up")):
        if not any(key in r for r in rows):
            continue
        fig.add_trace(go.Scatter(x=[abs(r[key]) if r.get(key) is not None else None for r in rows], y=[r["covariate"] for r in rows], mode="markers", name=name, marker=dict(size=11, color=col, symbol=sym),
                                 hovertemplate=f"{name}<br>%{{y}}: |SMD| %{{x:.3f}}<extra></extra>"))
    fig.add_vline(x=thr, line=dict(color="#B42318", dash="dash", width=1), annotation_text=f"threshold {thr}", annotation_position="top", annotation_font=dict(size=10, color="#B42318"))
    ref = (diag.get("smd") or {}).get("reference", "current control")   # PS commensurate and ADJ_REG: all current participants
    fig.update_xaxes(title=f"absolute standardised mean difference, external vs {ref}", rangemode="tozero"); fig.update_yaxes(autorange="reversed")
    return _style(fig, 60 * max(len(rows), 2) + 120)


_DASHES = ("solid", "dash", "dot", "dashdot")


def oc_metric_fig(df: pd.DataFrame, metric: str, ylab: str, ref: float | None = None, x: str = "hist_shift", xtitle: str | None = None) -> go.Figure:
    """Metric against the historical shift, one line per configuration, Monte Carlo SE bars. Binary grids: x = hist_shift
    (rate scale); continuous grids: x = hist_shift_sd (current-control SDs). A method's second, third ... configuration
    is dashed, dotted ..."""
    fig = go.Figure()
    se_col = metric + "_mc_se" if metric + "_mc_se" in df else {"rejection_rate": "rejection_mc_se"}.get(metric)   # grid_v1: rejection_mc_se
    has_se = bool(se_col) and se_col in df
    nth: dict[str, int] = {}
    for cfg, sub in df.groupby("config", sort=False):
        sub = sub.sort_values(x); method = sub["method"].iloc[0]; color = _METHOD_COLORS.get(method, "#1F5FA8")
        k = nth[method] = nth.get(method, -1) + 1
        fig.add_trace(go.Scatter(x=sub[x], y=sub[metric], mode="lines+markers", name=f"{cfg} ({method})", line=dict(color=color, width=2, dash=_DASHES[k % len(_DASHES)]),
                                 marker=dict(size=7, color=color),
                                 error_y=dict(type="data", array=sub[se_col], visible=True, thickness=1, color="#8A94A6") if has_se else None,
                                 customdata=sub[se_col] if has_se else None,
                                 hovertemplate=f"<b>{cfg}</b> ({method})<br>shift %{{x:{'+.2f' if x == 'hist_shift' else '+.3f'}}}: {metric.replace('_', ' ')} %{{y:.3f}}"
                                               + (" (MC SE %{customdata:.4f})" if has_se else "") + "<extra></extra>"))
    if ref is not None:
        fig.add_hline(y=ref, line=dict(color="#9CA3AF", dash="dot", width=1))
    fig.update_xaxes(title=xtitle or "true historical control rate minus true current control rate",
                     tickvals=[-0.2, -0.1, 0, 0.1, 0.2] if x == "hist_shift" else [-1, -0.75, -0.5, -0.25, 0, 0.25, 0.5, 0.75, 1])
    fig.update_yaxes(title=ylab, rangemode="tozero")
    fig.update_layout(legend=dict(orientation="v", y=1, x=1.02, font=dict(size=11)))
    return _style(fig, 440)


def plotly_html(fig: go.Figure, height: int | None = None):
    """Plotly figure as inline HTML + script (plotly.js is loaded once from /www/plotly.min.js); interactive, no widget comm."""
    import uuid
    from shiny import ui as _ui
    if height:
        fig.update_layout(height=height)
    div_id = "plt-" + uuid.uuid4().hex[:10]
    html = fig.to_html(full_html=False, include_plotlyjs=False, div_id=div_id, config={"responsive": True, "displaylogo": False, "modeBarButtonsToRemove": ["select2d", "lasso2d"]})
    return _ui.HTML(html)


# ---- survival endpoint (docs/design/SURVIVAL_ENDPOINT.md) -----------------------------------------------------------
def km_fig(ds: dict, records: pd.DataFrame | None) -> go.Figure:
    """Kaplan-Meier curves of the current arms and of every historical study given as participant-level records."""
    from ..survival import kaplan_meier
    fig = go.Figure()
    unit = ds["endpoint"].get("time_unit", "")
    if records is not None:
        cols = ds["participant_level"]["columns"]
        src, arm, t, e = (records[cols[k]] for k in ("source", "arm", "time", "event"))
        groups = [("current treatment", (src == "current") & (arm == "treatment"), "#1F5FA8", "solid"),
                  ("current control", (src == "current") & (arm == "control"), "#15213B", "solid")]
        if cols.get("study"):
            st = records[cols["study"]].astype(str)
            groups += [(f"historical {h['study_id']}", (src == "historical") & (st == h["study_id"]), "#C7612B", "dot")
                       for h in ds.get("historical", []) if h["format"] == "participant_level"]
        for label, mask, col, dash in groups:
            if mask.any():
                x, y = kaplan_meier(t[mask], e[mask])
                fig.add_trace(go.Scatter(x=x, y=y, mode="lines", line=dict(shape="hv", color=col, dash=dash, width=2), name=f"{label} (n {int(mask.sum())})",
                                         hovertemplate=f"{label}<br>t %{{x:.3g}} {unit}<br>S %{{y:.3f}}<extra></extra>"))
    for b in ds["endpoint"]["time_breaks"][1:-1]:
        fig.add_vline(x=b, line=dict(color="#D1D5DB", width=1, dash="dot"))
    fig.update_yaxes(title="Kaplan-Meier survival", range=[0, 1.02])
    fig.update_xaxes(title=f"time ({unit}); dotted lines = the time breaks of the piecewise-exponential model")
    return _style(fig, 380)


# survival methods whose treatment arm is part of their proportional-hazards model (treatment hazard = control hazard x
# exp(log_hr)), so its curve depends on the method; the others share the conjugate treatment arm. PP_FIXED and NPP
# are PH models only with their hdbayes engine (2.0); their reference engines (analytic, quadrature) share the
# conjugate treatment arm.
PH_TREATMENT_METHODS = {"SURV_EXNEX", "COMMENSURATE_SURV"}
# survival methods with their own treatment model that is not the shared piecewise one: SAM 1.4's one constant hazard
OWN_TREATMENT_MODELS = {"SAM": "exponential"}
PH_TREATMENT_ENGINES = {"PP_FIXED": {"hdbayes"}, "NPP": {"hdbayes"}, "NO_BORROW": {"hdbayes"}, "FULL_POOL": {"hdbayes"}}


def ph_treatment(r: dict) -> bool:
    """Whether this result's treatment curve comes from its own PH model, decided by the result itself: SURV_EXNEX 1.x
    results (before 2.0) had the shared conjugate treatment arm, 2.0 records its model in conflict_diagnostics;
    PP_FIXED, NPP and the anchors NO_BORROW and FULL_POOL by the engine that ran (hdbayes; their engine analytic shares
    the conjugate treatment arm)."""
    if r["method_id"] == "SURV_EXNEX":
        model = ((r.get("borrowing") or {}).get("conflict_diagnostics") or {}).get("model") or ""
        return model.startswith("proportional hazards")
    if r["method_id"] == "ELASTIC_PRIOR":                    # survival: its own PH model (42_engine_elastic_survival.R)
        return bool(r.get("survival"))
    if r["method_id"] in PH_TREATMENT_ENGINES:
        return ((r.get("engine") or {}).get("name") or "") in PH_TREATMENT_ENGINES[r["method_id"]]
    return r["method_id"] in PH_TREATMENT_METHODS


def own_treatment(r: dict) -> str | None:
    """The label of this result's own treatment model, None when it shares the conjugate piecewise treatment arm."""
    if ph_treatment(r):
        return "proportional hazards"
    return OWN_TREATMENT_MODELS.get(r["method_id"])


def survival_curves_fig(results: list[dict]) -> go.Figure:
    """Posterior median S(t) of the control arm for every configuration (95% band for the anchors), the shared treatment
    arm once (it does not depend on the borrowing method), each own-model method's treatment curve (proportional hazards,
    SAM's exponential), and t*."""
    ok = [r for r in results if r["status"] == "ok" and (r.get("survival") or {}).get("curves")]
    fig = go.Figure()
    for r in ok:
        cv = r["survival"]["curves"]; col = _METHOD_COLORS.get(r["method_id"], "#1F5FA8")
        if r["method_id"] in ("NO_BORROW", "FULL_POOL"):
            fig.add_trace(go.Scatter(x=cv["time"] + cv["time"][::-1], y=cv["control"]["upper"] + cv["control"]["lower"][::-1], fill="toself",
                                     fillcolor="rgba(107,114,128,0.12)" if r["method_id"] == "NO_BORROW" else "rgba(17,24,39,0.10)",
                                     line=dict(width=0), hoverinfo="skip", showlegend=False))
        fig.add_trace(go.Scatter(x=cv["time"], y=cv["control"]["median"], mode="lines", line=dict(color=col, width=2), name=f"control · {r['config_id']}",
                                 hovertemplate=f"control · {r['config_id']}<br>t %{{x:.3g}}<br>S %{{y:.3f}}<extra></extra>"))
    if ok:
        shared = [r for r in ok if not own_treatment(r)]
        if shared:
            cv = shared[0]["survival"]["curves"]
            fig.add_trace(go.Scatter(x=cv["time"], y=cv["treatment"]["median"], mode="lines", line=dict(color="#1F5FA8", width=2, dash="dash"),
                                     name="treatment (shared)" if len(shared) < len(ok) else "treatment (all methods)"))
        for r in ok:
            if own_treatment(r):
                cv = r["survival"]["curves"]
                fig.add_trace(go.Scatter(x=cv["time"], y=cv["treatment"]["median"], mode="lines",
                                         line=dict(color=_METHOD_COLORS.get(r["method_id"], "#1F5FA8"), width=2, dash="dash"),
                                         name=f"treatment · {r['config_id']} ({own_treatment(r)})"))
        ts = ok[0]["survival"]["t_star"]
        fig.add_vline(x=ts, line=dict(color="#B42318", dash="dash", width=1), annotation_text=f"t* = {ts:.4g}", annotation_position="top",
                      annotation_font=dict(size=10, color="#B42318"))
        fig.update_xaxes(title=f"time ({ok[0]['survival'].get('time_unit', '')}); RMST = area under the curve up to t*")
    fig.update_yaxes(title="posterior median survival", range=[0, 1.02])
    return _style(fig, 400)
