"""Borrowing Studio: the dashboard redesigned as a product (2026-11-23 meeting: the old pages read like a research report).

Flow: pick the data (an example or the upload template) -> the data check: how far the external controls are from
the current trial on the covariates, then on the outcome of the control arms, with the covariate question next to it ->
set the decision rule and tick methods in the list on the left (a starting set is suggested from the design of the
data) -> Run: the plan is drafted first and shown in full, and the analyst approves it by name -> compare the analyses
side by side (effects first, then the decision rule, then the cautions), or open one method for its result, settings and
diagnostics -> export -> ask the assistant docked on the right (questions; it can tick methods or set a value, never run
anything).

Execution is the compare-all route of the workflow (screening.comparison_plan -> review -> the analyst's confirmation ->
engines -> comparison table), without a model. The explanation of a run is the existing explanation agent (numbers
filled in by the program). Run it with:  shiny run --app-dir src dynborrow.app.studio:app
"""
from __future__ import annotations

import functools
import json
import math
import os
import tempfile
import threading
import time
from html import escape as html_escape
from itertools import pairwise
from pathlib import Path

import numpy as np
import plotly.graph_objects as go
from shiny import App, reactive, render, ui

from .. import EXAMPLES_DIR, RUNS_DIR, ingest, tidy
from ..agent.adapters import make_adapter
from ..agent.explain import ExplanationToolbox
from ..agent.orchestrator import AgentTrace, WorkflowSession
from ..engine.runner import expand_configurations, sensitivity_changes
from ..param_guide import parameter_guide, show_value
from ..register import MethodRegister
from ..schemas import check_dataset
from ..screening import ANCHORS, assess_covariates, comparison_plan, example_values, prior_ess_unit
from ..survival import t_star_of
from . import studio_panels as P
from . import studio_results as SR
from . import studio_support as S
from .studio_theme import STUDIO_CSS, STUDIO_JS
from .theme import FONTS, METHOD_COLORS
from .views import QUANTITY_LABELS, _decimals, _style, means_fig, ps_hist_fig, rates_fig, results_table, smd_fig

REGISTER = MethodRegister()
DATASETS = {p.stem: p for p in sorted((EXAMPLES_DIR / "datasets").glob("*.json"))}
STUDIO_RUNS = RUNS_DIR / "studio"
SHARED_MODE = os.environ.get("DYNBORROW_SHARED", "") == "1"
PROVIDERS = {"codex": "Codex (ChatGPT subscription)", "claude_code": "Claude Code (Claude subscription)"}
if SHARED_MODE:
    from .shared_runtime import EFFORT, MODEL, SharedUploads, launch_shared, make_shared_adapter
    make_adapter = make_shared_adapter
    PROVIDERS = {"codex": f"{MODEL} · {EFFORT} (host subscription)"}
DEFAULT_PROVIDER = os.environ.get("DYNBORROW_PROVIDER", "codex")
if DEFAULT_PROVIDER not in PROVIDERS:
    DEFAULT_PROVIDER = "codex"
ENDPOINT_WORDS = {"binary": "binary", "continuous": "continuous outcome", "survival": "time to event"}
ENDPOINT_TITLES = {"binary": "Binary outcome", "continuous": "Continuous outcome", "survival": "Time to event"}
# parameters a reader cares about first; the rest of a method's settings go under "More settings"
MAIN_PARAMS = {"PP_FIXED": ("a0",), "NPP": ("a0_prior",), "RMAP": ("robust_weight", "tau_prior"), "EB_RMAP": ("gamma", "tau_prior"), "LEAP": ("gamma_upper",), "SAM": ("delta",),
               "COMMENSURATE": ("tau_prior",), "DISCOUNT_PRIOR": ("weibull_scale", "weibull_shape", "alpha_max"),
               "TEST_THEN_POOL": ("alpha_test",), "ELASTIC_PRIOR": ("q0",), "PSCL": ("total_borrow", "n_strata"), "PS_PP": ("total_borrow", "n_strata"), "PS_SAM": ("delta", "trim"),
               "SURV_EXNEX": ("ex_probability",), "PSKM": ("tau", "total_borrow", "test_sides", "n_strata")}


class RunSession(WorkflowSession):
    """The compare-all route with no model: screen, the analyst's confirmation, engines, comparison table."""

    def __init__(self, dataset, register, **kw):
        if SHARED_MODE:
            kw["workers"] = 2
        super().__init__(dataset, None, register, **kw)

    def _launch(self, operation, *, background=False, activity="Running engines"):
        if SHARED_MODE:
            return launch_shared(super()._launch, operation, background=background, activity=activity)
        return super()._launch(operation, background=background, activity=activity)

    def _trace(self, stage=None):
        return AgentTrace("none", "no model", error=self.error)


# ------------------------------------------------------------------------------------------------ small helpers
# Steve 2026-11-30: the simulated examples that are not one of the four demo files continue the demo numbering
# ("Demo 5, 6, 7 ... coherent"), each with a few words like the demo titles.
SIMULATED_LABELS = {"synthetic_pscl_poor_overlap_v1": "poor overlap",
                    "synthetic_pscl_continuous_imbalanced_v1": "continuous outcome",
                    "synthetic_survival_v1": "survival outcome"}


def _simulated(stem: str) -> bool:
    return stem.startswith(("synthetic", "demo"))


@functools.lru_cache(maxsize=1)
def _example_names() -> dict[str, str]:
    """Short names for the simulated examples listed on the start page that have no demo title: 'Demo N: a few words',
    numbered after the demo files in the order the start page lists them."""
    cards = _example_cards()
    n = sum(1 for c in cards if c["id"].startswith("demo"))
    names = {}
    for c in cards:
        if c["id"].startswith("synthetic"):
            n += 1
            words = SIMULATED_LABELS.get(c["id"])
            names[c["id"]] = f"Demo {n}: {words}" if words else f"Demo {n}"
    return names


SMD_NOTE = ("SMD = (mean of the external controls − mean of the current trial) / √((s²_external + s²_current) / 2), "
            "where s is each group's sample standard deviation and the current trial is both arms together; for a "
            "yes/no covariate the mean is the proportion with 1. |SMD| below 0.1 is usually read as a negligible "
            "difference; the dashed lines mark 0.1 and 0.25.")
PS_NOTE = ("Propensity score e(x) = P(current trial | x) = 1 / (1 + exp(−(β₀ + β₁x₁ + … + β_p x_p))), from a logistic "
           "regression of trial membership (current trial, both arms = 1; external controls = 0) on every covariate, "
           "main effects only. The overall level of the scores depends on the ratio of the group sizes. Where the two "
           "histograms overlap, the groups have comparable patients; external controls in the far-left bars have few "
           "comparable patients in the current trial. c-statistic = P(a random current patient scores higher than a "
           "random external control): 0.5 = no separation, 1 = complete separation.")


@functools.lru_cache(maxsize=1)
def _example_tags() -> dict[str, list[str]]:
    """Two short tags per synthetic example, worked out the way the data check page works them out (Steve 2026-11-30):
    the covariates (patient-level data only: poor overlap at c-statistic 0.8 or more, else imbalance when a covariate
    has |SMD| of 0.1 or more, else balanced) and the control outcome (external controls better or worse when the
    interval excludes no difference, else similar)."""
    out: dict[str, list[str]] = {}
    for stem in [c["id"] for c in _example_cards() if _simulated(c["id"])]:   # simulated data only
        p = DATASETS[stem]
        try:
            d = json.loads(p.read_text())
        except Exception:
            continue
        tags = []
        if d.get("participant_level"):
            try:
                cov = S.covariate_check(d, p.parent)
            except Exception:
                cov = None
            if cov:
                tags.append("Poor overlap" if cov["c_statistic"] >= 0.8 else
                            "Covariate imbalance" if cov["flagged"] else "Covariates balanced")
        try:
            oc = S.outcome_check(d)
        except Exception:
            oc = None
        if oc and oc.get("lower") is not None and oc.get("upper") is not None:
            null = 1.0 if d["endpoint"]["type"] == "survival" else 0.0       # survival: hazard ratio; else a difference
            tags.append("Similar outcome" if oc["lower"] <= null <= oc["upper"] or not oc.get("better") else
                        "External controls better" if oc["better"] == "historical" else "External controls worse")
        out[stem] = tags
    return out


def data_name(dataset_id: str | None, title: str | None) -> str:
    """What the page calls a data set: the short name of a synthetic example, the title of a real one, else (an upload)
    its file name."""
    if dataset_id in _example_names():
        return _example_names()[dataset_id]
    if dataset_id in DATASETS:
        return S.external_words(title or dataset_id)
    return dataset_id or S.external_words(title or "")


def _external_size(hist: list[dict]) -> str:
    """'1 external study, 300 patients'; the size is left out when a study does not give it."""
    n = [h.get("n") for h in hist]
    head = _plural(len(hist), "external study", "external studies")
    return f"{head}, {sum(n)} patients" if n and all(isinstance(x, int) and x > 0 for x in n) else head


# Steve 2026-11-30 (relayed by stat-ai-64, his words "旧例子按上表去掉 6 个可以吗？OK"): off the start page, files kept for
# the tests, the OC simulator and the planning requests; a hidden example can still be opened by id.
HIDDEN_EXAMPLES = frozenset({"synthetic_concordant_v1", "synthetic_conflict_v1", "synthetic_pscl_balanced_v1",
                             "synthetic_pscl_imbalanced_drift_neg_v1", "synthetic_pscl_imbalanced_drift_v1",
                             "synthetic_pscl_imbalanced_v1",
                             # PSKM's test dataset (survival, participant-level); Demo 7 is the survival example
                             "synthetic_pskm_v1"})


def _example_cards() -> list[dict]:
    cards = []
    for stem, p in DATASETS.items():
        if stem in HIDDEN_EXAMPLES:
            continue
        try:
            d = json.loads(p.read_text())
        except Exception:
            continue
        cur = d.get("current") or {}
        hist = d.get("historical") or []
        cards.append({"id": stem, "title": d.get("title") or stem, "endpoint": d["endpoint"]["type"],
                      "n_t": (cur.get("treatment") or {}).get("n"), "n_c": (cur.get("control") or {}).get("n"),
                      "n_h": len(hist), "n_hist": sum(h.get("n") or 0 for h in hist),
                      "patients": bool(d.get("participant_level"))})
    order = {"binary": 0, "continuous": 1, "survival": 2}
    return sorted(cards, key=lambda c: (order.get(c["endpoint"], 3), not _simulated(c["id"]), c["id"]))  # demos before real data


EXAMPLES = _example_cards()


def js(name: str, value) -> str:
    return f"studioSend({json.dumps(name)}, {json.dumps(value)})"


def js_view(name: str, value) -> str:
    """Change the view and bring it into sight (the page top; on a phone, the top of the results area)."""
    return f"studioScrollMain();{js(name, value)}"


def _num(v, d=3, signed=False) -> str:
    if v is None or (isinstance(v, float) and math.isnan(v)):
        return "—"
    return f"{v:+.{d}f}" if signed else f"{v:.{d}f}"


def _est(s: dict | None, cont: bool, signed=False) -> tuple[str, str]:
    """('0.157', '0.038 to 0.276') from a comparison-row summary."""
    if not s or s.get("point") is None:
        return "—", ""
    lo, hi = s.get("lower"), s.get("upper")
    d = _decimals(hi - lo) if cont and lo is not None and hi is not None else 3
    pt = _num(s["point"], d, signed)
    ci = f"{_num(lo, d, signed)} to {_num(hi, d, signed)}" if lo is not None and hi is not None else ""
    return pt, ci


def delta_details(mid: str, endpoint: str, hint: str, params: dict | None = None, dataset: dict | None = None):
    """'How SAM uses δ', short: what δ is, the weight's formula as SAMprior computes it, and two things that follow
    (studio_support.sam_weight_reading works the numbers out for the dataset). The hint can hold an uploaded endpoint
    name, so it is escaped."""
    binary = endpoint == "binary"
    surv = endpoint == "survival"
    who = "PS-SAM" if mid == "PS_SAM" else "SAM"
    what = "rate" if binary else "hazard" if surv else "mean"
    th = ("the external " + what if mid != "PS_SAM" else
          "the mean of the informative prior, (1 + Σw·y) / (2 + n*) from the re-weighted external controls" if binary else
          "the mean of the informative prior, the re-weighted external mean")
    lik = ("θ<sup>x</sup>(1 − θ)<sup>n − x</sup> for x of the n concurrent controls" if binary
           else "θ<sup>r</sup> e<sup>−θE</sup> for r events in follow-up time E of the concurrent controls (one constant hazard)" if surv
           else "the normal likelihood of the concurrent control mean")
    q = (params or {}).get("prior_odds")
    q = q if isinstance(q, (int, float)) and not isinstance(q, bool) and q != 1 else None
    if mid == "SAM" and S.sam_uses_map(params, dataset):
        th = "the mean of the MAP prior"
    weight = (f"w = qR / (1 + qR) with your prior odds q = {q:g},&nbsp;&nbsp; " if q else "w = R / (1 + R),&nbsp;&nbsp; ")
    band = (f"<li>With q = {q:g}, w &gt; ½ only where R &gt; 1/q: a {'narrower' if q < 1 else 'wider'} band than with q = 1.</li>" if q else
            f"<li>w &gt; ½ while the concurrent {what} is within {'about ' if binary else ''}δ/2 of θ<sub>h</sub>"
            + (" (not near 0% or 100%)" if binary else "") + ", whatever the sample size.</li>")
    html = (
        f"<p style='margin:6px 0'>{html_escape(hint)}</p>"
        "<p style='margin:6px 0;padding:6px 10px;background:#F3F5F8;border-radius:8px;font-family:ui-serif,Georgia,serif'>"
        + weight + "R = L(θ<sub>h</sub>) / max{ L(θ<sub>h</sub> − δ), L(θ<sub>h</sub> + δ) }<br>"
        "prior = w × informative prior + (1 − w) × vague prior</p>"
        f"<p style='margin:6px 0'>L(θ) = {lik}; θ<sub>h</sub> = {th}"
        + ("; θ<sub>h</sub> ± δ kept within 0.01–0.99" if binary else "") + ".</p>"
        "<ul style='margin:4px 0 0;padding-left:18px'>"
        + ("" if surv and not q else band)
        + "<li>A larger δ does not always mean more borrowing: try two or three values.</li></ul>"
        "<p style='margin:6px 0 0;color:var(--muted)'>Yang et al. (2023), Biometrics 79:2857–2868" + (", Web Appendix D" if surv else "")
        + ("; Zhao et al. (2025), J Biopharm Stat 35:1067–1082" if mid == "PS_SAM" else "") + ".</p>")
    return ui.tags.details(ui.tags.summary(f"How {who} uses δ", style="cursor:pointer;color:var(--accent-dk)"),
                           ui.HTML(html), style="margin-top:6px;font-size:.78rem;line-height:1.4;color:var(--ink2)")


def _plural(n: int, one: str, many: str) -> str:
    return f"{n} {one if n == 1 else many}"


def _color(mid: str) -> str:
    return METHOD_COLORS.get(mid, "#1F5FA8")


def plot(fig: go.Figure, height: int | None = None):
    """A plotly figure as inline HTML, without the toolbar: no export or share buttons (one of them uploads to plotly's
    cloud), hover still works."""
    import uuid
    if height:
        fig.update_layout(height=height)
    html = fig.to_html(full_html=False, include_plotlyjs=False, div_id="plt-" + uuid.uuid4().hex[:10],
                       config={"responsive": True, "displayModeBar": False, "displaylogo": False})
    return ui.HTML(html)


def _show(v) -> str:
    if isinstance(v, float):
        return f"{v:g}"
    if isinstance(v, dict) and "dist" in v:
        args = ", ".join(f"{v[k]:g}" if isinstance(v[k], (int, float)) else str(v[k]) for k in v if k != "dist")
        return f"{v['dist']}({args})"
    if isinstance(v, list):
        return "[" + ", ".join(_show(x) for x in v) + "]"
    return str(v)


# ------------------------------------------------------------------------------------------------ data check figures
def _plain(text) -> str:
    """Text for a plotly label: plotly reads a few HTML tags in labels, so <, > and & are written as entities (plotly shows
    them as the characters; names such as age<65 and age>65 stay distinct)."""
    return html_escape(str(text or "").strip(), quote=False)


def _external_labels(fig: go.Figure) -> go.Figure:
    """The shared data plots (views.rates_fig / means_fig) say 'historical'; the Studio says 'external' (Steve 2026-11-29)."""
    for tr in fig.data:
        if tr.y is not None:
            tr.y = [str(v).replace("historical ", "external ") for v in tr.y]
    return fig


def love_fig(cov: dict) -> go.Figure:
    """|SMD| of each covariate, external controls against the whole current trial, with the 0.1 and 0.25 marks. An
    infinite SMD (both groups constant at different values) sits at the right edge as an arrow; an undefined one (a group
    of one) is left out, the table shows it as a dash."""
    rows = sorted([r for r in cov["rows"] if not math.isnan(r["smd"])], key=lambda r: abs(r["smd"]))   # largest on top
    finite = [abs(r["smd"]) for r in rows if math.isfinite(r["smd"])]
    edge = 1.15 * max(finite + [S.SMD_MARK])
    vals = [abs(r["smd"]) if math.isfinite(r["smd"]) else edge for r in rows]
    cols = ["#B42318" if v >= S.SMD_MARK else "#A16207" if v >= S.SMD_FLAG else "#1F8A5B" for v in vals]
    shown = [f"{r['smd']:+.3f}" if math.isfinite(r["smd"]) else ("+∞" if r["smd"] > 0 else "−∞") for r in rows]
    fig = go.Figure(go.Scatter(x=vals, y=[_plain(r["covariate"]) for r in rows], mode="markers",
                               marker={"size": 12, "color": cols, "line": {"width": 1, "color": "#fff"},
                                       "symbol": ["circle" if math.isfinite(r["smd"]) else "triangle-right" for r in rows]},
                               customdata=[[x] for x in shown], hovertemplate="%{y}: SMD %{customdata[0]}<extra></extra>"))
    for x, dash in ((S.SMD_FLAG, "dot"), (S.SMD_MARK, "dash")):
        fig.add_vline(x=x, line={"color": "#9CA3AF", "dash": dash, "width": 1}, annotation_text=f"{x:g}", annotation_position="top",
                      annotation_font={"size": 10, "color": "#6B7280"})
    fig.update_xaxes(title="|SMD|", rangemode="tozero")
    fig.update_yaxes(type="category")
    fig.update_layout(showlegend=False)
    return _style(fig, 44 * max(len(rows), 2) + 110)


def overlap_fig(cov: dict) -> go.Figure:
    """Propensity score of being in the current trial: share of each group in bins of 0.05."""
    h = cov["ps_histogram"]
    e = h["edges"]
    centers = [(a + b) / 2 for a, b in pairwise(e)]
    fig = go.Figure()
    for key, label, col in (("current", "current trial", "#1F5FA8"), ("historical", "external controls", "#C7612B")):
        n = sum(h[key])
        fig.add_trace(go.Bar(x=centers, y=[100 * c / n if n else 0 for c in h[key]], width=e[1] - e[0], name=f"{label} (n {n})",
                             marker_color=col, opacity=0.55, customdata=h[key],
                             hovertemplate=f"{label}<br>score %{{x:.2f}}: %{{customdata}} patients (%{{y:.0f}}%)<extra></extra>"))
    fig.update_layout(barmode="overlay", bargap=0.02)
    fig.update_xaxes(title="propensity score", range=[0, 1])
    fig.update_yaxes(title="% of the group")
    return _style(fig, 300)


def control_fig(dataset: dict) -> tuple[go.Figure | None, str | None]:
    """The outcome of the control arms only: the concurrent controls, each external study and, with more than one, the pooled
    history. Binary: rates with 95% Wilson intervals; continuous: means with 95% intervals (arm sd treated as known, the
    pooled mean precision-weighted as in full pooling); time to event: survival from each group's events and follow-up per
    interval (the piecewise-exponential model the methods use)."""
    ep = dataset["endpoint"]
    name = _plain(ep.get("name"))
    cc = (dataset.get("current") or {}).get("control") or {}
    hs = dataset.get("historical") or []
    dot = {"size": 11, "line": {"width": 1, "color": "#fff"}}
    if ep["type"] == "binary":
        rows = [("concurrent controls", cc["x"], cc["n"], "#15213B")] + [(f"external {_plain(h['study_id'])}", h["x"], h["n"], "#9CA3AF") for h in hs]
        if len(hs) > 1:
            rows.append(("external, pooled", sum(h["x"] for h in hs), sum(h["n"] for h in hs), "#C7612B"))
        rows = rows[::-1]
        rates = [x / n for _, x, n, _ in rows]
        ci = [S.wilson(x, n) for _, x, n, _ in rows]
        fig = go.Figure(go.Scatter(
            x=rates, y=[r[0] for r in rows], mode="markers", marker={**dot, "color": [r[3] for r in rows]},
            error_x={"type": "data", "symmetric": False, "array": [hi - r for (lo, hi), r in zip(ci, rates)],
                     "arrayminus": [r - lo for (lo, hi), r in zip(ci, rates)], "thickness": 1.6, "color": "#9CA3AF"},
            customdata=[[x, n] for _, x, n, _ in rows], hovertemplate="%{y}<br>%{customdata[0]} of %{customdata[1]} = %{x:.1%}<extra></extra>"))
        fig.update_xaxes(title=f"observed rate of {name}" if name else "observed rate", range=[0, 1], tickformat=".0%")
        fig.update_yaxes(type="category")
        return _style(fig, 52 * len(rows) + 90), "rates with 95% Wilson intervals"
    if ep["type"] == "continuous":
        pts = [("concurrent controls", cc["mean"], cc["sd"] / cc["n"] ** 0.5, cc["n"], "#15213B")]
        pts += [(f"external {_plain(h['study_id'])}", h["mean"], h["sd"] / h["n"] ** 0.5, h["n"], "#9CA3AF") for h in hs]
        if len(hs) > 1:
            pooled = S._hist_normal(dataset)
            if pooled:
                pts.append(("external, pooled", pooled[0], pooled[1], sum(h["n"] for h in hs), "#C7612B"))
        pts = pts[::-1]
        fig = go.Figure(go.Scatter(
            x=[p[1] for p in pts], y=[p[0] for p in pts], mode="markers", marker={**dot, "color": [p[4] for p in pts]},
            error_x={"type": "data", "array": [S.Z95 * p[2] for p in pts], "thickness": 1.6, "color": "#9CA3AF"},
            customdata=[[p[3], p[2]] for p in pts], hovertemplate="%{y}<br>mean %{x:.4g} · n %{customdata[0]} · SE %{customdata[1]:.3g}<extra></extra>"))
        fig.update_xaxes(title=f"observed mean of {name}" if name else "observed mean")
        fig.update_yaxes(type="category")
        return _style(fig, 52 * len(pts) + 90), "means with 95% intervals"
    if ep["type"] == "survival":
        breaks = ep.get("time_breaks") or []
        unit = _plain(ep.get("time_unit"))
        cc_s, hs_s, pooled = S._survival_groups(dataset)
        fig = go.Figure()
        groups = [(f"external {_plain(h['study_id'])}", h, None, "#C7612B", "dot", 1.4) for h in hs_s]
        if len(hs_s) > 1:
            groups.append(("external, pooled", pooled, None, "#C7612B", "solid", 2.4))
        groups.append(("concurrent controls", cc_s, cc_s.get("max_followup"), "#15213B", "solid", 2.4))
        for label, obj, until, col, dash, wd in groups:
            x, y = S.survival_curve(obj, breaks, until)
            fig.add_trace(go.Scatter(x=x, y=y, mode="lines", name=label, line={"color": col, "dash": dash, "width": wd},
                                     hovertemplate=f"{label}<br>t %{{x:.3g}} {unit}<br>S %{{y:.3f}}<extra></extra>"))
        for b in breaks[1:-1]:
            fig.add_vline(x=b, line={"color": "#E5E7EB", "width": 1, "dash": "dot"})
        fig.update_xaxes(title=f"time ({unit})" if unit else "time")
        fig.update_yaxes(title="survival", range=[0, 1.02])
        return _style(fig, 340), "piecewise-exponential survival from each group's events and follow-up per interval"
    return None, None


# ------------------------------------------------------------------------------------------------ static UI
def start_screen():
    """Jiayue via Steve 2026-12-01: a simple first screen; uploading is the main, large thing on the left and the demo data
    sets are a compact list of examples on the right."""
    groups = []
    for ep in ("binary", "continuous", "survival"):
        rows = []
        for c in [c for c in EXAMPLES if c["endpoint"] == ep]:
            meta = [ui.span(f"{c['n_t']} treated · {c['n_c']} concurrent controls", class_="chip"),
                    ui.span(_plural(c["n_h"], "external study", "external studies") + f" · {c['n_hist']} patients", class_="chip")]
            if c["patients"]:
                meta.append(ui.span("patient-level", class_="chip warm"))
            meta += [ui.span(t, class_="chip tag") for t in _example_tags().get(c["id"], [])]
            rows.append(ui.div(ui.div(data_name(c["id"], c["title"]), class_="ex-title"), ui.div(*meta, class_="ex-sub"),
                               class_="ex-row", onclick=js("pick_example", c["id"]), title=S.external_words(c["title"])))
        if rows:
            groups.append(ui.div(ui.div(ENDPOINT_TITLES[ep], class_="ex-ep"), *rows, class_="ex-group"))
    upload = ui.div(ui.div("Your own data", class_="sec-label"), ui.div(
        ui.tags.h2("Upload your trial data"),
        ui.p("One CSV file with the current trial and the external controls: one row per arm (counts, or n / mean / sd) "
             "or one row per patient.", class_="up-lead"),
        ui.div(ui.div("⇪", class_="up-icon"),
               ui.input_action_button("open_upload", "Choose a CSV file", class_="btn2 primary up-btn"),
               ui.div("Every problem in the table is reported with its row and column.", class_="up-hint"),
               class_="up-drop", onclick="if(!event.target.closest('#open_upload')){document.getElementById('open_upload').click()}"),
        ui.div(ui.span("Start from a template: ", class_="src"),
               ui.download_link("tpl_binary", "binary, per arm"), ui.span(" · ", class_="src"),
               ui.download_link("tpl_continuous", "continuous, per arm"), ui.span(" · ", class_="src"),
               ui.download_link("tpl_patients", "binary, per patient"), ui.span(" · ", class_="src"),
               ui.download_link("tpl_survival", "time to event"), class_="tpl-links"),
        ui.div(ui.div("What happens next", class_="sec-label", style="margin-top:20px"),
               ui.tags.ol(ui.tags.li("Compare the external controls with the concurrent controls."),
                          ui.tags.li("Keep or change the suggested methods and the decision rule."),
                          ui.tags.li("Approve the plan by name; nothing runs before that."),
                          ui.tags.li("Compare the results side by side and export."), class_="steps")),
        class_="upload-hero"))
    examples = ui.div(ui.div("Examples", class_="sec-label"),
                      ui.div(ui.tags.h2("Or try an example"),
                             ui.p("Simulated demos and two published data sets; click one to open it.", class_="up-lead"),
                             *groups, class_="ex-list"))
    return ui.div(
        ui.output_ui("resume_card"),
        ui.h1("Borrow external controls, and see what it changes"),
        ui.p("The studio suggests methods that suit your data, runs them when you approve, and puts the results side by "
             "side with no borrowing and full pooling.", class_="lead"),
        ui.div(upload, examples, class_="start-grid"),
        class_="start")


def chat_panel():
    return ui.div(
        ui.tags.button(ui.span("✦", class_="spark"), "Ask the assistant", class_="chat-fab", onclick="studioToggleChat()"),
        ui.div(
            ui.div(ui.span("Assistant", class_="t"), ui.output_ui("chat_model_label", inline=True),
                   ui.tags.button("×", class_="chat-x", onclick="studioToggleChat()", title="Close"), class_="chat-head"),
            ui.div(ui.output_ui("chat_log"), class_="chat-log", id="chat-log-box"),
            ui.output_ui("chat_sugg"),
            ui.div(ui.input_text_area("chat_input", None, rows=2, placeholder="Ask about the methods, a setting or the results…", width="100%"),
                   ui.input_action_button("chat_send", "Send"), class_="chat-input"),
            class_="chat-panel", id="chat-panel"),
    )


app_ui = ui.page_fluid(
    ui.head_content(FONTS, ui.tags.style(STUDIO_CSS), ui.tags.script(src="www/plotly.min.js"), ui.tags.script(STUDIO_JS),
                    ui.tags.title("Borrowing Studio")),
    ui.div(
        ui.div(ui.div(ui.span(class_="brand-mark"), ui.div(ui.div("Borrowing Studio", class_="brand-name"),
                                                           ui.div("external controls for clinical trials", class_="brand-sub")),
                      class_="brand"),
               ui.output_ui("header_data", class_="hdr-data"),
               ui.div(ui.input_action_button("open_settings", "Settings", class_="btn-ghost"), class_="hdr-right"),
               class_="studio-header"),
        ui.navset_hidden(
            ui.nav_panel("start", start_screen(), value="start"),
            ui.nav_panel("workspace",
                         ui.div(ui.div(ui.output_ui("method_panel", fill=True), class_="ws-left"),
                                ui.div(ui.div(ui.output_ui("setup_bar"), ui.output_ui("stale_banner"), ui.output_ui("main_view"),
                                              ui.output_ui("decision_card"),
                                              class_="ws-main-inner"), class_="ws-main"),
                                class_="workspace"),
                         value="workspace"),
            id="screen", selected="start"),
        chat_panel(),
        class_="studio"),
)


# ------------------------------------------------------------------------------------------------ server
def server(input, output, session):
    ds = reactive.Value(None)
    ds_dir = reactive.Value(None)
    ds_label = reactive.Value("")
    question = reactive.Value(None)       # the covariate question (S.covariate_question) or None
    mode = reactive.Value(None)           # 'adjust' | 'ignore' | 'both' | None
    base_plan = reactive.Value(None)      # compare-all plan with the platform's defaults: available methods, example values
    available = reactive.Value([])        # non-anchor methods that can run on these data
    selected = reactive.Value([])
    values = reactive.Value({})           # method_id -> {param: value}
    values_src = reactive.Value({})       # method_id -> 'example' | 'yours'
    value_errors = reactive.Value({})     # method_id -> message
    extra = reactive.Value({})            # method_id -> {setting: value}: every other setting changed on the method's page
    extra_errors = reactive.Value({})     # method_id -> {setting: message}
    drafts = reactive.Value({})           # method_id -> {setting: value}: a prior with numbers still empty, not used yet
    trials = reactive.Value({})           # method_id -> [{"key", "raw"}]: up to two settings to try at several values
    cutoff = reactive.Value(0.975)
    alpha = reactive.Value(0.025)          # one-sided level of the frequentist methods, set apart from the Bayesian cut-off
    view = reactive.Value("compare")      # 'compare' or a method_id
    analyst = reactive.Value(os.environ.get("DYNBORROW_ANALYST", ""))
    provider = reactive.Value(DEFAULT_PROVIDER)
    model_name = reactive.Value("")
    kick = reactive.Value(0)
    ver_run, ver_exp, ver_chat = reactive.Value(0), reactive.Value(0), reactive.Value(0)
    upload_msg = reactive.Value(None)
    nav_req = reactive.Value(None)        # the latest move, sent to the browser so that Back can undo it
    dir_src = reactive.Value(None)        # who set the outcome's direction for uploaded data: {"by", "reason", ...}
    check = reactive.Value({})            # the data check shown after a load: {"cov", "outcome", "cov_error", "outcome_error"}
    ver_dec = reactive.Value(0)           # the decision record of the shown run changed

    # plain objects shared with the worker threads; the poller below moves their changes into the page
    RUN: dict = {"session": None}
    EXP: dict = {"session": None}
    PENDING: dict = {"session": None}
    CHAT: dict = {"messages": [], "busy": False, "started": None}
    UPL: dict = {"busy": False, "result": None, "token": 0}   # a table waiting for the assistant to say which way is better
    # a refused table the assistant may tidy, its proposed version and the version the analyst approved; "gen" changes
    # with every new refused table or chosen file, so an answer or an approval for an earlier one is never used
    TIDY: dict = {"df": None, "proposal": None, "approved": None, "gen": 0}
    DRAFT: dict = {}                      # unsaved decision fields per run id
    ACTIVE: dict = {"conv": None, "file": None, "answer": None}  # the uploaded table on screen and the assistant's answer for it
    lock = threading.Lock()
    seen = {"run": None, "exp": None, "chat": None}
    if SHARED_MODE:
        shared_uploads = SharedUploads(RUNS_DIR.parent / "tmp")
        shared_work = []
        session.on_ended(lambda: shared_uploads.close_when_idle(lambda: any(s.busy for s in shared_work)))

    def wake():
        with reactive.isolate():
            kick.set(kick() + 1)

    def bump(v):
        with reactive.isolate():
            v.set(v() + 1)

    def note(text: str):
        with lock:
            CHAT["messages"].append({"role": "note", "text": text})

    # -------------------------------------------------------------------------------- back and forward
    def nav_push(screen: str, v: str | None = None, *, scroll: bool = False, replace: bool = False):
        """Record a move in the browser history (the page script pushes it), so Back returns to the previous step."""
        with reactive.isolate():
            n = (nav_req() or {}).get("n", 0) + 1
        nav_req.set({"n": n, "screen": screen, "view": v, "scroll": scroll, "replace": replace})

    @reactive.effect
    async def _nav_send():
        r = nav_req()
        if r:
            await session.send_custom_message("studio_nav", {k: r[k] for k in ("screen", "view", "scroll", "replace")})

    @reactive.effect
    @reactive.event(input.nav_pop)
    def _nav_pop():
        """Back or forward in the browser: show that step again without recording a new one."""
        st = input.nav_pop() or {}
        if st.get("screen") == "workspace" and ds() is not None:
            ui.update_navset("screen", selected="workspace")
            v = st.get("view") or "compare"
            view.set(v if v in set(available()) | set(ANCHORS) | {"data"} else "compare")
        else:
            ui.update_navset("screen", selected="start")
            if st.get("screen") == "workspace":     # the page was reloaded: there is no workspace to go back to
                nav_push("start", replace=True)

    @reactive.effect
    @reactive.event(input.resume_data)
    def _resume():
        if ds() is not None:
            ui.update_navset("screen", selected="workspace")
            nav_push("workspace", view())

    @render.ui
    def resume_card():
        d = ds()
        if not d:
            return None
        return ui.div(
            ui.div("You were working on ", ui.tags.b(data_name(ds_label(), d.get("title"))),
                   ". Your choices there are kept until you open other data.", class_="rtext"),
            ui.tags.button("← Back to it", class_="btn2 primary", onclick=js("resume_data", 1)),
            class_="resume-card")

    # -------------------------------------------------------------------------------- poller
    @reactive.effect
    def _poll():
        kick()
        busy = False
        s = RUN.get("session")
        if s is not None:
            if s.busy:
                busy = True
            elif RUN.get("finished") is None:
                _finish_run(s)
            ex = s.exec_state or {}
            fp = (id(s), s.busy, len(ex.get("events") or []), RUN.get("finished"),
                  int(time.time() - RUN["started"]) if s.busy and RUN.get("started") else None)
        else:
            fp = None
        if fp != seen["run"]:
            seen["run"] = fp
            bump(ver_run)
        e = EXP.get("session")
        if e is not None:
            if e.busy:
                busy = True
            elif EXP.get("status") == "running":
                _finish_explain(e)
            efp = (id(e), e.busy, EXP.get("status"), int(time.time() - EXP["started"]) // 5 if e.busy else None)
        else:
            efp = (None, EXP.get("status"))
        if efp != seen["exp"]:
            seen["exp"] = efp
            bump(ver_exp)
        with lock:
            cfp = (len(CHAT["messages"]), CHAT["busy"])
            if CHAT["busy"]:
                busy = True
            upl_done = UPL.get("result") is not None
            tidy_done = UPL.get("tidy_result") is not None
            if UPL.get("busy"):
                busy = True
        if upl_done:
            _finish_direction()
        if tidy_done:
            _finish_tidy()
        if cfp != seen["chat"]:
            seen["chat"] = cfp
            bump(ver_chat)
        if busy:
            reactive.invalidate_later(0.8)

    def _finish_run(s):
        RUN["finished"] = time.time()
        if s.error or s.record is None:
            RUN["error"] = s.error or "The run stopped without results."
            return
        rows = s.state.get("comparison") or []
        RUN.update(rows=rows, plan=s.plan, record=s.record, error=None,
                   verdicts=S.verdicts(rows, s.record.results, s.plan, alpha=RUN.get("alpha")))
        RUN["readout"] = S.readout(rows, RUN["verdicts"], s.plan, REGISTER)
        RUN["summary"] = S.summary_lines(rows, RUN["verdicts"], s.plan, s.record.results, REGISTER)
        with reactive.isolate():
            ck = dict(check() or {})
            d = ds()
        # the outcome check at the confirmed plan's t* (PSKM's tau, or the analyst's), not the dataset's default
        ts = (s.plan.get("estimand") or {}).get("t_star")
        if d and d["endpoint"]["type"] == "survival" and ts is not None:
            try:
                ck["outcome"] = S.outcome_check(d, t_star=float(ts))
            except Exception:  # noqa: BLE001 - keep the data page's check
                pass
        RUN["check"] = ck
        RUN["checks"] = SR.run_checks(ck.get("cov"), ck.get("outcome"), rows, s.record.results, REGISTER)
        rule = next((r for r in s.plan.get("decision_rules", []) if r.get("probability") is not None), None)
        cut = rule.get("probability") if rule else None
        RUN["test"] = P.test_rows(rows, RUN["verdicts"], cut, S.frequentist_level(RUN.get("alpha"), cut),
                                  S.plan_hypothesis(s.plan), REGISTER)
        try:     # the decision rule approved with the plan, kept with the run
            run_dir = STUDIO_RUNS / s.record.run_id
            (run_dir / "studio_rule.json").write_text(json.dumps(RUN.get("rule") or {}, indent=2, ensure_ascii=False))
            RUN["rule_sha256"] = SR.file_sha256(run_dir / "studio_rule.json")
        except OSError as e:
            note(f"The rule file could not be written: {e}")
        failed = [r["config_id"] for r in s.record.results if r.get("status") != "ok"]
        with reactive.isolate():
            if view() == "compare":
                nav_push("workspace", "compare", scroll=True)   # on a phone, bring the finished comparison into sight
        msg = f"Run finished in {RUN['finished'] - RUN['started']:.0f} s"
        note(msg + (f"; {len(failed)} analysis(es) failed: {', '.join(failed)}." if failed else "."))

    def _finish_explain(e):
        exp = e.explanation
        if exp is None or exp.text is None:
            EXP.update(status="failed", error=e.error or (exp.trace.error if exp else None) or "No explanation was submitted.")
        else:
            EXP.update(status="done", text=S.display_text(exp.text, REGISTER), verified=exp.verified, check=exp.check or {},
                       meta=f"{exp.trace.backend} · {exp.trace.turns} model calls · {exp.trace.duration_s:.0f} s")
        note("The explanation is ready under the comparison table." if EXP["status"] == "done"
             else f"The explanation failed: {EXP.get('error')}")

    # -------------------------------------------------------------------------------- data
    def load_dataset(d: dict, directory: Path, label: str):
        check_dataset(d, directory)
        cov = assess_covariates(d, directory)
        q = S.covariate_question(cov)
        plan = comparison_plan(d, REGISTER, directory)
        avail = list(dict.fromkeys([c["method_id"] for c in plan["configurations"] if c["method_id"] not in ANCHORS]
                                   + S.required_methods(d, REGISTER)))   # listed with an empty field; runs once chosen
        vals, vsrc = S.initial_values(plan, d)     # an unset value (None) keeps its field; the method's default applies
        m = q["default"] if q else None
        ds.set(d); ds_dir.set(directory); ds_label.set(label); question.set(q); mode.set(m); dir_src.set(None)
        base_plan.set(plan); available.set(avail); values.set(vals); values_src.set(vsrc); value_errors.set({})
        extra.set({}); extra_errors.set({}); drafts.set({}); trials.set({})
        ck = {}
        for key, fn in (("cov", lambda: S.covariate_check(d, directory)), ("outcome", lambda: S.outcome_check(d))):
            try:
                ck[key] = fn()
            except Exception as e:  # noqa: BLE001 - the page opens whatever the check finds; the error is shown in its place
                ck[key], ck[key + "_error"] = None, f"{type(e).__name__}: {e}"
        check.set(ck)
        listed_now = [a for a in avail if S.keep_for_mode(a, m, REGISTER, d)]
        selected.set(list(S.starting_set(listed_now, d, m)))
        cutoff.set(next((r["probability"] for r in plan.get("decision_rules", []) if r.get("probability") is not None), 0.975))
        alpha.set(round(1 - cutoff(), 6))
        view.set("data")                  # the data check comes first, before any method is chosen
        RUN.clear(); RUN["session"] = None
        EXP.clear(); EXP["session"] = None
        PENDING.clear(); PENDING["session"] = None
        note(f"Data: {d.get('title') or label}")
        ui.update_navset("screen", selected="workspace")
        nav_push("workspace", "data", scroll=True)
        bump(ver_run); bump(ver_exp); wake()

    @reactive.effect
    @reactive.event(input.pick_example)
    def _pick():
        stem = input.pick_example()
        p = DATASETS.get(stem)
        if not p:
            return
        cancel_pending()
        try:
            load_dataset(json.loads(p.read_text()), p.parent, stem)
            ACTIVE.update(conv=None, file=None, answer=None)     # only once the example is on screen
        except Exception as e:
            ui.notification_show(f"Could not open {stem}: {e}", type="error", duration=10)

    @reactive.effect
    @reactive.event(input.change_data)
    def _change():
        ui.update_navset("screen", selected="start")
        nav_push("start")

    @render.ui
    def header_data():
        d = ds()
        if not d:
            return ui.span("No data chosen yet", class_="hdr-chip")
        h = d.get("historical") or []
        cur = d.get("current") or {}
        return ui.TagList(
            ui.span(ui.tags.b(data_name(ds_label(), d.get("title"))), " · ", ENDPOINT_WORDS.get(d["endpoint"]["type"], ""), " · ",
                    f"{(cur.get('treatment') or {}).get('n')} treated, {(cur.get('control') or {}).get('n')} concurrent controls · ",
                    _external_size(h), class_="hdr-chip", title=S.external_words(d.get("title") or "")),
            ui.tags.button("Change data", class_="linkbtn", onclick=js("change_data", 1)))

    # templates and upload ----------------------------------------------------------------------------------
    @render.download(filename="binary_one_row_per_arm_template.csv")
    def tpl_binary():
        yield ingest.template_table("binary", "arm").to_csv(index=False)

    @render.download(filename="continuous_one_row_per_arm_template.csv")
    def tpl_continuous():
        yield ingest.template_table("continuous", "arm").to_csv(index=False)

    @render.download(filename="binary_one_row_per_patient_template.csv")
    def tpl_patients():
        yield ingest.template_table("binary", "patient").to_csv(index=False)

    @render.download(filename="survival_one_row_per_patient_template.csv")
    def tpl_survival():
        yield ingest.template_table("survival", "patient").to_csv(index=False)

    @reactive.effect
    @reactive.event(input.open_upload)
    def _open_upload():
        upload_msg.set(None)
        ui.modal_show(ui.modal(
            ui.p("One CSV file in the template layout; the column order is free. Common other names are read too (for example "
                 "responders, group, total; external, placebo, trt), as are semicolon or tab separated files. Every such "
                 "reading is listed when the table loads." + (" Maximum upload: 10 MB." if SHARED_MODE else ""),
                 style="font-size:.88rem"),
            ui.layout_columns(
                ui.input_select("up_endpoint", "Endpoint", {"binary": "Binary (responder yes / no)", "continuous": "Continuous",
                                                            "survival": "Time to event"}),
                ui.input_radio_buttons("up_layout", "One row per", {"arm": "arm (summary)", "patient": "patient"}, inline=True),
                col_widths=(6, 6)),
            ui.layout_columns(
                ui.input_text("up_name", "Outcome (what a 1, the value or the event is)",
                              placeholder="e.g. ASAS20 response, serious adverse event, CDAI score, death"),
                ui.input_text("up_disease", "Disease or condition", placeholder="e.g. ankylosing spondylitis"),
                col_widths=(6, 6)),
            ui.input_select("up_direction", "A better result is",
                            {"auto": "worked out by the assistant from the outcome and the disease",
                             "higher_is_better": "higher", "lower_is_better": "lower"}, selected="auto"),
            ui.panel_conditional("input.up_endpoint === 'survival'",
                                 ui.layout_columns(ui.input_text("up_unit", "Time unit", value="months"),
                                                   ui.input_text("up_breaks", "Interval cut points (optional)", placeholder="0, 3, 6, 12, 24"),
                                                   col_widths=(6, 6))),
            ui.input_checkbox("up_randomized", "The current trial is randomized", value=True),
            ui.input_checkbox("up_same", "The external studies measured the same endpoint", value=True),
            ui.input_file("up_file", "Table (CSV)", accept=[".csv"]),
            ui.output_ui("upload_feedback"),
            title="Upload your own data", easy_close=True, size="l",
            footer=ui.TagList(ui.modal_button("Cancel"), ui.input_action_button("up_use", "Use this table", class_="btn2 primary"))))

    @render.ui
    def upload_feedback():
        m = upload_msg()
        if not m:
            return None
        if m.get("proposal"):
            return _tidy_proposal(m["head"], m["proposal"])
        offer = None
        if m.get("tidy_offer") and not m.get("busy"):
            offer = ui.div(ui.input_action_button("up_tidy", "Let the assistant tidy it", class_="btn2"),
                           ui.span(" It proposes a tidied table and every change; nothing is used until you approve. It "
                                   "reads the column names, the first 15 rows and the words in text columns.", class_="src"),
                           style="margin-top:8px")
        return ui.div(ui.span(class_="spin") if m.get("busy") else None, ui.tags.b(m["head"]),
                      ui.tags.ul(*[ui.tags.li(x) for x in m["items"][:30]]) if m["items"] else None, offer,
                      class_="callout2 " + ("" if m.get("busy") else "bad"), style="margin-top:10px")

    def _tidy_proposal(head: str, p: dict):
        t = p["table"]
        shown = t.head(12)
        table = ui.tags.table(ui.tags.thead(ui.tags.tr(*[ui.tags.th(c) for c in shown.columns])),
                              ui.tags.tbody(*[ui.tags.tr(*[ui.tags.td(v) for v in r]) for r in shown.astype(str).values.tolist()]),
                              class_="tidy-table")
        more = ui.div(f"… and {len(t) - 12} more rows", class_="src") if len(t) > 12 else None
        if p["problems"]:
            foot = ui.div(ui.tags.b("The tidied table still has problems, so it cannot be used:"),
                          ui.tags.ul(*[ui.tags.li(x) for x in p["problems"][:20]]),
                          ui.input_action_button("up_tidy", "Ask the assistant again", class_="btn2"), class_="callout2 bad")
        else:
            foot = ui.div(ui.input_action_button("up_tidy_use", "Use the tidied table", class_="btn2 primary"),
                          ui.input_action_button("up_tidy", "Ask again", class_="btn2"),
                          ui.span(" Or correct the file yourself and choose it again.", class_="src"), style="margin-top:8px")
        return ui.div(ui.tags.b(head), ui.p(p["explanation"]) if p["explanation"] else None,
                      ui.div("Changes:", class_="src"), ui.tags.ol(*[ui.tags.li(c) for c in p["changes"]]),
                      ui.div(table, class_="tidy-wrap"), more,
                      (ui.div(ui.div("How this table will be read:", class_="src"),
                              ui.tags.ul(*[ui.tags.li(x) for x in p["reading"][:12]])) if p.get("reading") else None),
                      foot, class_="callout2", style="margin-top:10px")

    def finish_upload(conv, direction: str, source: dict, file_name: str, answer: dict | None = None) -> bool:
        """Load a checked table with its direction; `source` says who set the direction (shown on the data card) and
        `answer` is the assistant's answer for this table, kept so that turning the direction back restores it."""
        try:
            conv.dataset["endpoint"]["direction"] = direction
            d = shared_uploads.new() if SHARED_MODE else Path(tempfile.mkdtemp(prefix="studio-upload-"))
            _, warnings = ingest.write_dataset(conv, d)
            load_dataset(conv.dataset, d, file_name)
        except Exception as e:
            items = e.problems if isinstance(e, ingest.TableError) else [f"{type(e).__name__}: {e}"]
            upload_msg.set({"head": f"{file_name}: {len(items)} problem(s); nothing was loaded.", "items": items})
            return False
        ACTIVE.update(conv=conv, file=file_name, answer=answer)
        dir_src.set(source)
        ui.modal_remove()
        if warnings:      # every reading of another name, separator or number format is shown, not just the first few
            ui.notification_show(ui.div(ui.tags.b("Loaded. How the table was read:"),
                                        ui.tags.ul(*[ui.tags.li(w) for w in warnings[:12]]),
                                        ui.span(f"and {len(warnings) - 12} more") if len(warnings) > 12 else None),
                                 duration=20)
        return True

    def _upload_settings():
        endpoint = input.up_endpoint()
        return dict(endpoint=endpoint, name=(input.up_name() or "").strip(), choice=input.up_direction(),
                    randomized=input.up_randomized(), time_unit=input.up_unit() if endpoint == "survival" else None,
                    breaks=input.up_breaks() if endpoint == "survival" else None, same=input.up_same())

    def _convert(df, fname: str, st: dict):
        return ingest.dataset_from_table(
            df, endpoint=st["endpoint"], name=st["name"],
            direction=st["choice"] if st["choice"] in ingest.DIRECTIONS else "higher_is_better",
            dataset_id=ingest.slug(Path(fname).stem), randomized=st["randomized"], time_unit=st["time_unit"],
            time_breaks=ingest.parse_breaks(st["breaks"]) if st["endpoint"] == "survival" else None,
            definitions_match=st["same"], filename=fname)

    @reactive.effect
    @reactive.event(input.up_use)
    def _use_upload():
        if UPL.get("busy"):
            return
        f = input.up_file()
        if not f:
            upload_msg.set({"head": "Choose a CSV file first.", "items": []})
            return
        st = _upload_settings()
        if not st["name"]:
            upload_msg.set({"head": "Name the outcome first: what a 1 in the table, the measured value or the event is "
                                    "(for example ASAS20 response, serious adverse event, CDAI score, death).", "items": []})
            return
        ok = TIDY.get("approved")
        if ok and ok["gen"] == TIDY["gen"] and ok["file"] == f[0]["name"]:   # the approved tidy version of this file
            if st["endpoint"] != ok["endpoint"]:
                upload_msg.set({"head": "The endpoint type changed since the tidied table was approved; choose the file "
                                        "again to start over.", "items": []})
                return
            _check_and_load(tidy.reread(ok["table"]), ok["file"], st, tidied=ok["changes"])
            return
        try:
            df = ingest.read_table(f[0]["datapath"])
        except Exception as e:
            items = e.problems if isinstance(e, ingest.TableError) else [f"{type(e).__name__}: {e}"]
            upload_msg.set({"head": f"{f[0]['name']}: {len(items)} problem(s); nothing was loaded.", "items": items})
            return
        _check_and_load(df, f[0]["name"], st)

    def _check_and_load(df, fname: str, st: dict, tidied: list[str] | None = None):
        """The template reader's checks, then the outcome's direction; a refused table can be handed to the assistant."""
        try:   # check the whole table first; the direction is filled in below
            conv = _convert(df, fname, st)
        except Exception as e:
            items = e.problems if isinstance(e, ingest.TableError) else [f"{type(e).__name__}: {e}"]
            if tidied is not None:      # the approved version no longer passes (other settings): back to the original
                TIDY["approved"] = None
                upload_msg.set({"head": f"The tidied {fname} does not pass with these settings; nothing was loaded.",
                                "items": items, "tidy_offer": TIDY.get("df") is not None})
                return
            TIDY.update(df=df, file=fname, problems=items, settings=st, proposal=None, approved=None, gen=TIDY["gen"] + 1)
            upload_msg.set({"head": f"{fname}: {len(items)} problem(s); nothing was loaded.", "items": items,
                            "tidy_offer": isinstance(e, ingest.TableError)})
            return
        if tidied:
            conv.warnings[:0] = ["Tidied by the assistant, as you approved: " + " ".join(tidied)]
            conv.dataset["provenance"]["notes"] += "; tidied by the assistant (approved by the analyst): " + " ".join(tidied)
        endpoint, name, choice = st["endpoint"], st["name"], st["choice"]
        if choice in ingest.DIRECTIONS:
            cancel_pending()
            finish_upload(conv, choice, {"by": "analyst"}, fname)
            return
        rule = S.survival_direction_by_rule(name) if endpoint == "survival" else None
        if rule:          # a plainly adverse event: longer is better, no model call
            cancel_pending()
            finish_upload(conv, rule["direction"], rule, fname, answer=rule)
            return
        # the assistant reads what the outcome is (never the results) and says which way is better
        fixed = {c.lower() for c in ingest.BASE + ("id", "n", "events", "mean", "sd", "outcome", "time", "event")}
        ctx = S.direction_context(endpoint=endpoint, outcome_name=name, disease=input.up_disease(), file_name=fname,
                                  other_columns=[c for c in df.columns if str(c).strip().lower() not in fixed],
                                  time_unit=st["time_unit"])
        prov, mdl = provider(), model_name()
        with lock:
            UPL["token"] += 1
            tok = UPL["token"]
            UPL.update(busy=True, kind="direction", result=None, conv=conv, file=fname, name=name, started=time.time(), provider=prov)
        upload_msg.set({"head": f"The table is fine. Working out whether a higher or a lower {name} is better…", "items": [], "busy": True})

        def work():
            try:
                res = make_adapter(prov, model=mdl or None).generate(S.DIRECTION_INSTRUCTIONS, ctx, S.DIRECTION_SCHEMA)
            except Exception as e:  # the page must keep working whatever the model does
                res = type("R", (), {"status": "error", "error_code": type(e).__name__, "error": str(e), "data": None})()
            with lock:
                if UPL["token"] == tok:      # an upload cancelled or replaced in the meantime is dropped
                    UPL["result"] = res
                    UPL["busy"] = False

        threading.Thread(target=work, daemon=True).start()
        wake()

    # the assistant tidies a refused table: it proposes, the program applies and checks, the analyst approves
    @reactive.effect
    @reactive.event(input.up_tidy)
    def _tidy_ask():
        if UPL.get("busy") or TIDY.get("df") is None:
            return
        df, fname, problems, st, gen = TIDY["df"], TIDY["file"], TIDY["problems"], TIDY["settings"], TIDY["gen"]
        prov, mdl = provider(), model_name()
        with lock:
            UPL["token"] += 1
            tok = UPL["token"]
            UPL.update(busy=True, kind="tidy", tidy_result=None, started=time.time(), provider=prov)
        upload_msg.set({"head": "The assistant is reading the table and the problems to propose a tidied version "
                                "(it sees the column names, the first 15 rows and the words in text columns)…",
                        "items": [], "busy": True})

        def work():
            try:
                res = tidy.propose(make_adapter(prov, model=mdl or None), df, endpoint=st["endpoint"], problems=problems,
                                   file_name=fname, check=lambda t: _convert(t, fname, st))
            except Exception as e:  # the page must keep working whatever the model does
                res = {"status": "error", "error": f"{type(e).__name__}: {e}"}
            res["gen"] = gen
            with lock:
                if UPL["token"] == tok:
                    UPL["tidy_result"] = res
                    UPL["busy"] = False

        threading.Thread(target=work, daemon=True).start()
        wake()

    def _finish_tidy():
        with lock:
            res, UPL["tidy_result"] = UPL.get("tidy_result"), None
        if res is None or res.get("gen") != TIDY["gen"]:     # an answer for a table no longer on the page
            return
        fname = TIDY.get("file") or "the table"
        if res.get("status") == "error":
            upload_msg.set({"head": "The assistant could not answer; correct the table by hand using the problems above.",
                            "items": [res.get("error", "")], "tidy_offer": True})
            return
        if res.get("status") == "question":
            upload_msg.set({"head": "The assistant needs to know one thing before it can tidy the table: "
                                    + (res.get("question") or res.get("explanation") or "it could not tell how."),
                            "items": TIDY.get("problems") or [], "tidy_offer": True})
            return
        if res.get("status") != "ok":
            upload_msg.set({"head": "The assistant's plan did not fit the table, so nothing was changed. Correct it by hand.",
                            "items": [res.get("error", "")] + (TIDY.get("problems") or []), "tidy_offer": True})
            return
        TIDY["proposal"] = {"table": res["table"], "changes": res["changes"], "gen": res["gen"], "file": fname,
                            "endpoint": TIDY["settings"]["endpoint"]}
        upload_msg.set({"head": f"Proposed tidy version of {fname}", "items": [], "proposal": {
            "explanation": res.get("explanation", ""), "changes": res["changes"], "table": res["table"],
            "problems": res.get("problems") or [], "reading": res.get("reading") or []}})

    @reactive.effect
    @reactive.event(input.up_tidy_use)
    def _tidy_use():
        prop = TIDY.get("proposal")
        if UPL.get("busy") or not prop or prop["gen"] != TIDY["gen"]:
            return
        st = _upload_settings()          # the settings on the page now (direction, name, ...), checked again below
        if not st["name"]:
            upload_msg.set({"head": "Name the outcome first.", "items": []})
            return
        if st["endpoint"] != prop["endpoint"]:     # the proposal was made for the other endpoint: start from the file
            upload_msg.set({"head": "The endpoint type changed since the proposal, so it no longer applies. Press "
                                    "'Use this table' to check the file again for this endpoint.", "items": []})
            TIDY.update(proposal=None, gen=TIDY["gen"] + 1)
            return
        TIDY["approved"] = prop
        _check_and_load(tidy.reread(prop["table"]), prop["file"], st, tidied=prop["changes"])

    @reactive.effect
    @reactive.event(input.up_file)
    def _new_file():
        with lock:                       # an answer still coming for the earlier file (tidy or direction) is dropped
            pending = UPL.get("busy") or UPL.get("tidy_result") is not None or UPL.get("result") is not None
            if pending:
                UPL["token"] += 1
                UPL.update(busy=False, tidy_result=None, result=None, conv=None)
        if pending or TIDY.get("df") is not None or TIDY.get("approved"):
            upload_msg.set(None)         # the message was about the earlier file
        TIDY.update(df=None, proposal=None, approved=None, gen=TIDY["gen"] + 1)

    def cancel_pending():
        """Drop a table still waiting for the assistant (dialog closed, other data opened, or the analyst chose)."""
        with lock:
            UPL["token"] += 1
            UPL.update(busy=False, result=None, conv=None)

    @reactive.effect
    @reactive.event(input.modal_closed)
    def _modal_closed():
        if UPL.get("busy"):
            cancel_pending()
            upload_msg.set(None)

    def _finish_direction():
        with lock:
            res, UPL["result"] = UPL.get("result"), None
            conv, file_name, name = UPL.get("conv"), UPL.get("file"), UPL.get("name")
            UPL["conv"] = None
        if res is None or conv is None:
            return
        secs = time.time() - (UPL.get("started") or time.time())
        if res.status != "ok":
            upload_msg.set({"head": "The assistant could not answer, so choose under 'A better result is' whether a higher or a "
                                    "lower value is better, then press Use this table again.",
                            "items": [f"{res.error_code}: {res.error}"]})
            return
        a = S.check_direction_reply(res.data)
        if a["direction"] == "unsure":
            upload_msg.set({"head": "The assistant is not sure which way is better: " + a["question"],
                            "items": ["Choose higher or lower under 'A better result is', or describe the outcome more fully, "
                                      "then press Use this table again."]})
            return
        answer = {"by": "assistant", "direction": a["direction"], "reason": a["reason"], "compared": a["compared"],
                  "model": PROVIDERS.get(UPL.get("provider"), "").split(" (")[0], "seconds": round(secs)}
        finish_upload(conv, a["direction"], answer, file_name, answer=answer)

    @reactive.effect
    @reactive.event(input.flip_direction)
    def _flip_direction():
        """The analyst turns the assistant's answer round: reload the same table with the other direction."""
        d, conv = ds(), ACTIVE.get("conv")
        if not d or conv is None or dir_src() is None:
            return
        new = "lower_is_better" if d["endpoint"].get("direction", "higher_is_better") == "higher_is_better" else "higher_is_better"
        answer = ACTIVE.get("answer") or {}
        src = answer if answer.get("direction") == new else {"by": "analyst", "changed_from": answer.get("by") or "assistant"}
        if finish_upload(conv, new, src, ACTIVE.get("file") or ds_label(), answer=ACTIVE.get("answer")):
            ui.notification_show(f"Now: {S.direction_words(new)}. The method choices were reset for the new direction.", duration=8)

    # settings ----------------------------------------------------------------------------------------------
    @reactive.effect
    @reactive.event(input.open_settings)
    def _open_settings():
        ui.modal_show(ui.modal(
            ui.input_text("set_analyst", "Your name (recorded when you approve a run)", value=analyst()),
            ui.p(f"Assistant: {MODEL} · {EFFORT}. Provided through Steve's subscription.") if SHARED_MODE else
            ui.input_select("set_provider", "Assistant model", PROVIDERS, selected=provider()),
            None if SHARED_MODE else ui.input_text("set_model", "Model name (optional)", value=model_name(), placeholder="the subscription's default"),
            ui.p("Analyses run on Steve's Mac mini. Uploaded data and approved runs are saved in the shared workspace. "
                 "The assistant receives summaries and settings, never patient-level rows. No OpenAI login is needed. "
                 "Keep your invitation link within the research group.", style="font-size:.8rem;color:var(--muted)") if SHARED_MODE else
            ui.p("Where the data go: the engines run on this computer (methods marked 'cluster' send the dataset and plan to "
                 "your Rockfish account). Runs are saved under runs/studio/ in this folder. The assistant uses your own "
                 "subscription login; it reads summary numbers and settings, never patient-level rows. Everything except "
                 "the assistant and the written explanation works without it.", style="font-size:.8rem;color:var(--muted)"),
            title="Settings", easy_close=True,
            footer=ui.TagList(ui.modal_button("Cancel"), ui.input_action_button("set_save", "Save", class_="btn2 primary"))))

    @reactive.effect
    @reactive.event(input.set_save)
    def _save_settings():
        analyst.set((input.set_analyst() or "").strip())
        if not SHARED_MODE:
            provider.set(input.set_provider())
            model_name.set((input.set_model() or "").strip())
        ui.modal_remove()

    # -------------------------------------------------------------------------------- choices
    def _ep() -> str | None:
        d = ds()
        return d["endpoint"]["type"] if d else None

    def listed() -> list[str]:
        return [m for m in available() if S.keep_for_mode(m, mode(), REGISTER, ds())]

    def suggested() -> dict:
        d = ds()
        return S.starting_set(listed(), d, mode()) if d else {}

    @reactive.effect
    @reactive.event(input.toggle_method)
    def _toggle():
        mid = input.toggle_method()
        if mid not in available():
            return
        cur = list(selected())
        selected.set([m for m in cur if m != mid] if mid in cur else cur + [mid])

    @reactive.effect
    @reactive.event(input.select_all)
    def _select_all():
        what = input.select_all()
        selected.set(list(listed()) if what == "all" else list(suggested()) if what == "suggested" else [])


    @reactive.effect
    @reactive.event(input.cov_mode)
    def _mode():
        m = input.cov_mode()
        if m not in S.COVARIATE_MODES or m == mode():
            return
        mode.set(m)
        with reactive.isolate():
            selected.set(list(S.starting_set([a for a in available() if S.keep_for_mode(a, m, REGISTER, ds())], ds(), m)))

    def apply_value(mid, param, value) -> str | None:
        if isinstance(value, float) and value.is_integer() and param == "total_borrow":
            value = int(value)
        empty = value is None or (isinstance(value, float) and math.isnan(value))
        start = S.initial_values(base_plan() or {}, ds())[1].get(mid)
        if empty and start == "required":
            # clearing a value without a default leaves it unchosen; the run waits for it
            errs = dict(value_errors()); errs.pop(mid, None); value_errors.set(errs)
            vals = dict(values()); vals[mid] = {param: None}; values.set(vals)
            src = dict(values_src()); src[mid] = "required"; values_src.set(src)
            return None
        if empty and start == "unset":
            # clearing a value the plan leaves to the method's default goes back to that default, not to an error
            errs = dict(value_errors()); errs.pop(mid, None); value_errors.set(errs)
            vals = dict(values()); vals[mid] = {param: None}; values.set(vals)
            src = dict(values_src()); src[mid] = "unset"; values_src.set(src)
            return None
        err = S.check_value(mid, param, value, REGISTER, ds()["endpoint"]["type"], dataset=ds())
        errs = dict(value_errors())
        if err:
            errs[mid] = err
        else:
            errs.pop(mid, None)
            vals = dict(values()); vals[mid] = {param: value}; values.set(vals)
            src = dict(values_src()); src[mid] = "yours"; values_src.set(src)
        value_errors.set(errs)
        return err

    @reactive.effect
    @reactive.event(input.set_value)
    def _set_value():
        v = input.set_value() or {}
        if v.get("mid") in available():
            apply_value(v.get("mid"), v.get("param"), v.get("value"))

    def next_params(mid: str) -> dict:
        """The settings the next run uses for one method: the plan's, then its main value, then the ones changed on its page."""
        cfg = next((c for c in (base_plan() or {}).get("configurations", []) if c["method_id"] == mid), None)
        # a method the first plan left out (a value without a default) starts from the planner's example values
        p = dict((cfg or {}).get("params") or {}) if cfg else (example_values(mid, ds()) if ds() else {})
        p.update({k: S.required_override(mid, k, x) for k, x in (values().get(mid) or {}).items() if x is not None})
        for k, x in (extra().get(mid) or {}).items():   # a page edit of a prior keeps the main value's centre (RMAP beta_prior)
            p[k] = {**p[k], **x} if isinstance(x, dict) and isinstance(p.get(k), dict) else x
        m = mode()
        if m in ("adjust", "ignore", "both") and "adjust" not in (extra().get(mid) or {}) \
                and S.covariates_optional(REGISTER, mid, ds()):
            p["adjust"] = m != "ignore"             # as run_options sets it: the covariate answer, unless the page set adjust
        return p

    def next_plan() -> dict:
        """The plan as the next run would draft it, for the settings table: every method with next_params."""
        p = dict(base_plan() or {})
        p["configurations"] = [dict(c, params=next_params(c["method_id"])) if c["method_id"] not in ANCHORS else c
                               for c in p.get("configurations", [])]
        return p

    def _setting_error(mid, param, msg):
        errs = {m: dict(v) for m, v in extra_errors().items()}
        if msg:
            errs.setdefault(mid, {})[param] = msg
        else:
            errs.get(mid, {}).pop(param, None)
            if not errs.get(mid):
                errs.pop(mid, None)
        extra_errors.set(errs)

    def _drop(store, mid, param):
        d = {m: dict(v) for m, v in store().items()}
        d.get(mid, {}).pop(param, None)
        if mid in d and not d[mid]:
            d.pop(mid)
        store.set(d)

    def apply_setting(mid, param, path, raw) -> str | None:
        """One field of a setting changed on the method page: checked against its range and against the method's whole
        set of settings before the next run uses it."""
        ep = _ep()
        cur = (drafts().get(mid) or {}).get(param, next_params(mid).get(param))
        try:
            spec = S.setting_fields(mid, param, REGISTER, ep, cur)
        except Exception:
            return "This setting cannot be changed here."
        path = list(path or [])
        field = next((f for f in spec["fields"] if f["path"] == path), None)
        if not spec["editable"] or field is None:
            return "This setting cannot be changed here."
        if field["kind"] in ("number", "integer"):
            try:
                value = None if raw is None or raw == "" else float(raw)
            except (TypeError, ValueError):
                value = None
            if value is not None and math.isnan(value):
                value = None
            if value is None and not path and param not in (values().get(mid) or {}):
                reset_setting(mid, param)          # an emptied box goes back to the method's default
                return None
            if field["kind"] == "integer" and value is not None and float(value).is_integer():
                value = int(value)
        elif field["kind"] == "yesno":
            value = raw in (True, "true", "yes", 1)
        else:
            value = raw
        err = S.field_problem(field, value)
        if err:
            _setting_error(mid, param, err)
            return err
        if param in (values().get(mid) or {}) and not path:
            _setting_error(mid, param, None)
            return apply_value(mid, param, value)
        new = S.with_field(cur, path, value, spec.get("base"))
        missing = S.missing_fields(spec, new) if path else []
        bad_range = S.range_problem(spec, new) if not missing else None
        if bad_range:
            _setting_error(mid, param, bad_range)
            return bad_range
        if missing:
            d = {m: dict(v) for m, v in drafts().items()}; d.setdefault(mid, {})[param] = new; drafts.set(d)
            msg = "Also enter " + ", ".join(missing) + ": the run uses this setting once every number is in."
            _setting_error(mid, param, msg)
            return msg
        _drop(drafts, mid, param)
        err = S.check_settings(mid, {**next_params(mid), param: new}, REGISTER, ep, ds())
        if err:
            _setting_error(mid, param, err)
            return err
        x = {m: dict(v) for m, v in extra().items()}; x.setdefault(mid, {})[param] = new; extra.set(x)
        _setting_error(mid, param, None)
        return None

    def guided(mid: str) -> list[str]:
        return list(REGISTER.get(mid).param_guide or {})

    def tried(mid: str) -> dict:
        """The several-settings card of one method, worked out against the settings of the next run."""
        axes = trials().get(mid) or []
        if not axes:
            return {"sets": [], "labels": [], "axes": [], "problems": [], "same": 0, "left_out": []}
        return S.setting_sets(mid, next_params(mid), axes, REGISTER, _ep(), guided(mid), ds())

    def all_sets() -> dict:
        """method_id -> the other settings to run next to its own, for every ticked method that has some."""
        return {m: t["sets"] for m in listed() if m in selected() and (trials().get(m)) and (t := tried(m))["sets"]}

    def trial_problems(mid: str) -> list[str]:
        t = tried(mid)
        return [a["problem"] for a in t["axes"] if a["problem"]] + t["problems"]

    def _set_trial(mid, i, **change):
        cur = [dict(a) for a in (trials().get(mid) or [])]
        while len(cur) <= i:
            cur.append({"key": "", "raw": ""})
        cur[i].update(change)
        cur = [a for a in cur if a.get("key")][:S.MAX_AXES]
        t = dict(trials()); t[mid] = cur
        if not cur:
            t.pop(mid, None)
        trials.set(t)

    @reactive.effect
    @reactive.event(input.trial_axis)
    def _trial_axis():
        v = input.trial_axis() or {}
        mid, i = v.get("mid"), v.get("i")
        if mid in available() and isinstance(i, int) and 0 <= i < S.MAX_AXES:
            _set_trial(mid, i, key=v.get("key") or "", raw="")

    @reactive.effect
    @reactive.event(input.trial_values)
    def _trial_values():
        v = input.trial_values() or {}
        mid, i = v.get("mid"), v.get("i")
        if mid in available() and isinstance(i, int) and 0 <= i < len(trials().get(mid) or []):
            _set_trial(mid, i, raw=str(v.get("raw") or "")[:200])

    @reactive.effect
    @reactive.event(input.trial_clear)
    def _trial_clear():
        mid = (input.trial_clear() or {}).get("mid")
        t = dict(trials()); t.pop(mid, None); trials.set(t)

    def active_errors(mid) -> dict:
        """The problems of the settings in force for the next run: a setting used only with another choice (SAM's MAP
        settings with the pooled prior) cannot block the run while that choice is not made."""
        errs = extra_errors().get(mid) or {}
        if not errs:
            return {}
        params, ep = next_params(mid), _ep()
        return {k: v for k, v in errs.items() if S.setting_in_force(mid, k, params, REGISTER, ep, ds())}

    def reset_setting(mid, param):
        _drop(extra, mid, param); _drop(drafts, mid, param); _setting_error(mid, param, None)

    @reactive.effect
    @reactive.event(input.set_setting)
    def _set_setting():
        v = input.set_setting() or {}
        if v.get("mid") in available():
            apply_setting(v.get("mid"), v.get("param"), v.get("path"), v.get("value"))

    @reactive.effect
    @reactive.event(input.reset_all_settings)
    def _reset_all_settings():
        mid = (input.reset_all_settings() or {}).get("mid")
        for param in set(extra().get(mid) or {}) | set(drafts().get(mid) or {}) | set(extra_errors().get(mid) or {}):
            reset_setting(mid, param)

    @reactive.effect
    @reactive.event(input.reset_setting)
    def _reset_setting():
        v = input.reset_setting() or {}
        if v.get("mid") in available():
            reset_setting(v.get("mid"), v.get("param"))

    @reactive.effect
    @reactive.event(input.cutoff_set)
    def _cutoff():
        try:
            p = float(input.cutoff_set())
        except (TypeError, ValueError):
            return
        if 0.5 <= p < 1:
            cutoff.set(p)
        else:
            ui.notification_show("The probability cut-off must be at least 0.5 and below 1.", type="warning", duration=6)

    @reactive.effect
    @reactive.event(input.alpha_set)
    def _alpha():
        try:
            a = float(input.alpha_set())
        except (TypeError, ValueError):
            return
        if 0 < a <= 0.2:
            alpha.set(a)
        else:
            ui.notification_show("The one-sided level must be above 0 and at most 0.2.", type="warning", duration=6)

    @reactive.effect
    @reactive.event(input.open_method)
    def _open():
        if input.open_method() in set(available()) | set(ANCHORS):
            view.set(input.open_method())
            nav_push("workspace", input.open_method())

    @reactive.effect
    @reactive.event(input.go_compare)
    def _back():
        view.set("compare")
        nav_push("workspace", "compare")

    @reactive.effect
    @reactive.event(input.open_data)
    def _open_data():
        if ds() is not None:
            view.set("data")
            nav_push("workspace", "data")

    # -------------------------------------------------------------------------------- run: draft the plan, show it, approve
    def run_ids() -> list[str]:
        return list(ANCHORS) + [m for m in listed() if m in selected()]

    def current_signature() -> str:
        return S.run_signature([m for m in listed() if m in selected()], S.merged_values(values(), extra()), cutoff(), mode(), alpha(),
                               all_sets())

    def plan_with_cutoff() -> dict:
        p = dict(base_plan() or {})
        p["decision_rules"] = [dict(r, probability=cutoff()) if r.get("probability") is not None else r for r in p.get("decision_rules", [])]
        return p

    def spec_rows(plan: dict) -> list:
        """One line per configuration of the drafted plan: name, adjustment, every setting it will run with."""
        d = ds()
        try:
            guide = {e["config_id"]: e for e in parameter_guide(plan, d, REGISTER)}
        except Exception:
            guide = {}
        items = []
        for c in plan.get("configurations", []):
            mid = c["method_id"]
            rows = (guide.get(c["config_id"]) or {}).get("rows", [])
            src = values_src().get(mid)

            def tag_of(r, mid=mid, src=src):
                if src in ("yours", "example") and r["param"] in (values().get(mid) or {}):
                    return " (input value)" if src == "yours" else " (prefilled example)"
                if r["param"] in (extra().get(mid) or {}):
                    return " (input value)"
                return " (default)" if r["source"] in ("register default", "engine default") else ""
            sets = S.setting_lines(mid, rows, d, plan, tag_of)
            for sens in plan.get("sensitivity", []):
                if sens["base_config_id"] == c["config_id"]:
                    tries = ["; ".join(f"{S.setting_name(k)} {show_value(v)}" for k, v in ch.items()) for ch in sensitivity_changes(sens)]
                    sets.append(f"also run with {len(tries)} other setting{'s' if len(tries) > 1 else ''}: " + " | ".join(tries))
            adj = S.adjustment_label(mid, mode=mode(), dataset=ds())
            items.append(ui.tags.li(
                ui.span(class_="dot", style=f"background:{_color(mid)}"),
                ui.div(ui.div(ui.tags.b(S.method_name(mid, REGISTER)),
                              ui.span(f"  {adj}", class_="src") if adj != "unadjusted" else None,
                              ui.span("  benchmark", class_="src") if mid in ANCHORS else None),
                       ui.div("; ".join(sets), class_="src", style="margin-top:2px") if sets else None, style="min-width:0"),
                ui.span(S.typical_runtime(mid, REGISTER, _ep(), ds())["label"], class_="set")))
        return items

    @reactive.effect
    @reactive.event(input.run_click)
    def _run_click():
        d = ds()
        if not d or (RUN.get("session") is not None and RUN["session"].busy):
            return
        chosen = [m for m in listed() if m in selected()]
        bad = {m: e for m, e in value_errors().items() if m in chosen}
        if bad:
            ui.notification_show("Fix the value of " + ", ".join(S.method_name(m) for m in bad) + " first.", type="warning", duration=6)
            return
        unchosen = [m for m in chosen if values_src().get(m) == "required"]
        if unchosen:
            ui.notification_show("Choose " + "; ".join(f"{S.field_label(m, next(iter(values()[m])), d['endpoint']['type']).lower()} for "
                                                         f"{S.method_name(m)}" for m in unchosen)
                                 + " first: it has no default.", type="warning", duration=8)
            return
        bad = [m for m in chosen if active_errors(m)]
        if bad:
            ui.notification_show("Fix the settings of " + ", ".join(S.method_name(m) for m in bad) + " first (on the method's page).",
                                 type="warning", duration=8)
            return
        bad = [m for m in chosen if trial_problems(m)]
        if bad:
            ui.notification_show("Fix the values to try for " + ", ".join(S.method_name(m) for m in bad)
                                 + " first (Try several settings, on the method's page), or clear them.", type="warning", duration=8)
            return
        sets = all_sets()
        n_sets = sum(len(v) for v in sets.values())
        if n_sets > S.MAX_SETS_PER_RUN:
            ui.notification_show(f"{n_sets} analyses with other settings; at most {S.MAX_SETS_PER_RUN} in one run. "
                                 "Try fewer values, or fewer methods at once.", type="warning", duration=8)
            return
        try:   # draft the exact plan that will run, so the analyst approves what executes
            s = RunSession(d, REGISTER, dataset_dir=ds_dir(), out_root=STUDIO_RUNS, workers=4)
            if SHARED_MODE:
                shared_work.append(s)
            s.compare_all(S.run_options(available(), chosen, S.merged_values(values(), extra()), cutoff(), mode(), REGISTER, ds(), sets=sets))
            if s.error or s.state.get("status") != "needs_review":
                raise RuntimeError(s.error or f"the plan could not be prepared (status {s.state.get('status')})")
        except Exception as e:
            ui.notification_show(f"Plan not prepared: {e}", type="error", duration=12)
            return
        plan = s.plan
        dropped = [q for q in plan.get("review_questions", []) if " left out: " in q and q.split(":")[0] in sets]
        if dropped:      # a set the plan's own checks refused (rare: the page checks each set against the register first)
            ui.notification_show("Not run: " + " ".join(dropped), type="warning", duration=12)
        PENDING.clear(); PENDING.update(session=s, sig=current_signature(), chosen=chosen, alpha=alpha(), values=dict(values()),
                                        values_src=dict(values_src()), extra={m: dict(v) for m, v in extra().items()},
                                        axes={m: [{"label": a["label"], "param": a["param"], "path": a["path"]} for a in tried(m)["axes"]]
                                              for m in sets})
        ep = d["endpoint"]
        eq = next((r["quantity"] for r in plan.get("decision_rules", [])), None)
        prob = next((r["probability"] for r in plan.get("decision_rules", []) if r.get("probability") is not None), cutoff())
        dref = plan.get("dataset_ref") or {}
        every = expand_configurations(plan)
        secs = S.batch_seconds([c["method_id"] for c in every], REGISTER, endpoint=_ep(), dataset=ds())
        remote = any(S.typical_runtime(c["method_id"], REGISTER, _ep(), ds())["remote"] for c in plan["configurations"])
        facts = [("Data", f"{data_name(ds_label(), d.get('title'))} (fingerprint {str(dref.get('data_hash', ''))[7:19]})"),
                 ("Outcome", f"{ep.get('name', '')}: {ENDPOINT_WORDS.get(ep['type'], ep['type'])}, "
                             f"{'higher' if ep.get('direction', 'higher_is_better') == 'higher_is_better' else 'lower'} is better"
                             + {"assistant": " (worked out by the assistant; turn it round on the data card if it is wrong)",
                                "rule": " (set by rule: the event is adverse; turn it round on the data card if it is wrong)",
                                "analyst": " (chosen by you)"}.get((dir_src() or {}).get("by"), "")),
                 ("Effect", QUANTITY_LABELS.get(eq, eq or "")
                  + (f"; t* = {S.time_text(t_star_of(d, plan.get('estimand')))} {ep.get('time_unit') or 'time units'}, the same for every method"
                     + (" (PSKM's tau)" if any(c["method_id"] == "PSKM" for c in plan["configurations"]) else "")
                     if ep["type"] == "survival" else "")),
                 ("Covariates", _covariates_row(plan)),
                 ("Decision", f"{S.plan_hypothesis(plan)['null']} Reject H₀ if P({S.plan_hypothesis(plan)['event']} | data) > {prob:g} "
                              f"(Bayesian) or one-sided p < {alpha():g} (frequentist).")]
        ui.modal_show(ui.modal(
            ui.tags.table(*[ui.tags.tr(ui.tags.td(k, class_="k"), ui.tags.td(v)) for k, v in facts], class_="spec"),
            ui.div(f"{len(every)} analyses" + (f" ({len(every) - len(plan['configurations'])} of them with other settings)"
                                               if len(every) > len(plan["configurations"]) else ""), class_="kick", style="margin-top:14px"),
            ui.tags.ul(*spec_rows(plan), class_="confirm-list"),
            ui.p(f"Total estimated time: about {secs} seconds" + ("; those marked 'cluster' run on Rockfish and may wait in its queue." if remote else "."),
                 style="font-size:.8rem;color:var(--muted)"),
            ui.input_text("run_analyst", "Your name, recorded with this plan as the analyst who approved it", value=analyst(), width="100%"),
            title="Approve the analysis plan", easy_close=True, size="l",
            footer=ui.TagList(ui.modal_button("Cancel"), ui.input_action_button("run_confirm", "Approve and run", class_="btn2 primary"))))

    @reactive.effect
    @reactive.event(input.run_confirm)
    def _run_confirm():
        name = (input.run_analyst() or "").strip()
        if not name:
            ui.notification_show("Enter your name: every run records who approved it.", type="warning", duration=6)
            return
        s = PENDING.get("session")
        if s is None:
            return
        analyst.set(name)
        try:
            RUN.clear()
            RUN.update(session=s, sig=PENDING.get("sig"), started=time.time(), finished=None, error=None, chosen=PENDING.get("chosen"),
                       alpha=PENDING.get("alpha"), values=PENDING.get("values"), values_src=PENDING.get("values_src"), extra=PENDING.get("extra") or {}, axes=PENDING.get("axes") or {},
                       rule=SR.rule_record(s.plan, PENDING.get("alpha"), name))
            EXP.clear(); EXP["session"] = None
            RUN["approval_file"] = str(SR.save_approval(STUDIO_RUNS, RUN["rule"]))
            s.confirm_and_run(name, background=True)
        except Exception as e:
            RUN.clear(); RUN["session"] = None
            ui.notification_show(f"Run not started: {e}", type="error", duration=12)
            return
        PENDING.clear(); PENDING["session"] = None
        ui.modal_remove()
        view.set("compare")
        nav_push("workspace", "compare", scroll=True)
        wake()

    # -------------------------------------------------------------------------------- explanation
    def start_explain():
        if RUN.get("record") is None or (EXP.get("session") is not None and EXP["session"].busy):
            return False
        try:
            adapter = make_adapter(provider(), model=model_name() or None)
            e = WorkflowSession(ds(), adapter, REGISTER, dataset_dir=ds_dir(), out_root=STUDIO_RUNS, workers=1)
            if SHARED_MODE:
                shared_work.append(e)
            e.load_run(RUN["plan"], RUN["record"])
            e.explain(background=True, extra_context=rule_context() or None)
        except Exception as ex:
            EXP.clear(); EXP.update(session=None, status="failed", error=str(ex))
            bump(ver_exp)
            return False
        EXP.clear(); EXP.update(session=e, status="running", started=time.time(), run_id=RUN["record"].run_id)
        wake()
        return True

    @reactive.effect
    @reactive.event(input.explain_click)
    def _explain_click():
        if start_explain():
            note("Writing the explanation of this comparison (one to two minutes)…")
            wake()

    # -------------------------------------------------------------------------------- exports
    @render.download(filename=lambda: f"{RUN['record'].run_id}_results.csv" if RUN.get("record") else "results.csv")
    def dl_csv():
        rec = RUN.get("record")
        if rec is None:
            yield ""
            return
        yield results_table(rec.results, _ep()).to_csv(index=False)

    @render.download(filename=lambda: f"{RUN['record'].run_id}_reproduce.R" if RUN.get("record") else "reproduce.R")
    def dl_r():
        rec = RUN.get("record")
        if rec is None:
            yield ""
            return
        yield SR.r_script(str(STUDIO_RUNS / rec.run_id), [r["config_id"] for r in rec.results])[0]

    @render.download(filename=lambda: f"{RUN['record'].run_id}_analysis_package.zip" if RUN.get("record") else "analysis_package.zip")
    def dl_zip():
        """Everything one approved run needs to be read or re-run elsewhere: the run directory (dataset, plan, one
        envelope and one result per analysis, the record with versions, seeds and hashes), the comparison table, an R
        script with relative paths, and a README."""
        import io
        import zipfile
        rec = RUN.get("record")
        if rec is None:
            yield b""
            return
        run_dir = STUDIO_RUNS / rec.run_id
        buf = io.BytesIO()
        with zipfile.ZipFile(buf, "w", zipfile.ZIP_DEFLATED) as z:
            for f in sorted(run_dir.rglob("*")):
                # remote_job.json holds the cluster path with the user name: not part of an export
                if f.is_file() and not f.name.endswith(".stderr.log") and f.name != "remote_job.json":
                    z.write(f, f"{rec.run_id}/{f.relative_to(run_dir)}")
            z.writestr(f"{rec.run_id}/results.csv", results_table(rec.results, _ep()).to_csv(index=False))
            z.writestr(f"{rec.run_id}/plan_and_record.json", json.dumps(record_bundle(), indent=2, default=str))
            z.writestr(f"{rec.run_id}/reproduce.R", SR.r_script(".", [r["config_id"] for r in rec.results])[0])
            try:
                z.writestr(f"{rec.run_id}/method_appendix.docx", appendix_bytes())
            except Exception as e:  # noqa: BLE001 - the package is still useful without the appendix
                z.writestr(f"{rec.run_id}/method_appendix_error.txt", f"The method appendix could not be written: {type(e).__name__}: {e}\n")
            z.writestr(f"{rec.run_id}/README.txt",
                       "Borrowing Studio analysis package\n\n"
                       f"Run {rec.run_id}, approved by {(RUN.get('plan') or {}).get('confirmation', {}).get('confirmed_by', '')}.\n"
                       "dataset.json and plan.json are the inputs; <config>.envelope.json is what each engine received and\n"
                       "<config>.result.json what it returned (<config>.rockfish/result.json for an analysis run on the\n"
                       "cluster); record.json has package versions, seeds and hashes.\n"
                       "studio_rule.json is the decision rule approved with the plan;\n"
                       "decision_log.json the decisions recorded after the run (append-only); method_appendix.docx an\n"
                       "editable method appendix (data, decision rule, methods and settings, checks, results,\n"
                       "decisions).\n"
                       "To re-run: set BORROWENGINES_ROOT to the engines/ folder of the borrowing-dashboard repository\n"
                       "(its renv library pins the R packages), then run `Rscript reproduce.R` inside this folder.\n"
                       "Patient-level data, if any, are included only as the files the run itself read.\n")
        yield buf.getvalue()

    @render.download(filename=lambda: f"{RUN['record'].run_id}_plan_and_record.json" if RUN.get("record") else "record.json")
    def dl_json():
        rec = RUN.get("record")
        if rec is None:
            yield "{}"
            return
        yield json.dumps(record_bundle(), indent=2, default=str)   # as in the ZIP's plan_and_record.json

    def record_bundle() -> dict:
        rec = RUN["record"]
        return {"plan": RUN.get("plan"), "record": rec.to_dict(), "comparison": RUN.get("rows"), "frequentist_level": RUN.get("alpha"),
                "approval": RUN.get("rule"), "test_results": (RUN.get("test") or {}).get("sentence"),
                "checks": [{k: c[k] for k in ("name", "status", "line", "items")} for c in (RUN.get("checks") or {}).get("checks", [])],
                "decisions": SR.load_decisions(STUDIO_RUNS / rec.run_id)}

    def appendix_bytes() -> bytes:
        from .studio_report import method_appendix
        rec = RUN["record"]
        d = ds()
        return method_appendix(dataset=d, label=ds_label(), check=RUN.get("check") or check(), plan=RUN["plan"], rule=RUN.get("rule"),
                               test=RUN.get("test"), effect=P.effect_rows(RUN["rows"], d, REGISTER),
                               control=P.control_rows(RUN["rows"], rec.results, d, RUN["plan"], REGISTER),
                               checks=(RUN.get("checks") or {}).get("checks", []), rows=RUN["rows"],
                               results=rec.results, decisions=SR.load_decisions(STUDIO_RUNS / rec.run_id), run_id=rec.run_id,
                               register=REGISTER, parameter_rows=_parameter_rows())

    def _parameter_rows() -> dict:
        try:
            d = ds()
            return {e["config_id"]: [dict(r, param=S.setting_name(r["param"]),
                                          value=(S.setting_lines(e["method_id"], [r], d, RUN["plan"], lambda _r: "") or [r["value"]])[0].split(": ", 1)[-1]
                                          if r["value"] == "not set" else r["value"])
                                     for r in e["rows"] if r["param"] != "engine"]
                    for e in parameter_guide(RUN["plan"], d, REGISTER)}
        except Exception:  # noqa: BLE001 - the appendix lists the methods without their settings table
            return {}

    # -------------------------------------------------------------------------------- assistant
    def _cut_level():
        """The shown run's Bayesian cut-off and frequentist level (what its verdicts used)."""
        rule = next((r for r in (RUN.get("plan") or {}).get("decision_rules", []) if r.get("probability") is not None), None)
        cut = rule.get("probability") if rule else None
        return cut, S.frequentist_level(RUN.get("alpha"), cut)

    def _covariates_row(plan: dict) -> str:
        """The approval dialog's covariate line: the covariates and which chosen methods adjust for them (Steve 2026-11-30)."""
        q = question()
        if not q:
            return "none recorded in the data"
        mids = [c["method_id"] for c in plan["configurations"]]
        adj = list(dict.fromkeys(S.short_name(m, REGISTER) for m in mids if S.covariate_chip(m, mode(), ds())))
        ps = S.ps_fit_words(mids) if mode() != "ignore" else None
        return (f"{', '.join(q['covariates'])}; " + (f"adjusted for by {', '.join(adj)}" if adj else "no chosen method adjusts for them")
                + (f"; propensity score on these covariates (main effects), fitted by {ps}" if ps else ""))

    def rule_context() -> dict:
        """The shown run's test results, for the assistant and the explanation: no primary analysis, every method tested
        against the same decision rule (Steve 2026-11-30)."""
        test = RUN.get("test")
        if not test or RUN.get("record") is None:
            return {}
        hyp = S.plan_hypothesis(RUN.get("plan"))
        return {"null_hypothesis": hyp["null"],
                "test_results": test["sentence"],
                "per_method": [{"method": x["name"], "evidence": x["text"], "rejects_H0": x["rejects"]} for x in test["rows"]],
                "checks": [{"name": c["name"], "status": c["status"], "detail": c["line"]} for c in RUN["checks"]["checks"]],
                "on_the_conclusion": ("There is no primary analysis: every method is tested against the same decision rule. "
                                      "Report the test results as test_results gives them, and say how the methods differ "
                                      "and why; do not single out one method as the conclusion.")}

    def assistant_box():
        if RUN.get("record") is None:
            return None
        return ExplanationToolbox(RUN["plan"], RUN["record"].results, ds(), REGISTER)

    def method_rows_for_assistant() -> list[dict]:
        sug = suggested()
        out = []
        for mid in list(ANCHORS) + listed():
            v = next(iter((values().get(mid) or {}).values()), None)
            g = S.plan_guide(mid, ds(), v, next_params(mid)) if mid not in ANCHORS else {}
            out.append({"method_id": mid, "name": S.method_name(mid, REGISTER), "how": S.method_how(mid),
                        "adjustment": S.adjustment_label(mid, mode=mode(), dataset=ds()), "benchmark": mid in ANCHORS,
                        "selected": mid in ANCHORS or mid in selected(), "suggested_because": sug.get(mid),
                        "analyst_sets": g.get("set"), "good_to_know": g.get("note"),
                        "caution": S.caution(mid, ds()), "typical_time": S.typical_runtime(mid, REGISTER, _ep(), ds())["label"],
                        "other_settings_to_try_next_run": (all_sets().get(mid) or None) if mid not in ANCHORS else None})
        return out

    def guide_for_assistant() -> list[dict]:
        plan = RUN.get("plan") if RUN.get("plan") else base_plan()
        try:
            g = guide_with_required(plan, ds())
        except Exception:
            return []
        keep = set(selected()) | set(ANCHORS) | {view()}
        return [{"method_id": e["method_id"], "parameters": [{"param": r["param"], "value": r["value"], "source": r["source"],
                                                              "allowed": r["allowed"], "what_it_does": r["effect"]} for r in e["rows"]]}
                for e in g if e["method_id"] in keep]

    def allowed_numbers() -> set[float]:
        nums = {float(cutoff()), round(1 - float(cutoff()), 9)}
        def walk(x):
            if isinstance(x, dict):
                for y in x.values():
                    walk(y)
            elif isinstance(x, (list, tuple)):
                for y in x:
                    walk(y)
            elif isinstance(x, (int, float)) and not isinstance(x, bool):
                nums.add(float(x))
        walk(values()); walk(extra()); walk(all_sets()); walk((RUN.get("plan") or {}).get("sensitivity", []))
        plan = RUN.get("plan") or base_plan() or {}
        for c in plan.get("configurations", []):
            for x in (c.get("params") or {}).values():
                if isinstance(x, (int, float)) and not isinstance(x, bool):
                    nums.add(float(x))
        return nums

    def ask_assistant(text: str):
        with lock:
            if CHAT["busy"]:
                return
            history = [{"role": m["role"], "text": m.get("text", "")} for m in CHAT["messages"] if m["role"] in ("user", "bot")]
            CHAT["messages"].append({"role": "user", "text": text})
            CHAT["busy"] = True; CHAT["started"] = time.time()
        box = assistant_box()
        facts = box.get_results() if box is not None else None
        ctx = S.assistant_context(dataset=ds(), question=question(), mode=mode(), methods=method_rows_for_assistant(),
                                  values={m: {"param": next(iter(v)), "value": next(iter(v.values())),
                                              "set_by": {"yours": "the analyst", "unset": S.value_source_note("unset", m, _ep()),
                                                         "required": "no default: not chosen yet, the method does not run until the analyst chooses"}.get(
                                                  values_src().get(m), "prefilled example, not chosen by the analyst"),
                                              "meaning": S.value_hint(m, next(iter(v)), ds())} for m, v in values().items() if v and m in listed()},
                                  decision_rule=S.rule_text(plan_with_cutoff(), ds()), guide=guide_for_assistant(), facts=facts,
                                  history=history + [{"role": "user", "text": text}])
        ctx.update(rule_context())
        changed = {S.method_name(m, REGISTER): {S.setting_name(k): show_value(x) for k, x in v.items()}
                   for m, v in extra().items() if v and m in listed()}
        if changed:
            ctx["other_settings_set_by_analyst"] = changed
        prov, mdl = provider(), model_name()
        avail, allowed = list(ANCHORS) + listed(), allowed_numbers()
        vals = {m: {"param": next(iter(v)), "required": (m, _ep()) in S.REQUIRED_VALUES} for m, v in values().items() if v}

        def work():
            t0 = time.time()
            try:
                res = make_adapter(prov, model=mdl or None).generate(S.ASSISTANT_INSTRUCTIONS, ctx, S.ASSISTANT_SCHEMA)
                if res.status != "ok":
                    msg = {"role": "bot", "text": f"I could not answer ({res.error_code}): {res.error}", "error": True}
                else:
                    rr = S.render_reply(res.data.get("reply", ""), box, allowed)
                    msg = {"role": "bot", "text": S.display_text(rr["text"], REGISTER), "verified": rr["verified"], "unverified": rr["unverified"],
                           "actions": S.check_actions(res.data.get("actions"), avail, vals),
                           "meta": f"{PROVIDERS.get(prov, prov).split(' (')[0]} · {time.time() - t0:.0f} s"}
            except Exception as e:  # the page must keep working whatever the model does
                msg = {"role": "bot", "text": f"I could not answer: {type(e).__name__}: {e}", "error": True}
            with lock:
                CHAT["messages"].append(msg)
                CHAT["busy"] = False

        threading.Thread(target=work, daemon=True).start()
        wake()

    @reactive.effect
    @reactive.event(input.chat_send)
    def _chat_send():
        text = (input.chat_input() or "").strip()
        if not text or not ds():
            if not ds():
                ui.notification_show("Choose the data first.", duration=4)
            return
        ui.update_text_area("chat_input", value="")
        ask_assistant(text)

    @reactive.effect
    @reactive.event(input.chat_quick)
    def _chat_quick():
        text = input.chat_quick()
        if not ds() or not text:
            return
        if text == "__explain__":
            with lock:
                CHAT["messages"].append({"role": "user", "text": "Explain the differences between the methods."})
            if start_explain():
                note("Writing the explanation (one to two minutes); it appears under the comparison table.")
            else:
                note("Run the methods first; the explanation reads their results.")
            wake()
            return
        ask_assistant(text)

    @reactive.effect
    @reactive.event(input.chat_action)
    def _chat_action():
        a = input.chat_action() or {}
        with lock:
            try:
                act = CHAT["messages"][int(a.get("m"))]["actions"][int(a.get("a"))]
            except (IndexError, KeyError, TypeError, ValueError):
                return
        t = act["type"]
        if t == "select_methods":
            keep = [m for m in act["method_ids"] if m in listed()]
            before = list(selected())
            selected.set(keep)
            msg = "Selected: " + ", ".join(S.method_name(m, REGISTER) for m in keep) + ". Press Run to run them."
            if set(before) - set(keep):
                msg += " Deselected: " + ", ".join(S.method_name(m, REGISTER) for m in before if m not in keep) + "."
        elif t == "open_method":
            view.set(act["method_id"]); nav_push("workspace", act["method_id"])
            msg = f"Opened {S.method_name(act['method_id'], REGISTER)}."
        elif t == "set_value":
            err = apply_value(act["method_id"], act["param"], act["value"])
            if err:
                msg = f"Not set: {err}"
            else:
                if act["method_id"] not in selected():
                    selected.set(list(selected()) + [act["method_id"]])
                shown = act["value"] if isinstance(act["value"], str) else S.time_text(act["value"])
                msg = f"Set {act['param']} = {shown} for {S.method_name(act['method_id'], REGISTER)}. Press Run to use it."
        else:
            view.set("compare"); nav_push("workspace", "compare"); msg = "Showing the comparison."
        note(msg)
        wake()

    @render.ui
    def chat_model_label():
        return ui.span(PROVIDERS.get(provider(), provider()).split(" (")[0] + (f" · {model_name()}" if model_name() else ""), class_="m")

    @render.ui
    def chat_log():
        ver_chat()
        with lock:
            msgs = list(CHAT["messages"]); busy = CHAT["busy"]
        out = []
        if not [m for m in msgs if m["role"] in ("user", "bot")]:
            out.append(ui.div(ui.markdown("I can explain the methods and their settings, suggest which ones suit the design of "
                                          "these data, and walk you through the results. I can tick methods and fill in values; "
                                          "**only you can run** them."), class_="msg bot"))
        for i, m in enumerate(msgs):
            if m["role"] == "user":
                out.append(ui.div(m["text"], class_="msg user"))
            elif m["role"] == "note":
                out.append(ui.div(m["text"], class_="msg note"))
            else:
                badge = None
                if m.get("verified") is False:
                    badge = ui.span("numbers not checked: " + ", ".join(m.get("unverified") or [])[:120], class_="unverified")
                elif m.get("verified"):
                    badge = ui.span("numeric references checked", class_="verified",
                                    title="Every number about the results was filled in by the program; the reasoning is the assistant's.")
                acts = [ui.tags.button(a["label"], onclick=js("chat_action", {"m": i, "a": j})) for j, a in enumerate(m.get("actions") or [])]
                out.append(ui.div(ui.HTML(S.render_markdown(m["text"])), ui.div(*acts, class_="acts") if acts else None,
                                  ui.div(badge, " ", ui.span(m.get("meta", "")), class_="meta") if (badge or m.get("meta")) else None,
                                  class_="msg bot"))
        if busy:
            out.append(ui.div(ui.div(ui.tags.i(), ui.tags.i(), ui.tags.i(), class_="typing"), class_="msg bot"))
        return ui.TagList(*out)

    @render.ui
    def chat_sugg():
        ver_run(); d = ds()
        if not d:
            return None
        if RUN.get("rows"):
            items = [("Explain the differences", "__explain__"),
                     ("Which one should I report?", "Which method should I report, and why?"),
                     ("How much did each borrow?", "How much did each method borrow from the external controls?")]
        else:
            first = next((m for m in selected() if m in values()), None)
            items = [("Which methods suit my data?", "Which methods suit the design of these data, and why?"),
                     ("What must I decide?", "Which values do I need to choose before running, and what do they mean?")]
            if first:
                param = next(iter(values()[first]))
                items.append((f"What does {param} do in {S.METHOD_INFO.get(first, {}).get('short', first)}?",
                              f"What does {param} do in the {S.method_name(first, REGISTER)}, and how should I choose it?"))
        return ui.div(*[ui.tags.button(lbl, onclick=f"studioAsk({json.dumps(q)})") for lbl, q in items], class_="chat-sugg")

    # -------------------------------------------------------------------------------- left: methods
    @render.ui
    def method_panel():
        ver_run()
        d = ds()
        if not d:
            return None
        sug = suggested(); sel = set(selected()); vals = values(); errs = value_errors(); src = values_src()
        n_changed = {m: len(v) for m, v in extra().items() if v}
        bad_settings = {m for m in extra_errors() if active_errors(m)}
        base_ids = {r["config_id"] for r in (RUN.get("rows") or []) if not r.get("base_config_id")}
        verdict = {v["method_id"]: v for v in (RUN.get("verdicts") or []) if v["config_id"] in base_ids}
        mid_of = {r["config_id"]: r["method_id"] for r in (RUN.get("rows") or [])}
        caution_of = {mid_of.get(c) for c, v in ((RUN.get("checks") or {}).get("failed") or {}).items() if v}  # failed checks
        running = RUN.get("session") is not None and RUN["session"].busy
        ep = _ep()

        latest = ((RUN["session"].exec_state or {}).get("latest") or {}) if RUN.get("session") is not None else {}
        cfg_of = {c["method_id"]: c["config_id"] for c in (RUN["session"].plan or {}).get("configurations", [])} \
            if RUN.get("session") is not None and RUN["session"].plan else {}

        def result_tag(mid):
            if running and mid in cfg_of:
                st = latest.get(cfg_of[mid])
                if st in (None, "SUBMITTING", "RUNNING"):
                    return ui.span(class_="spin", title="running")
                return ui.span("✓" if st == "DONE" else "✗", class_="okmark" if st == "DONE" else "failmark")
            v = verdict.get(mid)
            if not v:
                return None
            if v["status"] != "ok":
                return ui.span("failed", class_="mres fail")
            warn = ui.span("⚠", class_="mres warnmark", title="a check failed: see 'To check' under the results") if mid in caution_of else None
            if v["value"] is None:
                if (v.get("how") or "").startswith("no conclusion"):   # the engine marks the quantity not estimable
                    return ui.TagList(ui.span("no conclusion", class_="mres not", title=v["how"]), warn)
                return warn
            row = next((x for x in (RUN.get("test") or {}).get("rows", []) if x["method_id"] == mid), None)
            txt = row["text"] if row else (f"p {v['value']:.3f}" if v["kind"] == "p_value" else f"P {1 - v['value']:.3f}")
            return ui.TagList(ui.span(txt, class_="mres " + ("meets" if v["meets"] else "not"),
                                      title="rejects H₀" if v["meets"] else "does not reject H₀"), warn)

        def row(mid, locked=False):
            on = locked or mid in sel
            rt = S.typical_runtime(mid, REGISTER, _ep(), ds())
            chips = [ui.span(rt["label"], class_="chip warm" if rt["remote"] else "chip")]
            if mid in sug and not locked:
                chips.insert(0, ui.span("suggested", class_="chip blue"))
            if S.covariate_chip(mid, mode(), ds()):
                chips.append(ui.span(S.covariate_chip(mid, mode(), ds()), class_="chip", title=S.adjustment_label(mid, mode=mode(), dataset=ds())))
            if S.inference_word(mid, _ep()):
                chips.append(ui.span(S.inference_word(mid, _ep()).lower(), class_="chip"))
            why = sug.get(mid) if mid in sug else None
            warn = S.caution(mid, d)
            head = ui.div(
                ui.span("✓" if on else "", class_="cb"),
                ui.div(ui.div(S.method_name(mid, REGISTER), class_="mname"),
                       ui.div(why, class_="mwhy") if why else (ui.div(bench.get(mid) or S.method_how(mid), class_="mwhy") if locked else None),
                       ui.div(warn, class_="mwarn") if warn and not locked else None,
                       ui.div(*chips, result_tag(mid), class_="mmeta"), class_="mtext"),
                ui.span("›", class_="mopen", title="Open this method", onclick=f"event.stopPropagation();{js_view('open_method', mid)}"),
                class_="mrow" + (" sel" if on else "") + (" locked" if locked else ""),
                onclick=None if locked else js("toggle_method", mid))
            extra = None
            if on and not locked and mid in vals:
                param, value = next(iter(vals[mid].items()))
                live = S.value_meaning(mid, param, value, d, next_params(mid))
                extra = ui.div(
                    ui.div(ui.tags.label(S.field_label(mid, param, d["endpoint"]["type"])), style="margin-bottom:4px"),
                    ui.div(ui.tags.input(type="number", value=S.time_text(value) if isinstance(value, (int, float)) else "",
                                         step="any", title=S.value_hint(mid, param, d),
                                         onchange=f"studioSend('set_value', {{mid: {json.dumps(mid)}, param: {json.dumps(param)}, value: this.valueAsNumber}})"),
                           historical_mean_button(mid, param, d),
                           ui.span(S.value_source_note(src.get(mid), mid, d["endpoint"]["type"]), class_="hint", style="margin:0"),
                           class_="mval-row"),
                    ui.div(live, class_="live", style="margin-top:4px;line-height:1.35") if live else None,
                    ui.div(errs[mid], class_="err") if mid in errs else None,
                    delta_details(mid, d["endpoint"]["type"], S.value_hint(mid, param, d), next_params(mid), d) if param == "delta" else None,
                    class_="mval")
            link = None
            if on and not locked:
                n = n_changed.get(mid, 0)
                k = len(all_sets().get(mid) or [])
                link = ui.div(ui.tags.a("All settings" + (f" · {n} changed" if n else "") + (f" · {k} more to try" if k else "") + " ›",
                                        href="#", class_="mlink", onclick=f"event.preventDefault();{js_view('open_method', mid)}"),
                              ui.span(" · a setting needs fixing", class_="err") if mid in bad_settings or trial_problems(mid) else None,
                              class_="mset")
            return ui.TagList(head, extra, link)

        bench = {m: t[0].upper() + t[1:] for m, t in S.benchmark_lines(d)}
        items = listed()
        sug_ids = [m for m in items if m in sug]
        other = [m for m in items if m not in sug]
        hidden = [r for r in REGISTER.compatibility(d, dataset_dir=ds_dir()) if not r["compatible"] and r["method_id"] not in ANCHORS]
        not_listed = [m for m in available() if m not in items]
        groups = {"Validation pending": [], "Not implemented": [], "Not for these data": []}
        for r in hidden:
            groups[SR.method_status(r, ep) if r.get("status") != "ready" else "Not for these data"].append(r)

        def grey(r, why):
            return ui.tags.li(ui.tags.b(S.method_name(r["method_id"], REGISTER)), (": " + why) if why else None)
        n_run = len(run_ids())
        secs = S.batch_seconds(run_ids(), REGISTER, endpoint=_ep(), dataset=ds())
        return ui.div(
            ui.div(
                ui.div(ui.tags.h2("Methods"), ui.span(f"{len(sel & set(items))} of {len(items)} selected"), class_="panel-title"),
                ui.div(ui.tags.a("suggested", onclick=js("select_all", "suggested")), " · ", ui.tags.a("all", onclick=js("select_all", "all")),
                       " · ", ui.tags.a("none", onclick=js("select_all", "none")), class_="selrow"),
                ui.div("Benchmarks, always run", class_="group-label"),
                *[row(m, locked=True) for m in ANCHORS],
                ui.div("Suggested for these data", class_="group-label") if sug_ids else None,
                *[row(m) for m in sug_ids],
                ui.div("Also available", class_="group-label") if other else None,
                *[row(m) for m in other],
                ui.tags.details(ui.tags.summary(f"Not listed here ({len(hidden) + len(not_listed)})"),
                                *[ui.TagList(ui.div(g, class_="hl-group"), ui.tags.ul(*[
                                    grey(r, None if g != "Not for these data" else (r["reasons"] or [""])[0][:110]) for r in rs]))
                                  for g, rs in groups.items() if rs],
                                ui.TagList(ui.div("Left out by the covariate choice", class_="hl-group"),
                                           ui.tags.ul(*[ui.tags.li(ui.tags.b(S.method_name(m, REGISTER))) for m in not_listed]))
                                if not_listed else None,
                                class_="hidden-list") if hidden or not_listed else None,
                class_="ws-left-scroll"),
            ui.div(
                ui.tags.button("Running…" if running else f"Review and run {n_run} analyses", class_="btn-run",
                               onclick=js("run_click", time.time()), disabled=running or None),
                ui.div(f"2 benchmarks + {n_run - len(ANCHORS)} selected · about {secs} s · you see the full plan first", class_="foot-note"),
                class_="ws-left-foot"),
            style="display:flex;flex-direction:column;height:100%")

    # -------------------------------------------------------------------------------- the decision record
    @render.ui
    def decision_card():
        """The last card of a finished run: the test results over all methods, the conclusion the analyst adopts and why,
        who records it. Saved entries are appended to decision_log.json in the run folder and never changed. Its own
        output, so typed text survives the results' re-renders (an explanation arriving, a poll)."""
        ver_dec(); ver_run()
        if view() != "compare" or ds() is None:
            return None
        rec = RUN.get("record")
        test = RUN.get("test")
        if rec is None or not test or (RUN.get("session") is not None and RUN["session"].busy):
            return None
        entries = SR.load_decisions(STUDIO_RUNS / rec.run_id)
        with reactive.isolate():
            who = analyst()
        draft = DRAFT.get(rec.run_id) or {}       # what was typed before leaving this page
        rows = [ui.tags.li(
            ui.div(ui.tags.b(e["adopted_conclusion"]["words"]),
                   ui.span(f" · {e['recorder']} · {e['time'].replace('T', ' ')[:16]}", class_="src")),
            ui.div("Reason: " + e["reason"], class_="src") if e.get("reason") else None,
            ui.div("Note: " + e["note"], class_="src") if e.get("note") else None)
            for e in entries]
        default = "reject" if P.rejecting(test) else "do_not_reject"
        return ui.div(
            ui.div(ui.tags.h3("Decision record"), ui.span("saved entries are never changed; save a new one to revise", class_="sub"),
                   class_="card2-h"),
            ui.div(
                ui.p(ui.span("Test results: ", class_="src"), test["sentence"], style="margin:0 0 10px"),
                ui.layout_columns(
                    ui.input_select("dec_adopted", "Conclusion you adopt", dict(SR.CONCLUSIONS),
                                    selected=draft.get("adopted") if draft.get("adopted") in SR.CONCLUSIONS else default),
                    ui.input_text("dec_recorder", "Recorded by", value=draft.get("recorder", who), placeholder="your name"),
                    col_widths=(6, 6)),
                ui.input_text_area("dec_reason", "Reason (optional)", rows=2, width="100%", value=draft.get("reason", "")),
                ui.input_text_area("dec_sens", "How you read the methods side by side (optional)", rows=2, width="100%",
                                   value=draft.get("sens", "")),
                ui.input_action_button("dec_save", "Save to the run record and analysis package", class_="btn2 primary"),
                ui.tags.ul(*rows, class_="dec-list") if rows else None,
                class_="card2-b"),
            class_="card2", id="decision")

    @reactive.effect
    def _dec_draft():
        """Keep the decision fields of the shown run while the analyst types, so leaving the page and coming back keeps them."""
        try:
            vals = {"adopted": input.dec_adopted(), "recorder": input.dec_recorder(), "reason": input.dec_reason(),
                    "sens": input.dec_sens()}
        except Exception:  # noqa: BLE001 - the card is not on the page
            return
        rec = RUN.get("record")
        if rec is not None:
            DRAFT[rec.run_id] = vals

    @reactive.effect
    @reactive.event(input.dec_save)
    def _dec_save():
        rec, test = RUN.get("record"), RUN.get("test")
        if rec is None or not test:
            return
        run_dir = STUDIO_RUNS / rec.run_id
        try:
            entry = SR.decision_entry(adopted_key=input.dec_adopted(), recorder=input.dec_recorder() or "",
                                      reason=input.dec_reason() or "", note=input.dec_sens() or "",
                                      test_summary=test["sentence"], snapshot=SR.results_digest(rec.results),
                                      rule_file_sha256=RUN.get("rule_sha256"))
            SR.append_decision(run_dir, entry)
        except (ValueError, RuntimeError, OSError) as e:
            ui.notification_show(str(e), type="warning", duration=8)
            return
        analyst.set(entry["recorder"])
        DRAFT.pop(rec.run_id, None)
        bump(ver_dec)
        ui.notification_show("Saved to the run record (decision_log.json); the analysis package includes it.", duration=6)

    # -------------------------------------------------------------------------------- top: setup
    def direction_note():
        src = dir_src()
        if not src:
            return None
        if src.get("by") in ("assistant", "rule"):
            who = "worked out by the assistant" if src["by"] == "assistant" else "set by rule"
            return ui.div(ui.tags.b(f"Which way is better was {who}: "), src.get("reason") or "",
                          " ", ui.tags.button("It is the other way round", class_="linkbtn", onclick=js("flip_direction", time.time())),
                          class_="m dirnote")
        if src.get("changed_from") in ("assistant", "rule"):
            whose = "the assistant's answer" if src["changed_from"] == "assistant" else "the rule"
            return ui.div(f"You turned round {whose} about which way is better. ",
                          ui.tags.button("Turn it back", class_="linkbtn", onclick=js("flip_direction", time.time())),
                          class_="m dirnote")
        return None

    @render.ui
    def setup_bar():
        d = ds()
        if not d:
            return None
        on_data = view() == "data"
        cur = d.get("current") or {}; hist = d.get("historical") or []
        n_hist = sum(h.get("n") or 0 for h in hist)
        ep = d["endpoint"]
        better = "higher is better" if ep.get("direction", "higher_is_better") == "higher_is_better" else "lower is better"
        data_card = ui.div(
            ui.div("Data", class_="kick"),
            ui.div(data_name(ds_label(), d.get("title")), class_="t"),
            ui.div(f"Current trial: {(cur.get('treatment') or {}).get('n')} treated, {(cur.get('control') or {}).get('n')} concurrent controls. "
                   f"External controls: {_plural(len(hist), 'study', 'studies')}, {n_hist} patients.", class_="s"),
            ui.div(f"Outcome: {ep.get('name', '')} ({ENDPOINT_WORDS.get(ep['type'], ep['type'])}; {better}).",
                   None if on_data else ui.tags.button("Data check", class_="linkbtn", onclick=js_view("open_data", time.time())),
                   class_="m"),
            direction_note(),
            class_="scard")
        if on_data:       # the data check has the covariate question next to its evidence; the decision rule comes later
            return ui.div(data_card, class_="setup one")
        q = question()
        cov_card = None
        if q:
            names = ", ".join(q["covariates"][:6]) + ("…" if len(q["covariates"]) > 6 else "")
            adj = [m for m in available() if S.adjustment_label(m, mode=mode(), dataset=ds()) != "unadjusted"]
            cov_card = ui.div(
                ui.div(f"Covariates ({names})", class_="kick"),
                ui.div("Which analyses do you want?", class_="t"),
                ui.div(*[ui.tags.button(lbl, class_="on" if mode() == k else None, onclick=js("cov_mode", k)) for k, lbl in q["choices"].items()],
                       class_="seg"),
                ui.div(q["why"], class_="m"),
                ui.div("Adjusted here: " + ", ".join(f"{S.METHOD_INFO.get(m, {}).get('short', m)} ({S.adjustment_label(m, mode=mode(), dataset=ds())})" for m in adj)
                       + (". SAM and PS-SAM are related analyses, but PS-SAM builds its prior from trimmed, re-weighted external controls, so their external information differs." if {"SAM", "PS_SAM"} <= set(available()) else "."),
                       class_="m") if adj else None,
                class_="scard")
        rule_card = ui.div(
            ui.div("Decision rule", class_="kick"),
            ui.div(ui.span(f"Bayesian: reject H₀ when P({S.plan_hypothesis(base_plan())['event']} | data) >"),
                   ui.tags.input(type="number", min="0.5", max="0.999", step="0.005", value=f"{cutoff():g}",
                                 onchange="studioSend('cutoff_set', this.value)"),
                   class_="cut t"),
            ui.div(ui.span("Frequentist: one-sided p <"),
                   ui.tags.input(type="number", min="0.001", max="0.2", step="0.005", value=f"{alpha():g}",
                                 onchange="studioSend('alpha_set', this.value)"), class_="cut s"),
            ui.div("A posterior cut-off is not by itself a type I error rate; that needs the simulations (next version).", class_="m"),
            class_="scard")
        return ui.div(data_card, cov_card, rule_card, class_="setup" + ("" if cov_card else " two"))

    @render.ui
    def stale_banner():
        ver_run()
        if not RUN.get("rows") or RUN.get("sig") is None:
            return None
        if current_signature() == RUN["sig"]:
            return None
        return ui.div(ui.span("Your choices changed since these results were computed; the results below are the last approved run."),
                      ui.tags.button("Review and run again", class_="btn2", onclick=js("run_click", time.time())), class_="banner")

    # -------------------------------------------------------------------------------- main
    @render.ui
    def main_view():
        ver_run(); ver_exp()
        d = ds()
        if not d:
            return None
        v = view()
        if v == "data":
            return data_view()
        if v != "compare":
            return method_page(v)
        s = RUN.get("session")
        if s is None:
            return ready_view()
        if s.busy:
            return progress_view(s)
        if RUN.get("error"):
            return ui.div(ui.div(ui.tags.b("The run did not finish. "), RUN["error"], class_="callout2 bad"),
                          ui.div(ui.tags.button("Try again", class_="btn2", onclick=js("run_click", time.time())), style="margin-top:12px"))
        return comparison_view()

    def direction_words() -> str:
        ep = ds()["endpoint"]
        return f"{'higher' if ep.get('direction', 'higher_is_better') == 'higher_is_better' else 'lower'} {ep.get('name', 'outcome')} is better"

    def data_figure():
        d = ds()
        if d["endpoint"]["type"] == "binary":
            # the outcome's own name, not "response": an adverse event or death is not a response
            name = "".join(ch for ch in (d["endpoint"].get("name") or "") if ch not in "<>&").strip()
            fig = rates_fig(d)
            fig.update_xaxes(title=f"observed rate of {name}" if name else "observed rate")
            return _external_labels(fig), (f"observed rates of {name} with 95% intervals" if name else "observed rates with 95% intervals")
        if d["endpoint"]["type"] == "continuous":
            return _external_labels(means_fig(d)), "observed means with 95% intervals"
        return None, None

    def tiles_of(tiles: list[dict]):
        shown = [t for t in tiles if not t.get("hide")]          # the tiles share the row equally, however many
        return ui.div(*[ui.div(ui.div(t["label"], class_="l"), ui.div(t["value"], class_="v"),
                               ui.div(t["sub"], class_="d") if t.get("sub") else None, class_="kpi2 " + t.get("tone", "plain"))
                        for t in shown], class_="kpis res", style=f"--kpi-n:{max(len(shown), 1)}")

    def card_of(title: str, sub: str | None, *body):
        return ui.div(ui.div(ui.tags.h3(title), ui.span(sub, class_="sub") if sub else None, class_="card2-h"),
                      ui.div(*body, class_="card2-b"), class_="card2")

    def table1(cov: dict):
        """Table 1 of the covariates by group; SMD and variance ratio of the external controls against the current trial."""
        n = cov["n"]

        def g(x):
            return f"{x:.3g}" if abs(x) < 1000 else f"{x:,.0f}"

        def cell(v, binary):
            if v["mean"] is None:
                return "—"
            if binary:
                return f"{100 * v['mean']:.0f}%"
            return f"{g(v['mean'])} ({g(v['sd'])})" if v["sd"] is not None else g(v["mean"])

        trs = []
        for r in cov["rows"]:
            b = r["type"] == "binary"
            smd, vr = r["smd"], r["variance_ratio"]
            a = abs(smd)
            trs.append(ui.tags.tr(
                ui.tags.td(r["covariate"], ui.div("share with 1" if b else "mean (SD)", class_="src")),
                ui.tags.td(cell(r["treatment"], b), class_="num"), ui.tags.td(cell(r["control"], b), class_="num"),
                ui.tags.td(cell(r["historical"], b), class_="num"),
                ui.tags.td("—" if math.isnan(smd) else (f"{smd:+.2f}" if math.isfinite(smd) else ("+∞" if smd > 0 else "−∞")),
                           class_="num" + ("" if math.isnan(smd) else " smd-bad" if a >= S.SMD_MARK else " smd-warn" if a >= S.SMD_FLAG else "")),
                ui.tags.td("—" if vr is None else ("∞" if math.isinf(vr) else f"{vr:.2f}"), class_="num")))
        return ui.TagList(
            ui.tags.table(ui.tags.thead(ui.tags.tr(ui.tags.th("Covariate"), ui.tags.th(f"Treatment, n {n['treatment']}"),
                                                   ui.tags.th(f"Control, n {n['control']}"), ui.tags.th(f"External, n {n['historical']}"),
                                                   ui.tags.th("SMD"), ui.tags.th("Variance ratio"))),
                          ui.tags.tbody(*trs), class_="t2"),
            ui.div("Variance ratio = variance in the external controls / variance in the current trial (both arms).", class_="note"))

    def data_view():
        """The data check, before any method is chosen: the covariates first (no outcomes) with the covariate question
        next to them, then the outcome of the control arms (never the treatment effect). Numbers: studio_support's
        covariate_check and outcome_check, worked out from the dataset when it was loaded."""
        d = ds()
        ck = check() or {}
        q = question()
        nxt = ui.tags.button("Next: your plan →", class_="btn2 primary", onclick=js_view("go_compare", time.time()))

        def section(title, sub, *body):
            return ui.div(ui.div(ui.tags.h3(title), ui.span(sub, class_="sub") if sub else None, class_="dc-sec-h"),
                          *body, class_="dc-sec")
        # one card (Steve 2026-11-30): the title, then the covariate check and the outcome check as its two sections
        sections = []
        cov = ck.get("cov")
        if cov:
            choice = None
            if q:
                choice = ui.div(ui.span("Which analyses do you want?", style="font-weight:600"),
                                ui.div(*[ui.tags.button(lbl, class_="on" if mode() == k else None, onclick=js("cov_mode", k))
                                         for k, lbl in q["choices"].items()], class_="seg"),
                                ui.span(f"suggested: {q['choices'][q['default']].lower()}", class_="src"), class_="dc-q")
            sections.append(section(
                "1 · Covariate check", "external controls vs the whole current trial (treatment and control arms)",
                ui.div(cov["headline"], class_="dc-big"), tiles_of(cov["tiles"]), choice,
                ui.div(ui.div(ui.div("Standardized mean difference (SMD) by covariate", class_="src"), plot(love_fig(cov)),
                              ui.div(SMD_NOTE, class_="note")),
                       ui.div(ui.div("Propensity score by group", class_="src"), plot(overlap_fig(cov)),
                              ui.div(PS_NOTE, class_="note")), class_="two-col", style="margin-top:14px"),
                *[ui.p(x, class_="dc-note") for x in cov["notes"]],
                ui.tags.details(ui.tags.summary("Covariate table"), table1(cov), class_="more")))
        else:
            why = (f"The covariate check could not be worked out ({ck['cov_error']})." if ck.get("cov_error") else
                   "No patient-level covariates in these data: only the outcome can be compared.")
            sections.append(section("1 · Covariate check", None, ui.p(why, class_="dc-note", style="margin:0")))
        oc = ck.get("outcome")
        if oc:
            fig, cap = control_fig(d)
            sections.append(section(
                "2 · Outcome check", "external vs concurrent controls",
                ui.div(oc["headline"], class_="dc-big"), tiles_of(oc["tiles"]),
                ui.div(ui.div(cap, class_="src", style="margin:12px 0 2px"), plot(fig)) if fig is not None else None,
                *[ui.p(x, class_="dc-note") for x in oc["notes"]]))
        else:
            why = (f"The outcome comparison could not be worked out ({ck['outcome_error']})." if ck.get("outcome_error") else
                   "No external controls with outcome counts to compare.")
            sections.append(section("2 · Outcome check", None, ui.p(why, class_="dc-note", style="margin:0")))
        parts = [ui.div(ui.div(ui.tags.h2("Similarity check between the external controls and concurrent controls",
                                          style="min-width:0"), nxt, class_="dc-head"),
                        *sections, class_="card2 data-page")]
        parts.append(ui.div(ui.tags.button("Next: your plan →", class_="btn2 primary", onclick=js_view("go_compare", time.time())),
                            class_="dc-next"))
        return ui.TagList(*parts)

    def ready_view():
        """The plan before it runs, short: one line on where the suggestions come from, the two benchmarks on one line,
        then each selected method in at most two lines (short name, what it does, the value to set as a tag; a note),
        grouped by whether it adjusts for the covariates first."""
        d = ds()
        chosen = [m for m in listed() if m in selected()]
        vals = values()
        q = question()
        plain = [m for m in chosen if not S.covariate_chip(m, mode(), ds())]
        adjusted = [m for m in chosen if S.covariate_chip(m, mode(), ds())]
        muted = "color:var(--muted);font-size:.84rem"

        def item(m):
            g = S.plan_guide(m, d, next(iter((vals.get(m) or {}).values()), None), next_params(m))
            word = S.inference_word(m, _ep())
            return ui.tags.li(
                ui.div(ui.tags.a(S.short_name(m, REGISTER), class_="mlink", title=S.method_name(m, REGISTER),
                                 onclick=js_view("open_method", m)),
                       ui.span(f" · {word}", style="color:var(--muted)") if word else None,
                       " — ", g["does"],
                       ui.span(g["set"], class_="chip", style="margin-left:6px") if g["set"] else None),
                ui.div(g["note"], style=muted) if g["note"] else None,
                style="margin:0 0 7px;line-height:1.4")

        bench = dict(S.benchmark_lines(d))
        body = [ui.p(ui.tags.b("Benchmarks: "), S.method_name("NO_BORROW", REGISTER), f" ({bench['NO_BORROW'].rstrip('.')}) · ",
                     S.method_name("FULL_POOL", REGISTER), f" ({bench['FULL_POOL'].rstrip('.')})",
                     style="font-size:.86rem;color:var(--ink2);margin:8px 0 0")]
        if plain:
            body += [ui.div("Borrow as is", class_="group-label", style="margin-left:0"), ui.tags.ul(*[item(m) for m in plain])]
        if adjusted:
            body += [ui.div("Adjust for covariates first",
                            ui.span(f" · {q['short']}", style="text-transform:none;letter-spacing:0;font-weight:500")
                            if q and q.get("short") else None,       # covariate names keep their case
                            class_="group-label", style="margin-left:0"),
                     ui.tags.ul(*[item(m) for m in adjusted])]
        if not chosen:
            body.append(ui.p("No method selected: the run compares the two benchmarks only.", style=muted + ";margin-top:8px"))
        fig, cap = data_figure()
        return ui.TagList(
            ui.div(ui.div(
                ui.div(ui.tags.h2(f"Your plan: {_plural(len(chosen), 'method', 'methods')} + 2 benchmarks"),
                       *body, style="min-width:0"),
                ui.div(ui.tags.button(f"Review and run {len(run_ids())} analyses", class_="btn2 primary",
                                      onclick=js("run_click", time.time())),
                       ui.tags.button("Ask which methods suit these data", class_="btn2", onclick="studioAsk('Which methods suit the design of these data, and why?')"),
                       style="display:flex;flex-direction:column;gap:8px;margin-left:auto;flex:none"),
                class_="ready"), class_="card2"),
            ui.div(ui.div(ui.tags.h3("The data"), ui.span(cap, class_="sub"), class_="card2-h"),
                   ui.div(plot(fig, height=300), class_="card2-b"), class_="card2") if fig is not None else None)

    def progress_view(s):
        ex = s.exec_state or {}
        latest = ex.get("latest") or {}
        items = []
        plan = s.plan or {}
        shown = []
        for c in plan.get("configurations", []):       # each method, then its analyses at other settings
            shown.append((c, None))
            extra = [x for x in expand_configurations({"configurations": [c], "sensitivity":
                     [e for e in plan.get("sensitivity", []) if e["base_config_id"] == c["config_id"]]})[1:]]
            changes = [ch for e in plan.get("sensitivity", []) if e["base_config_id"] == c["config_id"] for ch in sensitivity_changes(e)]
            shown += list(zip(extra, changes))
        for c, change in shown:
            st = latest.get(c["config_id"])
            mark = (ui.span(class_="spin") if st in ("SUBMITTING", "RUNNING") else
                    ui.span("✓", class_="okmark") if st == "DONE" else ui.span("✗", class_="failmark") if st == "FAILED" else ui.span("•", class_="waitmark"))
            words = {"SUBMITTING": "sent to the cluster", "RUNNING": "running", "DONE": "done", "FAILED": "failed"}.get(st, "waiting")
            name = S.method_name(c["method_id"], REGISTER) + ("" if change is None else
                   " · " + ", ".join(f"{S.setting_name(k)} {show_value(v)}" for k, v in change.items()))
            items.append(ui.tags.li(mark, ui.span(name),
                                    ui.span(words + " · typically " + S.typical_runtime(c["method_id"], REGISTER, _ep(), ds())["label"], class_="st")))
        el = time.time() - (RUN.get("started") or time.time())
        return ui.div(ui.div(ui.tags.h3("Running"), ui.span(f"{el:.0f} s so far · approved by {analyst()} · you can keep reading other pages", class_="sub"),
                             class_="card2-h"),
                      ui.div(ui.tags.ul(*items, class_="prog"), class_="card2-b"), class_="card2")

    def comparison_view():
        """The results without a primary analysis (Steve 2026-11-30, mockup studio_results_mockup_2026-11-30.html): the
        data in three tiles; 1 the test of H0 for every method on one 'smaller = more evidence' axis; 2 the control
        estimate after borrowing; 3 the treatment effect and its interval width against no borrowing; 4 only what to
        check; a footer with who approved the plan and the downloads. Panels 1-3 share one row order (studio_panels)."""
        rows, plan, rec = RUN["rows"], RUN["plan"], RUN["record"]
        d = ds()
        if not rows or RUN.get("test") is None:
            return ui.div("This run has no results to show; run it again from the plan.", class_="callout2 warn")
        hyp = S.plan_hypothesis(plan)
        eq = rows[0]["effect_quantity"]
        tiles = P.data_tiles(d)
        test = RUN["test"]
        ctl = P.control_rows(rows, rec.results, d, plan, REGISTER)
        eff = P.effect_rows(rows, d, REGISTER)
        with reactive.isolate():
            ck = check() or {}
        tc = P.to_check(RUN["checks"], rows, REGISTER)
        strip = ui.div(*[ui.div(ui.div(t["label"], class_="l"), ui.div(t["value"], ui.span(f" {t['sub']}", class_="d"), class_="v"),
                                class_="kpi2 plain") for t in tiles], class_="kpis res rs-tiles", style=f"--kpi-n:{max(len(tiles), 1)}")
        footer = ui.div(
            ui.span(f"Plan approved by {(plan.get('confirmation') or {}).get('confirmed_by', analyst())} · run {rec.run_id}", class_="src"),
            ui.download_button("dl_csv", "Results (CSV)", class_="linkbtn"),
            ui.download_button("dl_zip", "Analysis package", class_="linkbtn"),
            ui.download_button("dl_r", "R script", class_="linkbtn"),
            ui.tags.button("Explain the differences", class_="btn2", onclick=js("explain_click", time.time()),
                           disabled=(EXP.get("status") == "running") or None),
            class_="rs-foot")
        return ui.TagList(
            strip,
            panel_test(test, hyp),
            panel_control(ctl, d),
            panel_effect(eff, eq),
            panel_check(tc, ck),
            footer,
            explanation_card())

    def _panel(title: str, sentence: str | None, *body, note: str | None = None):
        return ui.div(ui.div(ui.div(title, class_="rs-kick"), ui.div(sentence, class_="rs-sent") if sentence else None,
                             *body, ui.div(note, class_="note") if note else None, class_="card2-b"), class_="card2 rs-panel")

    def _logpos(v: float, lo: float = 0.01) -> float:
        """Panel 1's axis, lo (0.01, or a decade below the smallest threshold) to 1 on a log scale, as a share of the width."""
        return 100.0 * min(1.0, max(0.0, math.log10(max(v, lo) / lo) / -math.log10(lo)))

    def panel_test(test: dict, hyp: dict):
        shared = test["shared_threshold"]
        thr = [x["threshold"] for x in test["rows"] if x["threshold"]]
        lo = 0.01 if not thr or min(thr) > 0.01 else 10.0 ** (math.floor(math.log10(min(thr))) - 1)   # strictly below
        lp = lambda v: _logpos(v, lo)          # noqa: E731
        ticks = sorted({lo, 0.1, 1.0} | ({shared} if shared else set()))
        head = ui.div(ui.span("Method"),
                      ui.div(*[ui.span(f"{t:.3g}", style=f"left:{lp(t):.1f}%") for t in ticks], class_="rs-ax"),
                      ui.span("Evidence"), class_="rs-r1 rs-hd")
        out = [head]
        for x in test["rows"]:
            marks = []
            if shared is not None:
                marks.append(ui.span(class_="zn", style=f"width:{lp(shared):.1f}%"))
                marks.append(ui.span(class_="z", style=f"left:{lp(shared):.1f}%"))
            elif x["threshold"] is not None:
                marks.append(ui.span(class_="z", style=f"left:{lp(x['threshold']):.1f}%"))
            if x["value"] is not None:
                marks.append(ui.span(class_="pt" + (" on" if x["rejects"] else ""), style=f"left:{lp(x['value']):.1f}%"))
            out.append(ui.div(ui.span(x["name"], class_="rs-name"), ui.div(*marks, class_="rs-pl"),
                              ui.span(x["text"], class_="rs-val"), class_="rs-r1"))
        return _panel(f"1 · Test of H₀: {hyp['null_short']}", test["sentence"], *out, note=test["note"])

    def panel_control(ctl: dict, d: dict):
        """One row per method like panels 1 and 3: the name, a strip with the density (where exact, a stretched SVG), the
        interval and the estimate, the reference lines; the estimate and interval as text on the right."""
        lo, hi = ctl["range"]
        binary = d["endpoint"]["type"] == "binary"

        def pos(v):
            return 100.0 * (v - lo) / ((hi - lo) or 1.0)
        refs = [(k, w, ctl["refs"].get(k)) for k, w in (("concurrent", "concurrent"), ("treatment", "treatment"), ("external", "external"))]
        refs = [(k, w, v) for k, w, v in refs if v is not None and lo <= v <= hi]
        dens = [x["density"] for x in ctl["rows"] if x["density"] is not None]
        peak = max((float(np.max(z)) for z in dens), default=1.0) or 1.0
        g = ctl["grid"]
        out = [ui.div(ui.span("Method"), ui.span(""), ui.span("Rate, 95% interval" if binary else "Mean, 95% interval"),
                      class_="rs-r1 rs-hd")]
        for x in ctl["rows"]:
            marks = [ui.span(class_="z" + (" acc" if k == "treatment" else ""), style=f"left:{pos(v):.1f}%") for k, _, v in refs]
            if x["density"] is not None:
                h = 30.0 * x["density"] / peak
                idx = np.where(h > 0.05)[0]
                if len(idx):
                    pts = [(pos(g[idx[0]]) * 10, 32.0)] + [(pos(g[j]) * 10, 32.0 - h[j]) for j in idx] + [(pos(g[idx[-1]]) * 10, 32.0)]
                    marks.insert(0, ui.HTML('<svg class="rs-dsvg" viewBox="0 0 1000 32" preserveAspectRatio="none">'
                                            '<polygon vector-effect="non-scaling-stroke" points="'
                                            + " ".join(f"{a:.1f},{b:.2f}" for a, b in pts) + '"/></svg>'))
            if x["lower"] is not None and x["upper"] is not None:
                marks.append(ui.span(class_="ci", style=f"left:{pos(x['lower']):.1f}%;width:{pos(x['upper']) - pos(x['lower']):.1f}%"))
            if x["point"] is not None:
                marks.append(ui.span(class_="pt", style=f"left:{pos(x['point']):.1f}%"))
            out.append(ui.div(ui.span(x["name"], class_="rs-name"), ui.div(*marks, class_="rs-pl rs-dl"),
                              ui.span(x["text"], class_="rs-val"), class_="rs-r1"))
        labels, last, row = [], -1e9, 0
        for k, w, v in sorted(refs, key=lambda t: t[2]):
            row = (1 - row) if pos(v) - last < 14 else 0           # a label too close to the previous one goes one line down
            last = pos(v)
            labels.append(ui.span(f"{w} {100 * v:.0f}%" if binary else f"{w} {v:.3g}",
                                  style=f"left:{pos(v):.1f}%;top:{14 * row}px", class_="acc" if k == "treatment" else None))
        out.append(ui.div(ui.span(""), ui.div(*labels, class_="rs-ax rs-refs"), ui.span(""), class_="rs-r1 rs-hd rs-refrow"))
        if refs:          # on a phone the labels under the strip would collide: one line instead
            out.append(ui.div("Dashed lines: " + " · ".join((f"{w} {100 * v:.0f}%" if binary else f"{w} {v:.3g}")
                                                             for _, w, v in sorted(refs, key=lambda t: t[2])), class_="rs-legend src"))
        title = "2 · Control rate after borrowing" if binary else f"2 · {ctl['what'][0].upper() + ctl['what'][1:]} after borrowing"
        return _panel(title, ctl["sentence"], *out, note=ctl["note"])

    def panel_effect(eff: dict, eq: str):
        vals = [v for x in eff["rows"] for v in (x["lower"], x["upper"], x["point"]) if v is not None] + [0.0]
        lo, hi = min(vals), max(vals)
        pad = 0.05 * ((hi - lo) or 1.0)
        lo, hi = lo - pad, hi + pad

        def pos(v):
            return 100.0 * (v - lo) / ((hi - lo) or 1.0)
        dd = eff["decimals"]
        head = ui.div(ui.span("Method"),
                      ui.div(ui.span(f"{lo:+.{max(dd - 1, 1)}f}".replace("-", "−"), style="left:0"),
                             ui.span("0", style=f"left:{pos(0.0):.1f}%"),
                             ui.span(f"{hi:+.{max(dd - 1, 1)}f}".replace("-", "−"), style="left:100%"), class_="rs-ax"),
                      ui.span("Estimate, 95% interval"), ui.span("Width"), class_="rs-r3 rs-hd")
        out = [head]
        for x in eff["rows"]:
            marks = [ui.span(class_="z", style=f"left:{pos(0.0):.1f}%")]
            if x["lower"] is not None and x["upper"] is not None:
                marks.append(ui.span(class_="ci", style=f"left:{pos(x['lower']):.1f}%;width:{pos(x['upper']) - pos(x['lower']):.1f}%"))
            if x["point"] is not None:
                marks.append(ui.span(class_="pt", style=f"left:{pos(x['point']):.1f}%"))
            out.append(ui.tags.details(
                ui.tags.summary(ui.span(x["name"], class_="rs-name"), ui.div(*marks, class_="rs-pl"),
                                ui.span(x["text"], class_="rs-val"), ui.span(x["width"], class_="rs-val"), class_="rs-r3"),
                row_expansion({"config_id": x["config_id"], "method_id": x["method_id"]}), class_="rs-row", id=f"sc-{x['config_id']}"))
        lab3 = QUANTITY_LABELS.get(eq, eq).replace(" (", ", ").rstrip(")")
        return _panel(f"3 · {lab3[0].upper() + lab3[1:]}", eff["sentence"], *out,
                      note="Width is the interval width compared with no borrowing. Click a row for how it was computed.")

    CHECK_SHORT = {
        ("balance", "Fail"): "Covariates are still unbalanced after the propensity-score adjustment.",
        ("balance", "Attention"): "Balance after the propensity-score adjustment could not be confirmed for every covariate.",
        ("overlap", "Attention"): "Part of the external controls has few comparable concurrent patients (limited overlap).",
        ("convergence", "Fail"): "Sampling did not converge cleanly; the estimate may be unreliable.",
        ("convergence", "Attention"): "Sampling convergence could not be confirmed (the engine reported no R-hat) or was slow.",
        ("covariates", "Attention"): "External and current patients differ on the covariates.",
    }

    def panel_check(tc: dict, ck: dict):
        cov = (ck or {}).get("cov") or {}
        partial = bool(cov) and (cov.get("tiles") or [{}, {}, {}])[2].get("tone") == "warn"
        items = []
        for it in tc["items"]:
            line = CHECK_SHORT.get((it["key"], it["status"]), it["line"])
            if it["key"] == "overlap" and not any(w in it["line"] for w in ("low overlap", "dropped", "fewer than")):
                line = it["line"]                  # e.g. PSCL borrowed less than requested: say that, not 'limited overlap' (Codex)
            elif it["key"] == "covariates" and "could not be worked out" in it["line"]:
                line = it["line"]                  # too few patients to compare: say that, not that they differ (Codex)
            elif it["key"] == "covariates" and partial:
                line = "External and current patients differ on the covariates and overlap only in part."
            items.append(ui.div(ui.span(", ".join(it["tags"]), class_="rs-tag " + ("fail" if it["status"] == "Fail" else "attn")),
                                ui.span(line), class_="rs-chk"))
        if not items:
            items.append(ui.div("Nothing failed or needs a look.", class_="rs-chk src"))
        detail = ui.tags.details(
            ui.tags.summary("Other checks passed, do not apply or were not run (type I error needs simulations) · details", class_="src"),
            ui.tags.ul(*[ui.tags.li(ui.tags.b(c["name"]), f" — {c['status']}: ", c["line"]) for c in RUN["checks"]["checks"]],
                       class_="ck-items"), class_="rs-more")
        return _panel("4 · To check before relying on these", None, *items, detail)

    def row_expansion(c: dict):
        """How one analysis was computed: method and version, engine and package, prior, weight, the settings against
        their defaults, its own check notes, the R call cut from the run's script, and its method page."""
        rec = RUN["record"]
        result = next((r for r in rec.results if r["config_id"] == c["config_id"]), {}) or {}
        eng = result.get("engine") or {}
        pv = (result.get("provenance") or {}).get("package_versions") or {}
        pkg = eng.get("package")
        b = result.get("borrowing") or {}
        try:
            entry = next((e for e in parameter_guide(RUN["plan"], ds(), REGISTER) if e["config_id"] == c["config_id"]), None)
        except Exception:  # noqa: BLE001 - the expansion opens without the settings table
            entry = None
        settings = [r for r in (entry or {}).get("rows", []) if r["param"] != "engine"]
        cfg_ids = [x["config_id"] for x in RUN["plan"]["configurations"]]
        _, blocks = SR.r_script(str(STUDIO_RUNS / rec.run_id), cfg_ids)
        block = blocks.get(c["config_id"], "")
        engine = " · ".join(x for x in (pkg, eng.get("function")) if x) or "—"
        if pkg and pv.get(pkg):       # the package version only when this run recorded it
            engine += f" (package {pkg} {pv[pkg]})"
        facts = [("Method", f"{S.method_name(c['method_id'], REGISTER)}, version {result.get('method_version') or '—'}"),
                 ("Engine", engine),
                 *([("Data", S.calculation_words(result))] if S.calculation_words(result) else []),
                 ("Prior", S.external_words(b.get("prior_description")) or "—"),
                 ("Weight", S.external_words(". ".join(x.rstrip(".") for x in (S.weight_words(b.get("weight")), (b.get("weight") or {}).get("note")) if x)) or "—")]
        tests = S.survival_tests_line(result)
        if tests:
            facts.append(("Tests", tests))
        notes = (RUN.get("checks") or {}).get("row_notes", {}).get(c["config_id"], [])
        return ui.div(
            ui.tags.table(*[ui.tags.tr(ui.tags.td(k, class_="k"), ui.tags.td(v)) for k, v in facts], class_="spec"),
            ui.tags.table(ui.tags.thead(ui.tags.tr(ui.tags.th("Setting"), ui.tags.th("Used"), ui.tags.th("Default"))),
                          ui.tags.tbody(*[ui.tags.tr(ui.tags.td(r["param"], class_="p"), ui.tags.td(r["value"]), ui.tags.td(r["default"], class_="e"))
                                          for r in settings]), class_="t2 ptable") if settings else None,
            ui.div(*[ui.div("⚠ " + n, class_="mwarn") for n in notes]) if notes else None,
            ui.div(ui.div(ui.span("R call, from this run's R script", class_="src"),
                          ui.tags.button("Copy", class_="linkbtn", onclick="studioCopy(this)"), class_="rhead"),
                   ui.tags.pre(block, class_="rcall"), ui.div("Runs after the setup lines at the top of the R script (download above).", class_="src"),
                   class_="rbox") if block else None,
            ui.tags.button("Open the method page →", class_="linkbtn", onclick=js_view("open_method", c["method_id"])),
            class_="sc-more")

    def explanation_card():
        st = EXP.get("status")
        if not st:
            return None
        if st == "running":
            el = time.time() - (EXP.get("started") or time.time())
            body = ui.div(ui.span(class_="spin"), ui.span(f"  The assistant is reading the results ({el:.0f} s so far; usually one to two minutes)…"),
                          style="display:flex;align-items:center;gap:8px;color:var(--ink2);font-size:.9rem")
        elif st == "failed":
            body = ui.div(ui.tags.b("The explanation failed. "), EXP.get("error") or "", class_="callout2 bad")
        else:
            chk = EXP.get("check") or {}
            badge = (ui.span(f"numeric references checked ({chk.get('numbers_checked', 0)})", class_="verified", title=EXP.get("meta", ""))
                     if EXP.get("verified") else ui.span("some numbers could not be checked: " + ", ".join(chk.get("unverified", []))[:150], class_="unverified"))
            body = ui.TagList(ui.div(badge, style="margin-bottom:10px"), ui.div(ui.HTML(S.render_markdown(EXP.get("text") or "")), class_="explain"),
                              ui.div("The numbers are filled in from the results by the program; the reading is the assistant's and is not a check of the analysis.",
                                     class_="note"))
        return ui.div(ui.div(ui.tags.h3("Why the analyses differ"), ui.span("written by the assistant", class_="sub"),
                             ui.div(ui.tags.button("Write again", class_="btn2", onclick=js("explain_click", time.time()),
                                                   disabled=(st == "running") or None), class_="right"), class_="card2-h"),
                      ui.div(body, class_="card2-b"), class_="card2")

    def forest(base: list[dict], verdict: dict, eq: str, cont: bool, sides=("favours control", "favours treatment"),
               flagged: set | None = None) -> go.Figure:
        ok = [r for r in base if r["status"] == "ok" and r.get("effect") and r["effect"].get("point") is not None][::-1]
        names = [S.method_name(r["method_id"], REGISTER) + (" ⚠" if r["method_id"] in (flagged or set()) else "") for r in ok]
        pts = [r["effect"]["point"] for r in ok]
        lo = [r["effect"].get("lower", p) for r, p in zip(ok, pts)]
        hi = [r["effect"].get("upper", p) for r, p in zip(ok, pts)]
        meets = [verdict.get(r["config_id"], {}).get("meets") for r in ok]
        colors = [_color(r["method_id"]) for r in ok]
        fig = go.Figure()
        fig.add_trace(go.Scatter(
            x=pts, y=names, mode="markers",
            marker=dict(size=13, color=[c if m else "#FFFFFF" for c, m in zip(colors, meets)], line=dict(width=2.2, color=colors), symbol="circle"),
            error_x=dict(type="data", symmetric=False, array=[h - p for h, p in zip(hi, pts)], arrayminus=[p - l for l, p in zip(lo, pts)],
                         thickness=2, width=0, color="#9CA3AF"),
            customdata=[[l, h, "rule met" if m else ("rule not met" if m is not None else "no decision")] for l, h, m in zip(lo, hi, meets)],
            hovertemplate="<b>%{y}</b><br>%{x:.3f}  (%{customdata[0]:.3f} to %{customdata[1]:.3f})<br>%{customdata[2]}<extra></extra>"))
        fig.add_vline(x=0, line=dict(color="#6B7280", dash="dot", width=1))
        fig.add_annotation(x=0, y=1.0, xref="x", yref="paper", text=f"← {sides[0]}", showarrow=False, xanchor="right", yanchor="bottom",
                           xshift=-6, font=dict(size=11, color="#6B7280"))
        fig.add_annotation(x=0, y=1.0, xref="x", yref="paper", text=f"{sides[1]} →", showarrow=False, xanchor="left", yanchor="bottom",
                           xshift=6, font=dict(size=11, color="#6B7280"))
        fig.update_layout(height=48 * max(len(ok), 2) + 90, margin=dict(l=10, r=20, t=30, b=48), plot_bgcolor="#FFFFFF", paper_bgcolor="#FFFFFF",
                          font=dict(family="IBM Plex Sans, system-ui, sans-serif", size=13, color="#14213D"), showlegend=False)
        fig.update_xaxes(title=QUANTITY_LABELS.get(eq, eq), zeroline=False, gridcolor="#EEF0F3")
        fig.update_yaxes(gridcolor="#FFFFFF", automargin=True)
        return fig

    # -------------------------------------------------------------------------------- method page
    def method_page(mid: str):
        d = ds()
        rows = RUN.get("rows") or []
        row = next((r for r in rows if r["method_id"] == mid and not r.get("base_config_id")), None)
        v = next((x for x in RUN.get("verdicts") or [] if row and x["config_id"] == row["config_id"]), None)
        result = next((r for r in RUN["record"].results if row and r["config_id"] == row["config_id"]), None) if RUN.get("record") else None
        crumb = ui.div(ui.tags.a("← All analyses", class_="linkbtn", onclick=js_view("go_compare", time.time())), class_="crumb")
        toggle = None
        if mid not in ANCHORS:
            on = mid in selected()
            toggle = ui.tags.button("✓ In the next run · remove" if on else "+ Add to the next run", class_="btn2" + ("" if on else " primary"),
                                    onclick=js("toggle_method", mid))
        verdict_chip = None
        if v and v.get("meets") is not None:
            verdict_chip = ui.span("decision rule met" if v["meets"] else "decision rule not met", class_="chip ok" if v["meets"] else "chip")
        cs = S.cautions(result, row)
        head = ui.div(ui.div(ui.div(ui.tags.h1(S.method_name(mid, REGISTER)), verdict_chip,
                                    ui.span(S.adjustment_label(mid, row.get("uses_covariates") if row and row.get("status") == "ok" else None, mode(), ds()) if mid not in ANCHORS else "benchmark", class_="chip"),
                                    style="display:flex;align-items:center;gap:10px;flex-wrap:wrap"),
                             ui.div(S.method_how(mid), class_="how"),
                             ui.div(S.caution(mid, d), class_="mwarn", style="margin-top:4px") if S.caution(mid, d) else None),
                      ui.div(toggle, style="margin-left:auto;flex:none"), class_="mhead")
        parts = [crumb, head]
        if cs:
            parts.append(ui.div(ui.tags.b("Check before reporting: "), ui.tags.ul(*[ui.tags.li(c) for c in cs]), class_="callout2 warn",
                                style="margin-bottom:14px"))
        mini = None
        if row and row["status"] == "ok":
            cont = row["control_quantity"] in ("mean_control", "rmst_control")
            ept, eci = _est(row.get("effect"), cont, signed=True)
            cpt, cci = _est(row.get("control"), cont)
            nb = next((r for r in rows if r["method_id"] == "NO_BORROW"), None)
            nbpt, _ = _est(nb.get("control") if nb else None, cont)
            ess = row.get("prior_ess_elir"); unit = prior_ess_unit(rows)
            cut = RUN["readout"]["cut"]
            if v and v.get("kind") == "probability":
                evl, ev, evd = f"Posterior P({S.plan_hypothesis(RUN.get('plan'))['event']})", f"{v['value']:.3f}", f"rule: above {cut:g}"
            elif v and v.get("kind") == "p_value":
                level = S.frequentist_level(RUN.get("alpha"), cut)     # the level the verdict used, not 1 - cut
                two = v.get("sides") == "two-sided"         # the verdict's own level: 2 x level, benefit direction only
                evl = "Two-sided p (frequentist)" if two else "One-sided p (frequentist)"
                evd = (f"rule: below {2 * level:.3g}, in the direction of benefit only; {v.get('how')}" if two
                       else f"rule: below {level:.3g}; {v.get('how')}")
                ev = f"{v['value']:.3f}"
            else:
                evl, ev, evd = "Evidence", "—", "no decision for this method"
            kpis = ui.div(
                ui.div(ui.div("Treatment effect", class_="l"), ui.div(ept, class_="v"),
                       ui.div(f"{QUANTITY_LABELS.get(row['effect_quantity'], 'effect')}; 95% {S.interval_kind(row.get('effect'))} interval {eci}", class_="d"),
                       class_="kpi2 plain"),
                ui.div(ui.div(evl, class_="l"), ui.div(ev, class_="v"), ui.div(evd, class_="d"),
                       class_="kpi2 " + ("good" if v and v.get("meets") else "no")),
                ui.div(ui.div(f"Prior ESS (ELIR, {unit})", class_="l"), ui.div(f"{ess:.0f}" if isinstance(ess, (int, float)) else "—", class_="v"),
                       ui.div(f"whole control prior, vague part included; full pooling {row.get('prior_ess_full_pooling') or 0:.0f}" if isinstance(ess, (int, float))
                              else "no prior ESS on this scale for this method", class_="d"), class_="kpi2 plain"),
                ui.div(ui.div("Control arm", class_="l"), ui.div(cpt, class_="v"),
                       ui.div(f"{QUANTITY_LABELS.get(row['control_quantity'], 'control')}; 95% interval {cci}; without borrowing {nbpt}", class_="d"),
                       class_="kpi2 plain"),
                class_="kpis")
            parts.append(kpis)
            refs = [r for r in rows if not r.get("base_config_id") and (r["method_id"] in ANCHORS or r["method_id"] == mid)]
            verdict = {x["config_id"]: x for x in RUN["verdicts"]}
            rule = next((r for r in RUN["plan"].get("decision_rules", []) if r.get("probability") is not None), None)
            mini = ui.div(ui.div(ui.tags.h3("Against the benchmarks"), class_="card2-h"),
                          ui.div(plot(forest(refs, verdict, row["effect_quantity"], cont, S.favours(rule)), height=240), class_="card2-b"), class_="card2")
        elif row:
            parts.append(ui.div(ui.tags.b("This method failed in the last run. "), (row.get("error") or "")[:400], class_="callout2 bad"))
        else:
            parts.append(ui.div("Not run yet. Add it to the next run and approve the plan to see its result." if mid not in ANCHORS
                                else "The benchmarks run with every analysis plan.", class_="callout2", style="margin-bottom:16px"))
        weight = S.external_words(S.weight_words(((result or {}).get("borrowing") or {}).get("weight")))
        if mini is not None:
            parts.append(ui.div(mini, borrowing_card(mid, result, weight), class_="two-col"))
        notes = [S.external_words(n) for n in S.engine_notes(result)]
        if notes:
            parts.append(ui.tags.details(ui.tags.summary(f"Engine notes ({len(notes)})"), ui.tags.ul(*[ui.tags.li(n) for n in notes]),
                                         class_="card2 data-details"))
        parts.append(settings_card(mid))
        tc = trial_card(mid)
        if tc is not None:
            parts.append(tc)
        if result:
            diag = ps_card(result)
            if diag is not None:
                parts.append(diag)
        return ui.TagList(*parts)

    def borrowing_card(mid, result, weight):
        b = (result or {}).get("borrowing") or {}
        lines = []
        if weight:
            lines.append(ui.p(ui.tags.b(weight)))
        w = b.get("weight") or {}
        if w.get("note"):
            lines.append(ui.p(S.external_words(w["note"]), class_="note", style="margin-top:0"))
        if b.get("prior_description"):
            lines.append(ui.p(ui.tags.b("Prior used: "), S.external_words(b["prior_description"]), class_="note"))
        if not lines:
            lines.append(ui.p("This method has no borrowing weight of its own." if mid in ANCHORS else "No weight reported.", class_="note"))
        return ui.div(ui.div(ui.tags.h3("How it borrowed"), class_="card2-h"), ui.div(*lines, class_="card2-b"), class_="card2")

    def setting_editor(mid: str, r: dict, d: dict):
        """The 'Next run' cell of one setting: a field for every number and choice in it (a prior's numbers side by side),
        with its range, whether the value is yours, the problem if one was entered, and the way back to the default."""
        param, ep = r["param"], d["endpoint"]["type"]
        choice = values().get(mid) or {}
        if param in choice:                       # the method's main value: also in the method list
            cur = choice[param]                   # None: not set, the method's default applies
            shown = S.time_text(cur) if isinstance(cur, (int, float)) and not isinstance(cur, bool) else ""   # in full: re-saving never rounds it
            return ui.div(ui.div(ui.tags.input(type="number", step="any", value=shown,
                                               onchange=f"studioSend('set_value', {{mid: {json.dumps(mid)}, param: {json.dumps(param)}, value: this.valueAsNumber}})"),
                                 historical_mean_button(mid, param, d), class_="inline-edit"),
                          ui.div(S.value_meaning(mid, param, cur, d, next_params(mid)) or "", class_="src"),
                          ui.div(S.value_source_note(values_src().get(mid), mid, ep), class_="src"),
                          ui.div(value_errors()[mid], class_="err") if mid in value_errors() else None)
        draft = (drafts().get(mid) or {}).get(param)
        mine = param in (extra().get(mid) or {})
        cur = draft if draft is not None else next_params(mid).get(param)
        try:
            spec = S.setting_fields(mid, param, REGISTER, ep, cur)
        except Exception:
            spec = {"editable": False, "fields": [], "why": None}
        if not spec["editable"]:
            return ui.span(spec.get("why") or "same", class_="src")
        parts = []
        for f in spec["fields"]:
            def send(expr, f=f):
                return (f"studioSend('set_setting', {{mid: {json.dumps(mid)}, param: {json.dumps(param)}, "
                        f"path: {json.dumps(f['path'])}, value: {expr}, t: Date.now()}})")
            v = f.get("value")
            if f["kind"] in ("number", "integer"):
                lo, hi = f.get("min"), f.get("max")
                rng = (f"{'>' if f.get('min_open') else '≥'} {lo:g}" if lo is not None else "") + \
                      (" and " if lo is not None and hi is not None else "") + \
                      (f"{'<' if f.get('max_open') else '≤'} {hi:g}" if hi is not None else "")
                el = ui.tags.input(type="number", step="1" if f["kind"] == "integer" else "any",
                                   value=f"{v:g}" if isinstance(v, (int, float)) and not isinstance(v, bool) else "",
                                   placeholder="default" if v is None else None, title=rng or None,
                                   onchange=send("this.value === '' ? null : this.valueAsNumber"))
            elif f["kind"] == "yesno":
                el = ui.tags.select(ui.tags.option("no", value="no", selected="selected" if not v else None),
                                    ui.tags.option("yes", value="yes", selected="selected" if v else None),
                                    onchange=send("this.value === 'yes'"))
            else:
                el = ui.tags.select(*[ui.tags.option(str(o).replace("_", " "), value=str(o), selected="selected" if o == v else None)
                                      for o in f["options"]], onchange=send("this.value"))
            parts.append(ui.tags.label(ui.span(f["label"], class_="fl"), el, class_="fld") if f["label"] != "value" else el)
        prefix = spec.get("prefix")
        row = ui.div(ui.span(prefix + "(", class_="pfx") if prefix else None, *parts, ui.span(")", class_="pfx") if prefix else None,
                     class_="inline-edit")
        lst = next((f["list_value"] for f in spec["fields"] if f.get("list_value")), None)
        err = (extra_errors().get(mid) or {}).get(param)
        status = ui.div("your value · " if mine or draft is not None else "",
                        ui.tags.a("back to default", href="#", class_="mlink",
                                  onclick=f"event.preventDefault();{js('reset_setting', {'mid': mid, 'param': param})}"),
                        class_="src") if mine or draft is not None or err else ui.div("the plan's value" if r["source"] == "set in the plan" else "default", class_="src")
        return ui.div(row,
                      ui.div(f"per-study values {show_value(lst)}; a number here applies to every one", class_="src") if lst else None,
                      status, ui.div(err, class_="err") if err else None)

    def guide_with_required(plan: dict, d: dict) -> list[dict]:
        """parameter_guide plus an entry for each method waiting for a value without a default (not in the plan yet)."""
        g = parameter_guide(plan, d, REGISTER)
        have = {e["method_id"] for e in g}
        need = [{"field": f"{m} {S.REQUIRED_VALUES[(m, d['endpoint']['type'])][0]}", "question": ""}
                for m in S.required_methods(d, REGISTER) if m not in have]
        return g + (parameter_guide({"configurations": [], "missing_specifications": need}, d, REGISTER) if need else [])

    def historical_mean_button(mid: str, param: str, d: dict):
        """For a value without a default that may be the pooled historical mean (robust MAP's centre, continuous)."""
        if d["endpoint"]["type"] != "continuous" or mid not in ("RMAP", "EB_RMAP"):
            return None
        return ui.tags.button("Use the mean of all historical patients", class_="btn2", type="button",
                              title="Patient-weighted: sum of n x mean over the historical studies, divided by their total n",
                              onclick=f"studioSend('set_value', {{mid: {json.dumps(mid)}, param: {json.dumps(param)}, value: {json.dumps(S.HISTORICAL_MEAN)}}})")

    def settings_card(mid: str):
        d = ds()
        ran = bool(RUN.get("plan")) and any(c["method_id"] == mid for c in RUN["plan"]["configurations"])
        try:
            entry = next((e for e in guide_with_required(next_plan(), d) if e["method_id"] == mid), None)
        except Exception:
            entry = None
        try:
            used_entry = next((e for e in parameter_guide(RUN["plan"], d, REGISTER) if e["method_id"] == mid), None) if ran else None
        except Exception:
            used_entry = None
        used_rows = {r["param"]: r for r in (used_entry or {}).get("rows", [])}
        choice = values().get(mid) or {}
        mine = extra().get(mid) or {}
        used_src = (RUN.get("values_src") or {}).get(mid) if ran else None
        used_mine = (RUN.get("extra") or {}).get(mid) or {}
        main, more = [], []
        rows = list((entry or {}).get("rows", []))
        nxt_params = {r["param"] for r in rows}
        rows += [dict(u, inactive=True) for p, u in used_rows.items() if p not in nxt_params]   # ran, not in the next run
        for r in rows:
            if r["param"] in S.FIXED_SETTINGS:
                more.append(r); continue
            (main if r["param"] in choice or r["param"] in mine or r["param"] in MAIN_PARAMS.get(mid, ()) else more).append(r)

        def tr(r):
            u = used_rows.get(r["param"])
            if not ran:
                used = ui.span("not run yet", class_="src")
            elif u is None:
                used = ui.span("not used", class_="src")
            else:
                used_words = ("your value" if r["param"] in used_mine else
                              ("your value" if used_src == "yours" else "prefilled example") if r["param"] in choice and used_src in ("yours", "example")
                              else u["source"])
                shown_value = (S.setting_lines(mid, [u], d, RUN["plan"], lambda _r: "") or [u["value"]])[0].split(": ", 1)[-1] \
                    if u["value"] == "not set" else u["value"]
                used = ui.TagList(ui.span(shown_value), ui.div(used_words.replace("engine default", "default").replace("register default", "default"),
                                                                class_="src"))
            nxt = (ui.span("not used in the next run with these settings", class_="src") if r.get("inactive")
                   else setting_editor(mid, r, d))
            return ui.tags.tr(ui.tags.td(S.setting_name(r["param"]), class_="p"), ui.tags.td(used), ui.tags.td(nxt),
                              ui.tags.td(S.external_words(r["default"]), class_="e"), ui.tags.td(S.external_words(r["effect"]), class_="e"))

        head = ui.tags.thead(ui.tags.tr(ui.tags.th("Setting"), ui.tags.th("Used in this run"), ui.tags.th("Next run"),
                                        ui.tags.th("Default"), ui.tags.th("What it does")))
        tech = (entry or {}).get("technical") or []
        body = []
        if main:
            body.append(ui.tags.table(head, ui.tags.tbody(*[tr(r) for r in main]), class_="t2 ptable"))
        if more:
            body.append(ui.tags.details(ui.tags.summary(f"More settings ({len(more)})"),
                                        ui.tags.table(head, ui.tags.tbody(*[tr(r) for r in more]), class_="t2 ptable"), class_="more",
                                        open=True if any(r["param"] in mine or r["param"] in (drafts().get(mid) or {})
                                                          or r["param"] in (extra_errors().get(mid) or {}) for r in more) else None))
        if not body:
            body.append(ui.p("No settings: this method has nothing to tune.", style="color:var(--muted);font-size:.86rem;margin:0"))
        if tech:
            body.append(ui.div("Sampling and accuracy settings (" + ", ".join(tech) + ") change precision and run time, not the model.", class_="note"))
        if mid in ("SAM", "PS_SAM"):
            body.append(delta_details(mid, d["endpoint"]["type"], S.value_hint(mid, "delta", d), next_params(mid), d))
        if mine or (drafts().get(mid) or {}) or (extra_errors().get(mid) or {}):
            body.append(ui.div(ui.tags.button("Back to the defaults", class_="btn2", onclick=js("reset_all_settings", {"mid": mid, "t": time.time()})),
                               style="margin-top:10px"))
        changed = RUN.get("sig") is not None and current_signature() != RUN.get("sig") and mid in selected()
        if changed:
            body.append(ui.div(ui.tags.button("Review and run again with these settings", class_="btn2 primary", onclick=js("run_click", time.time())),
                               style="margin-top:12px"))
        elif mid not in selected() and mid not in ANCHORS and mine:
            body.append(ui.div("Add this method to the analysis (tick it in the list) to run it with these settings.", class_="note"))
        sub = "change any setting in the Next run column; each is checked against its range and the method's other settings"
        return ui.div(ui.div(ui.tags.h3("Settings"), ui.span(sub, class_="sub"), class_="card2-h"),
                      ui.div(*body, class_="card2-b"), class_="card2")

    def _dig(value, path):
        for k in path:
            value = value.get(k) if isinstance(value, dict) else (value[k] if isinstance(value, list) and len(value) > k else None)
        return value

    def trial_results(mid: str):
        """The last run's analyses of this method at the settings tried, next to its own: one table row each, and for two
        settings a grid of the evidence (rows: the first setting, columns: the second)."""
        rows = RUN.get("rows") or []
        family = [r for r in rows if r["method_id"] == mid]
        if not any(r.get("base_config_id") for r in family):
            return None
        axes = (RUN.get("axes") or {}).get(mid) or []
        verdict = {x["config_id"]: x for x in RUN.get("verdicts") or []}
        cont = family[0]["control_quantity"] in ("mean_control", "rmst_control")
        cut = (RUN.get("readout") or {}).get("cut")

        def val(r, a):
            return _dig((r.get("grid_settings") or {}).get(a["param"]), a["path"])

        def evidence(r):
            v = verdict.get(r["config_id"]) or {}
            if r["status"] != "ok":
                return ui.span("failed", class_="chip bad"), None
            if v.get("kind") == "probability":
                txt = f"P = {v['value']:.3f}"
            elif v.get("kind") == "p_value":
                txt = f"p = {v['value']:.3f}"
            else:
                return ui.span("—"), None
            return ui.span(txt), v.get("meets")

        notes = (RUN.get("checks") or {}).get("row_notes") or {}
        res = {x["config_id"]: x for x in (RUN["record"].results if RUN.get("record") else [])}

        def checks_of(r):
            out = list(notes.get(r["config_id"], []))
            out += [c for c in S.cautions(res.get(r["config_id"]), r) if c not in out]
            return out

        body = []
        for r in family:
            ev, meets = evidence(r)
            warn = checks_of(r)
            ept, eci = _est(r.get("effect"), cont, signed=True)
            cpt, _ = _est(r.get("control"), cont)
            ess = r.get("prior_ess_elir")
            own = not r.get("base_config_id")
            body.append(ui.tags.tr(
                *[ui.tags.td(S.show_axis_value(val(r, a)), class_="num") for a in axes],
                ui.tags.td(ept, ui.div(eci, class_="src"), class_="num"),
                ui.tags.td(cpt, class_="num"),
                ui.tags.td(ev, class_="num"),
                ui.tags.td(ui.span("met", class_="chip ok") if meets else (ui.span("not met", class_="chip") if meets is False else "—")),
                ui.tags.td(f"{ess:.0f}" if isinstance(ess, (int, float)) else "—", class_="num"),
                ui.tags.td(ui.span(f"⚠ {len(warn)} to check", class_="chip warn", title=" ".join(warn)) if warn else "", ui.tags.ul(*[ui.tags.li(w) for w in warn], class_="src twarn") if warn else None),
                ui.tags.td("the method's own settings" if own else "", class_="src"),
                class_="anchor" if own else None))
        head = ui.tags.thead(ui.tags.tr(*[ui.tags.th(a["label"]) for a in axes], ui.tags.th("Treatment effect"), ui.tags.th("Control arm"),
                                        ui.tags.th("Evidence"), ui.tags.th("Decision rule"), ui.tags.th(f"Prior ESS ({prior_ess_unit(rows)})"),
                                        ui.tags.th("Check"), ui.tags.th("")))
        out = [ui.div(ui.tags.table(head, ui.tags.tbody(*body), class_="t2"), class_="tscroll")]
        def norm(v):          # 1 and 1.0 are the same value (a default may be an integer, a typed value a float)
            return ("n", float(v)) if isinstance(v, (int, float)) and not isinstance(v, bool) else ("o", json.dumps(v, sort_keys=True, default=str))

        kinds = {(verdict.get(r["config_id"]) or {}).get("kind") for r in family} - {None}
        sides = {(verdict.get(r["config_id"]) or {}).get("sides") for r in family} - {None}
        if kinds == {"p_value"}:
            level = S.frequentist_level(RUN.get("alpha"), cut)
            # PSKM's two-sided test is judged at twice the one-sided level, in the direction of benefit
            rule_words = ("" if not isinstance(level, (int, float)) else
                          f" (two-sided p below {2 * level:.3g}, in the direction of benefit)" if sides == {"two-sided"} else
                          f" (one-sided p below {level:.3g}; two-sided p below {2 * level:.3g})" if "two-sided" in sides else
                          f" (one-sided p below {level:.3g})")
        elif kinds == {"probability"} and isinstance(cut, (int, float)):
            rule_words = f" (posterior probability above {cut:g})"
        else:
            rule_words = ""
        if len(axes) == 2:
            xs = list({norm(val(r, axes[0])): val(r, axes[0]) for r in reversed(family)}.values())[::-1]
            ys = list({norm(val(r, axes[1])): val(r, axes[1]) for r in reversed(family)}.values())[::-1]
            if len(xs) > 1 and len(ys) > 1:
                def key(v):
                    return (0, v) if isinstance(v, (int, float)) and not isinstance(v, bool) else (1, str(v))
                xs.sort(key=key); ys.sort(key=key)
                at = {}
                for r in family:
                    at.setdefault((norm(val(r, axes[0])), norm(val(r, axes[1]))), r)
                grid_rows = []
                for x in xs:
                    cells = []
                    for y in ys:
                        r = at.get((norm(x), norm(y)))
                        if r is None:
                            cells.append(ui.tags.td("—", class_="num")); continue
                        ev, meets = evidence(r)
                        cells.append(ui.tags.td(ev, class_="num " + ("gmet" if meets else "gno" if meets is False else ""),
                                                title="the method's own settings" if not r.get("base_config_id") else None))
                    grid_rows.append(ui.tags.tr(ui.tags.th(S.show_axis_value(x)), *cells))
                out.append(ui.div(
                    ui.div(f"Evidence by {axes[0]['label']} (rows) and {axes[1]['label']} (columns); green meets the decision rule"
                           + rule_words + ".", class_="note"),
                    ui.div(ui.tags.table(ui.tags.thead(ui.tags.tr(ui.tags.th(""), *[ui.tags.th(S.show_axis_value(y)) for y in ys])),
                                         ui.tags.tbody(*grid_rows), class_="t2 tgrid"), class_="tscroll"), style="margin-top:12px"))
        return ui.TagList(*out)

    def trial_card(mid: str):
        """Try several settings: up to two of the method's settings, a few values each; every combination runs next to
        the method's own settings in the next run, and the last run's analyses at the settings tried are listed here."""
        if mid in ANCHORS:
            return None
        ep = _ep()
        opts = S.axis_options(mid, next_params(mid), REGISTER, ep, guided(mid), ds())
        done = trial_results(mid)
        if not opts and done is None:
            return None
        axes = trials().get(mid) or []
        t = tried(mid)
        by_key = {a["key"]: a for a in t["axes"]}
        body = []
        if done is not None:
            body += [ui.div("In the last run", class_="kick"), done]
        if opts:
            if done is not None:
                body.append(ui.div("Next run", class_="kick", style="margin-top:16px"))
            body.append(ui.p(f"Choose one or two settings and a few values of each (up to {S.MAX_AXIS_VALUES}, separated by commas). Every "
                             f"combination runs in the next run next to the settings above, at most {S.MAX_SETS} more analyses.",
                             class_="note", style="margin-top:0"))
            for i in range(min(len(axes) + 1, S.MAX_AXES)):
                a = axes[i] if i < len(axes) else {"key": "", "raw": ""}
                o = next((x for x in opts if x["key"] == a["key"]), None)
                sel = ui.tags.select(
                    ui.tags.option("choose a setting" if i == 0 else "a second setting (optional)", value=""),
                    *[ui.tags.option(x["label"], value=x["key"], selected="selected" if x["key"] == a["key"] else None) for x in opts],
                    onchange=f"studioSend('trial_axis', {{mid: {json.dumps(mid)}, i: {i}, key: this.value, t: Date.now()}})")
                inp = None
                if o is not None:
                    f = o["field"]
                    if f["kind"] == "choice":
                        hint = "e.g. " + ", ".join(map(str, f["options"]))
                    elif f["kind"] == "yesno":
                        hint = "yes, no"
                    else:
                        lo, hi = f.get("min"), f.get("max")
                        cur = f.get("value")
                        hint = ("now " + S.show_axis_value(cur) + "; " if isinstance(cur, (int, float)) and not isinstance(cur, bool) else "") + \
                               ("values " + (f"{'>' if f.get('min_open') else '≥'} {lo:g}" if lo is not None else "")
                                + (" and " if lo is not None and hi is not None else "")
                                + (f"{'<' if f.get('max_open') else '≤'} {hi:g}" if hi is not None else "") if lo is not None or hi is not None else "e.g. 0.5, 1, 2")
                    inp = ui.tags.input(type="text", value=a.get("raw", ""), placeholder=hint, class_="tvals", **{"aria-label": f"values of {o['label']}"},
                                        onchange=f"studioSend('trial_values', {{mid: {json.dumps(mid)}, i: {i}, raw: this.value, t: Date.now()}})")
                prob = (by_key.get(a["key"]) or {}).get("problem") if a.get("raw") else None
                body.append(ui.div(ui.div(sel, inp, class_="inline-edit trow"), ui.div(prob, class_="err") if prob else None))
            if t["problems"]:
                body.append(ui.tags.ul(*[ui.tags.li(p) for p in t["problems"]], class_="err"))
            if t.get("left_out"):
                body.append(ui.tags.ul(*[ui.tags.li(p) for p in t["left_out"]], class_="note"))
            if t["sets"]:
                words = " × ".join(f"{a['label']} " + "/".join(S.show_axis_value(v) for v in a["values"]) for a in t["axes"])
                body.append(ui.div(ui.tags.b(f"{len(t['sets'])} more analys{'is' if len(t['sets']) == 1 else 'es'}"), f" in the next run: {words}"
                                   + (" (the combination equal to the settings above runs once, as the method's own)" if t["same"] else "") + ".",
                                   class_="note"))
                if mid not in selected():
                    body.append(ui.div("Add this method to the analysis (tick it in the list) to run them.", class_="note"))
            if axes:
                body.append(ui.div(ui.tags.a("clear", href="#", class_="mlink", onclick=f"event.preventDefault();{js('trial_clear', {'mid': mid, 't': time.time()})}"),
                                   class_="src", style="margin-top:6px"))
        return ui.div(ui.div(ui.tags.h3("Try several settings"), ui.span("each combination is a separate analysis of the same data", class_="sub"),
                             class_="card2-h"),
                      ui.div(*body, class_="card2-b"), class_="card2", id=f"try-{mid}")

    def ps_card(result: dict):
        ps = (result.get("borrowing") or {}).get("ps_diagnostics")
        if not ps:
            return None
        thr = ps.get("thresholds", {}); trim = ps.get("trimming", {}) or {}
        tf = (trim.get("n_trimmed", 0) / trim["n_external"]) if trim.get("n_external") else None
        smd_rows = (ps.get("smd") or {}).get("rows", [])
        worst = max((abs(x["after_weighting"]) for x in smd_rows if x.get("after_weighting") is not None), default=None)
        kish = (ps.get("weighting") or {}).get("kish_ess")
        facts = [("External controls dropped for poor overlap", f"{trim.get('n_trimmed', 0)} of {trim.get('n_external', 0)}"
                  + (f" ({tf:.0%})" if tf is not None else ""), tf is not None and tf > thr.get("trimmed_fraction", 0.2)),
                 ("Effective size of the kept external controls (Kish)", f"{kish:.1f}" if isinstance(kish, (int, float)) else "—", False),
                 (f"Largest covariate imbalance {S.after_text(ps)} (|SMD|)", f"{worst:.2f}" if worst is not None else "—",
                  worst is not None and worst > thr.get("abs_smd", 0.1))]
        lis = [ui.tags.li(ui.span(k), ui.tags.b(v, style="margin-left:auto;color:" + ("var(--bad)" if flag else "var(--ink)")),
                          style="display:flex;gap:10px;padding:5px 0;border-bottom:1px solid var(--line2);font-size:.86rem") for k, v, flag in facts]
        return ui.div(ui.div(ui.tags.h3("Propensity-score check"), ui.span(ps.get("ps_model", ""), class_="sub"), class_="card2-h"),
                      ui.div(ui.tags.ul(*lis, style="list-style:none;padding:0;margin:0 0 12px"),
                             ui.div(ui.div(plot(ps_hist_fig(ps), height=330)), ui.div(plot(smd_fig(ps), height=330)), class_="two-col"),
                             class_="card2-b"), class_="card2")


app = App(app_ui, server, static_assets={"/www": Path(__file__).parent / "www"})
