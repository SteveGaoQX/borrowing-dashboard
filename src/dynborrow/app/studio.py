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

import plotly.graph_objects as go
from shiny import App, reactive, render, ui

from .. import EXAMPLES_DIR, RUNS_DIR, ingest
from ..agent.adapters import make_adapter
from ..agent.explain import ExplanationToolbox
from ..agent.orchestrator import AgentTrace, WorkflowSession
from ..param_guide import parameter_guide
from ..register import MethodRegister
from ..schemas import check_dataset
from ..survival import t_star_of
from ..screening import ANCHORS, assess_covariates, comparison_plan, prior_ess_note, prior_ess_unit
from . import studio_results as SR
from . import studio_support as S
from .studio_theme import STUDIO_CSS, STUDIO_JS
from .theme import FONTS, METHOD_COLORS
from .views import QUANTITY_LABELS, _decimals, _style, means_fig, ps_hist_fig, rates_fig, results_table, smd_fig

REGISTER = MethodRegister()
DATASETS = {p.stem: p for p in sorted((EXAMPLES_DIR / "datasets").glob("*.json"))}
STUDIO_RUNS = RUNS_DIR / "studio"
PROVIDERS = {"codex": "Codex (ChatGPT subscription)", "claude_code": "Claude Code (Claude subscription)"}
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
        super().__init__(dataset, None, register, **kw)

    def _trace(self, stage=None):
        return AgentTrace("none", "no model", error=self.error)


# ------------------------------------------------------------------------------------------------ small helpers
@functools.lru_cache(maxsize=1)
def _example_names() -> dict[str, str]:
    """Short names for the synthetic examples (Steve 2026-11-30: 'Synthetic data set 1', not the file name or a long
    title), numbered in the order the start page lists them."""
    names = {}
    for c in _example_cards():
        if c["id"].startswith("synthetic"):
            names[c["id"]] = f"Synthetic data set {len(names) + 1}"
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
    for stem in _example_names():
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


def _example_cards() -> list[dict]:
    cards = []
    for stem, p in DATASETS.items():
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
    return sorted(cards, key=lambda c: (order.get(c["endpoint"], 3), c["id"]))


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


def delta_details(mid: str, endpoint: str, hint: str):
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
    html = (
        f"<p style='margin:6px 0'>{html_escape(hint)}</p>"
        "<p style='margin:6px 0;padding:6px 10px;background:#F3F5F8;border-radius:8px;font-family:ui-serif,Georgia,serif'>"
        "w = R / (1 + R),&nbsp;&nbsp; R = L(θ<sub>h</sub>) / max{ L(θ<sub>h</sub> − δ), L(θ<sub>h</sub> + δ) }<br>"
        "prior = w × informative prior + (1 − w) × vague prior</p>"
        f"<p style='margin:6px 0'>L(θ) = {lik}; θ<sub>h</sub> = {th}"
        + ("; θ<sub>h</sub> ± δ kept within 0.01–0.99" if binary else "") + ".</p>"
        "<ul style='margin:4px 0 0;padding-left:18px'>"
        + ("" if surv else f"<li>w &gt; ½ while the concurrent {what} is within {'about ' if binary else ''}δ/2 of θ<sub>h</sub>"
           + (" (not near 0% or 100%)" if binary else "") + ", whatever the sample size.</li>")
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
    groups = []
    for ep in ("binary", "continuous", "survival"):
        cards = []
        for c in [c for c in EXAMPLES if c["endpoint"] == ep]:
            meta = [ui.span(f"{c['n_t']} treated · {c['n_c']} concurrent controls", class_="chip"),
                    ui.span(_plural(c["n_h"], "external study", "external studies") + f" · {c['n_hist']} patients", class_="chip")]
            if c["patients"]:
                meta.append(ui.span("patient-level", class_="chip warm"))
            meta += [ui.span(t, class_="chip tag") for t in _example_tags().get(c["id"], [])]
            cards.append(ui.div(ui.div(data_name(c["id"], c["title"]), class_="ex-title"), ui.div(*meta, class_="ex-meta"),
                                class_="ex-card", onclick=js("pick_example", c["id"]), title=S.external_words(c["title"])))
        if cards:
            groups.append(ui.div(ui.div(ENDPOINT_TITLES[ep], class_="sec-label"), ui.div(*cards, class_="ex-grid"), class_="ex-group"))
    upload = ui.div(
        ui.div("Your own data", class_="sec-label"),
        ui.div(
            ui.p("One CSV file: one row per arm (counts, or n / mean / sd) or one row per patient. Every problem is "
                 "reported with its row and column."),
            ui.input_action_button("open_upload", "Upload a table", class_="btn2 primary"),
            ui.div(ui.span("Templates, filled with an example:", class_="src"),
                   ui.download_link("tpl_binary", "binary, per arm"), ui.span(" · ", class_="src"),
                   ui.download_link("tpl_continuous", "continuous, per arm"), ui.span(" · ", class_="src"),
                   ui.download_link("tpl_patients", "binary, per patient"), ui.span(" · ", class_="src"),
                   ui.download_link("tpl_survival", "time to event"), class_="tpl-links"),
            class_="upload-card"),
        ui.div(ui.div("What happens next", class_="sec-label", style="margin-top:22px"),
               ui.tags.ol(ui.tags.li("See how the external controls compare with the concurrent controls: covariates, then the control arms' outcome."),
                          ui.tags.li("Set the decision rule; keep or change the suggested methods, each shows what it needs from you."),
                          ui.tags.li("Approve the analysis plan by name; nothing runs before that."),
                          ui.tags.li("Compare the results side by side, open any method, export."), class_="steps"),
               class_="upload-card", style="margin-top:12px"))
    return ui.div(
        ui.output_ui("resume_card"),
        ui.h1("Borrow external controls, and see what it changes"),
        ui.p("Choose the current trial data. The studio suggests methods that suit its design, runs them when you approve, and "
             "puts the results side by side with two benchmarks: no borrowing and full pooling.", class_="lead"),
        ui.div(ui.div(*groups), upload, class_="start-grid"),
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
    primary = reactive.Value(None)        # the primary analysis (a selected borrowing method), required before a run
    ver_dec = reactive.Value(0)           # the decision record of the shown run changed

    # plain objects shared with the worker threads; the poller below moves their changes into the page
    RUN: dict = {"session": None}
    EXP: dict = {"session": None}
    PENDING: dict = {"session": None}
    CHAT: dict = {"messages": [], "busy": False, "started": None}
    UPL: dict = {"busy": False, "result": None, "token": 0}   # a table waiting for the assistant to say which way is better
    DRAFT: dict = {}                      # unsaved decision fields per run id
    ACTIVE: dict = {"conv": None, "file": None, "answer": None}  # the uploaded table on screen and the assistant's answer for it
    lock = threading.Lock()
    seen = {"run": None, "exp": None, "chat": None}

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
            if UPL.get("busy"):
                busy = True
        if upl_done:
            _finish_direction()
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
        RUN["outcome"] = SR.rule_outcome(RUN.get("primary"), RUN["verdicts"], RUN["checks"]["failed"])
        RUN["cards"] = SR.scorecard(rows, RUN["verdicts"], RUN.get("primary"), RUN["checks"]["failed"], s.plan, REGISTER)
        try:     # the primary analysis and the rule table approved with the plan, kept with the run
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
        ds.set(d); ds_dir.set(directory); ds_label.set(label); question.set(q); mode.set(m); dir_src.set(None); primary.set(None)
        base_plan.set(plan); available.set(avail); values.set(vals); values_src.set(vsrc); value_errors.set({})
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
            ui.p("One CSV file in the template layout. Column names are fixed; their order is free.", style="font-size:.88rem"),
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
        return ui.div(ui.span(class_="spin") if m.get("busy") else None, ui.tags.b(m["head"]),
                      ui.tags.ul(*[ui.tags.li(x) for x in m["items"][:30]]) if m["items"] else None,
                      class_="callout2 " + ("" if m.get("busy") else "bad"), style="margin-top:10px")

    def finish_upload(conv, direction: str, source: dict, file_name: str, answer: dict | None = None) -> bool:
        """Load a checked table with its direction; `source` says who set the direction (shown on the data card) and
        `answer` is the assistant's answer for this table, kept so that turning the direction back restores it."""
        try:
            conv.dataset["endpoint"]["direction"] = direction
            d = Path(tempfile.mkdtemp(prefix="studio-upload-"))
            _, warnings = ingest.write_dataset(conv, d)
            load_dataset(conv.dataset, d, file_name)
        except Exception as e:
            items = e.problems if isinstance(e, ingest.TableError) else [f"{type(e).__name__}: {e}"]
            upload_msg.set({"head": f"{file_name}: {len(items)} problem(s); nothing was loaded.", "items": items})
            return False
        ACTIVE.update(conv=conv, file=file_name, answer=answer)
        dir_src.set(source)
        ui.modal_remove()
        if warnings:
            ui.notification_show("Loaded with notes: " + "; ".join(warnings[:3]), duration=10)
        return True

    @reactive.effect
    @reactive.event(input.up_use)
    def _use_upload():
        if UPL.get("busy"):
            return
        f = input.up_file()
        if not f:
            upload_msg.set({"head": "Choose a CSV file first.", "items": []})
            return
        endpoint, name, choice = input.up_endpoint(), (input.up_name() or "").strip(), input.up_direction()
        if not name:
            upload_msg.set({"head": "Name the outcome first: what a 1 in the table, the measured value or the event is "
                                    "(for example ASAS20 response, serious adverse event, CDAI score, death).", "items": []})
            return
        try:   # check the whole table first; the direction is filled in below
            df = ingest.read_table(f[0]["datapath"])
            conv = ingest.dataset_from_table(
                df, endpoint=endpoint, name=name,
                direction=choice if choice in ingest.DIRECTIONS else "higher_is_better", dataset_id=ingest.slug(Path(f[0]["name"]).stem),
                randomized=input.up_randomized(), time_unit=input.up_unit() if endpoint == "survival" else None,
                time_breaks=ingest.parse_breaks(input.up_breaks()) if endpoint == "survival" else None,
                definitions_match=input.up_same(), filename=f[0]["name"])
        except Exception as e:
            items = e.problems if isinstance(e, ingest.TableError) else [f"{type(e).__name__}: {e}"]
            upload_msg.set({"head": f"{f[0]['name']}: {len(items)} problem(s); nothing was loaded.", "items": items})
            return
        if choice in ingest.DIRECTIONS:
            cancel_pending()
            finish_upload(conv, choice, {"by": "analyst"}, f[0]["name"])
            return
        rule = S.survival_direction_by_rule(name) if endpoint == "survival" else None
        if rule:          # a plainly adverse event: longer is better, no model call
            cancel_pending()
            finish_upload(conv, rule["direction"], rule, f[0]["name"], answer=rule)
            return
        # the assistant reads what the outcome is (never the results) and says which way is better
        fixed = {c.lower() for c in ingest.BASE + ("id", "n", "events", "mean", "sd", "outcome", "time", "event")}
        ctx = S.direction_context(endpoint=endpoint, outcome_name=name, disease=input.up_disease(), file_name=f[0]["name"],
                                  other_columns=[c for c in df.columns if str(c).strip().lower() not in fixed],
                                  time_unit=input.up_unit() if endpoint == "survival" else None)
        prov, mdl = provider(), model_name()
        with lock:
            UPL["token"] += 1
            tok = UPL["token"]
            UPL.update(busy=True, result=None, conv=conv, file=f[0]["name"], name=name, started=time.time(), provider=prov)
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
            ui.input_select("set_provider", "Assistant model", PROVIDERS, selected=provider()),
            ui.input_text("set_model", "Model name (optional)", value=model_name(), placeholder="the subscription's default"),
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
    @reactive.event(input.set_primary)
    def _set_primary():
        mid = input.set_primary()
        if mid in listed() and mid in selected() and mid not in ANCHORS:
            primary.set(mid)

    @reactive.effect
    def _primary_still_selected():
        """The primary analysis must stay one of the selected methods; deselecting it (or other data) clears it."""
        p = primary()
        if p is not None and (ds() is None or p not in selected() or p not in listed()):
            primary.set(None)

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
        return S.run_signature([m for m in listed() if m in selected()], values(), cutoff(), mode(), alpha()) + f"|primary={primary()}"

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
            sets = []
            for r in rows:
                if r["param"] == "engine":
                    continue
                tag = (" (your value)" if src == "yours" else " (prefilled example)") \
                    if src in ("yours", "example") and r["param"] in (values().get(mid) or {}) else \
                    ("" if r["source"] == "set in the plan" else f" ({r['source']})")
                sets.append(f"{r['param']} = {r['value']}{tag}")
            items.append(ui.tags.li(
                ui.span(class_="dot", style=f"background:{_color(mid)}"),
                ui.div(ui.div(ui.tags.b(S.method_name(mid, REGISTER)), ui.span(f"  {S.adjustment_label(mid, mode=mode(), dataset=ds())}", class_="src"),
                              ui.span("  benchmark", class_="src") if mid in ANCHORS else None),
                       ui.div("; ".join(sets) if sets else "no settings", class_="src", style="margin-top:2px"), style="min-width:0"),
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
        if primary() not in chosen:      # the conclusion follows a primary analysis fixed before the run
            ui.notification_show("Choose the primary analysis first: ☆ make primary on a selected method.", type="warning", duration=6)
            return
        try:   # draft the exact plan that will run, so the analyst approves what executes
            s = RunSession(d, REGISTER, dataset_dir=ds_dir(), out_root=STUDIO_RUNS, workers=4)
            s.compare_all(S.run_options(available(), chosen, values(), cutoff(), mode(), REGISTER, ds()))
            if s.error or s.state.get("status") != "needs_review":
                raise RuntimeError(s.error or f"the plan could not be prepared (status {s.state.get('status')})")
        except Exception as e:
            ui.notification_show(f"Plan not prepared: {e}", type="error", duration=12)
            return
        plan = s.plan
        prim_cfg = next((c for c in plan["configurations"] if c["method_id"] == primary()), None)
        if prim_cfg is None:
            ui.notification_show("The primary analysis is not in the drafted plan; choose it again.", type="error", duration=10)
            return
        PENDING.clear(); PENDING.update(session=s, sig=current_signature(), chosen=chosen, alpha=alpha(), values=dict(values()),
                                        values_src=dict(values_src()), primary=prim_cfg)
        ep = d["endpoint"]
        eq = next((r["quantity"] for r in plan.get("decision_rules", [])), None)
        prob = next((r["probability"] for r in plan.get("decision_rules", []) if r.get("probability") is not None), cutoff())
        dref = plan.get("dataset_ref") or {}
        secs = S.batch_seconds([c["method_id"] for c in plan["configurations"]], REGISTER, endpoint=_ep(), dataset=ds())
        remote = any(S.typical_runtime(c["method_id"], REGISTER, _ep(), ds())["remote"] for c in plan["configurations"])
        facts = [("Data", f"{d.get('title') or ds_label()} (fingerprint {str(dref.get('data_hash', ''))[7:19]})"),
                 ("Outcome", f"{ep.get('name', '')}: {ENDPOINT_WORDS.get(ep['type'], ep['type'])}, "
                             f"{'higher' if ep.get('direction', 'higher_is_better') == 'higher_is_better' else 'lower'} is better"
                             + {"assistant": " (worked out by the assistant; turn it round on the data card if it is wrong)",
                                "rule": " (set by rule: the event is adverse; turn it round on the data card if it is wrong)",
                                "analyst": " (chosen by you)"}.get((dir_src() or {}).get("by"), "")),
                 ("Effect", QUANTITY_LABELS.get(eq, eq or "")
                  + (f"; t* = {S.time_text(t_star_of(d, plan.get('estimand')))} {ep.get('time_unit') or 'time units'}, the same for every method"
                     + (" (PSKM's tau)" if any(c["method_id"] == "PSKM" for c in plan["configurations"]) else "")
                     if ep["type"] == "survival" else "")),
                 ("Covariates", ({"adjust": "adjusted methods only", "ignore": "unadjusted methods only", "both": "adjusted and unadjusted methods"}.get(mode(), "")
                                 + (f"; propensity score on {', '.join(question()['covariates'])} (main effects), fitted by "
                                    + S.ps_fit_words(c["method_id"] for c in plan["configurations"])
                                    if question() and mode() != "ignore" and S.ps_fit_words(c["method_id"] for c in plan["configurations"]) else "")) if question() else "none recorded in the data"),
                 ("Decision", f"Bayesian: P(benefit) > {prob:g}. Frequentist: one-sided p < {alpha():g}."),
                 ("Primary", SR.primary_label(prim_cfg["method_id"], prim_cfg.get("params"), REGISTER)
                  + "; every other method is a sensitivity analysis")]
        ui.modal_show(ui.modal(
            ui.tags.table(*[ui.tags.tr(ui.tags.td(k, class_="k"), ui.tags.td(v)) for k, v in facts], class_="spec"),
            ui.div("Conclusion rules, fixed with this plan", class_="kick", style="margin-top:14px"),
            ui.tags.table(*[ui.tags.tr(ui.tags.td(w), ui.tags.td(ui.tags.b(c))) for _, w, c in SR.RULE_TABLE],
                          class_="spec rules"),
            ui.div(f"{len(plan['configurations'])} analyses", class_="kick", style="margin-top:14px"),
            ui.tags.ul(*spec_rows(plan), class_="confirm-list"),
            ui.p(f"Usually about {secs} seconds; analyses run side by side" + (", and those marked 'cluster' run on Rockfish and may wait in its queue." if remote else "."),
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
                       alpha=PENDING.get("alpha"), values=PENDING.get("values"), values_src=PENDING.get("values_src"),
                       primary=PENDING["primary"]["config_id"],
                       rule=SR.rule_record(PENDING["primary"], s.plan, PENDING.get("alpha"), name, REGISTER))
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
                       "studio_rule.json is the primary analysis and the conclusion rules approved with the plan;\n"
                       "decision_log.json the decisions recorded after the run (append-only); method_appendix.docx an\n"
                       "editable method appendix (data, primary analysis and rules, methods and settings, checks, results,\n"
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
                "primary_and_rules": RUN.get("rule"), "conclusion_by_rule": (RUN.get("outcome") or {}).get("key"),
                "checks": [{k: c[k] for k in ("name", "status", "line", "items")} for c in (RUN.get("checks") or {}).get("checks", [])],
                "decisions": SR.load_decisions(STUDIO_RUNS / rec.run_id)}

    def appendix_bytes() -> bytes:
        from .studio_report import method_appendix
        rec = RUN["record"]
        return method_appendix(dataset=ds(), label=ds_label(), check=RUN.get("check") or check(), plan=RUN["plan"], rule=RUN.get("rule"),
                               outcome=RUN.get("outcome"), checks=(RUN.get("checks") or {}).get("checks", []), cards=RUN.get("cards") or [],
                               results=rec.results, decisions=SR.load_decisions(STUDIO_RUNS / rec.run_id), run_id=rec.run_id,
                               register=REGISTER, parameter_rows=_parameter_rows())

    def _parameter_rows() -> dict:
        try:
            return {e["config_id"]: [r for r in e["rows"] if r["param"] != "engine"] for e in parameter_guide(RUN["plan"], ds(), REGISTER)}
        except Exception:  # noqa: BLE001 - the appendix lists the methods without their settings table
            return {}

    # -------------------------------------------------------------------------------- assistant
    def rule_context() -> dict:
        """The primary analysis and the rule table's conclusion of the shown run, for the assistant and the explanation."""
        if not RUN.get("outcome") or not RUN.get("cards"):
            with reactive.isolate():
                p = primary()
            return {"primary_analysis": {"method": S.method_name(p, REGISTER), "status": "chosen for the next run, not run yet"}} if p else {}
        prim = next((c for c in RUN["cards"] if c["role"] == "Primary"), None)
        out = RUN["outcome"]
        return {"primary_analysis": {"method": prim["full_name"] if prim else None, "label": prim["name"] if prim else None,
                                     "config_id": RUN.get("primary"), "fixed": "before the run, with the plan"},
                "conclusion_by_rule": SR.headline(out, prim["name"] if prim else "—", [SR.CHECK_NAMES[k].lower() for k in out["failed_checks"]]),
                "rule_table": [{"when": w, "conclusion": c} for _, w, c in SR.RULE_TABLE],
                "checks": [{"name": c["name"], "status": c["status"], "detail": c["line"]} for c in RUN["checks"]["checks"]],
                "on_the_conclusion": ("The primary analysis was fixed before the run. State the conclusion exactly as "
                                      "conclusion_by_rule gives it, and describe every other borrowing method as a sensitivity "
                                      "analysis: one that meets the decision rule does not make the trial a success when the "
                                      "primary analysis does not.")}

    def assistant_box():
        if RUN.get("record") is None:
            return None
        return ExplanationToolbox(RUN["plan"], RUN["record"].results, ds(), REGISTER)

    def method_rows_for_assistant() -> list[dict]:
        sug = suggested()
        out = []
        for mid in list(ANCHORS) + listed():
            v = next(iter((values().get(mid) or {}).values()), None)
            g = S.plan_guide(mid, ds(), v) if mid not in ANCHORS else {}
            out.append({"method_id": mid, "name": S.method_name(mid, REGISTER), "how": S.method_how(mid),
                        "adjustment": S.adjustment_label(mid, mode=mode(), dataset=ds()), "benchmark": mid in ANCHORS,
                        "selected": mid in ANCHORS or mid in selected(), "suggested_because": sug.get(mid),
                        "analyst_sets": g.get("set"), "good_to_know": g.get("note"),
                        "caution": S.caution(mid, ds()), "typical_time": S.typical_runtime(mid, REGISTER, _ep(), ds())["label"]})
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
        for v in values().values():
            nums |= {float(x) for x in v.values() if isinstance(x, (int, float)) and not isinstance(x, bool)}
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
        base_ids = {r["config_id"] for r in (RUN.get("rows") or []) if not r.get("base_config_id")}
        verdict = {v["method_id"]: v for v in (RUN.get("verdicts") or []) if v["config_id"] in base_ids}
        mid_of = {r["config_id"]: r["method_id"] for r in (RUN.get("rows") or [])}
        caution_of = {mid_of.get(c) for c, v in ((RUN.get("checks") or {}).get("failed") or {}).items() if v}  # failed checks
        running = RUN.get("session") is not None and RUN["session"].busy
        ep = _ep()
        prim = primary()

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
            warn = ui.span("⚠", class_="mres warnmark", title="a check failed: see the checks above the results") if mid in caution_of else None
            if v["value"] is None:
                if (v.get("how") or "").startswith("no conclusion"):   # the engine marks the quantity not estimable
                    return ui.TagList(ui.span("no conclusion", class_="mres not", title=v["how"]), warn)
                return warn
            txt = f"P {v['value']:.3f}" if v["kind"] == "probability" else f"p {v['value']:.3f}"
            return ui.TagList(ui.span(txt, class_="mres " + ("meets" if v["meets"] else "not"),
                                      title="decision rule met" if v["meets"] else "decision rule not met"), warn)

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
            if on and not locked:       # the primary analysis can be chosen here too, on every page
                chips.insert(0, ui.tags.button("★ primary" if mid == prim else "☆ make primary",
                                               class_="chip prim-chip" + (" on" if mid == prim else ""),
                                               title="The conclusion follows the primary analysis; the others are sensitivity analyses",
                                               onclick=f"event.stopPropagation();{js('set_primary', mid)}"))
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
                live = S.value_meaning(mid, param, value, d)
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
                    delta_details(mid, d["endpoint"]["type"], S.value_hint(mid, param, d)) if param == "delta" else None,
                    class_="mval")
            return ui.TagList(head, extra)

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
                               onclick=js("run_click", time.time()), disabled=running or prim not in sel or None),
                ui.div(f"2 benchmarks + {n_run - len(ANCHORS)} selected · about {secs} s · you see the full plan first"
                       if prim in sel else "Choose the primary analysis first: ☆ make primary on a selected method.", class_="foot-note"),
                class_="ws-left-foot"),
            style="display:flex;flex-direction:column;height:100%")

    # -------------------------------------------------------------------------------- the decision record
    @render.ui
    def decision_card():
        """The last card of a finished run: the rule's conclusion, the conclusion adopted (another one is a deviation from
        the plan and needs a reason), how the sensitivity analyses are read, who records it. Saved entries are appended to
        decision_log.json in the run folder and never changed. Its own output, so typed text survives the results'
        re-renders (an explanation arriving, a poll)."""
        ver_dec(); ver_run()
        if view() != "compare" or ds() is None:
            return None
        rec = RUN.get("record")
        out = RUN.get("outcome")
        if rec is None or not out or (RUN.get("session") is not None and RUN["session"].busy):
            return None
        entries = SR.load_decisions(STUDIO_RUNS / rec.run_id)
        with reactive.isolate():
            who = analyst()
        draft = DRAFT.get(rec.run_id) or {}       # what was typed before leaving this page
        prim = next((c for c in RUN.get("cards") or [] if c["role"] == "Primary"), None)
        rows = [ui.tags.li(
            ui.div(ui.tags.b(e["adopted_conclusion"]["words"]),
                   ui.span(" · deviation from the plan", class_="dev") if e.get("deviation_from_plan") else None,
                   ui.span(f" · {e['recorder']} · {e['time'].replace('T', ' ')[:16]}", class_="src")),
            ui.div("Reason: " + e["reason"], class_="src") if e.get("reason") else None,
            ui.div("Sensitivity analyses: " + e["sensitivity_note"], class_="src") if e.get("sensitivity_note") else None)
            for e in entries]
        return ui.div(
            ui.div(ui.tags.h3("Decision record"), ui.span("saved entries are never changed; save a new one to revise", class_="sub"),
                   class_="card2-h"),
            ui.div(
                ui.p(ui.span("By the plan's rule: ", class_="src"), ui.tags.b(SR.CONCLUSIONS[out["key"]]),
                     f" (primary analysis {prim['name']})" if prim else None, style="margin:0 0 10px"),
                ui.layout_columns(
                    ui.input_select("dec_adopted", "Conclusion you adopt", dict(SR.CONCLUSIONS),
                                    selected=draft.get("adopted") if draft.get("adopted") in SR.CONCLUSIONS else out["key"]),
                    ui.input_text("dec_recorder", "Recorded by", value=draft.get("recorder", who), placeholder="your name"),
                    col_widths=(6, 6)),
                ui.input_text_area("dec_reason", "Reason (required when it differs from the rule: a deviation from the plan)", rows=2,
                                   width="100%", value=draft.get("reason", "")),
                ui.input_text_area("dec_sens", "How you read the sensitivity analyses (optional)", rows=2, width="100%",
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
        rec, out = RUN.get("record"), RUN.get("outcome")
        if rec is None or not out:
            return
        run_dir = STUDIO_RUNS / rec.run_id
        try:
            entry = SR.decision_entry(rule_key=out["key"], adopted_key=input.dec_adopted(), recorder=input.dec_recorder() or "",
                                      reason=input.dec_reason() or "", sensitivity_note=input.dec_sens() or "",
                                      snapshot=SR.results_digest(rec.results),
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
            ui.div(ui.span("Bayesian: success when P(benefit) >"),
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

        prim = primary()

        def item(m):
            g = S.plan_guide(m, d, next(iter((vals.get(m) or {}).values()), None))
            word = S.inference_word(m, _ep())
            on = m == prim
            return ui.tags.li(
                ui.div(ui.tags.button("★ Primary" if on else "Make primary", class_="prim" + (" on" if on else ""),
                                      onclick=js("set_primary", m), title="The conclusion follows the primary analysis"),
                       ui.tags.a(S.short_name(m, REGISTER), class_="mlink", title=S.method_name(m, REGISTER),
                                 onclick=js_view("open_method", m)),
                       ui.span(f" · {word}", style="color:var(--muted)") if word else None,
                       " — ", g["does"],
                       ui.span(g["set"], class_="chip", style="margin-left:6px") if g["set"] else None),
                ui.div(g["note"], style=muted) if g["note"] else None,
                style="margin:0 0 7px;line-height:1.4", class_="prim-on" if on else None)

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
            body.append(ui.p("No method selected: choose at least one; the primary analysis is one of them.", style=muted + ";margin-top:8px"))
        elif prim in chosen:
            body.insert(0, ui.p(ui.tags.b("Primary analysis: "), SR.primary_label(prim, vals.get(prim), REGISTER),
                                ". The conclusion follows it; the other methods are sensitivity analyses.", class_="prim-line"))
        else:
            body.insert(0, ui.p("Choose the primary analysis (Make primary): the conclusion will follow it, and the other "
                                "methods become sensitivity analyses.", class_="prim-line need"))
        fig, cap = data_figure()
        return ui.TagList(
            ui.div(ui.div(
                ui.div(ui.tags.h2(f"Your plan: {_plural(len(chosen), 'method', 'methods')} + 2 benchmarks"),
                       *body, style="min-width:0"),
                ui.div(ui.tags.button(f"Review and run {len(run_ids())} analyses", class_="btn2 primary",
                                      onclick=js("run_click", time.time()), disabled=None if prim in chosen else True,
                                      title=None if prim in chosen else "Choose the primary analysis first"),
                       ui.tags.button("Ask which methods suit these data", class_="btn2", onclick="studioAsk('Which methods suit the design of these data, and why?')"),
                       style="display:flex;flex-direction:column;gap:8px;margin-left:auto;flex:none"),
                class_="ready"), class_="card2"),
            ui.div(ui.div(ui.tags.h3("The data"), ui.span(cap, class_="sub"), class_="card2-h"),
                   ui.div(plot(fig, height=300), class_="card2-b"), class_="card2") if fig is not None else None)

    def progress_view(s):
        ex = s.exec_state or {}
        latest = ex.get("latest") or {}
        items = []
        for c in (s.plan or {}).get("configurations", []):
            st = latest.get(c["config_id"])
            mark = (ui.span(class_="spin") if st in ("SUBMITTING", "RUNNING") else
                    ui.span("✓", class_="okmark") if st == "DONE" else ui.span("✗", class_="failmark") if st == "FAILED" else ui.span("•", class_="waitmark"))
            words = {"SUBMITTING": "sent to the cluster", "RUNNING": "running", "DONE": "done", "FAILED": "failed"}.get(st, "waiting")
            items.append(ui.tags.li(mark, ui.span(S.method_name(c["method_id"], REGISTER)),
                                    ui.span(words + " · typically " + S.typical_runtime(c["method_id"], REGISTER, _ep(), ds())["label"], class_="st")))
        el = time.time() - (RUN.get("started") or time.time())
        return ui.div(ui.div(ui.tags.h3("Running"), ui.span(f"{el:.0f} s so far · approved by {analyst()} · you can keep reading other pages", class_="sub"),
                             class_="card2-h"),
                      ui.div(ui.tags.ul(*items, class_="prog"), class_="card2-b"), class_="card2")

    def comparison_view():
        """The results, led by the plan's own rule: the rule table's sentence for the primary analysis, one line on the
        sensitivity analyses, three tiles; the six checks; one row per analysis (click a row for how it was computed)."""
        rows = RUN["rows"]; plan = RUN["plan"]
        if not RUN.get("cards"):
            return ui.div("This run has no primary analysis; run it again from the plan.", class_="callout2 warn")
        cont = rows[0]["control_quantity"] in ("mean_control", "rmst_control") if rows else False
        eq = rows[0]["effect_quantity"] if rows else "risk_difference"
        rule = next((r for r in plan.get("decision_rules", []) if r.get("probability") is not None), None)
        cut = rule.get("probability") if rule else None
        level = S.frequentist_level(RUN.get("alpha"), cut)
        out, cards, chk = RUN["outcome"], RUN["cards"], RUN["checks"]
        prim = next((c for c in cards if c["role"] == "Primary"), None)
        label = prim["name"] if prim else "—"
        failed_names = [SR.CHECK_NAMES[k].lower() for k in out["failed_checks"]]
        row_of = {r["config_id"]: r for r in rows if not r.get("base_config_id")}

        def tile(c, title):
            if c is None:
                return None
            r = row_of.get(c["config_id"]) or {}
            pt, ci = _est(r.get("effect"), cont, signed=True) if c["point"] is not None else ("—", "")
            ev = (f"P {c['evidence']:.3f}" if c["evidence_kind"] == "probability" else
                  f"p {c['evidence']:.3f}" if c["evidence_kind"] == "p_value" else None)
            kind = "CrI" if c["interval_kind"] == "credible" else "CI"
            sub = " · ".join(x for x in ((f"95% {kind} {ci}" if ci else None), ev, c["tag"]) if x)
            tone = {"ok": "good", "warn": "warnt", "bad": "no"}.get(c["tone"], "plain")
            head, _, name = title.partition(" · ")
            return ui.div(ui.div(head, (" · ", ui.span(name, class_="keep-case")) if name else None, class_="l"),
                          ui.div(pt, class_="v"), ui.div(sub, class_="d"), class_="kpi2 " + tone)

        nb = next((c for c in cards if c["method_id"] == "NO_BORROW"), None)
        fp = next((c for c in cards if c["method_id"] == "FULL_POOL"), None)
        detail = SR._verdict_words(out.get("verdict"), cut, level)
        head = ui.div(
            ui.div(ui.div(ui.span("By the plan's rule", class_="kick"), class_="rule-kick"),
                   ui.div(SR.headline(out, label, failed_names), class_="big"),
                   ui.div((detail + ". ") if detail else "", SR.sensitivity_line(RUN["primary"], rows, RUN["verdicts"], chk["failed"], REGISTER),
                          class_="rule"),
                   ui.div(f"Treatment effect: {QUANTITY_LABELS.get(eq, 'effect')}", class_="rule"),
                   ui.div(tile(prim, f"Primary · {label}"), tile(nb, "No borrowing"), tile(fp, "Full pooling"), class_="kpis res"),
                   ui.div(f"Plan approved by {(plan.get('confirmation') or {}).get('confirmed_by', analyst())} · run {RUN['record'].run_id}",
                          class_="rule"),
                   style="min-width:0;flex:1"),
            ui.div(ui.tags.button("Explain the differences", class_="btn2 primary", onclick=js("explain_click", time.time()),
                                  disabled=(EXP.get("status") == "running") or None),
                   ui.download_button("dl_csv", "Results (CSV)", class_="btn2"),
                   ui.download_button("dl_zip", "Analysis package (ZIP)", class_="btn2"),
                   ui.download_button("dl_r", "R script", class_="btn2"), class_="act"),
            class_="headline")
        fig, cap = data_figure()
        return ui.TagList(
            ui.div(head, class_="card2 rule-" + out["key"]),
            checks_strip(chk),
            scorecard_card(cards, cont, eq),
            explanation_card(),
            ui.tags.details(ui.tags.summary("The data"), plot(fig, height=300), class_="card2 data-details") if fig is not None else None)

    STATUS_CLASS = {"Fail": "fail", "Attention": "attn", "Info": "info", "Not run": "nr", "Not applicable": "na", "Pass": "pass"}

    def checks_strip(chk: dict):
        """Six named checks: the ones that need a look first, the passed ones counted; click for the details."""
        checks = chk["checks"]
        mid_of = {c["config_id"]: c["method_id"] for c in RUN.get("cards") or []}
        quiet = ("Pass", "Not applicable")
        shown = [c for c in checks if c["status"] not in quiet]
        passed = [c for c in checks if c["status"] == "Pass"]
        na = [c for c in checks if c["status"] == "Not applicable"]
        chips = [ui.span(ui.span(c["status"], class_="st"), c["name"], class_="ck " + STATUS_CLASS[c["status"]]) for c in shown]
        if passed or na:
            words = " · ".join(x for x in ((f"{len(passed)} passed" if passed else None), (f"{len(na)} not applicable" if na else None)) if x)
            chips.append(ui.span(words, class_="ck " + ("pass" if passed else "na"), title=", ".join(c["name"] for c in passed + na)))

        def links(c):
            if c.get("link") == "data":
                return ui.tags.button("See the data check →", class_="linkbtn", onclick=js_view("open_data", time.time()))
            concerned = [cfg for cfg, ks in list((chk.get("failed") or {}).items()) + list((chk.get("attention") or {}).items())
                         if c["key"] in ks]
            return ui.TagList(*[ui.tags.button(f"{S.short_name(mid_of.get(cfg, cfg), REGISTER)} row →", class_="linkbtn",
                                               onclick=f"studioOpenRow({json.dumps(cfg)})") for cfg in dict.fromkeys(concerned)])

        def more(c):
            extra = [x for x in c["items"] if x not in c["line"]]
            return ui.tags.ul(*[ui.tags.li(x) for x in extra], class_="ck-items") if extra else None

        items = [ui.tags.li(
            ui.span(c["status"], class_="ck " + STATUS_CLASS[c["status"]]),
            ui.div(ui.tags.b(c["name"]), ui.div(c["line"], class_="ck-line"), more(c),
                   ui.div(links(c), class_="ck-links"), style="min-width:0"))
            for c in checks]
        return ui.tags.details(
            ui.tags.summary(ui.span("Checks", class_="ck-title"), ui.div(*chips, class_="ck-row"), ui.span("details ▾", class_="ck-more")),
            ui.tags.ul(*items, class_="ck-list"), class_="card2 checks", id="checks")

    def scorecard_card(cards: list[dict], cont: bool, eq: str):
        """One row per analysis on a shared axis; a row opens to show how it was computed."""
        lo, hi = SR.axis_range(cards)
        span = (hi - lo) or 1.0

        def pos(x):
            return f"{100 * (x - lo) / span:.2f}%"

        rows = RUN["rows"]
        unit = prior_ess_unit(rows)
        d = _decimals(max(((c["upper"] - c["lower"]) for c in cards if c["upper"] is not None and c["lower"] is not None), default=0)) \
            if cont else 3
        out = []
        for c in cards:
            if c["point"] is not None:
                filled = bool(c["meets"])
                bar = ui.div(ui.div(class_="zero", style=f"left:{pos(0.0)}"),
                             ui.div(class_="ci", style=f"left:{pos(c['lower'])};width:calc({pos(c['upper'])} - {pos(c['lower'])})"),
                             ui.div(class_="pt" + (" met" if filled else ""), style=f"left:{pos(c['point'])}"), class_="ibar")
                est = ui.div(f"{c['point']:+.{d}f}", ui.span(f"{c['lower']:+.{d}f} to {c['upper']:+.{d}f}", class_="src"), class_="sc-est")
            else:
                bar = ui.div(c.get("error") or "no result", class_="src sc-err")
                est = ui.div("—", class_="sc-est")
            ev = (f"P {c['evidence']:.3f}" if c["evidence_kind"] == "probability" else
                  f"p {c['evidence']:.3f}" if c["evidence_kind"] == "p_value" else "—")
            if c["ess"] is not None and c["ess_full"]:
                frac = max(0.0, min(1.0, c["ess"] / c["ess_full"]))
                ess = ui.div(ui.div(ui.div(class_="fill", style=f"width:{100 * frac:.1f}%"), class_="essbar"),
                             ui.span(f"{c['ess']:.0f}", class_="essn"), class_="sc-ess", title=f"prior ESS {c['ess']:.0f} of {c['ess_full']:.0f} ({unit}) with full pooling")
            else:
                ess = ui.div("—", class_="sc-ess src", title="frequentist: no prior" if S.inference_word(c["method_id"], _ep()) == "Frequentist" else None)
            summary = ui.tags.summary(
                ui.span(c["role"], class_="role " + c["role"].lower()),
                ui.span(ui.span(class_="dot", style=f"background:{_color(c['method_id'])}"), c["name"],
                        ui.span(" ⚠", class_="warnmark", title="failed check: " + ", ".join(SR.CHECK_NAMES[k] for k in c["warn"]))
                        if c["warn"] else None, class_="sc-name", title=c["full_name"]),
                bar, est, ui.span(ev, class_="sc-ev"), ui.span(c["tag"], class_="chip sc-tag " + c["tone"]), ess,
                class_="sc-grid")
            out.append(ui.tags.details(summary, row_expansion(c), class_="sc-row", id=f"sc-{c['config_id']}"))
        zero_at = (0.0 - lo) / span
        axis = ui.div(ui.span(""), ui.span(""), ui.div(ui.span(f"{lo:+.{d}f}", style="left:0"),
                                                      ui.span("0", style=f"left:{pos(0.0)}", class_="z") if 0.14 < zero_at < 0.86 else None,
                                                      ui.span(f"{hi:+.{d}f}", style="left:100%"), class_="axis"),
                      ui.span(QUANTITY_LABELS.get(eq, eq).split(" (")[0], class_="src"), ui.span("P(benefit) / p", class_="src"),
                      ui.span("Rule", class_="src"), ui.span(f"Prior ESS ({unit})", class_="src"), class_="sc-grid sc-head")
        return ui.div(ui.div(ui.tags.h3("Analyses"),
                             ui.span(f"filled dot = rule met · ⚠ = a check failed · {direction_words()} · click a row for how it was computed",
                                     class_="sub"), class_="card2-h"),
                      ui.div(axis, *out, ui.div(S.external_words(prior_ess_note(rows)), class_="note"), class_="card2-b scorecard"), class_="card2")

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
                evl, ev, evd = "Posterior P(benefit)", f"{v['value']:.3f}", f"rule: above {cut:g}"
            elif v and v.get("kind") == "p_value":
                level = S.frequentist_level(RUN.get("alpha"), cut)     # the level the verdict used, not 1 - cut
                evl, ev, evd = "One-sided p (frequentist)", f"{v['value']:.3f}", f"rule: below {level:.3g}; {v.get('how')}"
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
        plan = RUN["plan"] if ran else base_plan()
        try:
            entry = next((e for e in guide_with_required(plan, d) if e["method_id"] == mid), None)
        except Exception:
            entry = None
        choice = values().get(mid) or {}
        src = values_src().get(mid)
        used_src = (RUN.get("values_src") or {}).get(mid) if ran else None
        main, more = [], []
        for r in (entry or {}).get("rows", []):
            if r["param"] == "engine":
                more.append(r); continue
            (main if r["param"] in choice or r["param"] in MAIN_PARAMS.get(mid, ()) else more).append(r)

        def tr(r):
            used_words = (("your value" if used_src == "yours" else "prefilled example")
                          if r["param"] in choice and used_src in ("yours", "example") else r["source"])
            used = ui.TagList(ui.span(r["value"]), ui.div(used_words, class_="src")) if ran else ui.span("not run yet", class_="src")
            if r["param"] in choice:
                cur = choice[r["param"]]     # None: not set, the method's default applies
                shown = S.time_text(cur) if isinstance(cur, (int, float)) and not isinstance(cur, bool) else ""   # in full: re-saving never rounds it
                nxt = ui.div(ui.div(ui.tags.input(type="number", step="any", value=shown,
                                                  onchange=f"studioSend('set_value', {{mid: {json.dumps(mid)}, param: {json.dumps(r['param'])}, value: this.valueAsNumber}})"),
                                    historical_mean_button(mid, r["param"], d), class_="inline-edit"),
                             ui.div(S.value_meaning(mid, r["param"], cur, d) or "", class_="src"),
                             ui.div(S.value_source_note(src, mid, d["endpoint"]["type"]), class_="src"))
            else:
                nxt = ui.span("same", class_="src")
            return ui.tags.tr(ui.tags.td(r["param"], class_="p"), ui.tags.td(used), ui.tags.td(nxt),
                              ui.tags.td(S.external_words(r["default"]), class_="e"), ui.tags.td(S.external_words(r["effect"]), class_="e"))

        head = ui.tags.thead(ui.tags.tr(ui.tags.th("Setting"), ui.tags.th("Used in this run"), ui.tags.th("Next run"),
                                        ui.tags.th("Default"), ui.tags.th("What it does")))
        tech = (entry or {}).get("technical") or []
        body = []
        if main:
            body.append(ui.tags.table(head, ui.tags.tbody(*[tr(r) for r in main]), class_="t2 ptable"))
        if more:
            body.append(ui.tags.details(ui.tags.summary(f"More settings ({len(more)})"),
                                        ui.tags.table(head, ui.tags.tbody(*[tr(r) for r in more]), class_="t2 ptable"), class_="more"))
        if not body:
            body.append(ui.p("No settings: this method has nothing to tune.", style="color:var(--muted);font-size:.86rem;margin:0"))
        if tech:
            body.append(ui.div("Sampling and accuracy settings (" + ", ".join(tech) + ") change precision and run time, not the model.", class_="note"))
        if mid in ("SAM", "PS_SAM"):
            body.append(delta_details(mid, d["endpoint"]["type"], S.value_hint(mid, "delta", d)))
        changed = RUN.get("sig") is not None and current_signature() != RUN.get("sig") and mid in selected()
        if changed:
            body.append(ui.div(ui.tags.button("Review and run again with these settings", class_="btn2 primary", onclick=js("run_click", time.time())),
                               style="margin-top:12px"))
        sub = "the value in the box is the one you set; the other settings show what the plan uses" if choice else None
        return ui.div(ui.div(ui.tags.h3("Settings"), ui.span(sub, class_="sub") if sub else None, class_="card2-h"),
                      ui.div(*body, class_="card2-b"), class_="card2")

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
