"""Shiny for Python dashboard: data → methods → plan (agent or example) → confirm → results → export.
Layout and components come from theme.py; figures from views.py; all statistics from the R engines via the orchestrator."""
from __future__ import annotations

import asyncio
import io
import json
import os
from pathlib import Path

import pandas as pd
from shiny import App, reactive, render, req, ui
from shinywidgets import output_widget, render_plotly

from .. import EXAMPLES_DIR, RUNS_DIR, REPO_ROOT
from ..agent.backends import make_backend
from ..agent.orchestrator import PlanningSession
from ..plans import example_plan
from ..register import MethodRegister
from ..schemas import SchemaError, check_dataset
from .theme import CSS, FONTS, METHOD_COLORS, callout, empty, kpi, make_theme, page_head, pill, role_pill, status_pill, stepper, table, timeline
from .views import dataset_tables, forest_fig, plan_tables, rates_fig, reproduce_r_script, results_display, results_table, weights_fig

try:
    from dotenv import load_dotenv
    load_dotenv(REPO_ROOT / '.env')
except Exception:
    pass
REGISTER = MethodRegister()
DATASETS = {p.stem: p for p in sorted((EXAMPLES_DIR / "datasets").glob("*.json"))}
BACKENDS = {"claude": "Claude Agent SDK (developer login)", "gemini": "Gemini (GEMINI_API_KEY)"}
THEME = make_theme()


def _card(title, *body, **kw):
    return ui.card(ui.card_header(title), *body, **kw)


app_ui = ui.page_navbar(
    ui.nav_panel("Data",
        ui.layout_sidebar(
            ui.sidebar(ui.input_select("dataset", "Example dataset", choices=list(DATASETS)),
                       ui.input_file("upload", "Or upload a dataset JSON", accept=[".json"]),
                       ui.p("One binary endpoint, two current arms, historical control counts; participant-level files enable the propensity-score route.", class_="meta"), width=320),
            ui.output_ui("ds_head"), ui.output_ui("ds_kpis"),
            ui.layout_columns(_card("Observed response rates with 95% Wilson intervals", output_widget("rates_plot")),
                              _card("Historical control studies", ui.output_ui("ds_hist_tbl")), col_widths=(7, 5)),
            ui.layout_columns(_card("Validation", ui.output_ui("ds_validation")), _card("Which methods this dataset supports", ui.output_ui("ds_compat")), col_widths=(5, 7)),
        )),
    ui.nav_panel("Methods",
        ui.layout_sidebar(
            ui.sidebar(ui.input_select("method_doc", "Method documentation", choices=REGISTER.ids()),
                       ui.input_select("status_filter", "Show in the catalogue", choices={"all": "all 20 entries", "ready": "ready only", "pending": "not yet executable"}),
                       ui.p("Statuses change only with validation evidence; only ready methods are in the executable set.", class_="meta"), width=300),
            ui.output_ui("methods_head"), ui.output_ui("method_detail"), ui.output_ui("method_grid"),
        )),
    ui.nav_panel("Plan",
        ui.layout_sidebar(
            ui.sidebar(ui.input_select("backend", "Planning agent", choices=BACKENDS, selected=os.environ.get("DYNBORROW_BACKEND") or ("gemini" if os.environ.get("GEMINI_API_KEY") else "claude")),
                       ui.p(("Gemini key found in .env" if os.environ.get("GEMINI_API_KEY") else "No GEMINI_API_KEY in .env — Gemini will refuse") + "; Claude uses the developer login of the claude CLI.", class_="meta"),
                       ui.input_text_area("request", "Analyst request", rows=7, value="Compare no borrowing, full pooling, a fixed power prior with a0 = 0.5, and a robust MAP prior with a 20% robust weight for the control response rate and the risk difference. 95% credible intervals."),
                       ui.input_action_button("draft", "Draft plan with the agent", class_="btn-primary"),
                       ui.input_action_button("example_plan", "Use the example plan (no agent)", class_="btn-outline-secondary"),
                       ui.hr(), ui.input_text_area("correction", "Correction for the agent (optional)", rows=3), ui.input_action_button("revise", "Revise plan", class_="btn-outline-primary"),
                       ui.hr(), ui.input_text("analyst", "Your name (confirmation record)", value=""),
                       ui.input_action_button("confirm_run", "Confirm plan and run engines", class_="btn-success"), width=380),
            ui.output_ui("plan_head"), ui.output_ui("plan_steps"),
            ui.layout_columns(_card("Plan preview — nothing runs before confirmation", ui.output_ui("plan_status"), ui.output_ui("plan_configs")),
                              _card("Agent trace", ui.output_ui("trace_view")), col_widths=(8, 4)),
            ui.output_ui("plan_lists"),
            ui.accordion(ui.accordion_panel("Plan JSON (what the gates and engines read)", ui.output_code("plan_json")), open=False),
        )),
    ui.nav_panel("Results",
        ui.output_ui("results_head"), ui.output_ui("run_header"),
        _card("Explanation — written by the agent after the run; every number it quotes is checked against the results",
              ui.input_action_button("explain_btn", "Explain results", class_="btn-outline-primary btn-sm", style="width:max-content"), ui.output_ui("explanation_view")),
        ui.layout_columns(_card("Risk difference (treatment − control)", output_widget("rd_plot")), _card("Control response rate", output_widget("pc_plot")), col_widths=(6, 6)),
        _card("Borrowing weights", output_widget("w_plot")),
        _card("Aligned estimates — interval types, weight and ESS definitions are labelled, never pooled", ui.output_data_frame("results_grid")),
        ui.accordion(ui.accordion_panel("Provenance (package versions, seeds, hashes, execution site)", ui.output_code("provenance")), open=False)),
    ui.nav_panel("Export",
        ui.output_ui("export_head"),
        _card("Reproducible exports", ui.output_ui("export_body"),
              ui.div(ui.download_button("dl_results_json", "results.json"), ui.download_button("dl_results_csv", "results.csv"),
                     ui.download_button("dl_plan", "plan.json"), ui.download_button("dl_record", "run_record.json"), ui.download_button("dl_r", "reproduce.R"), class_="chips"))),
    title=ui.span(ui.span(class_="brand-mark"), "Dynamic Borrowing Dashboard"), id="nav", fillable=False, theme=THEME,
    header=ui.head_content(FONTS, ui.tags.style(CSS)),
)


class _NullBackend:
    """Placeholder backend for sessions created from the example plan (no LLM calls)."""
    name = "none"; model = "deterministic example"

    def run(self, *a, **k):
        raise RuntimeError("no LLM backend configured for this session")


def _fmt(x, d=4):
    return "—" if x is None else f"{x:.{d}f}"


def fmt_params(p: dict) -> str:
    """Compact one-line rendering of a configuration's parameters: a0: 0.5 · tau_prior: HalfNormal(scale=0.5) · robust_weight: 0.2"""
    if not p:
        return "defaults"
    parts = []
    for k, v in p.items():
        if isinstance(v, dict) and "dist" in v:
            parts.append(f"{k}: {v['dist']}(" + ", ".join(f"{a}={b}" for a, b in v.items() if a != "dist") + ")")
        elif isinstance(v, dict):
            parts.append(f"{k}: {{" + ", ".join(f"{a}={b}" for a, b in v.items()) + "}")
        else:
            parts.append(f"{k}: {v}")
    return " · ".join(parts)


def server(input, output, session):
    dataset = reactive.Value(None)
    dataset_dir = reactive.Value(None)
    plan_session = reactive.Value(None)
    tick = reactive.Value(0)   # bumped whenever the PlanningSession mutates
    busy = reactive.Value("")
    record_rv = reactive.Value(None)   # the finished run record; set once per run so plots and grids do not re-render on every tick

    def bump():
        with reactive.isolate():
            tick.set(tick() + 1)

    @reactive.effect
    def _load_dataset():
        f = input.upload()
        if f:
            p = Path(f[0]["datapath"])
            dataset.set(json.loads(p.read_text())); dataset_dir.set(p.parent)
        else:
            p = DATASETS[input.dataset()]
            dataset.set(json.loads(p.read_text())); dataset_dir.set(p.parent)
        plan_session.set(None); record_rv.set(None); bump()

    # ---- Data ------------------------------------------------------------------------------------------------
    def _validation():
        ds = req(dataset())
        try:
            return check_dataset(ds, dataset_dir()), None
        except SchemaError as e:
            return [], str(e)

    @render.ui
    def ds_head():
        ds = req(dataset()); warns, err = _validation()
        chips = [pill("invalid", "bad", dot=True) if err else pill("valid", "ok", dot=True),
                 pill(f"{ds['endpoint']['type']} endpoint · {ds['endpoint']['name']}", "info"),
                 pill(f"{ds['design']['arms']} arms · {'randomized' if ds['design']['randomized'] else 'non-randomized'}", "muted"),
                 pill("participant-level data" if ds.get("participant_level") else "aggregate counts only", "muted"),
                 pill(f"source: {ds['provenance']['source']}", "muted")]
        return page_head("Dataset", ds.get("title", ds["dataset_id"]), ds.get("description") or f"dataset id {ds['dataset_id']}", *chips)

    @render.ui
    def ds_kpis():
        ds = req(dataset()); cur = ds["current"]; hist = ds.get("historical", [])
        pt, pc = cur["treatment"], cur["control"]
        n0 = sum(h["n"] for h in hist); x0 = sum(h["x"] for h in hist)
        gap = (x0 / n0 - pc["x"] / pc["n"]) if n0 else None
        gap_tone = "ok" if gap is not None and abs(gap) < 0.05 else ("warn" if gap is not None and abs(gap) < 0.15 else "accent2")
        return ui.layout_columns(
            kpi("Current treatment", f"{pt['x']} / {pt['n']}", f"rate {pt['x']/pt['n']:.3f}", "accent"),
            kpi("Current control", f"{pc['x']} / {pc['n']}", f"rate {pc['x']/pc['n']:.3f}", "ink"),
            kpi("Historical controls", f"{x0} / {n0}" if n0 else "none", f"{len(hist)} stud{'y' if len(hist)==1 else 'ies'}; pooled rate {x0/n0:.3f}" if n0 else "no borrowing possible", "warn" if n0 else "accent2"),
            kpi("History minus current control", f"{gap:+.3f}" if gap is not None else "—", "observed gap in response rate; large gaps mean prior-data conflict" if gap is not None else "", gap_tone),
            col_widths=(3, 3, 3, 3))

    @render_plotly
    def rates_plot():
        return rates_fig(req(dataset()))

    @render.ui
    def ds_hist_tbl():
        _, hist = dataset_tables(req(dataset()))
        if hist.empty:
            return empty("No historical studies", "Only the no-borrowing analysis is available for this dataset.")
        rows = [[ui.span(r["study"], class_="mono"), str(r["n"]), str(r["responders"]), f"{r['rate']:.3f}",
                 pill("endpoint matches", "ok") if r["endpoint match"] else pill("endpoint match unknown", "warn")] for r in hist.to_dict("records")]
        return table(rows, ["study", "n", "responders", "rate", "endpoint"], ["", "num", "num", "num", ""])

    @render.ui
    def ds_validation():
        warns, err = _validation()
        if err:
            return callout(ui.p(ui.tags.b("Dataset is invalid.")), ui.pre(err, class_="small"), kind="bad")
        items = [ui.tags.li(w) for w in warns]
        return ui.div(callout(ui.p(ui.tags.b("Schema and semantic checks passed.")), kind="ok"),
                      (ui.div(ui.h6("Warnings", class_="small muted", style="margin-top:.8rem;text-transform:uppercase;letter-spacing:.08em;font-size:.7rem"), ui.tags.ul(*items, class_="small")) if items else ui.p("No warnings.", class_="meta", style="margin-top:.6rem")))

    @render.ui
    def ds_compat():
        rows = REGISTER.compatibility(req(dataset()))
        body = [[ui.span(r["method_id"], class_="mono"), status_pill(r["status"]), pill("compatible", "ok") if r["compatible"] else pill("not available", "muted"),
                 ui.span((lambda t: t if len(t) <= 110 else t[:107] + "…")("; ".join(r["reasons"])) or "—", class_="small muted", title="; ".join(r["reasons"]) or None)] for r in rows]
        return table(body, ["method", "status", "this dataset", "reasons"])

    # ---- Methods ---------------------------------------------------------------------------------------------
    @render.ui
    def methods_head():
        t = REGISTER.table(); n_ready = sum(r["status"] == "ready" for r in t)
        return page_head("Method register", f"{len(t)} formulations, {n_ready} executable",
                         "One entry per formulation: what sets the borrowing, how the weight and the effective sample size are defined, and which evidence stands behind the status.",
                         pill(f"register {REGISTER.version}", "ink"), pill(f"updated {REGISTER.updated}", "muted"))

    def _list(items, cls="small"):
        return ui.tags.ul(*[ui.tags.li(str(i)) for i in items], class_=cls) if items else ui.p("—", class_="meta")

    @render.ui
    def method_detail():
        d = REGISTER.get(input.method_doc()).doc()
        props = (d.get("params_schema") or {}).get("properties") or {}
        prow = [[ui.span(k, class_="mono"), ui.span(json.dumps(v.get("default")) if "default" in v else ("required" if k in ((d.get("params_schema") or {}).get("required") or []) else "—"), class_="mono"),
                 ui.span(v.get("description") or (f"enum {v['enum']}" if "enum" in v else v.get("type", "")), class_="small muted")] for k, v in props.items()]
        engines = [pill(f"{e.get('name')} · {e.get('package')} · {e.get('site', 'local')}", "info") for e in d.get("engines", [])]
        head = ui.div(ui.div(ui.span(d["method_id"], class_="mono muted"), " ", status_pill(d["status"]), " ", pill(d["family"].replace("_", " "), "muted"), " ", pill(f"v{d['version']}" + (f" · review row {d['review_row']}" if d.get('review_row') else ""), "muted"), class_="chips", style="margin:0 0 .4rem"),
                      ui.h4(d["name"], style="font-family:var(--serif);font-weight:600;margin:0 0 .6rem"), ui.p(d.get("model", ""), class_="small", style="max-width:95ch"))
        left = ui.div(ui.h6("Parameters and defaults"), (table(prow, ["parameter", "default", "meaning"]) if prow else ui.p("no parameters", class_="meta")),
                      ui.h6("Weight reported as"), ui.p(d.get("weight_definition", "—"), class_="small"), ui.h6("ESS reported as"), ui.p(d.get("ess_definition", "—"), class_="small"),
                      ui.h6("Engines"), ui.div(*engines, class_="chips"), class_="doc-section")
        right = ui.div(ui.h6("Validation evidence"), _list(d.get("validation_evidence", [])), ui.h6("Assumptions"), _list(d.get("assumptions", [])),
                       ui.h6("Support boundaries"), _list(d.get("support_boundaries", [])), ui.h6("References"), _list(d.get("references", [])), class_="doc-section")
        return ui.card(ui.card_header("Documentation"), head, ui.layout_columns(left, right, col_widths=(6, 6)))

    @render.ui
    def method_grid():
        f = input.status_filter(); ds = dataset()
        compat = {r["method_id"]: r for r in REGISTER.compatibility(ds)} if ds else {}
        cards = []
        for r in REGISTER.table():
            if f == "ready" and r["status"] != "ready" or f == "pending" and r["status"] == "ready":
                continue
            d = REGISTER.get(r["method_id"]).doc(); c = compat.get(r["method_id"])
            chips = [status_pill(r["status"]), pill(r["family"].replace("_", " "), "muted")]
            if c is not None and r["status"] == "ready":
                chips.append(pill("compatible with this dataset", "ok") if c["compatible"] else pill("not for this dataset", "warn"))
            cards.append(ui.card(ui.div(ui.span(r["method_id"], class_="mid"), ui.h5(r["name"]), ui.div(*chips, class_="chips", style="margin:0 0 .5rem"),
                                        ui.p(ui.tags.b("weight"), (d.get("weight_definition") or "—").split(" (")[0], class_="def"),
                                        ui.p(ui.tags.b("ESS"), (d.get("ess_definition") or "—").split(" (")[0], class_="def"),
                                        (ui.p(d.get("reason"), class_="meta") if d.get("reason") else None)), class_="method-card"))
        return ui.layout_columns(*cards, col_widths=4) if cards else empty("Nothing matches the filter")

    # ---- Plan ------------------------------------------------------------------------------------------------
    async def _run_agent(fn, label):
        busy.set(label); bump()
        try:
            with ui.Progress(min=0, max=1) as p:
                p.set(0.2, message=label, detail="the agent is reading the dataset and the register…")
                res = await asyncio.to_thread(fn)
                p.set(1.0)
            if res.accepted:
                ui.notification_show(res.summary(), duration=8)
            else:
                ui.notification_show(f"No plan submitted: {res.trace.error or 'agent stopped before submit_plan'}", type="error", duration=12)
        finally:
            busy.set(""); bump()

    @reactive.effect
    @reactive.event(input.draft)
    async def _draft():
        ds = req(dataset())
        s = PlanningSession(ds, make_backend(input.backend()), REGISTER, dataset_dir=dataset_dir())
        plan_session.set(s); record_rv.set(None)
        await _run_agent(lambda: s.draft(input.request()), "Drafting plan")

    @reactive.effect
    @reactive.event(input.example_plan)
    def _example_plan():
        ds = req(dataset())
        s = PlanningSession(ds, _NullBackend(), REGISTER, dataset_dir=dataset_dir())
        s.plan = example_plan(ds, clinical_margin=0.15, dataset_dir=dataset_dir())
        plan_session.set(s); record_rv.set(None); bump()
        ui.notification_show("Example plan loaded (deterministic, no agent). Review it, then confirm to run.", duration=6)

    @reactive.effect
    @reactive.event(input.revise)
    async def _revise():
        s = req(plan_session()); req(s.plan); req(input.correction().strip())
        await _run_agent(lambda: s.revise(input.correction()), "Revising plan")

    @reactive.effect
    @reactive.event(input.confirm_run)
    async def _confirm_run():
        s = req(plan_session()); req(s.plan)
        issues = s.blocking_issues()
        if issues:
            ui.notification_show("Cannot run: " + "; ".join(issues), type="error", duration=12); return
        try:
            s.confirm(input.analyst() or "analyst")
            s.execute_async(out_root=RUNS_DIR, workers=4)
            busy.set("Running engines"); bump()
            ui.notification_show("Plan confirmed. Engines are running (remote configurations queue on Rockfish); this page refreshes every 5 s.", duration=6)
        except Exception as e:
            ui.notification_show(f"Execution refused or failed: {e}", type="error", duration=15)
            busy.set(""); bump()

    seen = {"exec": None, "explain": None}   # last state reported by the two pollers (so a finished run is announced exactly once)

    @reactive.effect
    def _poll_execution():
        # Depends on tick(): the run is started by _confirm_run (which bumps), so this effect must wake up on bumps and not
        # only on a new session; while the background thread runs it re-schedules itself every 5 s and bumps the views.
        tick(); s = plan_session()
        st = getattr(s, "exec_state", None) if s else None
        if st is None:
            return
        if st["status"] == "running":
            seen["exec"] = "running"
            reactive.invalidate_later(5)
            bump()
        elif seen["exec"] == "running":
            seen["exec"] = st["status"]
            busy.set("")
            if st["status"] == "done" and s.record:
                record_rv.set(s.record)
            bump()
            if st["status"] == "done" and s.record:
                rec = s.record
                ui.notification_show(f"run {rec.run_id}: {sum(r['status']=='ok' for r in rec.results)}/{len(rec.results)} configurations ok", duration=8)
            else:
                ui.notification_show(f"Execution failed: {st.get('error')}", type="error", duration=15)

    @reactive.effect
    @reactive.event(input.explain_btn)
    async def _explain():
        s = req(plan_session()); req(s.record)
        try:
            if isinstance(s.backend, _NullBackend):          # example plan: no agent was involved; use the backend chosen in the sidebar
                s.backend = make_backend(input.backend())
            s.explain_async()
            busy.set("Explaining results"); bump()
            ui.notification_show("The agent is reading the results; the explanation appears below in about a minute.", duration=6)
        except Exception as e:
            ui.notification_show(f"Explanation not started: {e}", type="error", duration=12)

    @reactive.effect
    def _poll_explain():
        tick(); s = plan_session()
        st = getattr(s, "explain_state", None) if s else None
        if st is None:
            return
        if st["status"] == "running":
            seen["explain"] = "running"
            reactive.invalidate_later(5)
            bump()
        elif seen["explain"] == "running":
            seen["explain"] = st["status"]
            busy.set(""); bump()
            if st["status"] != "done":
                ui.notification_show(f"Explanation failed: {st.get('error')}", type="error", duration=15)

    def _phase(s):
        """draft | confirmed | running | done | failed | none"""
        if not s or not s.plan:
            return "none"
        st = getattr(s, "exec_state", None)
        if st and st["status"] == "running":
            return "running"
        if st and st["status"] == "failed":
            return "failed"
        if s.record:
            return "done"
        return "confirmed" if s.plan.get("status") == "confirmed" else "draft"

    @render.ui
    def plan_head():
        tick(); s = plan_session(); ds = dataset()
        chips = [pill(f"dataset {ds['dataset_id']}", "muted")] if ds else []
        if s and s.plan:
            chips += [pill(f"plan {s.plan['plan_id']}", "ink"), pill(f"{len(s.plan['configurations'])} configurations", "info"),
                      pill(f"{s.plan['agent']['backend']} / {s.plan['agent']['model']}", "muted")]
        return page_head("Analysis plan", "From request to confirmed plan", "The agent proposes; the gates check; you confirm. Nothing runs before confirmation, and what runs is compared with what was confirmed.", *chips)

    @render.ui
    def plan_steps():
        tick(); s = plan_session(); ph = _phase(s); exp = getattr(s, "explanation", None) if s else None
        order = ["draft", "confirmed", "running", "done"]
        def st(step):
            idx = order.index(step); cur = order.index(ph) if ph in order else (-1 if ph == "none" else 3)
            if ph == "failed" and step == "running": return "bad"
            if ph == "none": return "active" if step == "draft" else "todo"
            return "done" if idx < cur or (idx == cur and ph == "done") else ("active" if idx == cur else "todo")
        steps = [("Plan drafted", st("draft")), ("Confirmed by the analyst", st("confirmed")), ("Engines running", st("running")), ("Results in", st("done")),
                 ("Explained and checked", "done" if exp and exp.text else ("active" if ph == "done" else "todo"))]
        return ui.div(stepper(steps), style="margin:-.25rem 0 1rem")

    @render.ui
    def plan_status():
        tick(); s = plan_session()
        st = getattr(s, "exec_state", None) if s else None
        if st and st["status"] == "running":
            rows = [ui.tags.li(ui.span(cid, class_="mono"), " ", pill(state.lower(), "info" if state in ("RUNNING", "DONE") else "muted")) for cid, state in st["latest"].items()] or [ui.tags.li("submitting…")]
            return callout(ui.p(ui.tags.b(f"Running since {st['started_at'][11:]}"), " — the page refreshes every 5 s; remote configurations queue on Rockfish."), ui.tags.ul(*rows, class_="small", style="margin:0"))
        if busy():
            return callout(ui.p(ui.tags.b(busy() + "…")))
        if not s or not s.plan:
            return empty("No plan yet", "Describe the analysis in the sidebar and press Draft plan, or load the example plan.")
        p = s.plan; blocking = s.blocking_issues()
        line = f"**{p['plan_id']}** · status **{p['status']}** · dataset hash `{p['dataset_ref']['data_hash'][:19]}…`"
        if blocking:
            return callout(ui.markdown(line), ui.p(ui.tags.b("Blocked: "), "; ".join(blocking)), kind="warn")
        return callout(ui.markdown(line + (" · ready for confirmation" if p["status"] == "draft" else "")), kind="ok" if p["status"] == "confirmed" else "")

    @render.ui
    def plan_configs():
        tick(); s = plan_session(); req(s and s.plan)
        rows = [[ui.div(ui.span(c["config_id"], class_="mono"), (ui.div(c.get("label") or "", class_="meta") if c.get("label") else None)),
                 ui.span(c["method_id"], style=f"color:{METHOD_COLORS.get(c['method_id'], '#15213B')};font-weight:600;white-space:nowrap"), role_pill(c["role"]),
                 ui.span(fmt_params(c.get("params", {})), class_="mono small")]
                for c in s.plan.get("configurations", [])]
        return ui.div(table(rows, ["configuration", "method", "role", "parameters"]), style="margin-top:.8rem")

    @render.ui
    def plan_lists():
        tick(); s = plan_session(); req(s and s.plan)
        t = plan_tables(s.plan); p = s.plan
        def df_table(df):
            if df.empty: return ui.p("none", class_="meta")
            return table([[str(v) for v in r] for r in df.astype(str).values.tolist()], list(df.columns))
        missing = p.get("missing_specifications", []); unsupported = p.get("unsupported_requests", []); questions = p.get("review_questions", [])
        return ui.layout_columns(
            _card("Decision rules", df_table(t["rules"])),
            _card("Sensitivity grids", df_table(t["sensitivity"])),
            _card("Missing specifications (block execution)", *([callout(ui.p(ui.tags.b(m["field"]), ": ", m["question"], " ", pill("blocking", "bad") if m.get("blocking", True) else pill("non-blocking", "muted")), kind="warn") for m in missing] or [ui.p("none", class_="meta")])),
            _card("Unsupported requests (with catalogue evidence)", *([callout(ui.p(ui.tags.b(u.get("request", "")), ": ", u.get("reason", "")), ui.p(u.get("catalogue_evidence", ""), class_="meta")) for u in unsupported] or [ui.p("none", class_="meta")])),
            _card("Questions for statistical review", (ui.tags.ol(*[ui.tags.li(q, class_="small") for q in questions]) if questions else ui.p("none", class_="meta"))),
            col_widths=(4, 4, 4, 6, 6))

    @render.ui
    def trace_view():
        tick(); s = plan_session()
        if not s or not s.traces:
            return empty("No agent activity yet", "Tool calls appear here as the agent reads the dataset and the register.")
        tr = s.traces[-1]
        items = [(c["name"] + ("" if c["ok"] else " — error"), "ok" if c["ok"] else "bad") for c in tr.tool_calls]
        return ui.div(ui.div(pill(f"{tr.backend} / {tr.model}", "ink"), pill(f"{tr.turns} turns", "muted"), pill(f"{tr.duration_s}s", "muted"), (pill(f"${tr.cost_usd:.3f}", "muted") if tr.cost_usd else None), class_="chips", style="margin:0 0 .6rem"),
                      timeline(items) if items else ui.p("no tool calls", class_="meta"),
                      (ui.p(tr.assistant_text[:1200], class_="meta", style="margin-top:.6rem") if tr.assistant_text else None),
                      (callout(ui.p(ui.tags.b("error: "), tr.error), kind="bad") if tr.error else None))

    @render.code
    def plan_json():
        tick(); s = plan_session(); req(s and s.plan)
        return json.dumps(s.plan, indent=1)

    # ---- Results ---------------------------------------------------------------------------------------------
    def _record():
        """The finished run; depends on record_rv (one change per run), not on the 5-second tick."""
        rec = record_rv()
        if rec is None:   # e.g. a run finished while this session was created elsewhere
            s = plan_session(); req(s and s.record); return s.record
        return rec

    @render.ui
    def results_head():
        tick(); s = plan_session(); rec = s.record if s else None
        chips = []
        if rec:
            n_ok = sum(r["status"] == "ok" for r in rec.results)
            sites = sorted({(r.get("provenance") or {}).get("executed_on", "local") for r in rec.results})
            chips = [pill(f"run {rec.run_id}", "ink"), pill(f"{n_ok} / {len(rec.results)} ok", "ok" if n_ok == len(rec.results) else "warn", dot=True), pill("executed on " + ", ".join(sites), "info")]
        return page_head("Results", "Same quantity, side by side", "Every interval, weight and effective sample size carries its definition; anchors (no borrowing, full pooling) frame the borrowing methods.", *chips)

    @render.ui
    def run_header():
        tick(); s = plan_session()
        if not s or not s.record:
            return empty("No run yet", "Confirm a plan on the Plan page; results appear here when the engines finish.")
        rec = s.record; corr = s.correspondence()
        match = corr.get("checked") and not corr["mismatches"]
        return ui.card(ui.div(ui.div(pill("plan ↔ execution match", "ok", dot=True) if match else pill(f"MISMATCH {corr.get('mismatches')}", "bad", dot=True),
                                     pill(f"started {rec.started_at[11:19]}", "muted"), pill(f"plan hash {rec.plan_hash[7:19]}…", "muted"), class_="chips"),
                              (ui.p("Gate notes: " + "; ".join(rec.gate_notes), class_="meta", style="margin:.5rem 0 0") if rec.gate_notes else None), class_="card-body"))

    @render.ui
    def explanation_view():
        tick(); s = plan_session(); req(s)
        st = getattr(s, "explain_state", None); exp = getattr(s, "explanation", None)
        if st and st["status"] == "running":
            return ui.p(ui.span(class_="spinner-border spinner-border-sm", style="margin-right:.5rem"), "the agent is reading the results…", class_="meta", style="margin-top:.6rem")
        if not exp:
            return ui.p("No explanation yet. Run a plan, then press the button; the agent may only quote numbers that appear in the results.", class_="meta", style="margin-top:.6rem")
        if exp.text is None:
            return callout(ui.p(ui.tags.b("No explanation submitted. "), exp.trace.error or "the agent stopped before submit_explanation"), kind="bad")
        chk = exp.check or {}
        badge = pill(f"verified — {chk.get('numbers_checked', 0)} numbers checked against the results", "ok", dot=True) if exp.verified else pill(f"UNVERIFIED — not in the results: {', '.join(chk.get('unverified', []))}", "bad", dot=True)
        meta = f"{exp.trace.backend} / {exp.trace.model} · {exp.attempts} submission(s) · {exp.trace.turns} turns · {exp.trace.duration_s}s · run {exp.run_id}"
        return ui.div(ui.div(badge, class_="chips", style="margin:.6rem 0"), ui.div(ui.markdown(exp.text), class_="explain-text"), ui.p(meta, class_="meta"))

    def _truth(key):
        ds = dataset() or {}
        t = (ds.get("provenance") or {}).get("truth") or {}
        if key == "risk_difference":
            return (t["p_treatment"] - t["p_control"]) if t.get("p_treatment") is not None and t.get("p_control") is not None else None
        return t.get(key)

    @render_plotly
    def rd_plot():
        return forest_fig(_record().results, "risk_difference", _truth("risk_difference"))

    @render_plotly
    def pc_plot():
        return forest_fig(_record().results, "p_control", _truth("p_control"))

    @render_plotly
    def w_plot():
        return weights_fig(_record().results)

    @render.data_frame
    def results_grid():
        return render.DataGrid(results_display(_record().results), width="100%", height="440px", summary=False)

    @render.code
    def provenance():
        rec = _record()
        prov = [{"config_id": r["config_id"], **{k: v for k, v in r["provenance"].items() if k != "package_versions"}, "engine": r["engine"]} for r in rec.results]
        pv = next((r["provenance"].get("package_versions") for r in rec.results if r["status"] == "ok"), {})
        return json.dumps({"package_versions": pv, "per_configuration": prov}, indent=1)

    # ---- Export ----------------------------------------------------------------------------------------------
    @render.ui
    def export_head():
        return page_head("Export", "Take the run with you", "Results, the confirmed plan, the run record with provenance, and an R script that re-runs the executed configurations with the pinned engines.")

    @render.ui
    def export_body():
        tick(); s = plan_session()
        if not s or not s.record:
            return empty("Nothing to export yet", "Run a plan first.")
        rec = s.record
        return ui.p(ui.span(f"run {rec.run_id}", class_="run-id"), f" · {len(rec.results)} configurations · saved under runs/{rec.run_id}/", class_="meta")

    @render.download(filename="results.json")
    def dl_results_json():
        yield json.dumps(_record().results, indent=1)

    @render.download(filename="results.csv")
    def dl_results_csv():
        buf = io.StringIO(); results_table(_record().results).to_csv(buf, index=False); yield buf.getvalue()

    @render.download(filename="plan.json")
    def dl_plan():
        s = req(plan_session()); req(s.plan); yield json.dumps(s.plan, indent=1)

    @render.download(filename="run_record.json")
    def dl_record():
        yield json.dumps(_record().to_dict(), indent=1)

    @render.download(filename="reproduce.R")
    def dl_r():
        rec = _record(); yield reproduce_r_script(str(RUNS_DIR / rec.run_id), [r["config_id"] for r in rec.results])


app = App(app_ui, server)
