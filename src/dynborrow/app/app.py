"""Shiny for Python dashboard: data import, method catalogue, agent plan preview + confirmation, comparison, export."""
from __future__ import annotations

import asyncio
import io
import json
import os
from pathlib import Path

import pandas as pd
from shiny import App, reactive, render, req, ui

from .. import EXAMPLES_DIR, RUNS_DIR, REPO_ROOT
from ..agent.backends import make_backend
from ..agent.orchestrator import PlanningSession
from ..plans import example_plan
from ..register import MethodRegister
from ..schemas import SchemaError, check_dataset
from .views import dataset_tables, forest_png_uri, plan_tables, reproduce_r_script, results_table, weights_png_uri

try:
    from dotenv import load_dotenv
    load_dotenv(REPO_ROOT / '.env')
except Exception:
    pass
REGISTER = MethodRegister()
DATASETS = {p.stem: p for p in sorted((EXAMPLES_DIR / "datasets").glob("*.json"))}
BACKENDS = {"claude": "Claude Agent SDK (developer login)", "gemini": "Gemini (GEMINI_API_KEY)"}

app_ui = ui.page_navbar(
    ui.nav_panel("1 · Data",
        ui.layout_sidebar(
            ui.sidebar(ui.input_select("dataset", "Example dataset", choices=list(DATASETS)),
                       ui.input_file("upload", "…or upload a dataset JSON", accept=[".json"]),
                       ui.markdown("Datasets follow `dataset.schema.json`: current two-arm counts plus historical control counts for one binary endpoint."), width=320),
            ui.card(ui.card_header("Dataset"), ui.output_ui("ds_header"), ui.output_table("ds_current"), ui.output_table("ds_hist")),
            ui.card(ui.card_header("Validation and compatibility"), ui.output_ui("ds_validation"), ui.output_table("ds_compat")),
        )),
    ui.nav_panel("2 · Methods",
        ui.layout_sidebar(ui.sidebar(ui.input_select("method_doc", "Method", choices=REGISTER.ids()), width=300),
                          ui.card(ui.card_header(f"Method register {REGISTER.version} ({REGISTER.updated})"), ui.output_table("register_table")),
                          ui.card(ui.card_header("Documentation"), ui.output_ui("method_doc_view")))),
    ui.nav_panel("3 · Plan",
        ui.layout_sidebar(
            ui.sidebar(ui.input_select("backend", "Planning agent backend", choices=BACKENDS, selected=os.environ.get("DYNBORROW_BACKEND", "gemini")),
                       ui.input_text_area("request", "Analyst request", rows=7, value="Compare no borrowing, full pooling, a fixed power prior with a0 = 0.5, and a robust MAP prior with a 20% robust weight for the control response rate and the risk difference. 95% credible intervals."),
                       ui.input_action_button("draft", "Draft plan", class_="btn-primary"),
                       ui.input_action_button("example_plan", "Use example plan (no agent)", class_="btn-outline-secondary"),
                       ui.hr(), ui.input_text_area("correction", "Correction (optional)", rows=3), ui.input_action_button("revise", "Revise plan"),
                       ui.hr(), ui.input_text("analyst", "Your name (for the confirmation record)", value=""),
                       ui.input_action_button("confirm_run", "Confirm plan and run engines", class_="btn-success"), width=380),
            ui.card(ui.card_header("Plan preview (nothing runs before confirmation)"), ui.output_ui("plan_status"), ui.output_table("plan_configs"),
                    ui.output_ui("plan_lists")),
            ui.card(ui.card_header("Agent trace"), ui.output_ui("trace_view")),
            ui.card(ui.card_header("Plan JSON"), ui.output_code("plan_json")),
        )),
    ui.nav_panel("4 · Results",
        ui.card(ui.card_header("Run"), ui.output_ui("run_header")),
        ui.card(ui.card_header("Explanation — written by the agent after the run; every number it quotes is checked against the results"),
                ui.input_action_button("explain_btn", "Explain results", class_="btn-outline-primary btn-sm"), ui.output_ui("explanation_view")),
        ui.card(ui.card_header("Risk difference (treatment − control)"), ui.output_ui("rd_plot")),
        ui.card(ui.card_header("Control response rate"), ui.output_ui("pc_plot")),
        ui.card(ui.card_header("Borrowing weights"), ui.output_ui("w_plot")),
        ui.card(ui.card_header("Aligned estimates — interval types, weight and ESS definitions are labelled, never pooled"), ui.output_table("results_tbl")),
        ui.card(ui.card_header("Provenance"), ui.output_code("provenance"))),
    ui.nav_panel("5 · Export",
        ui.card(ui.card_header("Reproducible exports"), ui.p("Available after a run."),
                ui.download_button("dl_results_json", "results.json"), ui.download_button("dl_results_csv", "results.csv"),
                ui.download_button("dl_plan", "plan.json"), ui.download_button("dl_record", "run_record.json"), ui.download_button("dl_r", "reproduce.R"))),
    title="Dynamic Borrowing Dashboard", id="nav", fillable=False,
)


class _NullBackend:
    """Placeholder backend for sessions created from the example plan (no LLM calls)."""
    name = "none"; model = "deterministic example"

    def run(self, *a, **k):
        raise RuntimeError("no LLM backend configured for this session")


def server(input, output, session):
    dataset = reactive.Value(None)
    dataset_dir = reactive.Value(None)
    plan_session = reactive.Value(None)
    tick = reactive.Value(0)   # bumped whenever the PlanningSession mutates
    busy = reactive.Value("")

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
        plan_session.set(None); bump()

    @render.ui
    def ds_header():
        ds = req(dataset())
        return ui.markdown(f"**{ds.get('title', ds['dataset_id'])}** — endpoint: {ds['endpoint']['name']} ({ds['endpoint']['type']}); "
                           f"design: {ds['design']['arms']} arms, {'randomized' if ds['design']['randomized'] else 'non-randomized'}; "
                           f"source: {ds['provenance']['source']}. Participant-level data: {'yes' if ds.get('participant_level') else 'no'}.")

    @render.table
    def ds_current():
        return dataset_tables(req(dataset()))[0]

    @render.table
    def ds_hist():
        return dataset_tables(req(dataset()))[1]

    @render.ui
    def ds_validation():
        ds = req(dataset())
        try:
            warnings = check_dataset(ds, dataset_dir())
            items = [ui.tags.li(w) for w in warnings] or [ui.tags.li("no warnings")]
            return ui.div(ui.p("Dataset is valid."), ui.tags.ul(*items))
        except SchemaError as e:
            return ui.div(ui.p("Dataset is INVALID:"), ui.pre(str(e)))

    @render.table
    def ds_compat():
        rows = REGISTER.compatibility(req(dataset()))
        return pd.DataFrame([{"method": r["method_id"], "status": r["status"], "compatible": "yes" if r["compatible"] else "no", "reasons": "; ".join(r["reasons"])} for r in rows])

    @render.table
    def register_table():
        return pd.DataFrame(REGISTER.table())

    @render.ui
    def method_doc_view():
        return ui.pre(json.dumps(REGISTER.get(input.method_doc()).doc(), indent=1))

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
        plan_session.set(s)
        await _run_agent(lambda: s.draft(input.request()), "Drafting plan")

    @reactive.effect
    @reactive.event(input.example_plan)
    def _example_plan():
        ds = req(dataset())
        s = PlanningSession(ds, _NullBackend(), REGISTER, dataset_dir=dataset_dir())
        s.plan = example_plan(ds, clinical_margin=0.15, dataset_dir=dataset_dir())
        plan_session.set(s); bump()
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
            busy.set(""); bump()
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

    @render.ui
    def explanation_view():
        tick(); s = plan_session(); req(s)
        st = getattr(s, "explain_state", None)
        exp = getattr(s, "explanation", None)
        if st and st["status"] == "running":
            return ui.p(ui.tags.small("agent working…"))
        if not exp:
            return ui.p(ui.tags.small("No explanation yet. Run a plan, then press the button; the agent may only quote numbers that appear in the results."))
        if exp.text is None:
            return ui.p(ui.tags.b("No explanation submitted. "), exp.trace.error or "the agent stopped before submit_explanation")
        chk = exp.check or {}
        badge = (ui.span(f"verified — {chk.get('numbers_checked', 0)} numbers checked against the results", class_="badge bg-success") if exp.verified
                 else ui.span(f"UNVERIFIED — not in the results: {', '.join(chk.get('unverified', []))}", class_="badge bg-danger"))
        meta = f"{exp.trace.backend} / {exp.trace.model}; {exp.attempts} submission(s); {exp.trace.turns} turns, {exp.trace.duration_s}s; run {exp.run_id}"
        return ui.div(ui.p(badge), ui.markdown(exp.text), ui.p(ui.tags.small(meta)))

    @render.ui
    def plan_status():
        tick(); s = plan_session()
        st = getattr(s, "exec_state", None) if s else None
        if st and st["status"] == "running":
            rows = [ui.tags.li(f"{cid}: {state}") for cid, state in st["latest"].items()] or [ui.tags.li("submitting…")]
            return ui.div(ui.p(ui.tags.em(f"Running since {st['started_at'][11:]} — refreshing every 5 s")), ui.tags.ul(*rows))
        if busy():
            return ui.p(ui.tags.em(busy() + "…"))
        if not s or not s.plan:
            return ui.p("No plan yet. Describe the analysis in the sidebar and press Draft plan.")
        p = s.plan
        blocking = s.blocking_issues()
        return ui.markdown(f"**{p['plan_id']}** — status **{p['status']}**; backend {p['agent']['backend']} / {p['agent']['model']}; "
                           f"{len(p['configurations'])} configurations; dataset hash `{p['dataset_ref']['data_hash'][:19]}…`. "
                           + ("**Blocked:** " + "; ".join(blocking) if blocking else "Ready for confirmation."))

    @render.table
    def plan_configs():
        tick(); s = plan_session(); req(s and s.plan)
        return plan_tables(s.plan)["configurations"]

    @render.ui
    def plan_lists():
        tick(); s = plan_session(); req(s and s.plan)
        t = plan_tables(s.plan)
        def block(title, df, empty):
            return ui.div(ui.h6(title), ui.HTML(df.to_html(index=False, classes="table table-sm")) if len(df) else ui.p(ui.tags.small(empty)))
        return ui.div(block("Decision rules", t["rules"], "none"), block("Sensitivity grids", t["sensitivity"], "none"),
                      block("Missing specifications (block execution)", t["missing"], "none"),
                      block("Unsupported requests (with catalogue evidence)", t["unsupported"], "none"),
                      ui.h6("Questions for statistical review"), ui.tags.ul(*[ui.tags.li(q) for q in s.plan.get("review_questions", [])]) if s.plan.get("review_questions") else ui.p(ui.tags.small("none")))

    @render.ui
    def trace_view():
        tick(); s = plan_session(); req(s and s.traces)
        tr = s.traces[-1]
        calls = ui.tags.ol(*[ui.tags.li(f"{c['name']}" + ("" if c["ok"] else " (error)")) for c in tr.tool_calls])
        return ui.div(ui.p(f"{tr.backend} / {tr.model}: {tr.turns} turns, {tr.duration_s}s" + (f", ${tr.cost_usd:.3f}" if tr.cost_usd else "")),
                      calls, ui.p(ui.tags.small(tr.assistant_text[:1500])) if tr.assistant_text else None,
                      ui.p(ui.tags.b("error: "), tr.error) if tr.error else None)

    @render.code
    def plan_json():
        tick(); s = plan_session(); req(s and s.plan)
        return json.dumps(s.plan, indent=1)

    def _record():
        tick(); s = plan_session(); req(s and s.record)
        return s.record

    @render.ui
    def run_header():
        rec = _record(); s = plan_session()
        corr = s.correspondence()
        return ui.markdown(f"**{rec.run_id}** — {sum(r['status']=='ok' for r in rec.results)}/{len(rec.results)} ok; started {rec.started_at}; "
                           f"plan hash `{rec.plan_hash[:19]}…`; correspondence plan↔execution: "
                           + ("**match**" if corr.get("checked") and not corr["mismatches"] else f"MISMATCH {corr.get('mismatches')}")
                           + (f"; gate notes: {'; '.join(rec.gate_notes)}" if rec.gate_notes else ""))

    def _truth(key):
        ds = dataset() or {}
        t = (ds.get("provenance") or {}).get("truth") or {}
        if key == "risk_difference":
            return (t["p_treatment"] - t["p_control"]) if t.get("p_treatment") is not None and t.get("p_control") is not None else None
        return t.get(key)

    @render.ui
    def rd_plot():
        rec = _record()
        return ui.img(src=forest_png_uri(rec.results, "risk_difference", "Risk difference (treatment − control)", _truth("risk_difference")), style="max-width:100%")

    @render.ui
    def pc_plot():
        rec = _record()
        return ui.img(src=forest_png_uri(rec.results, "p_control", "Control response rate", _truth("p_control")), style="max-width:100%")

    @render.ui
    def w_plot():
        return ui.img(src=weights_png_uri(_record().results), style="max-width:100%")

    @render.table
    def results_tbl():
        return results_table(_record().results)

    @render.code
    def provenance():
        rec = _record()
        prov = [{"config_id": r["config_id"], **{k: v for k, v in r["provenance"].items() if k != "package_versions"}, "engine": r["engine"]} for r in rec.results]
        pv = next((r["provenance"].get("package_versions") for r in rec.results if r["status"] == "ok"), {})
        return json.dumps({"package_versions": pv, "per_configuration": prov}, indent=1)

    @render.download_button(filename="results.json")
    def dl_results_json():
        yield json.dumps(_record().results, indent=1)

    @render.download_button(filename="results.csv")
    def dl_results_csv():
        buf = io.StringIO(); results_table(_record().results).to_csv(buf, index=False); yield buf.getvalue()

    @render.download_button(filename="plan.json")
    def dl_plan():
        s = plan_session(); req(s and s.plan); yield json.dumps(s.plan, indent=1)

    @render.download_button(filename="run_record.json")
    def dl_record():
        yield json.dumps(_record().to_dict(), indent=1)

    @render.download_button(filename="reproduce.R")
    def dl_r():
        rec = _record(); yield reproduce_r_script(str(RUNS_DIR / rec.run_id), [c["config_id"] for c in rec.executed_calls])


app = App(app_ui, server)
