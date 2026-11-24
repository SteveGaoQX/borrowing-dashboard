"""Borrowing Studio: the dashboard redesigned as a product (2026-11-23 meeting: the old pages read like a research report).

Flow: pick the data (an example or the upload template) -> answer the covariate question and set the decision rule ->
tick methods in the list on the left (a starting set is suggested from the design of the data) -> Run, which the analyst
confirms by name -> compare the methods side by side, or open one method for its result, settings and diagnostics ->
ask the assistant at the bottom right (questions, suggestions; it can tick methods or set a value, never run anything).

Execution is the compare-all route of the workflow (screening.comparison_plan -> review -> the analyst's confirmation ->
engines -> comparison table), without a model. The explanation of a run is the existing explanation agent (numbers
filled in by the program). Run it with:  shiny run --app-dir src dynborrow.app.studio:app
"""
from __future__ import annotations

import json
import math
import os
import tempfile
import threading
import time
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
from ..screening import ANCHORS, assess_covariates, comparison_plan, prior_ess_note, prior_ess_unit
from . import studio_support as S
from .studio_theme import STUDIO_CSS, STUDIO_JS
from .theme import FONTS, METHOD_COLORS
from .views import QUANTITY_LABELS, _decimals, means_fig, ps_hist_fig, rates_fig, smd_fig

REGISTER = MethodRegister()
DATASETS = {p.stem: p for p in sorted((EXAMPLES_DIR / "datasets").glob("*.json"))}
STUDIO_RUNS = RUNS_DIR / "studio"
PROVIDERS = {"codex": "Codex (ChatGPT subscription)", "claude_code": "Claude Code (Claude subscription)"}
DEFAULT_PROVIDER = os.environ.get("DYNBORROW_PROVIDER", "codex")
if DEFAULT_PROVIDER not in PROVIDERS:
    DEFAULT_PROVIDER = "codex"
ENDPOINT_WORDS = {"binary": "binary response", "continuous": "continuous outcome", "survival": "time to event"}


class RunSession(WorkflowSession):
    """The compare-all route with no model: screen, the analyst's confirmation, engines, comparison table."""

    def __init__(self, dataset, register, **kw):
        super().__init__(dataset, None, register, **kw)

    def _trace(self, stage=None):
        return AgentTrace("none", "no model", error=self.error)


# ------------------------------------------------------------------------------------------------ small helpers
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
    """Change the view and scroll the page back to its top."""
    return f"window.scrollTo(0,0);{js(name, value)}"


def _num(v, d=3, signed=False) -> str:
    if v is None or (isinstance(v, float) and math.isnan(v)):
        return "—"
    return f"{v:+.{d}f}" if signed else f"{v:.{d}f}"


def _est(s: dict | None, cont: bool, signed=False) -> tuple[str, str]:
    """('0.157', '[0.038, 0.276]') from a comparison-row summary."""
    if not s or s.get("point") is None:
        return "—", ""
    lo, hi = s.get("lower"), s.get("upper")
    d = _decimals(hi - lo) if cont and lo is not None and hi is not None else 3
    pt = _num(s["point"], d, signed)
    ci = f"[{_num(lo, d, signed)}, {_num(hi, d, signed)}]" if lo is not None and hi is not None else ""
    return pt, ci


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


# ------------------------------------------------------------------------------------------------ static UI
def start_screen():
    cards = []
    for c in EXAMPLES:
        meta = [ui.span(ENDPOINT_WORDS.get(c["endpoint"], c["endpoint"]), class_="chip blue"),
                ui.span(f"{c['n_t']} treated · {c['n_c']} controls", class_="chip"),
                ui.span(_plural(c["n_h"], "historical study", "historical studies") + f" ({c['n_hist']} controls)", class_="chip")]
        if c["patients"]:
            meta.append(ui.span("patient-level", class_="chip warm"))
        cards.append(ui.div(ui.div(c["title"], class_="ex-title"), ui.div(*meta, class_="ex-meta"), ui.div(c["id"], class_="ex-id"),
                            class_="ex-card", onclick=js("pick_example", c["id"])))
    upload = ui.div(
        ui.div("Your own data", class_="sec-label"),
        ui.div(
            ui.p("Fill in the template (one row per arm, or one row per patient) and upload it. "
                 "Every problem is reported with its row and column."),
            ui.input_action_button("open_upload", "Upload a table", class_="btn2 primary"),
            ui.p("The template comes filled with an example, so you can see the layout.", class_="small muted",
                 style="margin-top:10px;font-size:.78rem;color:var(--muted)"),
            class_="upload-card"))
    return ui.div(
        ui.h1("Borrow historical controls, and see what it changes"),
        ui.p("Choose your trial data. The studio suggests methods that suit it, runs them when you approve, and puts the "
             "results side by side with the two references: no borrowing and full pooling.", class_="lead"),
        ui.div(ui.div(ui.div("Examples", class_="sec-label"), ui.div(*cards, class_="ex-grid")), upload, class_="start-grid"),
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
                                                           ui.div("historical controls for clinical trials", class_="brand-sub")),
                      class_="brand"),
               ui.output_ui("header_data", class_="hdr-data"),
               ui.div(ui.input_action_button("open_settings", "Settings", class_="btn-ghost"), class_="hdr-right"),
               class_="studio-header"),
        ui.navset_hidden(
            ui.nav_panel("start", start_screen(), value="start"),
            ui.nav_panel("workspace",
                         ui.div(ui.div(ui.output_ui("method_panel", fill=True), class_="ws-left"),
                                ui.div(ui.div(ui.output_ui("setup_bar"), ui.output_ui("stale_banner"), ui.output_ui("main_view"),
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
    values = reactive.Value({})           # method_id -> {param: value} chosen by the analyst
    value_errors = reactive.Value({})     # method_id -> message
    cutoff = reactive.Value(0.975)
    view = reactive.Value("compare")      # 'compare' or a method_id
    analyst = reactive.Value(os.environ.get("DYNBORROW_ANALYST", ""))
    provider = reactive.Value(DEFAULT_PROVIDER)
    model_name = reactive.Value("")
    kick = reactive.Value(0)
    ver_run, ver_exp, ver_chat = reactive.Value(0), reactive.Value(0), reactive.Value(0)
    upload_msg = reactive.Value(None)

    # plain objects shared with the worker threads; the poller below moves their changes into the page
    RUN: dict = {"session": None}
    EXP: dict = {"session": None}
    CHAT: dict = {"messages": [], "busy": False, "started": None}
    lock = threading.Lock()
    seen = {"run": None, "exp": None, "chat": None}

    def wake():
        with reactive.isolate():
            kick.set(kick() + 1)

    def bump(v):
        with reactive.isolate():
            v.set(v() + 1)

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
            efp = None
        if efp != seen["exp"]:
            seen["exp"] = efp
            bump(ver_exp)
        with lock:
            cfp = (len(CHAT["messages"]), CHAT["busy"])
            if CHAT["busy"]:
                busy = True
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
                   verdicts=S.verdicts(rows, s.record.results, s.plan))
        RUN["readout"] = S.readout(rows, RUN["verdicts"], s.plan, REGISTER)
        failed = [r["config_id"] for r in s.record.results if r.get("status") != "ok"]
        msg = f"Run finished in {RUN['finished'] - RUN['started']:.0f} s"
        msg += f"; {len(failed)} configuration(s) failed: {', '.join(failed)}." if failed else "."
        with lock:
            CHAT["messages"].append({"role": "note", "text": msg})

    def _finish_explain(e):
        exp = e.explanation
        if exp is None or exp.text is None:
            EXP.update(status="failed", error=e.error or (exp.trace.error if exp else None) or "No explanation was submitted.")
        else:
            EXP.update(status="done", text=exp.text, verified=exp.verified, check=exp.check or {},
                       meta=f"{exp.trace.backend} · {exp.trace.turns} model calls · {exp.trace.duration_s:.0f} s")
        with lock:
            CHAT["messages"].append({"role": "note", "text": "The explanation is ready under the comparison table."
                                     if EXP["status"] == "done" else f"The explanation failed: {EXP.get('error')}"})

    # -------------------------------------------------------------------------------- data
    def load_dataset(d: dict, directory: Path, label: str):
        check_dataset(d, directory)
        cov = assess_covariates(d, directory)
        q = S.covariate_question(cov)
        plan = comparison_plan(d, REGISTER, directory)
        avail = list(dict.fromkeys(c["method_id"] for c in plan["configurations"] if c["method_id"] not in ANCHORS))
        vals = {mid: {v["param"]: v["value"]} for mid, v in S.analyst_values(plan, d).items() if v["value"] is not None}
        m = q["default"] if q else None
        ds.set(d); ds_dir.set(directory); ds_label.set(label); question.set(q); mode.set(m)
        base_plan.set(plan); available.set(avail); values.set(vals); value_errors.set({})
        listed = [a for a in avail if S.keep_for_mode(a, m, REGISTER)]
        selected.set(list(S.starting_set(listed, d, m)))
        cutoff.set(next((r["probability"] for r in plan.get("decision_rules", []) if r.get("probability") is not None), 0.975))
        view.set("compare")
        RUN.clear(); RUN["session"] = None
        EXP.clear(); EXP["session"] = None
        with lock:
            CHAT["messages"].append({"role": "note", "text": f"Data: {d.get('title') or label}"})
        ui.update_navset("screen", selected="workspace")
        bump(ver_run); bump(ver_exp); wake()

    @reactive.effect
    @reactive.event(input.pick_example)
    def _pick():
        stem = input.pick_example()
        p = DATASETS.get(stem)
        if not p:
            return
        try:
            load_dataset(json.loads(p.read_text()), p.parent, stem)
        except Exception as e:
            ui.notification_show(f"Could not open {stem}: {e}", type="error", duration=10)

    @reactive.effect
    @reactive.event(input.change_data)
    def _change():
        ui.update_navset("screen", selected="start")

    @render.ui
    def header_data():
        d = ds()
        if not d:
            return ui.span("No data chosen yet", class_="hdr-chip")
        h = d.get("historical") or []
        cur = d.get("current") or {}
        return ui.TagList(
            ui.span(ui.tags.b(d.get("title") or ds_label()), " · ", ENDPOINT_WORDS.get(d["endpoint"]["type"], ""), " · ",
                    f"{(cur.get('treatment') or {}).get('n')} treated, {(cur.get('control') or {}).get('n')} controls · ",
                    _plural(len(h), "historical study", "historical studies"), class_="hdr-chip", title=d.get("title") or ""),
            ui.tags.button("Change data", class_="linkbtn", onclick=js("change_data", 1)))

    # upload ------------------------------------------------------------------------------------------------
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
                ui.input_text("up_name", "Outcome name", value="response"),
                ui.input_radio_buttons("up_direction", "For this outcome, a better result is",
                                       {"higher_is_better": "higher", "lower_is_better": "lower"}, inline=True),
                col_widths=(6, 6)),
            ui.panel_conditional("input.up_endpoint === 'survival'",
                                 ui.layout_columns(ui.input_text("up_unit", "Time unit", value="months"),
                                                   ui.input_text("up_breaks", "Interval cut points (optional)", placeholder="0, 3, 6, 12, 24"),
                                                   col_widths=(6, 6))),
            ui.input_checkbox("up_randomized", "The current trial is randomized", value=True),
            ui.input_checkbox("up_same", "The historical studies measured the same endpoint", value=True),
            ui.input_file("up_file", "Table (CSV)", accept=[".csv"]),
            ui.download_button("up_template", "Download the template", class_="btn-ghost"),
            ui.output_ui("upload_feedback"),
            title="Upload your own data", easy_close=True, size="l",
            footer=ui.TagList(ui.modal_button("Cancel"), ui.input_action_button("up_use", "Use this table", class_="btn2 primary"))))

    @render.download(filename=lambda: f"{input.up_endpoint()}_template.csv")
    def up_template():
        layout = "patient" if input.up_endpoint() == "survival" else input.up_layout()
        yield ingest.template_table(input.up_endpoint(), layout).to_csv(index=False)

    @render.ui
    def upload_feedback():
        m = upload_msg()
        if not m:
            return None
        return ui.div(ui.tags.b(m["head"]), ui.tags.ul(*[ui.tags.li(x) for x in m["items"][:30]]) if m["items"] else None,
                      class_="callout2 bad", style="margin-top:10px")

    @reactive.effect
    @reactive.event(input.up_use)
    def _use_upload():
        f = input.up_file()
        if not f:
            upload_msg.set({"head": "Choose a CSV file first.", "items": []})
            return
        endpoint = input.up_endpoint()
        try:
            conv = ingest.dataset_from_table(
                ingest.read_table(f[0]["datapath"]), endpoint=endpoint, name=input.up_name() or "outcome",
                direction=input.up_direction(), dataset_id=ingest.slug(Path(f[0]["name"]).stem),
                randomized=input.up_randomized(), time_unit=input.up_unit() if endpoint == "survival" else None,
                time_breaks=ingest.parse_breaks(input.up_breaks()) if endpoint == "survival" else None,
                definitions_match=input.up_same(), filename=f[0]["name"])
            d = Path(tempfile.mkdtemp(prefix="studio-upload-"))
            _, warnings = ingest.write_dataset(conv, d)
            load_dataset(conv.dataset, d, f[0]["name"])
        except Exception as e:
            items = e.problems if isinstance(e, ingest.TableError) else [f"{type(e).__name__}: {e}"]
            upload_msg.set({"head": f"{f[0]['name']}: {len(items)} problem(s); nothing was loaded.", "items": items})
            return
        ui.modal_remove()
        if warnings:
            ui.notification_show("Loaded with notes: " + "; ".join(warnings[:3]), duration=10)

    # settings ----------------------------------------------------------------------------------------------
    @reactive.effect
    @reactive.event(input.open_settings)
    def _open_settings():
        ui.modal_show(ui.modal(
            ui.input_text("set_analyst", "Your name (recorded when you approve a run)", value=analyst()),
            ui.input_select("set_provider", "Assistant model", PROVIDERS, selected=provider()),
            ui.input_text("set_model", "Model name (optional)", value=model_name(), placeholder="the subscription's default"),
            ui.p("The assistant runs through your own subscription login on this computer. It reads the summary numbers "
                 "and settings, never patient-level rows.", style="font-size:.8rem;color:var(--muted)"),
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
        return [m for m in available() if S.keep_for_mode(m, mode(), REGISTER)]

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
    @reactive.event(input.cov_mode)
    def _mode():
        m = input.cov_mode()
        if m not in S.COVARIATE_MODES or m == mode():
            return
        mode.set(m)
        with reactive.isolate():
            selected.set(list(S.starting_set([a for a in available() if S.keep_for_mode(a, m, REGISTER)], ds(), m)))

    @reactive.effect
    @reactive.event(input.set_value)
    def _set_value():
        v = input.set_value() or {}
        mid, param, value = v.get("mid"), v.get("param"), v.get("value")
        if mid not in available():
            return
        if isinstance(value, float) and value.is_integer() and param == "total_borrow":
            value = int(value)
        err = S.check_value(mid, param, value, REGISTER, ds()["endpoint"]["type"])
        errs = dict(value_errors())
        if err:
            errs[mid] = err
        else:
            errs.pop(mid, None)
            vals = dict(values()); vals[mid] = {param: value}; values.set(vals)
        value_errors.set(errs)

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
    @reactive.event(input.open_method)
    def _open():
        if input.open_method() in set(available()) | set(ANCHORS):
            view.set(input.open_method())

    @reactive.effect
    @reactive.event(input.go_compare)
    def _back():
        view.set("compare")

    # -------------------------------------------------------------------------------- run
    def run_ids() -> list[str]:
        return list(ANCHORS) + [m for m in listed() if m in selected()]

    def current_signature() -> str:
        return S.run_signature([m for m in listed() if m in selected()], values(), cutoff(), mode())

    @reactive.effect
    @reactive.event(input.run_click)
    def _run_click():
        if not ds() or (RUN.get("session") is not None and RUN["session"].busy):
            return
        chosen = [m for m in listed() if m in selected()]
        bad = {m: e for m, e in value_errors().items() if m in chosen}
        if bad:
            ui.notification_show("Fix the value of " + ", ".join(S.method_name(m) for m in bad) + " first.", type="warning", duration=6)
            return
        items = []
        for mid in run_ids():
            v = (values().get(mid) or {})
            setting = ", ".join(f"{k} = {val:g}" if isinstance(val, (int, float)) else f"{k} = {val}" for k, val in v.items()) \
                if mid in chosen else ""
            items.append(ui.tags.li(ui.span(class_="dot", style=f"background:{_color(mid)}"),
                                    ui.span(S.method_name(mid, REGISTER), ui.span(" reference", class_="src") if mid in ANCHORS else None),
                                    ui.span(setting + ("  ·  " if setting else "") + S.typical_runtime(mid, REGISTER, _ep())["label"], class_="set")))
        secs = S.batch_seconds(run_ids(), REGISTER, endpoint=_ep())
        ui.modal_show(ui.modal(
            ui.p(f"These {len(items)} methods will run on {ds().get('title') or ds_label()}, with the decision rule "
                 f"{S.rule_text(plan_with_cutoff(), ds())}.", style="font-size:.9rem"),
            ui.tags.ul(*items, class_="confirm-list"),
            ui.p(f"Usually about {secs} seconds" + (" (methods marked 'cluster' run on Rockfish and may wait in its queue)."
                                                    if any(S.typical_runtime(m, REGISTER, _ep())["remote"] for m in run_ids()) else "."),
                 style="font-size:.8rem;color:var(--muted)"),
            ui.input_text("run_analyst", "Your name, recorded as the analyst who approved this run", value=analyst(), width="100%"),
            title="Approve and run", easy_close=True,
            footer=ui.TagList(ui.modal_button("Cancel"), ui.input_action_button("run_confirm", "Approve and run", class_="btn2 primary"))))

    @reactive.effect
    @reactive.event(input.run_confirm)
    def _run_confirm():
        name = (input.run_analyst() or "").strip()
        if not name:
            ui.notification_show("Enter your name: every run records who approved it.", type="warning", duration=6)
            return
        analyst.set(name)
        chosen = [m for m in listed() if m in selected()]
        opts = S.run_options(available(), chosen, values(), cutoff())
        try:
            s = RunSession(ds(), REGISTER, dataset_dir=ds_dir(), out_root=STUDIO_RUNS, workers=4)
            s.compare_all(opts)
            if s.error or s.state.get("status") != "needs_review":
                raise RuntimeError(s.error or f"the plan could not be prepared (status {s.state.get('status')})")
            RUN.clear()
            RUN.update(session=s, sig=current_signature(), started=time.time(), finished=None, error=None, chosen=chosen)
            EXP.clear(); EXP["session"] = None
            s.confirm_and_run(name, background=True)
        except Exception as e:
            ui.notification_show(f"Run not started: {e}", type="error", duration=12)
            return
        ui.modal_remove()
        view.set("compare")
        wake()

    # -------------------------------------------------------------------------------- explanation
    def start_explain():
        if RUN.get("record") is None or (EXP.get("session") is not None and EXP["session"].busy):
            return False
        try:
            adapter = make_adapter(provider(), model=model_name() or None)
            e = WorkflowSession(ds(), adapter, REGISTER, dataset_dir=ds_dir(), out_root=STUDIO_RUNS, workers=1)
            e.load_run(RUN["plan"], RUN["record"])
            e.explain(background=True)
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
            with lock:
                CHAT["messages"].append({"role": "note", "text": "Writing the explanation of this comparison (one to two minutes)…"})
            wake()

    # -------------------------------------------------------------------------------- assistant
    def assistant_box():
        if RUN.get("record") is None:
            return None
        return ExplanationToolbox(RUN["plan"], RUN["record"].results, ds(), REGISTER)

    def method_rows_for_assistant() -> list[dict]:
        sug = suggested()
        out = []
        for mid in list(ANCHORS) + listed():
            row = {"method_id": mid, "name": S.method_name(mid, REGISTER), "how": S.method_how(mid),
                   "reference": mid in ANCHORS, "ticked": mid in ANCHORS or mid in selected(),
                   "suggested_because": sug.get(mid), "caution": S.caution(mid, ds()),
                   "typical_time": S.typical_runtime(mid, REGISTER, _ep())["label"]}
            out.append(row)
        return out

    def guide_for_assistant() -> list[dict]:
        plan = RUN.get("plan") if RUN.get("plan") else base_plan()
        try:
            g = parameter_guide(plan, ds(), REGISTER)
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
        p = dict(base_plan() or {}); p["decision_rules"] = [dict(r, probability=cutoff()) if r.get("probability") is not None else r
                                                             for r in (base_plan() or {}).get("decision_rules", [])]
        ctx = S.assistant_context(dataset=ds(), question=question(), mode=mode(), methods=method_rows_for_assistant(),
                                  values={m: {"param": next(iter(v)), "value": next(iter(v.values())),
                                              "meaning": S.value_hint(m, next(iter(v)), ds())} for m, v in values().items() if v and m in listed()},
                                  decision_rule=S.rule_text(p, ds()), guide=guide_for_assistant(), facts=facts,
                                  history=history + [{"role": "user", "text": text}])
        prov, mdl = provider(), model_name()
        avail, vals, allowed = list(ANCHORS) + listed(), {m: {"param": next(iter(v))} for m, v in values().items() if v}, allowed_numbers()

        def work():
            t0 = time.time()
            try:
                res = make_adapter(prov, model=mdl or None).generate(S.ASSISTANT_INSTRUCTIONS, ctx, S.ASSISTANT_SCHEMA)
                if res.status != "ok":
                    msg = {"role": "bot", "text": f"I could not answer ({res.error_code}): {res.error}", "error": True}
                else:
                    rr = S.render_reply(res.data.get("reply", ""), box, allowed)
                    msg = {"role": "bot", "text": rr["text"], "verified": rr["verified"], "unverified": rr["unverified"],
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
                with lock:
                    CHAT["messages"].append({"role": "note", "text": "Writing the explanation (one to two minutes); it appears under the comparison table."})
            else:
                with lock:
                    CHAT["messages"].append({"role": "note", "text": "Run the methods first; the explanation reads their results."})
            wake()
            return
        ask_assistant(text)

    @reactive.effect
    @reactive.event(input.chat_action)
    def _chat_action():
        a = input.chat_action() or {}
        with lock:
            msgs = CHAT["messages"]
            try:
                act = msgs[int(a.get("m"))]["actions"][int(a.get("a"))]
            except (IndexError, KeyError, TypeError, ValueError):
                return
        t = act["type"]
        if t == "select_methods":
            keep = [m for m in act["method_ids"] if m in listed()]
            selected.set(keep)
            note = "Ticked: " + ", ".join(S.method_name(m, REGISTER) for m in keep) + ". Press Run to run them."
        elif t == "open_method":
            view.set(act["method_id"]); note = f"Opened {S.method_name(act['method_id'], REGISTER)}."
        elif t == "set_value":
            err = S.check_value(act["method_id"], act["param"], act["value"], REGISTER, ds()["endpoint"]["type"])
            if err:
                note = f"Not set: {err}"
            else:
                vals = dict(values()); vals[act["method_id"]] = {act["param"]: act["value"]}; values.set(vals)
                if act["method_id"] not in selected():
                    selected.set(list(selected()) + [act["method_id"]])
                note = f"Set {act['param']} = {act['value']:g} for {S.method_name(act['method_id'], REGISTER)}. Press Run to use it."
        else:
            view.set("compare"); note = "Showing the comparison."
        with lock:
            CHAT["messages"].append({"role": "note", "text": note})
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
            out.append(ui.div(ui.markdown("Hi. I can suggest methods for these data, explain what a setting does, or walk you "
                                          "through the results. I can tick methods and set values for you; **only you can run** them."),
                              class_="msg bot"))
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
                    badge = ui.span("numbers filled in from the results", class_="verified")
                acts = [ui.tags.button(a["label"], onclick=js("chat_action", {"m": i, "a": j})) for j, a in enumerate(m.get("actions") or [])]
                out.append(ui.div(ui.markdown(m["text"]), ui.div(*acts, class_="acts") if acts else None,
                                  ui.div(badge, " ", m.get("meta", ""), class_="meta") if (badge or m.get("meta")) else None,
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
            items = [("Explain the differences", "__explain__"), ("Which method should I report?", "Which method should I report, and why?"),
                     ("How much did each borrow?", "How much did each method borrow from the historical controls?")]
        else:
            first = next((m for m in selected() if m in values()), None)
            items = [("Which methods suit my data?", "Which methods suit these data, and why?"),
                     ("What do I need to decide?", "Which values do I need to choose before running, and what do they mean?")]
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
        sug = suggested(); sel = set(selected()); vals = values(); errs = value_errors()
        verdict = {v["method_id"]: v for v in (RUN.get("verdicts") or []) if v["config_id"] in
                   {r["config_id"] for r in (RUN.get("rows") or []) if not r.get("base_config_id")}}
        running = RUN.get("session") is not None and RUN["session"].busy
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
            if v["value"] is None:
                return None
            txt = f"P {v['value']:.3f}" if v["kind"] == "probability" else f"p {v['value']:.3f}"
            return ui.span(txt, class_="mres " + ("meets" if v["meets"] else "not"),
                           title="meets the decision rule" if v["meets"] else "does not meet the decision rule")

        def row(mid, locked=False):
            on = locked or mid in sel
            rt = S.typical_runtime(mid, REGISTER, _ep())
            chips = [ui.span(rt["label"], class_="chip warm" if rt["remote"] else "chip")]
            if mid in sug and not locked:
                chips.insert(0, ui.span("suggested", class_="chip blue"))
            if mid in S.FREQUENTIST:
                chips.append(ui.span("frequentist", class_="chip"))
            if S.uses_covariates(REGISTER, mid):
                chips.append(ui.span("uses covariates", class_="chip"))
            res = result_tag(mid)
            why = sug.get(mid) if mid in sug else None
            warn = S.caution(mid, d)
            head = ui.div(
                ui.span("✓" if on else "", class_="cb"),
                ui.div(ui.div(S.method_name(mid, REGISTER), class_="mname"),
                       ui.div(why, class_="mwhy") if why else (ui.div(S.method_how(mid), class_="mwhy") if locked else None),
                       ui.div(warn, class_="mwarn") if warn and not locked else None,
                       ui.div(*chips, res, class_="mmeta"), class_="mtext"),
                ui.span("›", class_="mopen", title="Open this method", onclick=f"event.stopPropagation();{js_view('open_method', mid)}"),
                class_="mrow" + (" sel" if on else "") + (" locked" if locked else ""),
                onclick=None if locked else js("toggle_method", mid))
            extra = None
            if on and not locked and mid in vals:
                param, value = next(iter(vals[mid].items()))
                live = S.value_meaning(mid, param, value, d)
                extra = ui.div(
                    ui.div(ui.tags.label(param), ui.tags.input(type="number", value=f"{value:g}" if isinstance(value, (int, float)) else "",
                                                               step="any",
                                                               onchange=f"studioSend('set_value', {{mid: {json.dumps(mid)}, param: {json.dumps(param)}, value: this.valueAsNumber}})"),
                           ui.span(live, class_="live") if live else None, class_="mval-row"),
                    ui.div(S.value_hint(mid, param, d), class_="hint"),
                    ui.div(errs[mid], class_="err") if mid in errs else None,
                    class_="mval")
            return ui.TagList(head, extra)

        items = listed()
        sug_ids = [m for m in items if m in sug]
        other = [m for m in items if m not in sug]
        hidden = [r for r in REGISTER.compatibility(d) if not r["compatible"] and r["method_id"] not in ANCHORS]
        not_listed = [m for m in available() if m not in items]
        n_run = len(run_ids())
        secs = S.batch_seconds(run_ids(), REGISTER, endpoint=_ep())
        return ui.div(
            ui.div(
                ui.div(ui.tags.h2("Methods"), ui.span(f"{len(sel & set(items))} ticked"), class_="panel-title"),
                ui.div("Suggested for these data", class_="group-label") if sug_ids else None,
                *[row(m) for m in sug_ids],
                ui.div("Also available", class_="group-label") if other else None,
                *[row(m) for m in other],
                ui.div("Always run: the two references", class_="group-label"),
                *[row(m, locked=True) for m in ANCHORS],
                ui.tags.details(ui.tags.summary(f"Not listed here ({len(hidden) + len(not_listed)})"),
                                ui.tags.ul(*[ui.tags.li(ui.tags.b(S.method_name(m, REGISTER)), ": left out by your covariate answer") for m in not_listed],
                                           *[ui.tags.li(ui.tags.b(S.method_name(r["method_id"], REGISTER)), ": ", (r["reasons"] or [""])[0][:110]) for r in hidden]),
                                class_="hidden-list") if hidden or not_listed else None,
                class_="ws-left-scroll"),
            ui.div(
                ui.tags.button(f"Running…" if running else f"Run {n_run} methods", class_="btn-run",
                               onclick=js("run_click", time.time()), disabled=running or None),
                ui.div(f"{len(ANCHORS)} references + {n_run - len(ANCHORS)} ticked · about {secs} s · you approve before it starts", class_="foot-note"),
                class_="ws-left-foot"),
            style="display:flex;flex-direction:column;height:100%")

    # -------------------------------------------------------------------------------- top: setup
    def plan_with_cutoff() -> dict:
        p = dict(base_plan() or {})
        p["decision_rules"] = [dict(r, probability=cutoff()) if r.get("probability") is not None else r for r in p.get("decision_rules", [])]
        return p

    @render.ui
    def setup_bar():
        d = ds()
        if not d:
            return None
        cur = d.get("current") or {}; hist = d.get("historical") or []
        n_hist = sum(h.get("n") or 0 for h in hist)
        ep = d["endpoint"]
        better = "Higher is better" if ep.get("direction", "higher_is_better") == "higher_is_better" else "Lower is better"
        data_card = ui.div(
            ui.div("Data", class_="kick"),
            ui.div(d.get("title") or ds_label(), class_="t"),
            ui.div(f"Current trial: {(cur.get('treatment') or {}).get('n')} treated, {(cur.get('control') or {}).get('n')} controls. "
                   f"History: {_plural(len(hist), 'study', 'studies')}, {n_hist} controls.", class_="s"),
            ui.div(f"Outcome: {ep.get('name', '')} ({ENDPOINT_WORDS.get(ep['type'], ep['type'])}; {better.lower()}).", class_="m"),
            class_="scard")
        q = question()
        cov_card = None
        if q:
            names = ", ".join(q["covariates"][:6]) + ("…" if len(q["covariates"]) > 6 else "")
            cov_card = ui.div(
                ui.div("Covariates", class_="kick"),
                ui.div(f"Adjust for {names}?", class_="t"),
                ui.div(*[ui.tags.button(lbl, class_="on" if mode() == k else None, onclick=js("cov_mode", k)) for k, lbl in q["choices"].items()],
                       class_="seg"),
                ui.div(q["why"], class_="m"),
                class_="scard")
        rule_card = ui.div(
            ui.div("Decision rule", class_="kick"),
            ui.div("Success when the treatment is better with probability above", class_="t"),
            ui.div(ui.span("cut-off"),
                   ui.tags.input(type="number", min="0.5", max="0.999", step="0.005", value=f"{cutoff():g}",
                                 onchange="studioSend('cutoff_set', this.value)"),
                   class_="cut"),
            ui.div(f"Bayesian methods compare their posterior probability with this cut-off; the frequentist ones use a "
                   f"one-sided test at level {1 - cutoff():.3g}.", class_="m"),
            class_="scard")
        return ui.div(data_card, cov_card, rule_card, class_="setup" + ("" if cov_card else " two"))

    @render.ui
    def stale_banner():
        ver_run()
        if not RUN.get("rows") or RUN.get("sig") is None:
            return None
        if current_signature() == RUN["sig"]:
            return None
        return ui.div(ui.span("Your choices changed since these results were computed."),
                      ui.tags.button("Run again", class_="btn2", onclick=js("run_click", time.time())), class_="banner")

    # -------------------------------------------------------------------------------- main
    @render.ui
    def main_view():
        ver_run(); ver_exp()
        d = ds()
        if not d:
            return None
        v = view()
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

    def ready_view():
        d = ds(); chosen = [m for m in listed() if m in selected()]
        sug = suggested()
        lis = [ui.tags.li(ui.tags.b(S.method_name(m, REGISTER)), f" — {sug[m]}" if m in sug else f" — {S.method_how(m)}") for m in chosen]
        fig = None
        if d["endpoint"]["type"] == "binary":
            fig = rates_fig(d)
        elif d["endpoint"]["type"] == "continuous":
            fig = means_fig(d)
        return ui.TagList(
            ui.div(ui.div(
                ui.div(ui.tags.h2(f"Ready to compare {len(chosen)} methods with the two references"),
                       ui.p("Tick or untick methods on the left; open one with › to read what it does and what it needs. "
                            "Nothing runs until you press Run and approve.", style="color:var(--ink2);font-size:.9rem;margin:0"),
                       ui.tags.ul(*lis) if lis else ui.p("No method ticked: the run would show the two references only.",
                                                         style="color:var(--muted);font-size:.86rem;margin-top:8px")),
                ui.div(ui.tags.button(f"Run {len(run_ids())} methods", class_="btn2 primary", onclick=js("run_click", time.time())),
                       ui.tags.button("Ask which methods suit these data", class_="btn2", onclick="studioAsk('Which methods suit these data, and why?')"),
                       style="display:flex;flex-direction:column;gap:8px;margin-left:auto;flex:none"),
                class_="ready"), class_="card2"),
            ui.div(ui.div(ui.tags.h3("The data"), ui.span("observed rates with 95% intervals" if fig is not None and d["endpoint"]["type"] == "binary"
                                                          else "observed means with 95% intervals", class_="sub"), class_="card2-h"),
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
                                    ui.span(words + " · " + S.typical_runtime(c["method_id"], REGISTER, _ep())["label"], class_="st")))
        el = time.time() - (RUN.get("started") or time.time())
        return ui.div(ui.div(ui.tags.h3("Running"), ui.span(f"{el:.0f} s so far · approved by {analyst()}", class_="sub"), class_="card2-h"),
                      ui.div(ui.tags.ul(*items, class_="prog"), class_="card2-b"), class_="card2")

    def comparison_view():
        rows = RUN["rows"]; plan = RUN["plan"]; d = ds()
        base = [r for r in rows if not r.get("base_config_id")]
        verdict = {v["config_id"]: v for v in RUN["verdicts"]}
        ro = RUN["readout"]
        cont = rows[0]["control_quantity"] in ("mean_control", "rmst_control") if rows else False
        eq = rows[0]["effect_quantity"] if rows else "risk_difference"
        unit = prior_ess_unit(rows)
        head = ui.div(
            ui.div(ui.div(ro["headline"], class_="big"), ui.div(ro["anchor_line"], class_="anchor") if ro.get("anchor_line") else None,
                   ui.div("Rule: " + S.rule_text(plan, d) + f". Approved by {plan.get('confirmation', {}).get('confirmed_by', analyst())}; run {RUN['record'].run_id}.",
                          class_="rule")),
            ui.div(ui.tags.button("Explain the differences", class_="btn2 primary", onclick=js("explain_click", time.time()),
                                  disabled=(EXP.get("status") == "running") or None),
                   ui.tags.button("Ask about these results", class_="btn2", onclick="studioOpenChat()"), class_="act"),
            class_="headline")
        trs = []
        for r in base:
            v = verdict.get(r["config_id"], {})
            pt, ci = _est(r.get("effect"), cont, signed=True)
            if v.get("kind") == "probability":
                ev = f"P = {v['value']:.3f}"
            elif v.get("kind") == "p_value":
                ev = f"one-sided p = {v['value']:.3f}"
            else:
                ev = "—"
            meets = v.get("meets")
            dec = ui.span("meets" if meets else "does not", class_="chip ok" if meets else "chip") if meets is not None else ui.span("—", class_="src")
            ess = r.get("prior_ess_elir")
            name = ui.tags.a(S.method_name(r["method_id"], REGISTER), class_="mlink", onclick=js_view("open_method", r["method_id"]))
            trs.append(ui.tags.tr(
                ui.tags.td(ui.span(class_="dot", style=f"background:{_color(r['method_id'])}"), name,
                           ui.span("  reference", class_="src") if r["method_id"] in ANCHORS else None),
                ui.tags.td(pt, " ", ui.span(ci, class_="src"), class_="num") if r["status"] == "ok" else ui.tags.td((r.get("error") or "failed")[:90]),
                ui.tags.td(ev, class_="num"), ui.tags.td(dec),
                ui.tags.td(f"{ess:.0f}" if isinstance(ess, (int, float)) else "—", class_="num"),
                class_="anchor" if r["method_id"] in ANCHORS else None))
        table = ui.tags.table(
            ui.tags.thead(ui.tags.tr(ui.tags.th("Method"), ui.tags.th(QUANTITY_LABELS.get(eq, eq) + ", 95% interval"),
                                     ui.tags.th("Evidence"), ui.tags.th("Decision"), ui.tags.th(f"Borrowed (prior ESS, {unit})"))),
            ui.tags.tbody(*trs), class_="t2")
        explain = explanation_card()
        return ui.TagList(
            ui.div(head, class_="card2"),
            ui.div(ui.div(ui.tags.h3("Treatment effect by method"), ui.span("point and 95% interval; filled = meets the rule", class_="sub"), class_="card2-h"),
                   ui.div(plot(forest(base, verdict, eq, cont)), class_="card2-b"), class_="card2"),
            ui.div(ui.div(ui.tags.h3("Side by side"), ui.span("click a method for its details", class_="sub"), class_="card2-h"),
                   ui.div(table, ui.div(prior_ess_note(rows), class_="note"), class_="card2-b"), class_="card2"),
            explain)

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
            badge = (ui.span(f"every number filled in from the results ({chk.get('numbers_checked', 0)})", class_="verified")
                     if EXP.get("verified") else ui.span("some numbers could not be checked: " + ", ".join(chk.get("unverified", []))[:150], class_="unverified"))
            body = ui.TagList(ui.div(badge, ui.span("  " + EXP.get("meta", ""), class_="src"), style="margin-bottom:10px"),
                              ui.div(ui.markdown(EXP.get("text") or ""), class_="explain"))
        return ui.div(ui.div(ui.tags.h3("Why the methods differ"), ui.span("written by the assistant; numbers filled in by the program", class_="sub"),
                             ui.div(ui.tags.button("Write again", class_="btn2", onclick=js("explain_click", time.time()),
                                                   disabled=(st == "running") or None), class_="right"), class_="card2-h"),
                      ui.div(body, class_="card2-b"), class_="card2")

    def forest(base: list[dict], verdict: dict, eq: str, cont: bool) -> go.Figure:
        ok = [r for r in base if r["status"] == "ok" and r.get("effect") and r["effect"].get("point") is not None][::-1]
        names = [S.method_name(r["method_id"], REGISTER) for r in ok]
        pts = [r["effect"]["point"] for r in ok]
        lo = [r["effect"].get("lower", p) for r, p in zip(ok, pts)]
        hi = [r["effect"].get("upper", p) for r, p in zip(ok, pts)]
        meets = [verdict.get(r["config_id"], {}).get("meets") for r in ok]
        colors = [_color(r["method_id"]) for r in ok]
        fig = go.Figure()
        fig.add_trace(go.Scatter(
            x=pts, y=names, mode="markers",
            marker=dict(size=13, color=[c if m else "#FFFFFF" for c, m in zip(colors, meets)], line=dict(width=2.2, color=colors),
                        symbol="circle"),
            error_x=dict(type="data", symmetric=False, array=[h - p for h, p in zip(hi, pts)], arrayminus=[p - l for l, p in zip(lo, pts)],
                         thickness=2, width=0, color="#9CA3AF"),
            customdata=[[l, h, "meets the rule" if m else ("does not meet the rule" if m is not None else "no decision")] for l, h, m in zip(lo, hi, meets)],
            hovertemplate="<b>%{y}</b><br>%{x:.3f}  [%{customdata[0]:.3f}, %{customdata[1]:.3f}]<br>%{customdata[2]}<extra></extra>"))
        fig.add_vline(x=0, line=dict(color="#6B7280", dash="dot", width=1))
        fig.update_layout(height=58 * max(len(ok), 2) + 70, margin=dict(l=10, r=20, t=10, b=48), plot_bgcolor="#FFFFFF", paper_bgcolor="#FFFFFF",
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
        crumb = ui.div(ui.tags.a("← All methods", class_="linkbtn", onclick=js_view("go_compare", time.time())), class_="crumb")
        tick = None
        if mid not in ANCHORS:
            on = mid in selected()
            tick = ui.tags.button("Ticked for the next run" if on else "Tick for the next run", class_="btn2" + ("" if on else " primary"),
                                  onclick=js("toggle_method", mid))
        verdict_chip = None
        if v and v.get("meets") is not None:
            verdict_chip = ui.span("meets the rule" if v["meets"] else "does not meet the rule", class_="chip ok" if v["meets"] else "chip")
        head = ui.div(ui.div(ui.div(ui.tags.h1(S.method_name(mid, REGISTER)), verdict_chip, style="display:flex;align-items:center;gap:10px"),
                             ui.div(S.method_how(mid), class_="how"),
                             ui.div(S.caution(mid, d), class_="mwarn", style="margin-top:4px") if S.caution(mid, d) else None),
                      ui.div(tick, style="margin-left:auto;flex:none"), class_="mhead")
        parts = [crumb, head]
        if row and row["status"] == "ok":
            cont = row["control_quantity"] in ("mean_control", "rmst_control")
            ept, eci = _est(row.get("effect"), cont, signed=True)
            cpt, cci = _est(row.get("control"), cont)
            nb = next((r for r in rows if r["method_id"] == "NO_BORROW"), None)
            nbpt, _ = _est(nb.get("control") if nb else None, cont)
            ess = row.get("prior_ess_elir"); unit = prior_ess_unit(rows)
            if v and v.get("kind") == "probability":
                ev, evd = f"{v['value']:.3f}", f"posterior probability of benefit; rule: above {RUN['readout']['cut']:g}"
            elif v and v.get("kind") == "p_value":
                ev, evd = f"{v['value']:.3f}", f"one-sided p ({v.get('how')}); rule: below {1 - RUN['readout']['cut']:.3g}"
            else:
                ev, evd = "—", "no decision for this method"
            kpis = ui.div(
                ui.div(ui.div("Treatment effect", class_="l"), ui.div(ept, class_="v"),
                       ui.div(f"{QUANTITY_LABELS.get(row['effect_quantity'], 'effect')}; 95% interval {eci}", class_="d"), class_="kpi2 plain"),
                ui.div(ui.div("Evidence", class_="l"), ui.div(ev, class_="v"), ui.div(evd, class_="d"),
                       class_="kpi2 " + ("good" if v and v.get("meets") else "no")),
                ui.div(ui.div("Borrowed", class_="l"), ui.div(f"{ess:.0f}" if isinstance(ess, (int, float)) else "—", class_="v"),
                       ui.div(f"prior ESS in {unit}; full pooling gives {row.get('prior_ess_full_pooling') or 0:.0f}" if isinstance(ess, (int, float))
                              else "no prior ESS on this scale for this method", class_="d"), class_="kpi2 plain"),
                ui.div(ui.div("Control arm", class_="l"), ui.div(cpt, class_="v"),
                       ui.div(f"{QUANTITY_LABELS.get(row['control_quantity'], 'control')}; 95% interval {cci}; without borrowing {nbpt}", class_="d"),
                       class_="kpi2 plain"),
                class_="kpis")
            parts.append(kpis)
            refs = [r for r in rows if not r.get("base_config_id") and (r["method_id"] in ANCHORS or r["method_id"] == mid)]
            verdict = {x["config_id"]: x for x in RUN["verdicts"]}
            mini = ui.div(ui.div(ui.tags.h3("Against the references"), class_="card2-h"),
                          ui.div(plot(forest(refs, verdict, row["effect_quantity"], cont), height=230), class_="card2-b"), class_="card2")
        elif row:
            parts.append(ui.div(ui.tags.b("This method failed in the last run. "), (row.get("error") or "")[:400], class_="callout2 bad"))
            mini = None
        else:
            msg = ("Not run yet. Tick it and press Run to see its result." if mid not in ANCHORS
                   else "The references run with every comparison; press Run.")
            parts.append(ui.div(msg, class_="callout2", style="margin-bottom:16px"))
            mini = None
        parts.append(ui.div(mini, settings_card(mid), class_="two-col") if mini else settings_card(mid))
        if result:
            diag = diagnostics_card(mid, result)
            if diag is not None:
                parts.append(diag)
        return ui.TagList(*parts)

    def settings_card(mid: str):
        d = ds()
        plan = RUN.get("plan") if RUN.get("plan") and any(c["method_id"] == mid for c in RUN["plan"]["configurations"]) else base_plan()
        try:
            entry = next((e for e in parameter_guide(plan, d, REGISTER) if e["method_id"] == mid), None)
        except Exception:
            entry = None
        trs = []
        choice = (values().get(mid) or {})
        for r in (entry or {}).get("rows", []):
            val = ui.span(r["value"])
            if r["param"] in choice:
                cur = choice[r["param"]]
                val = ui.div(ui.tags.input(type="number", step="any", value=f"{cur:g}",
                                           onchange=f"studioSend('set_value', {{mid: {json.dumps(mid)}, param: {json.dumps(r['param'])}, value: this.valueAsNumber}})"),
                             ui.span(S.value_meaning(mid, r["param"], cur, d) or "", class_="src"), class_="inline-edit")
            src = "your choice" if r["param"] in choice else r["source"]
            trs.append(ui.tags.tr(ui.tags.td(r["param"], class_="p"), ui.tags.td(val, ui.div(src, class_="src")), ui.tags.td(r["effect"], class_="e")))
        tech = (entry or {}).get("technical") or []
        body = ui.tags.table(ui.tags.thead(ui.tags.tr(ui.tags.th("Setting"), ui.tags.th("Value"), ui.tags.th("What it does"))),
                             ui.tags.tbody(*trs), class_="t2 ptable") if trs else ui.p("No settings: this method has nothing to tune.",
                                                                                         style="color:var(--muted);font-size:.86rem;margin:0")
        changed = RUN.get("sig") is not None and current_signature() != RUN.get("sig") and mid in selected()
        return ui.div(ui.div(ui.tags.h3("Settings"), ui.span("change a value, then run again", class_="sub") if choice else None, class_="card2-h"),
                      ui.div(body,
                             ui.div("Sampling and accuracy settings (" + ", ".join(tech) + ") change precision and run time, not the model.", class_="note") if tech else None,
                             ui.div(ui.tags.button("Run again with these settings", class_="btn2 primary", onclick=js("run_click", time.time())),
                                    style="margin-top:12px") if changed else None,
                             class_="card2-b"), class_="card2")

    def diagnostics_card(mid: str, result: dict):
        b = result.get("borrowing") or {}
        ps = b.get("ps_diagnostics")
        if ps:
            thr = ps.get("thresholds", {}); trim = ps.get("trimming", {}) or {}
            tf = (trim.get("n_trimmed", 0) / trim["n_external"]) if trim.get("n_external") else None
            smd_rows = (ps.get("smd") or {}).get("rows", [])
            worst = max((abs(x["after_weighting"]) for x in smd_rows if x.get("after_weighting") is not None), default=None)
            kish = (ps.get("weighting") or {}).get("kish_ess")
            facts = [("External controls dropped for poor overlap", f"{trim.get('n_trimmed', 0)} of {trim.get('n_external', 0)}"
                      + (f" ({tf:.0%})" if tf is not None else ""), tf is not None and tf > thr.get("trimmed_fraction", 0.2)),
                     ("Effective size of the kept external controls", f"{kish:.1f}" if isinstance(kish, (int, float)) else "—", False),
                     ("Largest covariate imbalance after weighting (|SMD|)", f"{worst:.2f}" if worst is not None else "—",
                      worst is not None and worst > thr.get("abs_smd", 0.1))]
            lis = [ui.tags.li(ui.span(k), ui.tags.b(v, style="margin-left:auto;color:" + ("var(--bad)" if flag else "var(--ink)")),
                              style="display:flex;gap:10px;padding:5px 0;border-bottom:1px solid var(--line2);font-size:.86rem") for k, v, flag in facts]
            return ui.div(ui.div(ui.tags.h3("Propensity-score check"), ui.span(ps.get("ps_model", ""), class_="sub"), class_="card2-h"),
                          ui.div(ui.tags.ul(*lis, style="list-style:none;padding:0;margin:0 0 12px"),
                                 ui.div(ui.div(plot(ps_hist_fig(ps), height=330)), ui.div(plot(smd_fig(ps), height=330)), class_="two-col"),
                                 class_="card2-b"), class_="card2")
        w = b.get("weight") or {}
        if w.get("value") is not None and w.get("definition") not in (None, "none"):
            return ui.div(ui.div(ui.tags.h3("How much it borrowed"), class_="card2-h"),
                          ui.div(ui.p(ui.tags.b(f"{w['value']:.3g}"), f"  ({w['definition'].replace('_', ' ')})", style="margin:0 0 6px"),
                                 ui.p(w.get("note") or "", class_="note", style="margin:0"), class_="card2-b"), class_="card2")
        return None


app = App(app_ui, server, static_assets={"/www": Path(__file__).parent / "www"})
