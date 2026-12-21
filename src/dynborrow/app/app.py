"""Shiny for Python dashboard: data → methods → plan (agent or example) → confirm → results → export.
Layout and components come from theme.py; figures from views.py; all statistics from the R engines via the orchestrator."""
from __future__ import annotations

import datetime as dt
import io
import json
import os
import shutil
import tempfile
import threading
from pathlib import Path

import pandas as pd
from shiny import App, reactive, render, req, ui

from .. import EXAMPLES_DIR, RUNS_DIR, REPO_ROOT
from .. import ingest
from ..agent.adapters import make_adapter
from ..agent.orchestrator import WorkflowSession
from ..engine.runner import expand_configurations, run_plan
from ..param_guide import parameter_guide
from ..provenance import plan_hash
from ..register import MethodRegister
from ..schemas import SchemaError, check_dataset, participant_level_path
from ..screening import prior_ess_note
from ..survival import read_records
from .theme import CSS, FONTS, METHOD_COLORS, callout, empty, kpi, make_theme, page_head, pill, role_pill, status_pill, stepper, table, timeline
from .views import (QUANTITY_LABELS, comparison_display, log_hr_note, dataset_tables, fmt_estimate, forest_fig, km_fig, means_fig, oc_metric_fig,
                    plan_tables, ps_hist_fig, quantity_keys, rates_fig, reproduce_r_script, results_display, results_table, screening_tables,
                    sens_fig, smd_fig, survival_curves_fig, weights_fig, plotly_html)

try:
    from dotenv import load_dotenv
    load_dotenv(REPO_ROOT / '.env')
except Exception:
    pass
REGISTER = MethodRegister()
# Binary and continuous example datasets; the pages show counts and rates or means and SDs according to the endpoint.
DATASETS = {p.stem: p for p in sorted((EXAMPLES_DIR / "datasets").glob("*.json"))}
DEFAULT_REQUESTS = {
    "binary": "Compare no borrowing, full pooling, a fixed power prior with a0 = 0.5, and a robust MAP prior with a 20% robust weight for the control response rate and the risk difference. 95% credible intervals.",
    "continuous": "Compare no borrowing, full pooling, a fixed power prior with a0 = 0.5, and a robust MAP prior with a 20% robust weight for the control mean and the mean difference. 95% credible intervals.",
    "survival": "Compare no borrowing, full pooling, a fixed power prior with a0 = 0.5 and the survival EXNEX method for the RMST difference at the default t*, with the control RMST and survival at t* and the log hazard ratio. 95% credible intervals.",
}
# Parameters that the Results page can vary on a slider: method -> {param: (min, max, step, label)}
SENS_PARAMS = {"PP_FIXED": {"a0": (0.0, 1.0, 0.05, "discount a0")}, "RMAP": {"robust_weight": (0.0, 1.0, 0.05, "robust (vague) weight")}, "EB_RMAP": {"gamma": (0.5, 0.95, 0.05, "ppp cutoff gamma")},
               "SAM": {"delta": (0.02, 0.4, 0.01, "clinical margin delta")}, "TEST_THEN_POOL": {"alpha_test": (0.005, 0.3, 0.005, "test level alpha")},
               "ELASTIC_PRIOR": {"q0": (0.5, 0.995, 0.005, "q0 (quantile of T under agreement)")},
               "DISCOUNT_PRIOR": {"alpha_max": (0.0, 1.0, 0.05, "alpha_max"), "weibull_scale": (0.05, 0.5, 0.005, "Weibull scale")},
               "PSCL": {"total_borrow": (0, 300, 10, "total borrowing A (patients)")}, "PS_PP": {"total_borrow": (0, 300, 10, "total borrowing A (patients)")}, "PS_SAM": {"delta": (0.02, 0.4, 0.01, "clinical margin delta")},
               # one value for every interval; each value is a JAGS fit of about a minute (Steve 2026-11-10: slow is acceptable)
               "SURV_EXNEX": {"ex_probability": (0.0, 1.0, 0.05, "exchangeability probability (all intervals)")}}


def _is_number(v) -> bool:
    return isinstance(v, (int, float)) and not isinstance(v, bool)


def _one_number(v):
    """A per-interval vector whose entries are all equal (SURV_EXNEX's ex_probability) is that number; any other vector
    stays a list: it has no place on a slider's axis."""
    if isinstance(v, (list, tuple)) and v and all(_is_number(x) for x in v) and len(set(v)) == 1:
        return v[0]
    return v


def sens_params(method_id: str, ds: dict | None) -> dict:
    """Slider parameters of one method on this dataset. The delta of SAM and PS-SAM is on the outcome scale, so for a
    continuous endpoint its range comes from the current-control sd: 0.05 to 1.5 sd in steps of 0.05 sd."""
    if method_id in ("SAM", "PS_SAM") and ds and ds["endpoint"]["type"] == "continuous":
        step = float(f"{float(ds['current']['control']['sd']) / 20:.2g}")
        return {"delta": (step, round(30 * step, 10), step, "clinical margin delta (outcome units)")}
    if method_id == "SAM" and ds and ds["endpoint"]["type"] == "survival":
        # delta on the hazard scale: 5% to 150% of the external hazard (SAM's exponential model)
        from .studio_support import historical_hazard
        lam = historical_hazard(ds)
        if not lam:
            return {}
        step = float(f"{lam / 20:.2g}")
        return {"delta": (step, round(30 * step, 10), step, "clinical margin delta (events per unit of time)")}
    return SENS_PARAMS.get(method_id, {})


def effective_param(cfg: dict, param: str, results: list[dict], endpoint: str | None = None):
    """The value of `param` a configuration ran with: its own, else the register default, else the value the engine
    recorded in conflict_diagnostics (a default it derives from the data; PS-SAM's continuous delta was one before
    PS_SAM 1.2); None when none of these has it."""
    params = cfg.get("params") or {}
    if param in params:
        return _one_number(params[param])
    try:
        full = REGISTER.validate_params(cfg["method_id"], params, endpoint)
    except Exception:
        full = {}
    if param in full:
        return _one_number(full[param])
    r = next((r for r in results if r.get("config_id") == cfg["config_id"] and r.get("status") == "ok"), None)
    return (((r or {}).get("borrowing") or {}).get("conflict_diagnostics") or {}).get(param)


def sens_rows(base: dict, param: str, values, results: list[dict], endpoint: str | None = None) -> list[tuple[float, dict]]:
    """(value of `param`, result) for every successful configuration of a sensitivity run: the base configuration and its
    grid (expand_configurations), each value resolved with effective_param."""
    cfgs = {c["config_id"]: c for c in expand_configurations({"configurations": [base], "sensitivity": [{"base_config_id": base["config_id"], "param": param, "values": list(values)}]})}
    rows = []
    for r in results:
        c = cfgs.get(r["config_id"])
        if r["status"] != "ok" or c is None:
            continue
        v = effective_param(c, param, [r], endpoint)
        if _is_number(v):                     # a base run with unequal per-interval values is not on the axis
            rows.append((float(v), r))
    return rows
OC_PATH = REPO_ROOT / "examples" / "oc_full" / "grid_v1" / "oc_summary.csv"
OC_DF = pd.read_csv(OC_PATH) if OC_PATH.exists() else None
OC_PSCL_PATH = next(iter(sorted((REPO_ROOT / "examples" / "oc_demo_pscl").glob("*.csv"))), None)
OC_PSCL_DF = pd.read_csv(OC_PSCL_PATH) if OC_PSCL_PATH else None
OC_METRICS = {"rejection_rate": ("P(declare superiority): type I error at effect 0, power at effect 0.15", 0.025), "coverage": ("95% interval coverage of the true risk difference", 0.95),
              "rmse": ("RMSE of the risk-difference estimate", None), "width": ("mean interval width", None), "bias": ("bias of the risk-difference estimate", 0.0)}
# Continuous grid with FIXED historical studies (docs/design/OC_CONTINUOUS.md): metrics in current-control SDs or patients.
OC_C_PATH = REPO_ROOT / "examples" / "oc_full" / "continuous_v1" / "oc_summary.csv"
OC_C_DF = pd.read_csv(OC_C_PATH) if OC_C_PATH.exists() else None
OC_C_METRICS = {"rejection_rate": ("P(declare benefit): type I error / power", 0.025),
                "coverage": ("95% interval coverage of the true MD", 0.95),
                "bias_sd": ("bias of the MD estimate, SDs (+ favours treatment)", 0.0),
                "rmse_sd": ("RMSE of the MD estimate, SDs", None), "width_sd": ("mean interval width, SDs", None),
                "mean_precision_gain": ("posterior precision gain (patients)", 0.0),
                "mean_prior_ess_sigma": ("prior ESS (patients, true SD)", None),
                "mean_borrowed_fraction": ("prior-ESS borrowed fraction (0 none, 1 full)", None)}
OC_C_METRIC_NAMES = {"rejection_rate": "rejection rate", "coverage": "coverage", "bias_sd": "bias (SDs)", "rmse_sd": "RMSE (SDs)",
                     "width_sd": "interval width (SDs)", "mean_precision_gain": "posterior precision gain", "mean_prior_ess_sigma": "prior ESS",
                     "mean_borrowed_fraction": "prior-ESS borrowed fraction"}
OC_C_HISTORIES = {"homog3": "3 x 100, homogeneous", "hetero3": "3 x 100, heterogeneous", "single1": "1 study x 300", "crohn": "Crohn placebo arms (6)"}
# Calibrated comparison (scripts/calibrate_oc.py): per history, n_c and method, the hyperparameter setting with the highest
# power at drift 0 among those whose largest type I error over |drift| <= 0.5 SD is <= 0.05
OC_CAL_PATH = REPO_ROOT / "examples" / "oc_full" / "continuous_calib_v1" / "calibration.csv"
OC_CAL_DF = pd.read_csv(OC_CAL_PATH) if OC_CAL_PATH.exists() else None
OC_C_XTITLE = "history better (+) or worse (−) than the current control, in current-control SDs"
PROVIDERS = {"codex": "Codex", "claude_code": "Claude Code"}
DEFAULT_PROVIDER = os.environ.get("DYNBORROW_PROVIDER", "codex")
if DEFAULT_PROVIDER not in PROVIDERS:
    DEFAULT_PROVIDER = "codex"
THEME = make_theme()


def _card(title, *body, **kw):
    return ui.card(ui.card_header(title), *body, **kw)


app_ui = ui.page_navbar(
    ui.nav_panel("Data",
        ui.layout_sidebar(
            ui.sidebar(ui.input_select("dataset", "Example dataset", choices=list(DATASETS)),
                       ui.input_file("upload", "Or upload a dataset JSON (+ participant CSV)", accept=[".json", ".csv"], multiple=True),
                       ui.p("One endpoint (binary: counts; continuous: n, mean and sd per arm; survival: participant-level times and events, historical studies as records or per-interval events and exposure), two current arms, historical control arms; participant-level files enable the propensity-score route.", class_="meta"),
                       ui.hr(),
                       ui.p(ui.tags.b("Or upload a table in the template layout"), class_="meta"),
                       ui.input_select("tbl_endpoint", "Endpoint", choices={"binary": "binary (0/1 response)", "continuous": "continuous", "survival": "time to event"}),
                       ui.panel_conditional("input.tbl_endpoint !== 'survival'",
                                            ui.input_radio_buttons("tbl_layout", "One row per", {"arm": "arm (summary counts)", "patient": "patient"}, inline=True)),
                       ui.download_button("tbl_template", "Download the template (filled with an example)", class_="btn-outline-secondary btn-sm"),
                       ui.input_text("tbl_name", "Outcome name", value="response", update_on="blur"),
                       ui.input_select("tbl_direction", "A better outcome is", choices={"higher_is_better": "higher", "lower_is_better": "lower"}),
                       ui.panel_conditional("input.tbl_endpoint === 'survival'",
                                            ui.input_text("tbl_time_unit", "Time unit", value="months", update_on="blur"),
                                            ui.input_text("tbl_breaks", "Interval cut points (optional)", placeholder="0, 3, 6, 12, 24", update_on="blur")),
                       ui.input_checkbox("tbl_randomized", "Randomized trial", value=True),
                       ui.input_checkbox("tbl_defs_match", "Historical studies measured the same endpoint", value=True),
                       ui.input_file("upload_table", "Upload the filled-in table (CSV)", accept=[".csv"]),
                       ui.output_ui("tbl_feedback"), width=320),
            ui.output_ui("ds_head"), ui.output_ui("ds_kpis"),
            ui.layout_columns(_card(ui.output_text("obs_title", inline=True), ui.output_ui("obs_plot")),
                              _card("Historical control studies", ui.output_ui("ds_hist_tbl")), col_widths=(7, 5)),
            ui.layout_columns(_card("Validation", ui.output_ui("ds_validation")), _card("Which methods this dataset supports", ui.output_ui("ds_compat")), col_widths=(5, 7)),
        )),
    ui.nav_panel("Methods",
        ui.layout_sidebar(
            ui.sidebar(ui.input_select("method_doc", "Method documentation", choices=REGISTER.ids()),
                       ui.input_select("status_filter", "Show in the catalogue", choices={"all": f"all {len(REGISTER.ids())} entries", "ready": "ready only", "pending": "not yet executable"}),
                       ui.p("Statuses change only with validation evidence; only ready methods are in the executable set.", class_="meta"), width=300),
            ui.output_ui("methods_head"), ui.output_ui("method_detail"), ui.output_ui("method_grid"),
        )),
    ui.nav_panel("Plan",
        ui.layout_sidebar(
            ui.sidebar(ui.input_select("backend", "Model provider", choices=PROVIDERS, selected=DEFAULT_PROVIDER),
                       ui.input_text("model", "Model (optional)", placeholder="Use the subscription default"),
                       ui.p("Uses your subscription login. The agent can inspect project files and create task files. Provider and model apply to the next draft.", class_="meta"),
                       ui.input_text_area("request", "Analyst request", rows=7, value=DEFAULT_REQUESTS["binary"]),
                       ui.input_action_button("draft", "Draft plan with the agent", class_="btn-primary"),
                       ui.hr(),
                       ui.input_action_button("compare_all", "Compare every available method", class_="btn-outline-secondary"),
                       ui.input_checkbox("cmp_grids", "with parameter grids (each method's main parameter at two more values)", value=True),
                       ui.input_selectize("cmp_exclude", "Leave out", choices=[], multiple=True, options={"placeholder": "no method left out"}),
                       ui.p("Drafted by the program, without a model: covariate balance, which methods can run, and one plan with all of them. You still confirm it before anything runs.", class_="meta"),
                       ui.hr(), ui.input_text_area("correction", "Correction for the agent (optional)", rows=3), ui.input_action_button("revise", "Revise plan", class_="btn-outline-primary"),
                       ui.hr(), ui.input_text("analyst", "Your name (confirmation record)", value=""),
                       ui.input_action_button("confirm_run", "Confirm plan and run engines", class_="btn-success"), width=380),
            ui.output_ui("plan_head"), ui.output_ui("plan_steps"), ui.output_ui("screen_card"),
            ui.layout_columns(_card("Plan preview — nothing runs before confirmation", ui.output_ui("plan_status"), ui.output_ui("plan_configs")),
                              _card("Agent trace", ui.output_ui("trace_view")), col_widths=(8, 4)),
            ui.output_ui("param_guide_card"),
            ui.output_ui("plan_lists"),
            ui.accordion(ui.accordion_panel("Plan JSON (what the gates and engines read)", ui.output_code("plan_json")), open=False),
        )),
    ui.nav_panel("Results",
        ui.output_ui("results_head"), ui.output_ui("run_header"), ui.output_ui("results_body")),
    ui.nav_panel("Simulations",
        ui.layout_sidebar(
            ui.sidebar(ui.input_select("oc_endpoint", "Endpoint", choices={"binary": "binary (grid_v1)", "continuous": "continuous (continuous_v1)"}),
                       ui.panel_conditional("input.oc_endpoint === 'binary'",
                           ui.input_select("oc_metric", "Metric", choices={k: k.replace("_", " ") for k in OC_METRICS}),
                           ui.input_select("oc_effect", "True effect", choices={"0.0": "0 (null: type I error)", "0.15": "+0.15 (power)"}),
                           ui.input_select("oc_nc", "Current control arm", choices={"30": "n_c = 30", "60": "n_c = 60"}),
                           ui.input_select("oc_history", "Historical studies", choices={"homog": "3 x 100, same rate", "hetero": "3 x 100, spread +-0.05"}),
                           ui.p("Synthetic data with known truth; 1,000 replicates per cell; the historical counts are redrawn in every replicate. These numbers describe the methods, not the observed trial.", class_="meta")),
                       ui.panel_conditional("input.oc_endpoint === 'continuous'",
                           ui.input_select("oc_c_metric", "Metric", choices=OC_C_METRIC_NAMES),
                           ui.input_select("oc_c_effect", "True effect (benefit direction)", choices={"0.0": "0 (null: type I error)", "0.4": "0.4 SD (power)"}),
                           ui.input_select("oc_c_nc", "Current control arm", choices={"20": "n_c = 20", "50": "n_c = 50"}),
                           ui.input_select("oc_c_history", "Fixed historical studies", choices=OC_C_HISTORIES),
                           ui.input_select("oc_c_sd", "Arm SD in the analysis", choices={"sampled": "observed SD (as in practice)", "true": "known SD (benchmark)"}),
                           ui.p("Synthetic current trials with known truth, 2,000 replicates per cell; effect 0.4 SD for power. The historical studies are FIXED (one realised history), so every number is conditional on that history. Homogeneous: means 49/50/51; heterogeneous: 47/50/53 (3 x 100, SD 10); single study: 1 x 300, mean 50 (RMAP's tau is then driven by its prior); Crohn: RBesT's 6 placebo arms, lower is better. The known-SD benchmark covers the homogeneous history. MD = treatment - control; benefit is declared when P(MD > 0) > 0.975 (Crohn: P(MD < 0) > 0.975). RMAP w = weight of the robust (vague) component; test-then-pool decides by a frequentist one-sided Wald test (p < 0.025). Precision gain = posterior precision of the control mean beyond no borrowing, in current-control patients (negative when a conflict widens the posterior). Hover a point or a table cell for its Monte Carlo SE. These numbers describe the methods, not the observed trial.", class_="meta")),
                       width=300),
            ui.output_ui("oc_head"), ui.output_ui("oc_kpis"),
            ui.layout_columns(_card("Metric against the historical shift — one line per configuration, error bars = Monte Carlo SE", ui.output_ui("oc_plot")),
                              _card("Selected cell", ui.output_ui("oc_table")), col_widths=(8, 4)),
            ui.output_ui("oc_calibrated"), ui.output_ui("oc_pscl"),
            ui.accordion(ui.accordion_panel("How the grid was produced, and how to run a new one",
                ui.markdown("Binary (grid_v1, historical counts redrawn in every replicate): `python scripts/make_oc_grid.py --reps 1000 --history-mode redraw` writes the scenario specs; on Rockfish `sbatch --array=1-40%40 --export=ALL,SPEC_DIR=examples/oc_full/specs,OUT_DIR=/scratch4/yxu70/$USER/borrowing-oc/grid_v2 rockfish/oc_array.slurm` runs one scenario per task (about 10 minutes each); `python scripts/collect_oc.py grid_v2` fetches the results, writes the CSV this page reads and the figures.\n\n"
                            "Continuous (continuous_v1, fixed history; docs/design/OC_CONTINUOUS.md): `python scripts/make_oc_grid_continuous.py --out <job>/specs` writes one spec bundle (260 scenarios), `Rscript engines/exec/prefit_map.R` fits each history's MAP prior once, `rockfish/oc_bundle.slurm` runs four scenarios per array task, and `python scripts/collect_oc.py continuous_v1` collects them. The calibrated comparison: `--calibration` writes the hyperparameter ladders (144 scenarios, drifts within ±0.5 SD), collected as continuous_calib_v1; `python scripts/calibrate_oc.py` picks each method's setting.\n\n"
                            "The simulator `engines/exec/simulate.R` sends every replicate through the same dispatcher and engines as an observed-data analysis, with identical replicate datasets and random numbers for every configuration.")), open=False),
        )),
    ui.nav_panel("Export",
        ui.output_ui("export_head"),
        _card("Reproducible exports", ui.output_ui("export_body"),
              ui.div(ui.download_button("dl_results_json", "results.json"), ui.download_button("dl_results_csv", "results.csv"),
                     ui.download_button("dl_plan", "plan.json"), ui.download_button("dl_record", "run_record.json"), ui.download_button("dl_r", "reproduce.R"), class_="chips"))),
    title=ui.span(ui.span(class_="brand-mark"), "Dynamic Borrowing Dashboard"), id="nav", fillable=False, theme=THEME,
    header=ui.head_content(FONTS, ui.tags.style(CSS), ui.tags.script(src="/www/plotly.min.js")),
)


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
    tick = reactive.Value(0)   # bumped whenever the WorkflowSession publishes an update
    busy = reactive.Value("")
    record_rv = reactive.Value(None)   # the finished run record; set once per run so plots and grids do not re-render on every tick
    kick = reactive.Value(0)           # bumped when a background job starts; the pollers depend on this, NOT on tick (a poller that
                                       # reads tick and bumps it invalidates itself inside one flush and the client never gets updates)

    def start_polling():
        with reactive.isolate():
            kick.set(kick() + 1)

    def bump():
        with reactive.isolate():
            tick.set(tick() + 1)

    @reactive.effect
    def _load_dataset():
        f = input.upload()
        if f:
            # keep the uploaded files together under their original names so a participant-level CSV resolves next to the JSON
            d = Path(tempfile.mkdtemp(prefix="dynborrow-upload-"))
            for item in f:
                shutil.copy(item["datapath"], d / Path(item["name"]).name)
            js = [x for x in f if x["name"].lower().endswith(".json")]
            if not js:
                ui.notification_show("Upload needs the dataset JSON (plus the participant CSV it points to, if any).", type="error", duration=10); return
            p = d / Path(js[0]["name"]).name
            try:
                new = json.loads(p.read_text()); dataset.set(new); dataset_dir.set(d)
            except Exception as e:
                ui.notification_show(f"Could not read {p.name}: {e}", type="error", duration=10); return
        else:
            p = DATASETS[input.dataset()]
            new = json.loads(p.read_text()); dataset.set(new); dataset_dir.set(p.parent)
        table_feedback.set(None); table_source.set(None); table_in_use.set(False)
        _after_new_dataset(new)

    def _after_new_dataset(new):
        plan_session.set(None); record_rv.set(None); busy.set(""); bump()
        # keep the example request in step with the endpoint, unless the analyst has written their own
        ep = (new.get("endpoint") or {}).get("type") if isinstance(new, dict) else None
        with reactive.isolate():
            cur = input.request()
        if ep in DEFAULT_REQUESTS and cur in DEFAULT_REQUESTS.values() and cur != DEFAULT_REQUESTS[ep]:
            ui.update_text_area("request", value=DEFAULT_REQUESTS[ep])

    # ---- Upload from the table template (src/dynborrow/ingest.py) --------------------------------------------------
    # The uploaded table stays the dataset's source until another dataset is chosen, so changing a form setting (endpoint,
    # direction, cut points, ...) converts it again: the dataset in use always matches the form.
    table_feedback = reactive.Value(None)
    table_source = reactive.Value(None)          # (saved copy of the upload, its file name)
    table_in_use = reactive.Value(False)         # the dataset in use was converted from that upload

    @reactive.effect
    @reactive.event(input.upload_table)
    def _store_table():
        f = input.upload_table()
        if not f:
            return
        keep = Path(tempfile.mkdtemp(prefix="dynborrow-table-src-")) / Path(f[0]["name"]).name
        shutil.copy(f[0]["datapath"], keep)
        table_in_use.set(False)
        table_source.set((str(keep), f[0]["name"]))

    @reactive.effect
    def _load_table():
        src = table_source()
        endpoint, name, direction = input.tbl_endpoint(), input.tbl_name(), input.tbl_direction()
        randomized, defs_match, unit, breaks = input.tbl_randomized(), input.tbl_defs_match(), input.tbl_time_unit(), input.tbl_breaks()
        if not src:
            return
        path, fname = src
        with reactive.isolate():
            in_use = table_in_use()
        try:
            conv = ingest.dataset_from_table(
                ingest.read_table(path), endpoint=endpoint, name=name, direction=direction,
                dataset_id=ingest.slug(Path(fname).stem), randomized=randomized,
                time_unit=unit if endpoint == "survival" else None,
                time_breaks=ingest.parse_breaks(breaks) if endpoint == "survival" else None,
                definitions_match=defs_match, filename=fname)
            d = Path(tempfile.mkdtemp(prefix="dynborrow-table-"))
            _, warnings = ingest.write_dataset(conv, d)
        except Exception as e:     # TableError lists the table's problems; anything else is reported, not raised
            problems = e.problems if isinstance(e, ingest.TableError) else [f"The table could not be converted ({type(e).__name__}: {e})."]
            table_feedback.set({"ok": False, "file": fname, "items": problems, "kept": in_use})
            ui.notification_show(f"{fname}: {len(problems)} problem(s), listed under the upload.", type="error", duration=10)
            return
        table_feedback.set({"ok": True, "file": fname, "items": warnings})
        dataset.set(conv.dataset); dataset_dir.set(d)
        _after_new_dataset(conv.dataset)
        table_in_use.set(True)
        if not in_use:
            ui.notification_show(f"{fname} converted and checked: {endpoint} endpoint, {len(conv.dataset['historical'])} historical "
                                 "study(ies). Its summary is on this page.", duration=8)

    @render.ui
    def tbl_feedback():
        fb = table_feedback()
        if not fb:
            return ui.p("Column names are fixed, their order is free; the template shows both layouts. Every problem is "
                        "reported with its row (the header is row 1) and column.", class_="meta")
        items = ui.tags.ul(*[ui.tags.li(x) for x in fb["items"][:40]], class_="small", style="margin:0") if fb["items"] else None
        if fb["ok"]:
            return callout(ui.p(ui.tags.b(f"{fb['file']}: converted."), " Notes:" if fb["items"] else ""), items,
                           kind="warn" if fb["items"] else "ok")
        if fb.get("kept"):     # a form setting changed after a good conversion: that conversion stays in use
            head = (f"{fb['file']}: {len(fb['items'])} problem(s) with these settings.",
                    " The dataset in use is still the one converted with the previous settings.")
        else:
            head = (f"{fb['file']}: {len(fb['items'])} problem(s); nothing was loaded.", "")
        return callout(ui.p(ui.tags.b(head[0]), head[1]), items, kind="bad")

    @render.download(filename=lambda: f"{input.tbl_endpoint()}_one_row_per_"
                                      f"{'patient' if input.tbl_endpoint() == 'survival' else input.tbl_layout()}_template.csv")
    def tbl_template():
        layout = "patient" if input.tbl_endpoint() == "survival" else input.tbl_layout()
        yield ingest.template_table(input.tbl_endpoint(), layout).to_csv(index=False)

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
                 pill("participant-level data" if ds.get("participant_level") else ("aggregate summaries only" if ds["endpoint"]["type"] == "continuous" else "aggregate counts only"), "muted"),
                 pill(f"source: {ds['provenance']['source']}", "muted")]
        return page_head("Dataset", ds.get("title", ds["dataset_id"]), ds.get("description") or f"dataset id {ds['dataset_id']}", *chips)

    @render.ui
    def ds_kpis():
        ds = req(dataset()); cur = ds["current"]; hist = ds.get("historical", [])
        pt, pc = cur["treatment"], cur["control"]
        if ds["endpoint"]["type"] == "survival":
            ev = lambda a: sum(a["interval_events"]); ex = lambda a: sum(a["interval_exposure"])
            r0 = sum(ev(h) for h in hist); e0 = sum(ex(h) for h in hist)
            hz_c = ev(pc) / ex(pc) if ex(pc) > 0 else None
            ratio = (r0 / e0) / hz_c if hist and e0 > 0 and hz_c else None
            unit = ds["endpoint"].get("time_unit", "time unit")
            return ui.layout_columns(
                kpi("Current treatment", f"{pt['events']} / {pt['n']}", f"events / patients · max follow-up {pt['max_followup']:.3g} {unit}", "accent"),
                kpi("Current control", f"{pc['events']} / {pc['n']}", f"events / patients · max follow-up {pc['max_followup']:.3g} {unit}", "ink"),
                kpi("Historical controls", f"{r0} events" if hist else "none", f"{len(hist)} stud{'y' if len(hist)==1 else 'ies'}; exposure {e0:.4g} {unit}" if hist else "no borrowing possible", "warn" if hist else "accent2"),
                kpi("Hazard ratio history / current control", f"{ratio:.2f}" if ratio else "—", "crude (events / exposure over all intervals); far from 1 means prior-data conflict" if ratio else "",
                    "ok" if ratio and abs(ratio - 1) < 0.1 else ("warn" if ratio and abs(ratio - 1) < 0.3 else "accent2")),
                col_widths=(3, 3, 3, 3))
        if ds["endpoint"]["type"] == "continuous":
            n0 = sum(h["n"] for h in hist)
            w = [h["n"] / h["sd"] ** 2 for h in hist]
            m0 = sum(wi * h["mean"] for wi, h in zip(w, hist)) / sum(w) if hist else None
            gap = (m0 - pc["mean"]) if hist else None
            g = abs(gap) / pc["sd"] if gap is not None else None   # in current-control SDs
            return ui.layout_columns(
                kpi("Current treatment", f"{pt['mean']:.4g}", f"mean of {pt['n']} · sd {pt['sd']:.3g}", "accent"),
                kpi("Current control", f"{pc['mean']:.4g}", f"mean of {pc['n']} · sd {pc['sd']:.3g}", "ink"),
                kpi("Historical controls", f"{m0:.4g}" if hist else "none", f"{len(hist)} stud{'y' if len(hist)==1 else 'ies'}, n {n0}; precision-weighted mean" if hist else "no borrowing possible", "warn" if hist else "accent2"),
                kpi("History minus current control", f"{gap:+.4g}" if gap is not None else "—", f"{gap / pc['sd']:+.2f} current-control SD; large gaps mean prior-data conflict" if gap is not None else "",
                    "ok" if g is not None and g < 0.1 else ("warn" if g is not None and g < 0.3 else "accent2")),
                col_widths=(3, 3, 3, 3))
        n0 = sum(h["n"] for h in hist); x0 = sum(h["x"] for h in hist)
        gap = (x0 / n0 - pc["x"] / pc["n"]) if n0 else None
        gap_tone = "ok" if gap is not None and abs(gap) < 0.05 else ("warn" if gap is not None and abs(gap) < 0.15 else "accent2")
        return ui.layout_columns(
            kpi("Current treatment", f"{pt['x']} / {pt['n']}", f"rate {pt['x']/pt['n']:.3f}", "accent"),
            kpi("Current control", f"{pc['x']} / {pc['n']}", f"rate {pc['x']/pc['n']:.3f}", "ink"),
            kpi("Historical controls", f"{x0} / {n0}" if n0 else "none", f"{len(hist)} stud{'y' if len(hist)==1 else 'ies'}; pooled rate {x0/n0:.3f}" if n0 else "no borrowing possible", "warn" if n0 else "accent2"),
            kpi("History minus current control", f"{gap:+.3f}" if gap is not None else "—", "observed gap in response rate; large gaps mean prior-data conflict" if gap is not None else "", gap_tone),
            col_widths=(3, 3, 3, 3))

    @render.text
    def obs_title():
        ds = req(dataset())
        if ds["endpoint"]["type"] == "survival":
            return "Kaplan-Meier curves of the current arms (and of historical studies given as records)"
        return ("Observed means with 95% intervals (arm sd treated as known)" if ds["endpoint"]["type"] == "continuous"
                else "Observed response rates with 95% Wilson intervals")

    @render.ui
    def obs_plot():
        ds = req(dataset())
        if ds["endpoint"]["type"] == "survival":
            p = participant_level_path(ds, dataset_dir())
            return plotly_html(km_fig(ds, read_records(p, ds) if p is not None and p.exists() else None))
        return plotly_html(means_fig(ds) if ds["endpoint"]["type"] == "continuous" else rates_fig(ds))

    @render.ui
    def ds_hist_tbl():
        ds = req(dataset()); _, hist = dataset_tables(ds)
        if hist.empty:
            return empty("No historical studies", "Only the no-borrowing analysis is available for this dataset.")
        match = lambda r: pill("endpoint matches", "ok") if r["endpoint match"] else pill("endpoint match unknown", "warn")
        if ds["endpoint"]["type"] == "survival":
            given = lambda r: ("records" if r["format"] == "participant_level" else "intervals") + ("" if pd.isna(r["n"]) else f", n {int(r['n'])}")
            rows = [[ui.span(r["study"], class_="mono"), given(r), str(r["events"]), f"{r['exposure']:.0f}", f"{r['hazard']:.3g}" if pd.notna(r["hazard"]) else "—", match(r)]
                    for r in hist.to_dict("records")]
            return table(rows, ["study", "given as", "events", "exposure", "hazard", "endpoint"], ["", "", "num", "num", "num", ""])
        if ds["endpoint"]["type"] == "continuous":
            rows = [[ui.span(r["study"], class_="mono"), str(r["n"]), f"{r['mean']:.4g}", f"{r['sd']:.4g}", match(r)] for r in hist.to_dict("records")]
            return table(rows, ["study", "n", "mean", "sd", "endpoint"], ["", "num", "num", "num", ""])
        rows = [[ui.span(r["study"], class_="mono"), str(r["n"]), str(r["responders"]), f"{r['rate']:.3f}", match(r)] for r in hist.to_dict("records")]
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
        rows = REGISTER.compatibility(req(dataset()), dataset_dir=dataset_dir())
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

        def ptable(schema):
            props = (schema or {}).get("properties") or {}; required = (schema or {}).get("required") or []
            rows = [[ui.span(k, class_="mono"), ui.span(json.dumps(v.get("default")) if "default" in v else ("required" if k in required else "—"), class_="mono"),
                     ui.span(v.get("description") or (f"enum {v['enum']}" if "enum" in v else v.get("type", "")), class_="small muted")] for k, v in props.items()]
            return table(rows, ["parameter", "default", "meaning"]) if rows else ui.p("no parameters", class_="meta")

        # methods whose parameters differ by endpoint (params_schema_by_endpoint) show one table per endpoint
        by_ep = d.get("params_schema_by_endpoint") or {}
        param_tables = [ui.h6("Parameters and defaults" + (" — binary" if by_ep else "")), ptable(d.get("params_schema"))]
        for ep, schema in by_ep.items():
            param_tables += [ui.h6(f"Parameters and defaults — {ep}"), ptable(schema)]
        engines = [pill(f"{e.get('name')} · {e.get('package')} · {e.get('site', 'local')}", "info") for e in d.get("engines", [])]
        head = ui.div(ui.div(ui.span(d["method_id"], class_="mono muted"), " ", status_pill(d["status"]), " ", pill(d["family"].replace("_", " "), "muted"), " ",
                             pill("endpoints: " + (", ".join(d.get("endpoints") or []) or "none"), "info"), " ", pill(f"v{d['version']}" + (f" · review row {d['review_row']}" if d.get('review_row') else ""), "muted"), class_="chips", style="margin:0 0 .4rem"),
                      ui.h4(d["name"], style="font-family:var(--serif);font-weight:600;margin:0 0 .6rem"), ui.p(d.get("model", ""), class_="small", style="max-width:95ch"))
        left = ui.div(*param_tables,
                      ui.h6("Weight reported as"), ui.p(d.get("weight_definition", "—"), class_="small"), ui.h6("ESS reported as"), ui.p(d.get("ess_definition", "—"), class_="small"),
                      ui.h6("Engines"), ui.div(*engines, class_="chips"), class_="doc-section")
        right = ui.div(ui.h6("Validation evidence"), _list(d.get("validation_evidence", [])), ui.h6("Assumptions"), _list(d.get("assumptions", [])),
                       ui.h6("Support boundaries"), _list(d.get("support_boundaries", [])), ui.h6("References"), _list(d.get("references", [])), class_="doc-section")
        return ui.card(ui.card_header("Documentation"), head, ui.layout_columns(left, right, col_widths=(6, 6)))

    @render.ui
    def method_grid():
        f = input.status_filter(); ds = dataset()
        compat = {r["method_id"]: r for r in REGISTER.compatibility(ds, dataset_dir=dataset_dir())} if ds else {}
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
    def task_busy():
        s = plan_session()
        return bool(busy() or (s and s.busy))

    def new_session(ds):
        return WorkflowSession(ds, make_adapter(input.backend(), model=input.model().strip() or None),
                               REGISTER, dataset_dir=dataset_dir(), out_root=RUNS_DIR, workers=4)

    @reactive.effect
    def _task_controls():
        tick(); s = plan_session()
        active = task_busy()
        for name in ("draft", "compare_all"):
            ui.update_action_button(name, disabled=active)
        ui.update_action_button("revise", disabled=active or not (s and s.plan))
        ui.update_action_button("confirm_run", disabled=active or not (
            s and s.plan and s.state.get("status") == "needs_review") or bool(s and s.blocking_issues()))
        ui.update_action_button("explain_btn", disabled=active or not (s and s.record))

    def _run_agent(s, fn, label):
        try:
            fn()
            busy.set(label); start_polling(); bump()
        except Exception as exc:
            ui.notification_show(f"Task failed: {exc}", type="error", duration=12)

    @reactive.effect
    @reactive.event(input.draft)
    def _draft():
        if task_busy():
            return
        ds = req(dataset()); request = input.request()
        try:
            s = new_session(ds)
        except Exception as exc:
            ui.notification_show(f"Cannot start: {exc}", type="error", duration=12); return
        plan_session.set(s); record_rv.set(None)
        _run_agent(s, lambda: s.draft(request, background=True), "Drafting plan")

    @reactive.effect
    def _compare_all_choices():
        """Compare-all can leave out any method that runs on the current dataset, except the two anchors. Its own effect on
        the dataset, so it follows every way a dataset arrives (example picker, upload)."""
        ds = dataset()
        try:
            runnable = [r["method_id"] for r in REGISTER.compatibility(ds, dataset_dir=dataset_dir()) if r["compatible"] and r["method_id"] not in ("NO_BORROW", "FULL_POOL")] if ds else []
        except Exception:
            runnable = []
        ui.update_selectize("cmp_exclude", choices=runnable, selected=[])

    @reactive.effect
    @reactive.event(input.compare_all)
    def _compare_all():
        """Compare-all: the program screens the dataset and drafts one plan with every available method (no model call)."""
        if task_busy():
            return
        ds = req(dataset())
        options = {"exclude": list(input.cmp_exclude() or []), **({"grids": True} if input.cmp_grids() else {})}
        try:
            s = new_session(ds)
        except Exception as exc:
            ui.notification_show(f"Cannot start: {exc}", type="error", duration=12); return
        plan_session.set(s); record_rv.set(None)
        _run_agent(s, lambda: s.compare_all(options, background=True), "Screening methods")

    @reactive.effect
    @reactive.event(input.revise)
    def _revise():
        if task_busy():
            return
        s = req(plan_session()); req(s.plan)
        correction = input.correction().strip(); req(correction)
        record_rv.set(None)
        _run_agent(s, lambda: s.revise(correction, background=True), "Revising plan")

    @reactive.effect
    @reactive.event(input.confirm_run)
    def _confirm_run():
        if task_busy():
            return
        s = req(plan_session()); req(s.plan)
        try:
            s.confirm_and_run(input.analyst(), background=True)
            busy.set("Running engines"); start_polling(); bump()
            ui.notification_show("Plan confirmed. Results and their explanation will appear automatically.", duration=6)
        except Exception as exc:
            ui.notification_show(f"Execution refused: {exc}", type="error", duration=12)

    @reactive.effect
    @reactive.event(input.explain_btn)
    def _explain():
        if task_busy():
            return
        s = req(plan_session()); req(s.record)
        try:
            s.explain(background=True)
            busy.set("Explaining results"); start_polling(); bump()
        except Exception as exc:
            ui.notification_show(f"Explanation not started: {exc}", type="error", duration=12)

    seen = {"terminal": None}

    @reactive.effect
    def _poll_workflow():
        kick(); s = plan_session()
        if not s:
            return
        with reactive.isolate():
            if s.record is not None and record_rv() is not s.record:
                record_rv.set(s.record)
        if s.busy:
            busy.set(s.activity)
            reactive.invalidate_later(1)
        else:
            busy.set("")
            marker = (id(s), s.state.get("status"), s.error, len(s.state.get("trace", [])))
            if seen["terminal"] != marker:
                seen["terminal"] = marker
                if s.error:
                    ui.notification_show(f"Task stopped: {s.error}", type="error", duration=15)
                elif s.state.get("status") == "needs_review":
                    ui.notification_show(s.warning or "Plan ready for review. Confirm to run, or enter a correction.",
                                         type="warning" if s.warning else "default", duration=12 if s.warning else 8)
                elif s.state.get("status") == "complete":
                    ui.notification_show("Results ready; explanation references verified." + (f" {s.warning}" if s.warning else ""),
                                         type="warning" if s.warning else "default", duration=12 if s.warning else 8)
        bump()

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
                 ("Explained and checked", "done" if exp and exp.verified else ("active" if ph == "done" else "todo"))]
        return ui.div(stepper(steps), style="margin:-.25rem 0 1rem")

    @render.ui
    def plan_status():
        tick(); s = plan_session()
        st = getattr(s, "exec_state", None) if s else None
        if st and st["status"] == "running":
            rows = [ui.tags.li(ui.span(cid, class_="mono"), " ", pill(state.lower(), "info" if state in ("RUNNING", "DONE") else "muted")) for cid, state in st["latest"].items()] or [ui.tags.li("submitting…")]
            return callout(ui.p(ui.tags.b(f"Running since {st['started_at'][11:]}"), " — the page refreshes every 5 s; remote configurations queue on Rockfish."), ui.tags.ul(*rows, class_="small", style="margin:0"))
        if s and s.error:
            return callout(ui.p(s.error), kind="bad")
        if busy():
            return callout(ui.p(ui.tags.b(busy() + "…")))
        if not s or not s.plan:
            return empty("No plan yet", "Describe the analysis in the sidebar and press Draft plan (the agent starts from the platform's recommended plan), or compare every available method.")
        p = s.plan; blocking = s.blocking_issues()
        line = f"**{p['plan_id']}** · status **{p['status']}** · dataset hash `{p['dataset_ref']['data_hash'][:19]}…`"
        conf = p.get("confirmation") or {}
        if p["status"] == "confirmed" and conf:
            line += (f" · confirmed by **{conf.get('confirmed_by', '?')}** at {str(conf.get('confirmed_at', ''))[11:16]}"
                     f" · plan hash `{str(conf.get('plan_hash', ''))[7:19]}…`")
        warning = s.state.get("warning")
        if blocking:
            return callout(ui.markdown(line), ui.p(ui.tags.b("Blocked: "), "; ".join(blocking)), kind="warn")
        if warning:
            return callout(ui.markdown(line), ui.p(warning), kind="warn")
        return callout(ui.markdown(line + (" · ready for confirmation — only you can run it" if p["status"] == "draft" else "")), kind="ok" if p["status"] == "confirmed" else "")

    @render.ui
    def screen_card():
        """Compare-all only: what the deterministic screen found before any plan is confirmed."""
        tick(); s = plan_session()
        scr = s.state.get("screening") if s else None
        if not scr:
            return None
        cov = scr["covariates"]; t = screening_tables(scr)
        kind = {"negligible": "ok", "moderate": "warn", "substantial": "bad"}.get(cov["verdict"], "")
        def df_table(df):
            return table([[str(v) for v in r] for r in df.values.tolist()], list(df.columns))
        flags = [ui.tags.li(f, class_="small") for f in cov.get("flags", [])]
        return ui.layout_columns(
            _card("Covariate balance — current trial against the external controls (computed by the program)",
                  callout(ui.p(ui.tags.b(f"Verdict: {cov['verdict'].replace('_', ' ')}. "), cov["summary"]), kind=kind),
                  (df_table(t["balance"]) if not t["balance"].empty else None), (ui.tags.ul(*flags) if flags else None),
                  (ui.p(cov["caveat"], class_="meta") if cov.get("caveat") else None)),
            _card("Which methods run on this dataset, and what the covariate verdict means for each",
                  table([[ui.span(m["method"], class_="mono"), status_pill(m["status"]), m["uses covariates"],
                          pill("runs", "ok") if m["this dataset"] == "runs" else pill("not available", "muted"),
                          ui.span(m["note"] if len(m["note"]) <= 110 else m["note"][:107] + "…", class_="small muted", title=m["note"])]
                         for m in t["methods"].to_dict("records")], ["method", "status", "uses covariates", "this dataset", "note"])),
            col_widths=(5, 7))

    @render.ui
    def plan_configs():
        tick(); s = plan_session(); req(s and s.plan)
        rows = [[ui.div(ui.span(c["config_id"], class_="mono"), (ui.div(c.get("label") or "", class_="meta") if c.get("label") else None)),
                 ui.span(c["method_id"], style=f"color:{METHOD_COLORS.get(c['method_id'], '#15213B')};font-weight:600;white-space:nowrap"), role_pill(c["role"]),
                 ui.span(fmt_params(c.get("params", {})), class_="mono small")]
                for c in s.plan.get("configurations", [])]
        return ui.div(table(rows, ["configuration", "method", "role", "parameters"]), style="margin-top:.8rem")

    @render.ui
    def param_guide_card():
        """For every method of the plan: each parameter's value here, the range the register accepts, the default and what
        the parameter does. Built by the program from the method register (dynborrow.param_guide); no model."""
        tick(); s = plan_session(); req(s and s.plan)
        try:
            guide = parameter_guide(s.plan, req(dataset()), REGISTER)
        except Exception:
            guide = []
        if not guide:
            return None
        kinds = {"set in the plan": "info", "register default": "muted", "engine default": "muted", "needs your value": "bad"}
        rows = []
        for e in guide:
            head = ui.div(ui.span(e["method_id"], style=f"color:{METHOD_COLORS.get(e['method_id'], '#15213B')};font-weight:600;white-space:nowrap"),
                          ui.div(e["config_id"] or "not in the plan yet", class_="meta mono"))
            for i, r in enumerate(e["rows"]):
                here = ui.div(ui.span(r["value"], class_="mono"), " ", pill(r["source"], kinds.get(r["source"], "muted")),
                              (ui.div("also run at " + ", ".join(f"{v:g}" if isinstance(v, (int, float)) else str(v) for v in r["grid"]), class_="meta") if r["grid"] else None))
                rows.append([head if i == 0 else "", ui.span(r["param"], class_="mono"), here, ui.span(r["allowed"], class_="small"),
                             ui.span(r["default"], class_="small"), ui.span(r["effect"], class_="small")])
            if e["technical"]:
                rows.append([head if not e["rows"] else "", ui.span("other settings", class_="meta"), ui.span(", ".join(e["technical"]), class_="mono small"), "", "",
                             ui.span("MCMC and numerical-accuracy settings: they affect precision and run time, not the model (see the Methods page).", class_="small muted")])
        return _card("Parameter guide — what each parameter of this plan's methods accepts and does (from the method register; no model)",
                     table(rows, ["method", "parameter", "in this plan", "accepts", "default", "what it does"]))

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
        return ui.div(ui.div(pill(f"{tr.backend} / {tr.model}", "ink"), pill(f"{tr.turns} model calls", "muted"), pill(f"{tr.duration_s}s", "muted"), class_="chips", style="margin:0 0 .6rem"),
                      timeline(items) if items else ui.p("no tool calls", class_="meta"),
                      ui.p("Task files: ", s.state["workspace"], class_="meta") if s.state.get("workspace") else None,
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
        st = getattr(s, "exec_state", None) if s else None
        if st and st["status"] == "running":
            rows = [ui.tags.li(ui.span(cid, class_="mono"), " ", pill(state.lower(), "info" if state in ("RUNNING", "DONE") else "muted")) for cid, state in st["latest"].items()] or [ui.tags.li("submitting…")]
            return callout(ui.p(ui.span(class_="spinner-border spinner-border-sm", style="margin-right:.5rem"), ui.tags.b(f"Engines running since {st['started_at'][11:]}"), " — this page fills in when they finish."), ui.tags.ul(*rows, class_="small", style="margin:0"))
        if not s or not s.record:
            return empty("No run yet", "Confirm a plan on the Plan page; results appear here when the engines finish.")
        rec = s.record; corr = s.correspondence()
        match = corr.get("checked") and not corr["mismatches"]
        return ui.card(ui.div(ui.div(pill("plan ↔ execution match", "ok", dot=True) if match else pill(f"MISMATCH {corr.get('mismatches')}", "bad", dot=True),
                                     pill(f"started {rec.started_at[11:19]}", "muted"), pill(f"plan hash {rec.plan_hash[7:19]}…", "muted"), class_="chips"),
                              (ui.p("Gate notes: " + "; ".join(rec.gate_notes), class_="meta", style="margin:.5rem 0 0") if rec.gate_notes else None), class_="card-body"))

    @render.ui
    def results_body():
        """The result cards exist only once a run has finished, so nothing spins while the engines work."""
        if record_rv() is None:
            return None
        ctrl, eff = quantity_keys(record_rv().results, _endpoint())
        title = lambda q: QUANTITY_LABELS[q][0].upper() + QUANTITY_LABELS[q][1:]
        return ui.div(
            _card("Explanation — written by the agent after the run; every number is filled in by the program from the results",
                  ui.input_action_button("explain_btn", "Regenerate explanation", class_="btn-outline-primary btn-sm", style="width:max-content", disabled=bool(plan_session() and plan_session().busy)), ui.output_ui("explanation_view")),
            ui.output_ui("comparison_card"),
            ui.layout_columns(_card(title(eff), ui.output_ui("rd_plot")), _card(title(ctrl), ui.output_ui("pc_plot")), col_widths=(6, 6)),
            ui.output_ui("surv_card"),
            _card("Borrowing weights", ui.output_ui("w_plot")),
            _card("Sensitivity — vary one parameter of a configuration, re-run on the same data, compare", ui.output_ui("sens_controls"), ui.output_ui("sens_view")),
            ui.output_ui("pscl_card"),
            ui.output_ui("pssam_card"),
            _card("Aligned estimates — interval types, weight and ESS definitions are labelled, never pooled", ui.output_data_frame("results_grid")),
            ui.accordion(ui.accordion_panel("Provenance (package versions, seeds, hashes, execution site)", ui.output_code("provenance")), open=False))

    @render.ui
    def comparison_card():
        """Compare-all only: every executed configuration in one table, a method's grid values under its name."""
        tick(); s = plan_session()
        rows = s.state.get("comparison") if s else None
        if not rows:
            return None
        df = comparison_display(rows)
        n_methods = len({r["method_id"] for r in rows}); n_grid = sum(1 for r in rows if r.get("base_config_id"))
        lead = (f"{n_methods} methods, {len(rows)} configurations" + (f" ({n_grid} of them grid values of a method's main parameter)" if n_grid else "")
                + ". Numbers are copied from the engine results. " + prior_ess_note(rows))
        return _card("Every method side by side — compare-all table", ui.p(lead, class_="meta"),
                     table([[str(v) for v in r] for r in df.values.tolist()], list(df.columns)))

    @render.ui
    def explanation_view():
        tick(); s = plan_session(); req(s)
        st = getattr(s, "explain_state", None); exp = getattr(s, "explanation", None)
        if st and st["status"] == "running":
            return ui.p(ui.span(class_="spinner-border spinner-border-sm", style="margin-right:.5rem"), "the agent is reading the results…", class_="meta", style="margin-top:.6rem")
        if st and st["status"] == "failed" and not exp:
            return callout(ui.p(st.get("error") or "Explanation failed; use Regenerate explanation to retry."), kind="bad")
        if not exp:
            return ui.p("The explanation follows the engine run automatically. Every numeric reference is filled from the results.", class_="meta", style="margin-top:.6rem")
        if exp.text is None:
            return callout(ui.p(ui.tags.b("No explanation submitted. "), exp.trace.error or "the agent stopped before submit_explanation"), kind="bad")
        chk = exp.check or {}
        n_derived = len(chk.get("derived", []))
        badge = (pill(f"verified — {chk.get('numbers_checked', 0)} numbers filled in from the results by the program" + (f", {n_derived} of them derived (formula shown)" if n_derived else ""), "ok", dot=True)
                 if exp.verified else pill(f"UNVERIFIED — {', '.join(chk.get('unverified', []))}", "bad", dot=True))
        meta = f"{exp.trace.backend} / {exp.trace.model} · {exp.attempts} submission(s) · {exp.trace.turns} model calls · {exp.trace.duration_s}s · run {exp.run_id}"
        failed = [r["config_id"] for r in (s.record.results if s.record else []) if r.get("status") != "ok"]
        note = (callout(ui.p(ui.tags.b("Not explained: "), ", ".join(failed), " — these configurations failed; see the run record for the errors."), kind="warn")
                if failed else None)
        return ui.div(ui.div(badge, class_="chips", style="margin:.6rem 0"), note, ui.div(ui.markdown(exp.text), class_="explain-text"), ui.p(meta, class_="meta"))

    def _endpoint():
        """The dataset's endpoint type; it names the result columns when no configuration produced estimates."""
        return ((dataset() or {}).get("endpoint") or {}).get("type")

    def _truth(key):
        ds = dataset() or {}
        t = (ds.get("provenance") or {}).get("truth") or {}
        if ds.get("endpoint", {}).get("type") == "survival":
            # the synthetic truth is given at the dataset's default t*; a run at another t* has no truth line
            ts = next(((r.get("survival") or {}).get("t_star") for r in _record().results if r.get("status") == "ok"), None)
            if key != "log_hr" and (ts is None or t.get("t_star") is None or abs(ts - t["t_star"]) > 1e-9):
                return None
        if key == "risk_difference":
            return (t["p_treatment"] - t["p_control"]) if t.get("p_treatment") is not None and t.get("p_control") is not None else None
        return t.get(key)

    @render.ui
    def rd_plot():
        res = _record().results; _, eff = quantity_keys(res, _endpoint())
        return plotly_html(forest_fig(res, eff, _truth(eff)))

    @render.ui
    def pc_plot():
        res = _record().results; ctrl, _ = quantity_keys(res, _endpoint())
        return plotly_html(forest_fig(res, ctrl, _truth(ctrl)))

    @render.ui
    def surv_card():
        res = _record().results
        ok = [r for r in res if r.get("status") == "ok" and r.get("survival")]
        if not ok:
            return None
        sv = ok[0]["survival"]
        # each result's own log HR label (marginal, or conditional on the covariates it fitted); mixed ones are said to differ
        note = f"t* = {sv['t_star']:.4g} {sv.get('time_unit', '')} ({sv['t_star_source']}). " + (log_hr_note(ok) or "log HR not requested in this plan.")
        return _card("Posterior survival curves (control by method; treatment arm shared, except the proportional-hazards methods' own)", ui.p(note, class_="meta"), ui.output_ui("surv_plot"))

    @render.ui
    def surv_plot():
        return plotly_html(survival_curves_fig(_record().results))

    @render.ui
    def w_plot():
        return plotly_html(weights_fig(_record().results))

    @render.data_frame
    def results_grid():
        return render.DataGrid(results_display(_record().results, _endpoint()), width="100%", height="440px", summary=False)

    @render.code
    def provenance():
        rec = _record()
        prov = [{"config_id": r["config_id"], **{k: v for k, v in r["provenance"].items() if k != "package_versions"}, "engine": r["engine"]} for r in rec.results]
        pv = next((r["provenance"].get("package_versions") for r in rec.results if r["status"] == "ok"), {})
        return json.dumps({"package_versions": pv, "per_configuration": prov}, indent=1)

    # ---- Sensitivity (task 5.6) ------------------------------------------------------------------------------
    sens_rv = reactive.Value(None)          # {"key": (run_id, cfg, param, values), "record": RunRecord, "base": cfg_dict, "param": str}
    sens_state = {"status": "idle", "error": None}

    def _sens_candidates(rec, plan):
        cfgs = {c["config_id"]: c for c in plan.get("configurations", [])}
        return {cid: c for cid, c in cfgs.items() if c["method_id"] in SENS_PARAMS and any(r["config_id"] == cid and r["status"] == "ok" for r in rec.results)}

    @render.ui
    def sens_controls():
        s = plan_session(); rec = record_rv()
        if not s or not rec:
            return empty("Run a plan first", "Then pick a configuration and a parameter to vary here.")
        cands = _sens_candidates(rec, s.plan)
        if not cands:
            return empty("No configuration with a slider parameter in this run", "Sliders exist for a0 (power prior), the robust weight (MAP), delta (SAM, PS-SAM), alpha (test-then-pool), alpha_max and the Weibull scale (discount prior), A (PSCL), the exchangeability probability (survival EXNEX).")
        return ui.layout_columns(
            ui.input_select("sens_cfg", "Configuration", choices={cid: f"{cid} · {c['method_id']}" for cid, c in cands.items()}),
            ui.output_ui("sens_param_ui"), ui.output_ui("sens_range_ui"),
            ui.input_select("sens_n", "Grid points", choices={"3": "3", "5": "5", "7": "7", "9": "9"}, selected="5"),
            ui.div(ui.input_action_button("sens_run", "Run sensitivity grid", class_="btn-primary"), style="padding-top:1.7rem"),
            col_widths=(3, 2, 3, 1, 3))

    @render.ui
    def sens_param_ui():
        s = plan_session(); rec = record_rv(); req(s and rec)
        cid = input.sens_cfg(); c = _sens_candidates(rec, s.plan).get(cid); req(c)
        params = sens_params(c["method_id"], dataset())
        return ui.input_select("sens_param", "Parameter", choices={k: v[3] for k, v in params.items()})

    @render.ui
    def sens_range_ui():
        s = plan_session(); rec = record_rv(); req(s and rec)
        cid = input.sens_cfg(); c = _sens_candidates(rec, s.plan).get(cid); req(c)
        prm = input.sens_param(); spec = sens_params(c["method_id"], dataset()).get(prm); req(spec)
        lo, hi, step, label = spec
        return ui.input_slider("sens_range", f"Range of {label}", min=lo, max=hi, value=(lo, hi), step=step)

    def _sens_values(c, prm, rng, n, base=None):
        """Grid values; `base` = the value the base configuration ran with (effective_param), which it runs with again."""
        lo, hi = float(rng[0]), float(rng[1]); n = int(n)
        if not _is_number(base):              # e.g. unequal per-interval ex_probability: the base run stays off the grid
            base = None
        vals = [lo + (hi - lo) * i / (n - 1) for i in range(n)] if n > 1 else [lo]
        spec = sens_params(c["method_id"], dataset())[prm]; nd = max(0, -int(f"{spec[2]:e}".split("e")[1])) + 1
        if base is not None:
            nd = max(nd, len(f"{float(base):.6f}".rstrip("0").split(".")[1]))
            vals.append(float(base))
        vals = sorted({round(v, nd) for v in vals})
        if all(isinstance(x, int) for x in spec[:3]):   # a count of patients (PSCL total_borrow)
            vals = [int(round(v)) for v in vals]
        return [v for v in vals if base is None or v != round(float(base), nd)] or vals, base

    @reactive.effect
    @reactive.event(input.sens_run)
    def _sens_run():
        s = req(plan_session()); rec = req(record_rv()); req(s.plan)
        c = _sens_candidates(rec, s.plan).get(input.sens_cfg()); req(c)
        prm = input.sens_param()
        vals, base = _sens_values(c, prm, input.sens_range(), input.sens_n(), effective_param(c, prm, rec.results, _endpoint()))
        plan = json.loads(json.dumps(s.plan))
        plan["configurations"] = [c]; plan["sensitivity"] = [{"base_config_id": c["config_id"], "param": prm, "values": vals}]
        plan["plan_id"] = f"{s.plan['plan_id']}-sens-{c['config_id']}-{prm}"; plan["status"] = "confirmed"
        plan["confirmation"] = {"confirmed_by": (input.analyst() or "analyst") + " (sensitivity grid from the dashboard)",
                                "confirmed_at": dt.datetime.now().isoformat(timespec="seconds"), "plan_hash": plan_hash(plan)}
        key = (rec.run_id, c["config_id"], prm, tuple(vals))
        sens_state.update({"status": "running", "error": None, "key": key}); busy.set("Running sensitivity grid"); start_polling(); bump()
        ds, ddir = dataset(), dataset_dir()

        def target():
            try:
                r = run_plan(plan, ds, REGISTER, out_root=RUNS_DIR, workers=4, dataset_dir=ddir)
                sens_state["result"] = {"key": key, "record": r, "base": c, "param": prm, "base_value": base}
                sens_state["status"] = "done"
            except Exception as e:
                sens_state["status"] = "failed"; sens_state["error"] = f"{type(e).__name__}: {e}"

        threading.Thread(target=target, daemon=True).start()
        slow = " Each SURV_EXNEX value is a JAGS fit of about a minute." if c["method_id"] == "SURV_EXNEX" else ""
        ui.notification_show(f"Sensitivity grid for {c['config_id']} over {prm}: {len(vals)} values; remote configurations queue on Rockfish.{slow}", duration=6 if not slow else 12)

    @reactive.effect
    def _poll_sens():
        kick()
        if sens_state["status"] == "running":
            reactive.invalidate_later(5); bump()
        elif sens_state["status"] in ("done", "failed") and busy() == "Running sensitivity grid":
            busy.set("")
            if sens_state["status"] == "done":
                sens_rv.set(sens_state.pop("result"))
            else:
                ui.notification_show(f"Sensitivity run failed: {sens_state.get('error')}", type="error", duration=15)
            sens_state["status"] = "idle"; bump()

    @render.ui
    def sens_view():
        tick(); res = sens_rv(); rec = record_rv()
        if sens_state["status"] == "running":
            return ui.p(ui.span(class_="spinner-border spinner-border-sm", style="margin-right:.5rem"), "running the grid…", class_="meta", style="margin-top:.8rem")
        if not res:
            return None
        stale = rec is None or res["key"][0] != rec.run_id
        rows = sens_rows(res["base"], res["param"], res["key"][3], res["record"].results, _endpoint())
        n_fail = sum(r["status"] != "ok" for r in res["record"].results)
        chips = [pill(f"{res['base']['config_id']} · {res['base']['method_id']}", "ink"), pill(f"{res['param']}: {len(rows)} values", "info"),
                 (pill("stale — the main run changed; re-run to refresh", "warn", dot=True) if stale else pill("current", "ok", dot=True)),
                 (pill(f"{n_fail} failed", "bad") if n_fail else None), pill(f"run {res['record'].run_id}", "muted")]
        ctrl, eff = quantity_keys([r for _, r in rows], _endpoint()); cont = ctrl in ("mean_control", "rmst_control")
        cn, en = {"mean_control": ("control mean", "mean difference"), "rmst_control": ("control RMST", "RMST difference")}.get(ctrl, ("p_control", "risk difference"))
        tbl_rows = [[f"{x:g}", fmt_estimate(r["estimates"][ctrl], cont) if ctrl in r["estimates"] else "—", fmt_estimate(r["estimates"][eff], cont, signed=True),
                     "; ".join(f"{d['name']} {d['posterior_probability']:.3f}" for d in r.get("decision_probabilities", []) or []) or "—",
                     (f"{(r.get('borrowing') or {}).get('weight', {}).get('value'):.3f}" if (r.get('borrowing') or {}).get('weight', {}).get('value') is not None else "—")]
                    for x, r in sorted(rows, key=lambda t: t[0])]
        return ui.div(ui.div(*chips, class_="chips", style="margin:.8rem 0"),
                      ui.layout_columns(ui.output_ui("sens_plot"), table(tbl_rows, [res["param"], cn, en, "P(rule)", "weight"], ["num", "num", "num", "", "num"]), col_widths=(8, 4)),
                      style="opacity:.55" if stale else None)

    @render.ui
    def sens_plot():
        res = sens_rv(); req(res)
        rows = sens_rows(res["base"], res["param"], res["key"][3], res["record"].results, _endpoint())
        return plotly_html(sens_fig(rows, res["param"], res.get("base_value")))

    # ---- PSCL diagnostics (task 5.7) -------------------------------------------------------------------------
    def _pscl_results():
        rec = record_rv()
        return [r for r in (rec.results if rec else []) if r["method_id"] == "PSCL" and r["status"] == "ok" and (r.get("borrowing") or {}).get("ps_diagnostics")]

    @render.ui
    def pscl_card():
        ps = _pscl_results()
        if not ps:
            return None
        r = ps[0]; d = r["borrowing"]["ps_diagnostics"]; thr = d.get("thresholds", {})
        trim = d.get("trimming", {}); tf = (trim.get("n_trimmed", 0) / trim["n_external"]) if trim.get("n_external") else 0
        worst = max((abs(x["within_strata"]) for x in d.get("smd", {}).get("rows", [])), default=0)
        alloc = d.get("allocation", {})
        kpis = ui.layout_columns(
            kpi("Overlap (overall)", f"{d.get('overlap_overall', float('nan')):.2f}", d.get("overlap_metric", "")[:70] + "…", "ok" if d.get("overlap_overall", 0) >= thr.get("stratum_overlap", 0.5) else "accent2"),
            kpi("External trimmed", f"{trim.get('n_trimmed', 0)} / {trim.get('n_external', 0)}", f"{tf:.0%} outside the current PS range (threshold {thr.get('trimmed_fraction', 0.2):.0%})", "ok" if tf <= thr.get("trimmed_fraction", 0.2) else "accent2"),
            kpi("Borrowed", f"{alloc.get('total_borrow_realised', 0):g}", f"patients' worth of information, requested {alloc.get('total_borrow_requested', 0):g}; {alloc.get('method')} allocation", "accent"),
            kpi("Worst |SMD| within strata", f"{worst:.3f}", f"threshold {thr.get('abs_smd', 0.1)}; before trimming up to {max((abs(x['before']) for x in d.get('smd', {}).get('rows', [])), default=0):.2f}", "ok" if worst <= thr.get("abs_smd", 0.1) else "accent2"),
            col_widths=(3, 3, 3, 3))
        strata_rows = [[str(st["stratum"]), f"{st['ps_lower']:.2f} – {st['ps_upper']:.2f}", str(st["n_external"]), str(st["n_current_control"]), str(st["n_current_treatment"]),
                        f"{st['overlap']:.2f}", f"{st['n_borrow']:.1f}", f"{st['lambda']:.3f}", (pill("ignored", "warn") if st.get("external_ignored") else pill("used", "ok"))] for st in d.get("strata", [])]
        return ui.card(ui.card_header(f"Propensity-score diagnostics — {r['config_id']} (PSCL): {d.get('ps_model', '')}"),
                       ui.div(kpis, style="margin-bottom:1rem"),
                       ui.layout_columns(ui.div(ui.h6("Propensity-score distributions", class_="small", style="text-transform:uppercase;letter-spacing:.08em;font-size:.7rem;color:var(--muted)"), ui.output_ui("ps_hist_plot")),
                                         ui.div(ui.h6("Covariate balance", class_="small", style="text-transform:uppercase;letter-spacing:.08em;font-size:.7rem;color:var(--muted)"), ui.output_ui("smd_plot")), col_widths=(7, 5)),
                       ui.h6("Strata", class_="small", style="text-transform:uppercase;letter-spacing:.08em;font-size:.7rem;color:var(--muted);margin-top:1rem"),
                       table(strata_rows, ["stratum", "PS range", "external", "current control", "current treatment", "overlap", "borrowed n", "lambda", ""], ["num", "", "num", "num", "num", "num", "num", "num", ""]),
                       ui.p(d.get("stratification", ""), class_="meta", style="margin-top:.6rem"))

    @render.ui
    def ps_hist_plot():
        ps = _pscl_results(); req(ps)
        return plotly_html(ps_hist_fig(ps[0]["borrowing"]["ps_diagnostics"]))

    @render.ui
    def smd_plot():
        ps = _pscl_results(); req(ps)
        return plotly_html(smd_fig(ps[0]["borrowing"]["ps_diagnostics"]))

    # ---- PS-SAM diagnostics: the same PS histogram and balance plot, with the trimming range and the weighted balance ----
    def _pssam_results():
        rec = record_rv()
        return [r for r in (rec.results if rec else []) if r["method_id"] == "PS_SAM" and r["status"] == "ok" and (r.get("borrowing") or {}).get("ps_diagnostics")]

    @render.ui
    def pssam_card():
        ps = _pssam_results()
        if not ps:
            return None
        r = ps[0]; d = r["borrowing"]["ps_diagnostics"]; thr = d.get("thresholds", {})
        trim = d.get("trimming", {}); tf = (trim.get("n_trimmed", 0) / trim["n_external"]) if trim.get("n_external") else 0
        lo, hi = (trim.get("range") or [float("nan"), float("nan")])[:2]
        rows = d.get("smd", {}).get("rows", [])
        worst = max((abs(x["after_weighting"]) for x in rows if x.get("after_weighting") is not None), default=0)
        before = max((abs(x["before"]) for x in rows if x.get("before") is not None), default=0)
        wt = d.get("weighting", {}); w = (r["borrowing"].get("weight") or {}).get("value", float("nan"))
        cd = r["borrowing"].get("conflict_diagnostics") or {}
        kpis = ui.layout_columns(
            kpi("External trimmed", f"{trim.get('n_trimmed', 0)} / {trim.get('n_external', 0)}", f"{tf:.0%} with PS outside [{lo:g}, {hi:g}] (threshold {thr.get('trimmed_fraction', 0.2):.0%})", "ok" if tf <= thr.get("trimmed_fraction", 0.2) else "accent2"),
            kpi("Kish n*", f"{wt.get('kish_ess', float('nan')):.1f}", f"effective size of the {wt.get('n_retained', 0)} PS-weighted external controls", "accent"),
            kpi("SAM weight", f"{w:.3f}", f"on the PS-weighted prior; likelihood-ratio test at delta = {cd.get('delta', float('nan')):.4g}", "accent"),
            kpi("Worst |SMD| after weighting", f"{worst:.3f}", f"threshold {thr.get('abs_smd', 0.1)}; before trimming up to {before:.2f}", "ok" if worst <= thr.get("abs_smd", 0.1) else "accent2"),
            col_widths=(3, 3, 3, 3))
        h6 = lambda t: ui.h6(t, class_="small", style="text-transform:uppercase;letter-spacing:.08em;font-size:.7rem;color:var(--muted)")
        return ui.card(ui.card_header(f"Propensity-score diagnostics — {r['config_id']} (PS-SAM): {d.get('ps_model', '')}"),
                       ui.div(kpis, style="margin-bottom:1rem"),
                       ui.layout_columns(ui.div(h6("Propensity-score distributions"), ui.output_ui("pssam_hist_plot")),
                                         ui.div(h6("Covariate balance"), ui.output_ui("pssam_smd_plot")), col_widths=(7, 5)),
                       ui.p(f"Informative prior: {cd.get('informative_prior', '')}. {wt.get('definition', '')}. {trim.get('note', '')}.", class_="meta", style="margin-top:.6rem"))

    @render.ui
    def pssam_hist_plot():
        ps = _pssam_results(); req(ps)
        return plotly_html(ps_hist_fig(ps[0]["borrowing"]["ps_diagnostics"]))

    @render.ui
    def pssam_smd_plot():
        ps = _pssam_results(); req(ps)
        return plotly_html(smd_fig(ps[0]["borrowing"]["ps_diagnostics"]))

    # ---- Simulations (task 3.6; continuous grid 2026-10-27) ----------------------------------------------------
    def _oc_continuous() -> bool:
        return input.oc_endpoint() == "continuous"

    def _oc_sub():
        if _oc_continuous():
            req(OC_C_DF is not None)
            d = OC_C_DF
            return d[(d.n_control == int(input.oc_c_nc())) & (d.history == input.oc_c_history()) & (d.current_sd == input.oc_c_sd())
                     & (d.effect_sd.round(2) == round(float(input.oc_c_effect()), 2))]
        req(OC_DF is not None)
        df = OC_DF[(OC_DF.n_control == int(input.oc_nc())) & (OC_DF.history == input.oc_history()) & (OC_DF.effect.round(2) == round(float(input.oc_effect()), 2))]
        return df

    @render.ui
    def oc_head():
        chips = [pill("simulation — synthetic truth", "warn", dot=True), pill("kept apart from observed-data results", "muted")]
        d = OC_C_DF if _oc_continuous() else OC_DF
        if d is not None:
            chips += [pill(f"{d.scenario.nunique()} scenarios", "info"), pill(f"{int(d.reps.min()):,} replicates per cell", "info"), pill(f"{d.config.nunique()} configurations", "info")]
            if _oc_continuous():
                chips.append(pill("fixed history: results are conditional on it", "warn"))
        lead = ("Continuous endpoint: type I error, power, coverage, error and borrowing of every configuration against the drift between the fixed history and the current control, from the cluster grid."
                if _oc_continuous() else "Type I error, power, coverage and error of every configuration across historical shifts, from the simulation grid run on the cluster.")
        return page_head("Operating characteristics", "How the methods behave when the truth is known", lead, *chips)

    def _oc_kpis_continuous():
        df = _oc_sub(); eff = float(input.oc_c_effect()); label = "type I error" if eff == 0 else "power"
        if df.empty:
            return empty("No scenarios for this selection", "The known-SD benchmark covers the homogeneous history only.")
        def cell(cfg, drift):
            v = df[(df.config == cfg) & (df.hist_shift_sd.round(3) == drift)]
            return v.iloc[0] if len(v) else None
        nb = cell("no_borrow", 0.0); fp = cell("full_pool", -0.5)
        adaptive = df[~df.method.isin(["NO_BORROW", "FULL_POOL", "PP_FIXED"]) & df.rejection_rate.notna()]   # data-adaptive borrowing
        if eff != 0:
            adaptive = adaptive[adaptive.hist_shift_sd.round(3) == 0.0]
        pick = adaptive.sort_values("rejection_rate").iloc[-1] if len(adaptive) else None   # eff 0: largest over the drifts; else highest at drift 0
        return ui.layout_columns(
            kpi(f"No borrowing, drift 0 — {label}", f"{nb.rejection_rate:.3f}" if nb is not None else "—", f"MC SE {nb.rejection_rate_mc_se:.3f}" if nb is not None else "", "ink"),
            kpi(f"Full pooling, history 0.5 SD worse — {label}", f"{fp.rejection_rate:.3f}" if fp is not None else "—", "static borrowing against a history that favours the treatment", "accent2"),
            kpi("Largest type I error of an adaptive method over the drifts" if eff == 0 else "Highest power of an adaptive method at drift 0",
                f"{pick.rejection_rate:.3f}" if pick is not None else "—", f"{pick.config}, drift {pick.hist_shift_sd:+.3f} SD" if pick is not None else "", "accent" if eff == 0 else "ok"),
            kpi("Failed fits in this grid", f"{int(OC_C_DF.failed.sum())}", f"of {int(OC_C_DF.attempted.sum()):,} fits; engine warnings only from {', '.join(sorted(OC_C_DF[OC_C_DF.warned.fillna(0) > 0].config.unique())) or 'none'}", "ok" if int(OC_C_DF.failed.sum()) == 0 else "accent2"),
            col_widths=(3, 3, 3, 3))

    @render.ui
    def oc_kpis():
        if _oc_continuous():
            if OC_C_DF is None:
                return empty("No continuous simulation results found", f"Expected {OC_C_PATH.relative_to(REPO_ROOT)}; run scripts/collect_oc.py continuous_v1 after the cluster grid.")
            return _oc_kpis_continuous()
        if OC_DF is None:
            return empty("No simulation results found", f"Expected {OC_PATH.relative_to(REPO_ROOT)}; run scripts/collect_oc.py after the cluster grid.")
        df = _oc_sub(); eff = float(input.oc_effect())
        def cell(cfg, shift):
            v = df[(df.config == cfg) & (df.hist_shift.round(2) == shift)]
            return v.iloc[0] if len(v) else None
        nb = cell("no_borrow", 0.0); fp = cell("full_pool", -0.2)
        best = df[(df.hist_shift.round(2) == -0.1) & (~df.config.isin(["no_borrow", "full_pool", "pp_a0_0.5"]))].sort_values("rejection_rate")
        label = "type I error" if eff == 0 else "power"
        return ui.layout_columns(
            kpi(f"No borrowing, shift 0 — {label}", f"{nb.rejection_rate:.3f}" if nb is not None else "—", f"MC SE {nb.rejection_mc_se:.3f}" if nb is not None else "", "ink"),
            kpi(f"Full pooling, shift −0.20 — {label}", f"{fp.rejection_rate:.3f}" if fp is not None else "—", "static borrowing against an optimistic history", "accent2"),
            kpi(f"Best adaptive method at shift −0.10 — {label}", f"{best.iloc[0].rejection_rate:.3f}" if len(best) else "—", f"{best.iloc[0].config}" if len(best) else "", "ok" if eff == 0 else "accent"),
            kpi("Failed fits in this grid", f"{int(OC_DF.failed.sum())}", f"of {int((OC_DF.reps + OC_DF.failed).sum()):,} fits", "ok" if int(OC_DF.failed.sum()) == 0 else "accent2"),
            col_widths=(3, 3, 3, 3))

    @render.ui
    def oc_plot():
        if _oc_continuous():
            df = _oc_sub(); metric = input.oc_c_metric(); ylab, ref = OC_C_METRICS[metric]
            if df.empty:
                return empty("No scenarios for this selection", "The known-SD benchmark covers the homogeneous history only.")
            if metric == "rejection_rate" and float(input.oc_c_effect()) != 0:
                ref = None
            return plotly_html(oc_metric_fig(df, metric, ylab, ref, x="hist_shift_sd", xtitle=OC_C_XTITLE))
        df = _oc_sub(); metric = input.oc_metric(); ylab, ref = OC_METRICS[metric]
        if metric == "rejection_rate" and float(input.oc_effect()) != 0:
            ref = None
        return plotly_html(oc_metric_fig(df, metric, ylab, ref))

    @render.ui
    def oc_table():
        if _oc_continuous():
            df = _oc_sub(); metric = input.oc_c_metric()
            if df.empty:
                return None
            # four drifts where the methods differ most, in ascending order (the card is narrow; the figure has all 13)
            cols = [c for c in (-0.5, -0.25, 0.0, 0.25) if (df.hist_shift_sd.round(3) == c).any()]
            dd = df.assign(d=df.hist_shift_sd.round(3))
            piv = dd.pivot_table(index="config", columns="d", values=metric, sort=False)[cols]
            se = dd.pivot_table(index="config", columns="d", values=metric + "_mc_se", sort=False)[cols] if metric + "_mc_se" in dd else None
            cell = lambda cfg, c: ui.span(f"{piv.loc[cfg, c]:.3f}", title=f"MC SE {se.loc[cfg, c]:.4f}" if se is not None else None)
            rows = [[ui.span(cfg, class_="mono"), *[cell(cfg, c) for c in cols]] for cfg in piv.index]
            return ui.div(table(rows, ["configuration", *[f"{c:+g}" for c in cols]], ["", *["num"] * len(cols)]),
                          ui.p(f"{OC_C_METRIC_NAMES[metric]} by drift (SDs; negative = history worse than the current control); n_c = {input.oc_c_nc()}, "
                               f"{OC_C_HISTORIES[input.oc_c_history()]}, true effect {float(input.oc_c_effect()):g} SD, "
                               f"{'observed' if input.oc_c_sd() == 'sampled' else 'known'} arm SD. The figure has all 13 drifts from -1 to +1 SD.", class_="meta", style="margin-top:.5rem"))
        df = _oc_sub(); metric = input.oc_metric()
        piv = df.pivot_table(index="config", columns="hist_shift", values=metric).round(3)
        rows = [[ui.span(cfg, class_="mono"), *[f"{piv.loc[cfg, c]:.3f}" for c in piv.columns]] for cfg in piv.index]
        return ui.div(table(rows, ["configuration", *[f"{c:+.2f}" for c in piv.columns]], ["", *["num"] * len(piv.columns)]),
                      ui.p(f"{metric.replace('_', ' ')} by historical shift; n_c = {input.oc_nc()}, {dict(homog='homogeneous', hetero='heterogeneous')[input.oc_history()]} history, true effect {float(input.oc_effect()):+.2f}.", class_="meta", style="margin-top:.5rem"))

    @render.ui
    def oc_calibrated():
        if not _oc_continuous() or OC_CAL_DF is None or input.oc_c_sd() != "sampled":
            return None
        d = OC_CAL_DF[(OC_CAL_DF.history == input.oc_c_history()) & (OC_CAL_DF.n_control == int(input.oc_c_nc()))]
        if d.empty:
            return None
        num = lambda v, f: "—" if pd.isna(v) else format(v, f)
        rows = [[r.method, ui.span("—" if pd.isna(r.config) else r.config, class_="mono"), f"{num(r.max_type1, '.3f')} ({num(r.max_type1_drift, '+g')})",
                 ui.span(num(r.power_drift0, ".3f"), title=f"MC SE {num(r.power_mc_se, '.4f')}"), num(r.power_gain_vs_no_borrow, "+.3f"),
                 "yes" if r.status == "meets the cap" else r.status] for r in d.itertuples()]
        return _card("Calibrated comparison — each method tuned so that its largest type I error over drifts within ±0.5 SD is at most 0.05",
                     table(rows, ["method", "chosen setting", "largest type I error (drift)", "power at drift 0", "gain vs no borrowing", "meets the cap"],
                           ["", "", "num", "num", "num", ""]),
                     ui.p(f"{OC_C_HISTORIES[input.oc_c_history()]}, n_c = {input.oc_c_nc()}, effect 0.4 SD, threshold 0.975, 2,000 replicates per cell. Each method's hyperparameter was varied over a ladder "
                          "(a0, robust weight, SAM delta and prior odds, test level, discount scale, NPP prior, commensurate tau prior); the chosen setting has the highest power among those meeting the cap. "
                          "Selection and power use the same replicates, so the chosen power is slightly optimistic.", class_="meta", style="margin-top:.5rem"))

    @render.ui
    def oc_pscl():
        if OC_PSCL_DF is None or _oc_continuous():   # the PSCL simulation is binary
            return None
        df = OC_PSCL_DF
        def num(x, fmt):
            return "—" if x is None or (isinstance(x, float) and x != x) else format(x, fmt)
        rows = [[ui.span(str(r.cell), class_="mono"), ui.span(str(r.config), class_="mono"), num(r.total_borrow, "g"), num(r.rejection_rate, ".3f"), num(r.rd_coverage, ".3f"), num(r.rd_bias, "+.4f"), num(r.rd_rmse, ".4f"), num(r.mean_trimmed_frac, ".2f")] for r in df.itertuples()]
        return _card("Propensity-score route (PSCL) — separate simulation on participant-level data (1,000 replicates per cell)",
                     table(rows, ["scenario", "configuration", "A", "rejection", "RD coverage", "RD bias", "RD RMSE", "trimmed"], ["", "", "num", "num", "num", "num", "num", "num"]),
                     ui.p("From examples/oc_demo_pscl (FINDINGS.md): unbiased under measured imbalance; an outcome drift that no covariate explains passes through.", class_="meta", style="margin-top:.5rem"))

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
        buf = io.StringIO(); results_table(_record().results, _endpoint()).to_csv(buf, index=False); yield buf.getvalue()

    @render.download(filename="plan.json")
    def dl_plan():
        s = req(plan_session()); req(s.plan); yield json.dumps(s.plan, indent=1)

    @render.download(filename="run_record.json")
    def dl_record():
        yield json.dumps(_record().to_dict(), indent=1)

    @render.download(filename="reproduce.R")
    def dl_r():
        rec = _record(); yield reproduce_r_script(str(RUNS_DIR / rec.run_id), [r["config_id"] for r in rec.results])


app = App(app_ui, server, static_assets={"/www": Path(__file__).parent / "www"})
