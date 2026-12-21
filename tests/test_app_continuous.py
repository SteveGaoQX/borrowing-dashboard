"""Dashboard pages for the continuous endpoint (stage 2 of docs/design/CONTINUOUS_ENDPOINT.md): both continuous examples are
in the picker, the view functions show means, SDs and the mean difference (and binary views keep their columns), the SAM
slider follows the outcome scale, and the planning and explanation prompts describe the continuous endpoint."""
import copy
import json
import math

import pytest

from dynborrow import EXAMPLES_DIR
from dynborrow.agent.explain import ExplanationToolbox, results_facts
from dynborrow.agent.tools import PROMPT_VERSION, PlanningToolbox, round_outcome
from dynborrow.app import views
from dynborrow.engine.runner import run_plan
from dynborrow.plans import example_plan
from dynborrow.register import MethodRegister
from conftest import reference_power_prior_engines

DATASETS = EXAMPLES_DIR / "datasets"
PROMPTS = EXAMPLES_DIR.parent / "src" / "dynborrow" / "agent" / "prompts"


def _load(name: str) -> dict:
    return json.loads((DATASETS / f"{name}.json").read_text())


@pytest.fixture(scope="module")
def crohn_run(tmp_path_factory):
    ds = _load("rbest_crohn")
    plan = reference_power_prior_engines(example_plan(ds, status="confirmed", dataset_dir=DATASETS))   # no CmdStan: reference engines
    return ds, run_plan(plan, ds, MethodRegister(), out_root=tmp_path_factory.mktemp("runs"), dataset_dir=DATASETS)


@pytest.fixture(scope="module")
def binary_run(tmp_path_factory):
    ds = _load("synthetic_concordant_v1")
    plan = example_plan(ds, status="confirmed", dataset_dir=DATASETS, include_sensitivity=False)
    plan["configurations"] = [c for c in plan["configurations"] if c["method_id"] in ("NO_BORROW", "FULL_POOL", "PP_FIXED")]
    return ds, run_plan(plan, ds, MethodRegister(), out_root=tmp_path_factory.mktemp("runs"), dataset_dir=DATASETS)


def test_both_continuous_examples_are_in_the_picker():
    from dynborrow.app import app
    for name in ("rbest_crohn", "synthetic_pscl_continuous_imbalanced_v1", "rbest_as_placebo", "synthetic_concordant_v1"):
        assert name in app.DATASETS
    assert set(app.DEFAULT_REQUESTS) == {"binary", "continuous", "survival"} and "mean difference" in app.DEFAULT_REQUESTS["continuous"]


def test_dataset_views_show_n_mean_and_sd():
    ds = _load("rbest_crohn")
    current, hist = views.dataset_tables(ds)
    assert list(current.columns) == ["arm", "n", "mean", "sd"] and current.loc[1, "mean"] == -63.1
    assert list(hist.columns) == ["study", "n", "mean", "sd", "endpoint match"] and len(hist) == 6
    fig = views.means_fig(ds)
    pts = dict(zip(fig.data[0].y, fig.data[0].x))
    assert len(pts) == 2 + 6 + 1 and pts["current control"] == -63.1
    w = [h["n"] / h["sd"] ** 2 for h in ds["historical"]]
    assert pts["historical pooled"] == pytest.approx(sum(wi * h["mean"] for wi, h in zip(w, ds["historical"])) / sum(w))
    half = dict(zip(fig.data[0].y, fig.data[0].error_x.array))["current control"]
    assert half == pytest.approx(1.959964 * 13.9, rel=1e-6)   # sd / sqrt(n) = 13.9, the article's standard error


def test_result_views_use_means_and_the_mean_difference(crohn_run):
    ds, rec = crohn_run
    res = rec.results
    assert views.quantity_keys(res) == ("mean_control", "mean_difference")
    disp = views.results_display(res)
    assert {"control mean", "mean difference"} <= set(disp.columns) and "p_control" not in disp.columns
    nb = disp[disp.configuration == "no_borrow"].iloc[0]
    # NO_BORROW 2.0 (hdbayes glm.post, the variance estimated): near the current control mean -63.1
    assert float(nb["control mean"].split()[0]) == pytest.approx(-63.1, abs=1.0) and nb["anchor position"] == "0.00"
    tab = views.results_table(res)
    assert {"mean_control point", "mean diff point", "mean diff interval", "MD basis"} <= set(tab.columns)
    fig = views.forest_fig(res, "mean_difference", None)
    assert "mean difference (treatment − control)" in fig.layout.xaxis.title.text and len(fig.layout.shapes) == 1   # zero line
    by = {r["config_id"]: r for r in res}
    sens = views.sens_fig([(0.0, by["no_borrow"]), (0.5, by["pp_a0_0.5"]), (1.0, by["full_pool"])], "a0", 0.5)
    assert [a.text for a in sens.layout.annotations][:2] == ["mean difference (treatment − control)", "control mean"]
    assert "res$estimates$mean_difference" in views.reproduce_r_script("runs/x", ["no_borrow"])


def test_estimates_are_printed_to_the_precision_of_their_interval():
    s = {"mean": -56.4031, "interval": {"lower": -78.21, "upper": -34.66}}
    assert views.fmt_estimate(s, True) == "-56.4  [-78.2, -34.7]"            # width 43.6: one decimal
    s = {"mean": 3.20441, "interval": {"lower": 1.29, "upper": 5.11}}
    assert views.fmt_estimate(s, True, signed=True) == "+3.20  [+1.29, +5.11]"  # width 3.8: two decimals
    s = {"mean": 0.31234, "interval": {"lower": 0.2001, "upper": 0.4402}}
    assert views.fmt_estimate(s, False) == "0.312  [0.200, 0.440]"            # binary: always three decimals


def test_binary_views_keep_their_columns(binary_run):
    _, rec = binary_run
    disp = views.results_display(rec.results)
    assert {"p_control", "risk difference"} <= set(disp.columns)
    assert disp.iloc[0]["risk difference"][0] in "+-" and len(disp.iloc[0]["p_control"].split("  ")[0].split(".")[1]) == 3
    tab = views.results_table(rec.results)
    assert {"p_control point", "risk diff point", "risk diff interval", "RD basis"} <= set(tab.columns)
    assert views.quantity_keys(rec.results) == ("p_control", "risk_difference")


def test_sam_delta_slider_follows_the_outcome_scale():
    from dynborrow.app import app
    crohn = _load("rbest_crohn")
    lo, hi, step, _ = app.sens_params("SAM", crohn)["delta"]
    sd = crohn["current"]["control"]["sd"]
    assert step == pytest.approx(sd / 20, rel=0.02) and lo == step and hi == pytest.approx(1.5 * sd, rel=0.02)
    assert app.sens_params("SAM", _load("synthetic_concordant_v1"))["delta"][:3] == (0.02, 0.4, 0.01)
    assert app.sens_params("PSCL", crohn)["total_borrow"][:3] == (0, 300, 10)


def test_prompts_describe_the_continuous_endpoint():
    assert PROMPT_VERSION == "planning-v0.23"
    planning = (PROMPTS / "planning_system.md").read_text()
    for needle in ("binary, continuous or survival", "mean_difference", "pooled_normal", "lower_is_better", "params_schema_by_endpoint"):
        assert needle in planning, needle
    assert "count or mean" in (PROMPTS / "explanation_system.md").read_text()


def test_small_outcome_units_keep_their_digits():
    """Codex review 2026-10-26: an outcome measured in small units (the synthetic example scaled by 1e-6) was exported as 0."""
    s = {"mean": 3.146098868682e-06, "sd": 1.2e-06,
         "interval": {"lower": 7.828193735e-07, "upper": 5.509378364e-06, "level": 0.95, "type": "equal_tail_credible"}}
    assert views.fmt_estimate(s, True, signed=True) == "+0.00000315  [+0.00000078, +0.00000551]"
    r = {"config_id": "no_borrow", "method_id": "NO_BORROW", "engine": {"name": "analytic"}, "status": "ok",
         "estimates": {"mean_control": s, "mean_difference": s}, "borrowing": {}}
    tab = views.results_table([r])
    assert tab.loc[0, "mean diff point"] == pytest.approx(3.146098868682e-06, rel=1e-9)
    assert tab.loc[0, "mean diff interval"] == "[7.828193735e-07, 5.509378364e-06]"
    assert round_outcome(3.146098868682e-06) == pytest.approx(3.14610e-06, rel=1e-12) and round_outcome(-63.14159) == -63.1416


def test_a_run_whose_configurations_all_failed_keeps_the_endpoint_names():
    failed = [{"config_id": "rmap", "method_id": "RMAP", "status": "failed", "error": "engine error"}]
    assert views.quantity_keys(failed, "continuous") == ("mean_control", "mean_difference")
    assert views.quantity_keys(failed) == ("p_control", "risk_difference")
    assert {"control mean", "mean difference"} <= set(views.results_display(failed, "continuous").columns)


def test_the_pooled_historical_mean_is_precision_weighted_everywhere(crohn_run):
    ds, rec = crohn_run
    ds = copy.deepcopy(ds); ds["historical"][0]["sd"] = 44.0   # unequal sds: precision- and n-weighting differ
    w = [h["n"] / h["sd"] ** 2 for h in ds["historical"]]
    m0 = sum(wi * h["mean"] for wi, h in zip(w, ds["historical"])) / sum(w)
    assert abs(m0 - sum(h["n"] * h["mean"] for h in ds["historical"]) / sum(h["n"] for h in ds["historical"])) > 0.5
    assert PlanningToolbox(ds, dataset_dir=DATASETS).describe_dataset()["historical_pooled"]["mean"] == pytest.approx(m0, abs=1e-4)
    facts = results_facts(example_plan(ds, status="confirmed", dataset_dir=DATASETS), rec.results, ds)
    assert facts["dataset"]["pooled_historical"]["mean"] == pytest.approx(m0, abs=1e-4)
    assert dict(zip(views.means_fig(ds).data[0].y, views.means_fig(ds).data[0].x))["historical pooled"] == pytest.approx(m0)


def test_the_explanation_prints_small_outcome_units_in_e_notation(crohn_run):
    """Codex review 2026-10-26: on a 1e-6 scale a number must not be rounded to zero; the program prints it in e-notation."""
    ds, rec = crohn_run

    def scale(e):
        out = dict(e, **{k: e[k] * 1e-6 for k in ("mean", "sd", "estimate") if e.get(k) is not None})
        out["interval"] = dict(e["interval"], lower=e["interval"]["lower"] * 1e-6, upper=e["interval"]["upper"] * 1e-6)
        return out

    results = [dict(r, estimates={k: scale(v) for k, v in r["estimates"].items()}) if r["status"] == "ok" else r for r in rec.results]
    tb = ExplanationToolbox(example_plan(ds, status="confirmed", dataset_dir=DATASETS), results, ds, MethodRegister())
    c = tb.dispatch("get_results", {})["configurations"][0]
    base = f"configurations/{c['config_id']}/estimates/mean_difference"
    text = f"{c['method_id']}: the mean difference is {{{{{base}/point}}}} ({{{{{base}/interval}}}})."
    r = tb.dispatch("submit_explanation", {"text": text})
    assert r["accepted"] and r["verified"], r
    assert r["printed_text"].count("e-") == 3, r["printed_text"]
