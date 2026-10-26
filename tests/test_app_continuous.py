"""Dashboard pages for the continuous endpoint (stage 2 of docs/design/CONTINUOUS_ENDPOINT.md): both continuous examples are
in the picker, the view functions show means, SDs and the mean difference (and binary views keep their columns), the SAM
slider follows the outcome scale, and the planning and explanation prompts describe the continuous endpoint."""
import json
import math

import pytest

from dynborrow import EXAMPLES_DIR
from dynborrow.agent.tools import PROMPT_VERSION
from dynborrow.app import views
from dynborrow.engine.runner import run_plan
from dynborrow.plans import example_plan
from dynborrow.register import MethodRegister

DATASETS = EXAMPLES_DIR / "datasets"
PROMPTS = EXAMPLES_DIR.parent / "src" / "dynborrow" / "agent" / "prompts"


def _load(name: str) -> dict:
    return json.loads((DATASETS / f"{name}.json").read_text())


@pytest.fixture(scope="module")
def crohn_run(tmp_path_factory):
    ds = _load("rbest_crohn")
    plan = example_plan(ds, status="confirmed", dataset_dir=DATASETS)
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
    assert set(app.DEFAULT_REQUESTS) == {"binary", "continuous"} and "mean difference" in app.DEFAULT_REQUESTS["continuous"]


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
    assert nb["control mean"].startswith("-63.") and nb["anchor position"] == "0.00"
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
    assert PROMPT_VERSION == "planning-v0.4"
    planning = (PROMPTS / "planning_system.md").read_text()
    for needle in ("binary or continuous", "mean_difference", "pooled_normal", "lower_is_better", "params_schema_by_endpoint"):
        assert needle in planning, needle
    assert "count or mean" in (PROMPTS / "explanation_system.md").read_text()
