"""The one rule that decides from the data whether a method is fitted to the participant-level records or computed
directly from the summaries (src/dynborrow/data_route.py; route_engine() in engines/R/05_wrapper_helpers.R applies the
same rule to a configuration that names no engine). Checked here: the engine chosen for the example datasets, Python and
R agree, plans pin it, the gate refuses a records engine on summary data and settings the chosen engine does not read,
no code that rebuilds patient rows from summaries is left, and the results page's sentence."""
import json
import os
import re
import subprocess

import pytest

from dynborrow import ENGINES_DIR, EXAMPLES_DIR
from dynborrow.data_route import (ROUTED_METHODS, calculation_text, engine_data_issues, offered_settings, records_reason,
                                  routed_engine)
from dynborrow.engine import runner as R
from dynborrow.engine.runner import ExecutionRefused, gate_plan
from dynborrow.plans import example_plan
from dynborrow.register import MethodRegister

DATASETS = EXAMPLES_DIR / "datasets"
REG = MethodRegister()


def _load(name: str) -> dict:
    return json.loads((DATASETS / f"{name}.json").read_text())


def _cases() -> dict[str, dict]:
    out = {n: _load(n) for n in ("rbest_as_placebo", "rbest_crohn", "synthetic_concordant_v1", "synthetic_pscl_imbalanced_v1",
                                 "synthetic_pscl_continuous_imbalanced_v1", "synthetic_survival_v1", "synthetic_pskm_v1")}
    two = _load("synthetic_pscl_imbalanced_v1")       # records that do not say which of two historical studies a row is from
    two["historical"] = [dict(two["historical"][0], study_id="A"), dict(two["historical"][0], study_id="B")]
    two["participant_level"]["columns"].pop("study", None)
    out["two_studies_no_study_column"] = two
    return out


# (dataset, method, params) -> engine
EXPECTED = {
    ("rbest_as_placebo", "NO_BORROW", None): "analytic", ("rbest_as_placebo", "FULL_POOL", None): "analytic",
    ("rbest_as_placebo", "PP_FIXED", None): "analytic", ("rbest_as_placebo", "NPP", None): "quadrature",
    ("rbest_as_placebo", "COMMENSURATE", None): "rstan",
    ("rbest_crohn", "NO_BORROW", None): "analytic", ("rbest_crohn", "PP_FIXED", None): "analytic",
    ("rbest_crohn", "NPP", None): "quadrature", ("rbest_crohn", "COMMENSURATE", None): "quadrature",
    ("synthetic_concordant_v1", "PP_FIXED", None): "analytic",
    ("synthetic_pscl_imbalanced_v1", "NO_BORROW", None): "hdbayes", ("synthetic_pscl_imbalanced_v1", "FULL_POOL", None): "hdbayes",
    ("synthetic_pscl_imbalanced_v1", "PP_FIXED", None): "hdbayes", ("synthetic_pscl_imbalanced_v1", "NPP", None): "hdbayes",
    ("synthetic_pscl_imbalanced_v1", "COMMENSURATE", None): "psborrow2",
    ("synthetic_pscl_continuous_imbalanced_v1", "NPP", None): "hdbayes",
    ("synthetic_pscl_continuous_imbalanced_v1", "COMMENSURATE", None): "psborrow2",
    # survival: one external study as records, two as interval summaries
    ("synthetic_survival_v1", "NO_BORROW", None): "hdbayes", ("synthetic_survival_v1", "FULL_POOL", None): "analytic",
    ("synthetic_survival_v1", "PP_FIXED", None): "analytic", ("synthetic_survival_v1", "NPP", None): "quadrature",
    ("synthetic_survival_v1", "COMMENSURATE_SURV", None): "rstan",
    ("synthetic_pskm_v1", "PP_FIXED", None): "hdbayes", ("synthetic_pskm_v1", "NPP", None): "hdbayes",
    ("synthetic_pskm_v1", "COMMENSURATE_SURV", None): "psborrow2",
    # without a study column: one common a0 can use the records, a0 per study or NPP's own a0 per study cannot
    ("two_studies_no_study_column", "PP_FIXED", None): "hdbayes",
    ("two_studies_no_study_column", "PP_FIXED", json.dumps({"a0": [0.3, 0.3]})): "hdbayes",
    ("two_studies_no_study_column", "PP_FIXED", json.dumps({"a0": [0.3, 0.6]})): "analytic",
    ("two_studies_no_study_column", "NPP", None): "quadrature",
    ("two_studies_no_study_column", "COMMENSURATE", None): "psborrow2",
}


def test_engine_chosen_from_the_data():
    cases = _cases()
    for (name, method, params), engine in EXPECTED.items():
        p = json.loads(params) if params else {}
        assert routed_engine(method, cases[name], p) == engine, (name, method, params)
    assert routed_engine("RMAP", cases["rbest_as_placebo"]) is None                  # not a routed method
    assert records_reason("NPP", cases["two_studies_no_study_column"]) == \
        "the records have no study column, so their 2 historical studies cannot each get their own discount"
    assert records_reason("PP_FIXED", cases["synthetic_survival_v1"]) == "external studies H2, H3 have interval summaries only"
    assert records_reason("NO_BORROW", cases["rbest_as_placebo"]) == "the dataset has summary data only"


def test_python_and_r_choose_the_same_engine(tmp_path):
    """route_engine() in R (a configuration without an engine) gives what data_route.routed_engine pins in a plan."""
    if not os.path.exists(R.RSCRIPT):
        pytest.skip("Rscript not available")
    cases = _cases()
    rows = [{"name": n, "method": m, "params": json.loads(p) if p else {}} for (n, m, p) in EXPECTED]
    (tmp_path / "cases.json").write_text(json.dumps({"datasets": cases, "rows": rows}))
    script = tmp_path / "route.R"
    script.write_text(r'''
root <- Sys.getenv("BORROWENGINES_ROOT")
for (f in sort(list.files(file.path(root, "R"), pattern = "\\.R$", full.names = TRUE))) source(f)
x <- jsonlite::fromJSON(commandArgs(trailingOnly = TRUE)[1], simplifyVector = FALSE)
out <- vapply(x$rows, function(r) route_engine(r$method, x$datasets[[r$name]], r$params), character(1))
cat(jsonlite::toJSON(out))
''')
    env = dict(os.environ, BORROWENGINES_ROOT=str(ENGINES_DIR))
    res = subprocess.run([R.RSCRIPT, str(script), str(tmp_path / "cases.json")], cwd=str(ENGINES_DIR), env=env,
                         capture_output=True, text=True, timeout=300)
    assert res.returncode == 0, res.stderr[-2000:]
    got = json.loads(res.stdout.strip().splitlines()[-1])
    assert got == list(EXPECTED.values())


@pytest.mark.parametrize("name", ["rbest_as_placebo", "rbest_crohn", "synthetic_concordant_v1", "synthetic_survival_v1"])
def test_plans_pin_the_direct_calculation_on_summary_data(name):
    ds = _load(name)
    plan = example_plan(ds, dataset_dir=DATASETS, status="confirmed")
    ep = ds["endpoint"]["type"]
    for c in plan["configurations"]:
        if c["method_id"] in ROUTED_METHODS:
            assert c["params"]["engine"] == routed_engine(c["method_id"], ds, c["params"]), c["config_id"]
            assert c["params"]["engine"] not in ("hdbayes", "psborrow2") or c["method_id"] == "NO_BORROW" and ep == "survival"
    gate_plan(plan, ds, REG, dataset_dir=DATASETS)


def test_records_engine_on_summary_data_is_refused():
    """Summary data never reach a records engine: a plan that names one is refused before anything runs, and no code that
    rebuilds patient rows from summaries is left in the engines."""
    ds = _load("rbest_as_placebo")
    plan = example_plan(ds, dataset_dir=DATASETS, status="confirmed", include_sensitivity=False)
    for c in plan["configurations"]:
        if c["method_id"] == "PP_FIXED":
            c["params"]["engine"] = "hdbayes"
    with pytest.raises(ExecutionRefused, match="engine hdbayes is fitted to participant-level records, and the dataset has "
                                               "summary data only; on these data the method is computed from the summaries "
                                               r"\(engine analytic\)"):
        gate_plan(plan, ds, REG, dataset_dir=DATASETS)
    sv = _load("synthetic_survival_v1")
    assert engine_data_issues("COMMENSURATE_SURV", {"engine": "psborrow2"}, sv) == [
        "COMMENSURATE_SURV: engine psborrow2 is fitted to participant-level records, and external studies H2, H3 have interval "
        "summaries only; on these data the method is computed from the summaries (engine rstan): draft the configuration again"]
    code = "\n".join(p.read_text() for p in (ENGINES_DIR / "R").glob("*.R"))
    for gone in ("pseudo_patients", "pwe_pseudo_records", "commensurate_survival_records"):
        assert not re.search(rf"\b{gone}\s*(<-|\()", code), gone


def test_settings_the_direct_calculation_does_not_read_are_refused():
    binary, cont = _load("rbest_as_placebo"), _load("rbest_crohn")
    assert engine_data_issues("PP_FIXED", {"a0": 0.5, "mcmc": {"chains": 4}}, binary) == [
        "PP_FIXED on binary: mcmc applies only for engine hdbayes, not for engine analytic (the calculation from the summaries)"]
    assert engine_data_issues("NPP", {"adjust": True}, cont) == [
        "NPP on continuous: adjust applies only for engine hdbayes, not for engine quadrature (the calculation from the summaries)"]
    assert engine_data_issues("NPP", {"adjust": False}, cont) == []          # adjust false says what the summaries do anyway
    assert engine_data_issues("COMMENSURATE", {"sd_prior": {"dist": "HalfCauchy", "location": 1, "scale": 5}}, cont) == [
        "COMMENSURATE on continuous: sd_prior applies only for engine psborrow2, not for engine quadrature (the calculation "
        "from the summaries)"]
    assert engine_data_issues("COMMENSURATE", {"trt_prior": {"dist": "normal", "mean": 0.3, "sd": 2}}, binary) == [
        "COMMENSURATE on binary: engine rstan (the calculation from the summary counts) centres the treatment prior at 0; "
        "trt_prior mean must be 0"]
    # the gate says so for a plan
    plan = example_plan(cont, dataset_dir=DATASETS, status="confirmed", include_sensitivity=False)
    next(c for c in plan["configurations"] if c["method_id"] == "NPP")["params"]["mcmc"] = {"chains": 4}
    with pytest.raises(ExecutionRefused, match="mcmc applies only for engine hdbayes, not for engine quadrature"):
        gate_plan(plan, cont, REG, dataset_dir=DATASETS)
    # the settings card offers only what the chosen engine reads
    assert offered_settings("NPP", "continuous", "quadrature") == {"a0_prior", "grid_size", "engine"}
    assert not {"adjust", "covariate_prior_scale"} & offered_settings("COMMENSURATE", "binary", "rstan")


def test_results_sentence():
    assert calculation_text("records", "PP_FIXED", "binary", "hdbayes") == "Fitted to the participant-level records."
    assert calculation_text("summary", "PP_FIXED", "continuous", "analytic") == (
        "Computed directly from the summary means and SDs (closed form; each group's SD taken as known; no covariates).")
    assert calculation_text("summary", "NPP", "binary", "quadrature") == (
        "Computed directly from the summary counts (numerical integration over one a0 common to all external studies; "
        "no covariates).")
    assert "no proportional hazards" in calculation_text("summary", "PP_FIXED", "survival", "analytic")
    from dynborrow.app.studio_support import calculation_words
    r = {"method_id": "NPP", "calculation": {"route": "summary", "engine": "quadrature", "endpoint": "survival",
                                             "records_not_used": "external studies H2, H3 have interval summaries only"}}
    assert calculation_words(r).endswith("The participant-level records were not used: external studies H2, H3 have "
                                         "interval summaries only.")
    assert calculation_words({"method_id": "RMAP"}) is None


def test_drafting_checks_the_settings_of_the_engine_the_data_choose():
    """validate_plan resolves the engine as pin_plan will (data_route.with_engine), so a draft is refused or accepted
    exactly as the gate will treat it; a grid value is checked with the engine pinned on its base configuration."""
    from dynborrow.agent.tools import PlanningToolbox
    from dynborrow.data_route import with_engine
    ds = _load("rbest_as_placebo")
    assert with_engine("NPP", {}, ds) == {"engine": "quadrature"} and with_engine("RMAP", {"a": 1}, ds) == {"a": 1}
    assert with_engine("NPP", {"engine": "hdbayes"}, ds) == {"engine": "hdbayes"}          # a named engine is kept
    tb = PlanningToolbox(ds, dataset_dir=DATASETS)

    def draft(params, sensitivity=()):
        plan = example_plan(ds, dataset_dir=DATASETS, include_sensitivity=False)
        npp = next(c for c in plan["configurations"] if c["method_id"] == "NPP")
        npp["params"] = params
        plan["sensitivity"] = [{"base_config_id": npp["config_id"], "param": p, "values": v} for p, v in sensitivity]
        return [x for x in tb.validate_plan(plan)["problems"] if "NPP" in x or "npp" in x]
    assert draft({"grid_size": 2001}) == []                                  # quadrature reads grid_size
    assert any("mcmc applies only for engine hdbayes" in x for x in draft({"mcmc": {"chains": 4}}))
    assert any("adjust applies only for engine hdbayes" in x for x in draft({"adjust": True}))
    assert any("a0_grid applies only for engine hdbayes" in x for x in draft({}, [("a0_grid", [[0, 0.5, 1]])]))
