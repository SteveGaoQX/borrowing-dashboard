"""SREC (srEC, review row B10) outside the R engine: what the register, the example plans and the run gate accept
(register.srec_data_issues, the same rules as srec_records() in engines/R/34_engine_srec.R), the per-endpoint parameter
schema, and the CSV results table for a method that reports no control estimate."""
import copy
import json

import pytest

from dynborrow import EXAMPLES_DIR
from dynborrow.app import views
from dynborrow.engine.runner import ExecutionRefused, gate_plan
from dynborrow.plans import example_plan
from dynborrow.register import MethodRegister, srec_data_issues

R = MethodRegister()
DATASETS = EXAMPLES_DIR / "datasets"


def _load(name):
    return json.loads((DATASETS / f"{name}.json").read_text())


def _surv_with_covariates(covariates=("x1", "x2")):
    """synthetic_survival_v1 with covariate columns declared and only its participant-level external study kept."""
    ds = _load("synthetic_survival_v1")
    ds["participant_level"]["columns"]["covariates"] = list(covariates)
    ds["historical"] = [h for h in ds["historical"] if h.get("format") == "participant_level"]
    return ds


def _compatible(ds):
    return next(r for r in R.compatibility(ds) if r["method_id"] == "SREC")


def test_continuous_rules():
    ds = _load("synthetic_pscl_continuous_imbalanced_v1")
    assert srec_data_issues(ds) == [] and _compatible(ds)["compatible"]
    assert "SREC" in [c["method_id"] for c in example_plan(ds, dataset_dir=DATASETS)["configurations"]]
    for col in ("outcome", "study", "arm", "id", "source"):          # the outcome or a design column as a covariate
        bad = copy.deepcopy(ds); bad["participant_level"]["columns"]["covariates"] = ["x1", col]
        assert any(f"covariate {col} is also a record column" in x for x in srec_data_issues(bad)), col
        assert not _compatible(bad)["compatible"]
    two = copy.deepcopy(ds); two["historical"] = two["historical"] * 2
    assert any("exactly one external study (the dataset has 2)" in x for x in srec_data_issues(two))
    assert "SREC" not in [c["method_id"] for c in example_plan(two, dataset_dir=DATASETS)["configurations"]]
    none = copy.deepcopy(ds); none["participant_level"]["columns"]["covariates"] = []
    assert any("at least one covariate" in x for x in srec_data_issues(none))


def test_survival_rules():
    ds = _load("synthetic_survival_v1")           # no covariates; two of its three external studies are interval summaries
    issues = srec_data_issues(ds)
    assert any("at least one covariate" in x for x in issues) and any("interval summaries only: H2, H3" in x for x in issues)
    assert not _compatible(ds)["compatible"]
    assert "SREC" not in [c["method_id"] for c in example_plan(ds, dataset_dir=DATASETS)["configurations"]]
    assert srec_data_issues(_surv_with_covariates()) == []
    assert any("at least two covariates" in x for x in srec_data_issues(_surv_with_covariates(["x1"])))
    assert any("covariate time is also a record column" in x for x in srec_data_issues(_surv_with_covariates(["x1", "time"])))
    mixed = _load("synthetic_survival_v1"); mixed["participant_level"]["columns"]["covariates"] = ["x1", "x2"]
    assert srec_data_issues(mixed) == ["srEC needs every external study as participant-level records with covariates; "
                                       "interval summaries only: H2, H3"]


def test_run_gate_refuses_what_the_engine_cannot_run():
    ds = _load("synthetic_pscl_continuous_imbalanced_v1")
    ds["participant_level"]["columns"]["covariates"] = ["x1", "outcome"]     # the outcome listed as a covariate
    plan = example_plan(ds, status="confirmed", dataset_dir=DATASETS)
    assert "SREC" not in [c["method_id"] for c in plan["configurations"]]
    plan["configurations"].append({"config_id": "srec", "method_id": "SREC", "role": "comparator", "params": {},
                                   "label": "srEC", "rationale": "added by hand"})
    with pytest.raises(ExecutionRefused, match="srec: srEC: covariate outcome is also a record column"):
        gate_plan(plan, ds, R, dataset_dir=DATASETS)


def test_parameters_by_endpoint():
    assert R.validate_params("SREC", {}, "continuous") == {"se_method": "eq4", "n_boot": 100}
    assert R.validate_params("SREC", {}, "survival") == {"n_boot": 50, "n_grid": 10}
    with pytest.raises(Exception, match="se_method"):
        R.validate_params("SREC", {"se_method": "eq4"}, "survival")      # survival's SE is always the bootstrap
    with pytest.raises(Exception, match="n_grid"):
        R.validate_params("SREC", {"n_grid": 5}, "continuous")


def _summary(est, lo, hi, kind):
    s = {"interval": {"type": kind, "level": 0.95, "lower": lo, "upper": hi}}
    s.update({"mean": est} if "credible" in kind else {"estimate": est, "se": 0.1})
    return s


def _result(cid, mid, ctrl_kind, with_control=True):
    est = {"mean_difference": _summary(1.0, 0.5, 1.5, ctrl_kind)}
    if with_control:
        est["mean_control"] = _summary(20.0, 19.0, 21.0, ctrl_kind)
    return {"config_id": cid, "method_id": mid, "status": "ok", "engine": {"name": "x"}, "estimates": est, "borrowing": {}}


def test_csv_keeps_each_rows_interval_type_and_leaves_a_missing_control_blank():
    res = [_result("no_borrow", "NO_BORROW", "equal_tailed_credible"), _result("pscl", "PSCL", "wald_confidence"),
           _result("srec", "SREC", "wald_confidence", with_control=False)]
    tab = views.results_table(res, "continuous").set_index("config_id")
    cred, wald = "mean_control 95% equal_tailed_credible", "mean_control 95% wald_confidence"
    assert tab.loc["no_borrow", cred] == "[19, 21]" and tab.loc["pscl", wald] == "[19, 21]"
    assert tab[cred].isna()["pscl"] and tab[wald].isna()["no_borrow"]          # not relabelled with another row's type
    assert tab.loc["srec", "mean_control point"] == "—" and tab.loc["srec", [cred, wald]].isna().all()
