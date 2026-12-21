"""CWPP (case-weighted power prior; survival and, from 1.2, continuous): register, compatibility, compare-all and Studio
handling, and one round trip per endpoint through the R engine with the result schema checked. The engine's numbers are
checked against fit_adaptive_ph() in engines/tests/testthat/test-cwpp-engine.R and against the RWD_lang code in
test-cwpp-continuous.R."""
import json
import os

import pytest

from dynborrow import EXAMPLES_DIR
from dynborrow.app import studio_support as S
from dynborrow.engine.runner import run_plan
from dynborrow.provenance import dataset_hash
from dynborrow.register import MethodRegister
from dynborrow.screening import comparison_plan

DATASETS = EXAMPLES_DIR / "datasets"
REG = MethodRegister()


def _ds(name: str = "synthetic_pskm_v1") -> dict:
    return json.loads((DATASETS / f"{name}.json").read_text())


def _plan(ds: dict, params: dict, rules: list, t_star=12) -> dict:
    return {
        "schema_version": "0.1", "plan_id": "test-cwpp",
        "request": {"text": "CWPP on the example", "received_at": "2026-12-20T00:00:00"},
        "dataset_ref": {"dataset_id": ds["dataset_id"], "data_hash": dataset_hash(ds, DATASETS)},
        "estimand": {"quantities": ["rmst_difference", "log_hr"],
                     "treatment_prior": {"dist": "gamma", "shape": 0.001, "rate": 0.001},
                     "control_vague_prior": {"dist": "gamma", "shape": 0.001, "rate": 0.001}, "clinical_margin": None, "t_star": t_star},
        "configurations": [
            {"config_id": "no_borrow", "method_id": "NO_BORROW", "role": "anchor_no_borrowing", "params": {"engine": "analytic"}, "label": "No borrowing"},
            {"config_id": "cwpp", "method_id": "CWPP", "role": "primary", "params": params, "label": "CWPP"}],
        "decision_rules": rules,
        "execution": {"seed": 20261220, "n_draws": 20000, "credible_level": 0.95},
        "status": "confirmed", "missing_specifications": [], "unsupported_requests": [],
        "agent": {"backend": "test", "model": "none", "prompt_version": "0"},
    }


def test_register_entry():
    m = REG.get("CWPP")
    assert m.status == "ready" and m.endpoints == ["continuous", "survival"]
    assert REG.validate_params("CWPP", {}, "continuous") == {"engine": "rstan"}
    # the continuous fit is Stan: it runs where Stan programs are compiled locally, else on the cluster; survival stays local
    assert m.site_for("rstan") == ("local" if os.environ.get("DYNBORROW_LOCAL_STAN") == "1" and os.environ.get("DYNBORROW_DEFAULT_SITE", "local") == "local" else "rockfish")
    assert m.site_for(None) == os.environ.get("DYNBORROW_DEFAULT_SITE", "local")
    with pytest.raises(Exception):
        REG.validate_params("CWPP", {"p_star": 3}, "continuous")
    assert REG.validate_params("CWPP", {}, "survival") == {"p_star": 1.5, "c_star": 0.5, "q": 20, "n_param_draws": 5, "n_boot": 100}
    for bad in ({"cut_points": []}, {"cut_points": [0]}, {"p_star": 0.5}, {"c_star": 2}):
        with pytest.raises(Exception):
            REG.validate_params("CWPP", bad, "survival")


def test_compatibility_needs_covariates_and_participant_level_external_studies():
    ok = next(r for r in REG.compatibility(_ds()) if r["method_id"] == "CWPP")
    assert ok["compatible"], ok["reasons"]
    old = next(r for r in REG.compatibility(_ds("synthetic_survival_v1")) if r["method_id"] == "CWPP")
    assert not old["compatible"]
    assert any("covariate" in x for x in old["reasons"]) and any("interval summaries only: H2, H3" in x for x in old["reasons"])
    binary = next(r for r in REG.compatibility(_ds("synthetic_pscl_balanced_v1")) if r["method_id"] == "CWPP")
    assert not binary["compatible"]
    cont = next(r for r in REG.compatibility(_ds("synthetic_pscl_continuous_imbalanced_v1")) if r["method_id"] == "CWPP")
    assert cont["compatible"], cont["reasons"]
    summary = next(r for r in REG.compatibility(_ds("rbest_crohn")) if r["method_id"] == "CWPP")
    assert not summary["compatible"]
    few = _ds("synthetic_pscl_continuous_imbalanced_v1"); few["current"]["control"]["n"] = 5   # 4 covariates + intercept
    from dynborrow.register import cwpp_data_issues
    assert any("more trial controls than coefficients" in x for x in cwpp_data_issues(few))


def test_compare_all_adds_it_with_the_register_defaults():
    plan = comparison_plan(_ds(), REG, DATASETS, overrides={"PSKM": {"tau": 12}})
    c = next(c for c in plan["configurations"] if c["method_id"] == "CWPP")
    assert c["params"] == {} and "median external censoring time" in c["label"]


def test_studio_names_it_frequentist_and_adjusted():
    assert S.method_name("CWPP") == "Case-weighted power prior"
    assert "CWPP" in S.FREQUENTIST and S.adjustment_label("CWPP") == "regression-adjusted (PH model)"
    assert S.inference_word("CWPP", "survival") == "Frequentist"
    assert "bootstrap" in S.plan_guide("CWPP", _ds())["note"]
    cont = _ds("synthetic_pscl_continuous_imbalanced_v1")
    assert S.inference_word("CWPP", "continuous") == "Bayesian"
    assert S.adjustment_label("CWPP", dataset=cont) == "regression-adjusted (linear model)"
    g = S.plan_guide("CWPP", cont)
    assert g["set"] is None and "not shrunk" in g["note"] and "mean difference" in g["does"]


def test_round_trip(tmp_path):
    ds = _ds()
    rules = [{"name": "rmst_superiority", "quantity": "rmst_difference", "direction": "greater", "threshold": 0.0, "probability": 0.975},
             {"name": "hazard_reduction", "quantity": "log_hr", "direction": "less", "threshold": 0.0}]
    rec = run_plan(_plan(ds, {"n_boot": 3}, rules), ds, REG, out_root=tmp_path, dataset_dir=DATASETS)
    by = {r["config_id"]: r for r in rec.results}
    assert all(r["status"] == "ok" for r in rec.results), [r.get("error") for r in rec.results]
    r = by["cwpp"]
    assert list(r["estimates"]) == ["log_hr", "rmst_difference"]
    rm = r["estimates"]["rmst_difference"]
    assert rm["se"] > 0 and rm["interval"]["type"] == "wald_confidence" and "bootstrap" in rm["se_method"]
    assert r["estimates"]["log_hr"]["basis"] == "weighted_likelihood"
    assert r["survival"]["log_hr"]["computed"] is True and r["survival"]["log_hr"]["label"] == "conditional"
    assert r["borrowing"]["weight"]["definition"] == "cwpp_mean_case_weight" and 0 <= r["borrowing"]["weight"]["value"] <= 1
    assert [d["quantity"] for d in r["frequentist_decisions"]] == ["rmst_difference", "log_hr"]
    d = r["borrowing"]["conflict_diagnostics"]
    assert d["cut_points_source"].startswith("default") and isinstance(d["rmst"]["difference"], float)


def test_continuous_gate_refuses_other_rule_quantities(tmp_path):
    from dynborrow.engine.runner import ExecutionRefused
    ds = _ds("synthetic_pscl_continuous_imbalanced_v1")
    plan = comparison_plan(ds, REG, DATASETS)
    plan["configurations"] = [x for x in plan["configurations"] if x["method_id"] in ("NO_BORROW", "CWPP")]
    plan["sensitivity"] = []
    plan["decision_rules"] = [{"name": "ctl", "quantity": "mean_control", "direction": "greater", "threshold": 0.0, "probability": 0.975}]
    plan["status"] = "confirmed"
    with pytest.raises(ExecutionRefused, match="mean_difference only"):
        run_plan(plan, ds, REG, out_root=tmp_path, dataset_dir=DATASETS)


def test_anchor_positions_keep_a_bayesian_result_without_control_estimate():
    from dynborrow.compare import anchor_positions
    rows = [{"config_id": m, "method_id": m, "status": "ok", "decision_probabilities": [{"posterior_probability": p}],
             "estimates": {"mean_difference": {"mean": 0.2}} if m == "CWPP" else {"mean_control": {"mean": p, "sd": 1.0}}}
            for m, p in (("NO_BORROW", 0.8), ("FULL_POOL", 0.9), ("CWPP", 0.85))]
    row = anchor_positions(rows)[-1]
    assert row["position_decision_probability"] is not None
    assert "frequentist" not in row["note"] and "no control-arm estimate" in row["note"]


@pytest.mark.skipif(os.environ.get("DYNBORROW_LOCAL_STAN") != "1", reason="Stan compilation disabled")
def test_continuous_round_trip_through_compare_all(tmp_path):
    ds = _ds("synthetic_pscl_continuous_imbalanced_v1")
    plan = comparison_plan(ds, REG, DATASETS)
    c = next(c for c in plan["configurations"] if c["method_id"] == "CWPP")
    assert c["params"] in ({}, {"engine": "rstan"})
    plan["configurations"] = [x for x in plan["configurations"] if x["method_id"] in ("NO_BORROW", "CWPP")]
    plan["sensitivity"] = []
    plan["decision_rules"] = [{"name": "benefit", "quantity": "mean_difference", "direction": "greater", "threshold": 0.0, "probability": 0.975}]
    plan["status"] = "confirmed"
    rec = run_plan(plan, ds, REG, out_root=tmp_path, dataset_dir=DATASETS)
    r = next(r for r in rec.results if r["method_id"] == "CWPP")
    assert r["status"] == "ok", r.get("error")
    md = r["estimates"]["mean_difference"]
    assert md["basis"] == "mcmc" and md["interval"]["type"] == "equal_tailed_credible"
    assert r["decision_probabilities"][0]["quantity"] == "mean_difference" and r["decision_probabilities"][0]["basis"] == "mcmc"
    assert r["borrowing"]["weight"]["definition"] == "cwpp_mean_case_weight" and 0 <= r["borrowing"]["weight"]["value"] <= 1
    d = r["borrowing"]["conflict_diagnostics"]
    assert d["n_external"] == 300 and d["mcmc"]["draws_retained"] == 200
