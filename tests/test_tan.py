"""TAN_TWO_STEP (Tan two-step, survival): register, compatibility, compare-all and Studio handling, and one round trip
through the R engine with the result schema checked. The engine's numbers are checked against TAN_method() itself in
engines/tests/testthat/test-tan.R."""
import json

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
        "schema_version": "0.1", "plan_id": "test-tan",
        "request": {"text": "Tan two-step on the example", "received_at": "2026-12-20T00:00:00"},
        "dataset_ref": {"dataset_id": ds["dataset_id"], "data_hash": dataset_hash(ds, DATASETS)},
        "estimand": {"quantities": ["rmst_difference", "log_hr"],
                     "treatment_prior": {"dist": "gamma", "shape": 0.001, "rate": 0.001},
                     "control_vague_prior": {"dist": "gamma", "shape": 0.001, "rate": 0.001}, "clinical_margin": None, "t_star": t_star},
        "configurations": [
            {"config_id": "no_borrow", "method_id": "NO_BORROW", "role": "anchor_no_borrowing", "params": {"engine": "analytic"}, "label": "No borrowing"},
            {"config_id": "tan", "method_id": "TAN_TWO_STEP", "role": "primary", "params": params, "label": "Tan two-step"}],
        "decision_rules": rules,
        "execution": {"seed": 20261220, "n_draws": 20000, "credible_level": 0.95},
        "status": "confirmed", "missing_specifications": [], "unsupported_requests": [],
        "agent": {"backend": "test", "model": "none", "prompt_version": "0"},
    }


def test_register_entry():
    m = REG.get("TAN_TWO_STEP")
    assert m.status == "ready" and m.endpoints == ["survival"] and m.family == "frequentist"
    assert REG.validate_params("TAN_TWO_STEP", {}, "survival") == {"c": 8.25, "n_boot": 100}      # c: the paper's design value
    with pytest.raises(Exception):
        REG.validate_params("TAN_TWO_STEP", {"c": -1}, "survival")
    assert m.data_requirements.get("participant_level") is None                       # no covariates needed


def test_compatibility_needs_every_external_study_participant_level():
    ok = next(r for r in REG.compatibility(_ds()) if r["method_id"] == "TAN_TWO_STEP")
    assert ok["compatible"], ok["reasons"]
    old = next(r for r in REG.compatibility(_ds("synthetic_survival_v1")) if r["method_id"] == "TAN_TWO_STEP")
    assert not old["compatible"] and any("interval summaries only: H2, H3" in x for x in old["reasons"])
    binary = next(r for r in REG.compatibility(_ds("synthetic_pscl_balanced_v1")) if r["method_id"] == "TAN_TWO_STEP")
    assert not binary["compatible"]


def test_compare_all_adds_it_with_the_register_default():
    plan = comparison_plan(_ds(), REG, DATASETS, overrides={"PSKM": {"tau": 12}})
    c = next(c for c in plan["configurations"] if c["method_id"] == "TAN_TWO_STEP")
    assert c["params"] == {} and "8.25" in c["label"]


def test_studio_names_it_frequentist_and_unadjusted():
    assert S.method_name("TAN_TWO_STEP") == "Tan two-step hybrid control arm"
    assert "TAN_TWO_STEP" in S.FREQUENTIST and S.adjustment_label("TAN_TWO_STEP") == "unadjusted"
    g = S.plan_guide("TAN_TWO_STEP", _ds())
    assert g["set"] == "c = 8.25 (the paper's)" and "bootstrap" in g["note"]


def test_round_trip(tmp_path):
    ds = _ds()
    rules = [{"name": "rmst_superiority", "quantity": "rmst_difference", "direction": "greater", "threshold": 0.0, "probability": 0.975},
             {"name": "hazard_reduction", "quantity": "log_hr", "direction": "less", "threshold": 0.0}]
    rec = run_plan(_plan(ds, {}, rules), ds, REG, out_root=tmp_path, dataset_dir=DATASETS)
    by = {r["config_id"]: r for r in rec.results}
    assert all(r["status"] == "ok" for r in rec.results), [r.get("error") for r in rec.results]
    r = by["tan"]
    assert list(r["estimates"]) == ["log_hr", "rmst_difference"]
    rm = r["estimates"]["rmst_difference"]
    assert rm["se"] > 0 and rm["interval"]["type"] == "wald_confidence" and "bootstrap" in rm["se_method"]
    e = r["estimates"]["log_hr"]
    assert e["interval"]["type"] == "wald_confidence" and e["basis"] == "weighted_likelihood"
    assert r["survival"]["log_hr"] == {**r["survival"]["log_hr"], "computed": True, "label": "marginal"}
    assert r["borrowing"]["weight"]["definition"] == "tan_two_step_weight" and 0 < r["borrowing"]["weight"]["value"] <= 1
    assert [d["quantity"] for d in r["frequentist_decisions"]] == ["rmst_difference", "log_hr"]
    assert r["borrowing"]["conflict_diagnostics"]["bootstrap"]["n_ok"] == 100
