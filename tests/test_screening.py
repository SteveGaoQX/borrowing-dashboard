"""Deterministic screening: covariate verdicts, method availability, the compare-all plan and the comparison table."""
import copy
import json
from pathlib import Path

import numpy as np
import pytest

from dynborrow import EXAMPLES_DIR
from dynborrow.agent.tools import PlanningToolbox
from dynborrow.plans import example_plan
from dynborrow.register import MethodRegister
from dynborrow.screening import (ANCHORS, _auc, _smd, assess_covariates, comparison_plan, comparison_table,
                                 method_overview, uses_covariates)
from dynborrow.sim.participants import ParticipantScenario, make_participant_dataset

DATA = EXAMPLES_DIR / "datasets"


def load(name):
    p = DATA / f"{name}.json"
    return json.loads(p.read_text()), p.parent


# ------------------------------------------------------------------------------------------- covariate assessment
def test_smd_and_c_statistic_by_hand():
    a, b = np.array([0.0, 1, 2, 3]), np.array([1.0, 2, 3, 4])
    assert _smd(a, b) == pytest.approx(1 / np.sqrt(np.var(a, ddof=1)))   # equal variances: difference / sd
    assert _smd(a, a) == 0
    assert _auc(np.array([3.0, 4]), np.array([1.0, 2])) == 1.0
    assert _auc(np.array([1.0, 2]), np.array([1.0, 2])) == 0.5


def test_aggregate_data_cannot_be_assessed_and_excludes_ps_methods():
    ds, d = load("synthetic_conflict_v1")
    cov = assess_covariates(ds, d)
    assert cov["verdict"] == "no_covariates" and cov["needs_covariate_adjustment"] is None
    rows = {r["method_id"]: r for r in method_overview(ds, dataset_dir=d, covariates=cov)}
    for mid in ("PSCL", "PS_SAM"):
        assert rows[mid]["uses_covariates"] and not rows[mid]["available"]
        assert any("participant-level" in reason for reason in rows[mid]["reasons"])
    assert rows["NO_BORROW"]["available"] and not rows["NO_BORROW"]["uses_covariates"]


@pytest.mark.parametrize("name", ["synthetic_pscl_imbalanced_v1", "synthetic_pscl_continuous_imbalanced_v1",
                                  "synthetic_pscl_imbalanced_drift_v1"])
def test_shifted_external_covariates_are_a_substantial_imbalance(name):
    ds, d = load(name)
    cov = assess_covariates(ds, d)
    assert cov["verdict"] == "substantial" and cov["needs_covariate_adjustment"] is True
    assert cov["max_abs_smd"] >= 0.25
    assert {r["covariate"] for r in cov["balance"]} == {"x1", "x2", "x3", "x4"}
    smd = {r["covariate"]: r["smd"] for r in cov["balance"]}
    assert smd["x1"] > 0.25 and smd["x2"] > 0.25              # the generator shifts the external x1, x2 by 0.5 SD
    rows = {r["method_id"]: r for r in method_overview(ds, dataset_dir=d, covariates=cov)}
    assert rows["PSCL"]["available"] and rows["PSCL"]["covariate_note"].startswith("priority")
    assert "may be biased" in rows["PP_FIXED"]["covariate_note"]
    assert rows["NO_BORROW"]["covariate_note"].startswith("anchor")


def test_poor_overlap_is_flagged():
    ds, d = load("synthetic_pscl_poor_overlap_v1")
    cov = assess_covariates(ds, d)
    assert cov["propensity"]["c_statistic"] >= 0.8
    assert len(cov["flags"]) == 2 and "Overlap is limited" in cov["summary"]
    ds, d = load("synthetic_pscl_imbalanced_v1")
    assert assess_covariates(ds, d)["flags"] == []


def test_balanced_large_sample_needs_no_adjustment(tmp_path):
    sc = ParticipantScenario(n_treatment=2000, n_control=1000, n_external=3000)
    ds = make_participant_dataset("balanced_large", 11, sc, tmp_path)
    cov = assess_covariates(ds, tmp_path)
    assert cov["verdict"] == "negligible" and cov["needs_covariate_adjustment"] is False
    assert cov["max_abs_smd"] < 0.1 and cov["flags"] == []
    assert 0.45 < cov["propensity"]["c_statistic"] < 0.55
    rows = {r["method_id"]: r for r in method_overview(ds, dataset_dir=tmp_path, covariates=cov)}
    assert rows["PSCL"]["covariate_note"].startswith("optional")


def test_chance_imbalance_in_the_balanced_example_is_reported():
    """The 'balanced' example comes from a generator without a shift, but its realised sample has x3 prevalence 0.25 in the
    current trial against 0.48 externally: the assessment reports the data, not the scenario name."""
    ds, d = load("synthetic_pscl_balanced_v1")
    cov = {r["covariate"]: r for r in assess_covariates(ds, d)["balance"]}
    assert cov["x3"]["imbalance"] == "substantial" and cov["x4"]["imbalance"] == "negligible"


def test_planning_agent_tool():
    ds, d = load("synthetic_pscl_imbalanced_v1")
    box = PlanningToolbox(ds, dataset_dir=d)
    assert "assess_covariates" in {s.name for s in box.specs()}
    out = box.dispatch("assess_covariates", {})
    assert out["verdict"] == "substantial" and out["covariate_aware_methods"] == ["PSCL", "PS_SAM"]
    ds, d = load("synthetic_conflict_v1")
    assert PlanningToolbox(ds, dataset_dir=d).dispatch("assess_covariates", {})["covariate_aware_methods"] == []


# ------------------------------------------------------------------------------------------- compare-all plan
@pytest.mark.parametrize("name", ["synthetic_conflict_v1", "synthetic_pscl_imbalanced_v1", "synthetic_pscl_continuous_imbalanced_v1",
                                  "rbest_crohn", "synthetic_survival_v1"])
def test_plan_has_every_available_ready_method_and_passes_the_gates(name):
    ds, d = load(name)
    reg = MethodRegister()
    plan = comparison_plan(ds, reg, d)
    available = {r["method_id"] for r in reg.compatibility(ds) if r["compatible"]}
    ids = [c["method_id"] for c in plan["configurations"]]
    left_out = {q.split()[0] for q in plan["review_questions"] if "is available but not included" in q}
    assert set(ids) | left_out == available and len(ids) == len(set(ids))
    assert ids[:2] == list(ANCHORS)
    check = PlanningToolbox(ds, reg, dataset_dir=d).validate_plan(plan)
    assert check["ok"], check["problems"]
    assert plan["status"] == "draft" and not plan["sensitivity"]


def test_a_method_the_plan_cannot_carry_is_left_out_with_its_reason():
    """Survival NPP has no log HR yet, while the survival estimand reports one: NPP is listed, not run, and the gates'
    reason goes to the review questions."""
    ds, d = load("synthetic_survival_v1")
    plan = comparison_plan(ds, dataset_dir=d)
    assert "NPP" not in [c["method_id"] for c in plan["configurations"]]
    assert any(q.startswith("NPP is available but not included") and "log_hr" in q for q in plan["review_questions"])


def test_analyst_choices_are_review_questions_and_overrides_replace_them():
    ds, d = load("synthetic_pscl_imbalanced_v1")
    plan = comparison_plan(ds, dataset_dir=d)
    q = " ".join(plan["review_questions"])
    for needle in ("PP_FIXED", "SAM", "PSCL", "PS_SAM", "Clinical margin"):
        assert needle in q
    plan = comparison_plan(ds, dataset_dir=d, clinical_margin=0.1, overrides={"PP_FIXED": {"a0": 0.3}},
                           exclude=["COMMENSURATE", "NO_BORROW"])
    pp = next(c for c in plan["configurations"] if c["method_id"] == "PP_FIXED")
    assert pp["params"]["a0"] == 0.3 and "a0 set by the analyst" in pp["rationale"]
    ids = [c["method_id"] for c in plan["configurations"]]
    assert "COMMENSURATE" not in ids and "NO_BORROW" in ids          # anchors cannot be excluded
    q = " ".join(plan["review_questions"])
    assert "PP_FIXED" not in q and "Clinical margin" not in q and "COMMENSURATE" in q
    assert plan["estimand"]["clinical_margin"] == 0.1


def test_screening_does_not_change_the_example_plan():
    ds, d = load("synthetic_pscl_imbalanced_v1")
    before = example_plan(ds, dataset_dir=d)
    comparison_plan(ds, dataset_dir=d, overrides={"SAM": {"delta": 0.05}})
    after = example_plan(ds, dataset_dir=d)
    before["request"].pop("received_at"); after["request"].pop("received_at")
    assert before == after


# ------------------------------------------------------------------------------------------- comparison table
def saved_results():
    run = EXAMPLES_DIR / "runs" / "synthetic_concordant_v1"
    return [json.loads(p.read_text()) for p in sorted(run.glob("*.result.json")) if "__" not in p.name]


def test_table_copies_engine_numbers(dataset):
    results = saved_results()
    plan = example_plan(dataset, include_sensitivity=False)
    plan["configurations"] = [c for c in plan["configurations"] if c["config_id"] in {r["config_id"] for r in results}]
    rows = comparison_table(results, plan, dataset)
    assert [r["config_id"] for r in rows] == [c["config_id"] for c in plan["configurations"]]
    by_id = {r["config_id"]: r for r in results}
    for row in rows:
        r = by_id[row["config_id"]]
        assert row["control"]["point"] == r["estimates"]["p_control"]["mean"]
        assert row["effect"]["lower"] == r["estimates"]["risk_difference"]["interval"]["lower"]
        assert row["decision_probability"] == r["decision_probabilities"][0]["posterior_probability"]
        assert row["borrowed_fraction"] == r["borrowing"]["comparison"]["borrowed_fraction"]
    assert rows[0]["borrowed_fraction"] == 0 and rows[1]["borrowed_fraction"] == 1


def test_table_marks_failed_and_missing_configurations(dataset):
    results = saved_results()
    failed = {"config_id": "rmap", "method_id": "RMAP", "status": "failed", "error": "no R"}
    results = [failed if r["config_id"] == "rmap" else r for r in results]
    plan = example_plan(dataset, include_sensitivity=False)
    rows = {r["config_id"]: r for r in comparison_table(results, plan, dataset)}
    assert rows["rmap"]["status"] == "failed" and rows["rmap"]["error"] == "no R" and rows["rmap"]["effect"] is None
    assert rows["no_borrow"]["status"] == "ok"


def test_an_invalid_override_drops_that_method_with_the_gates_reason():
    ds, d = load("synthetic_conflict_v1")
    plan = comparison_plan(ds, dataset_dir=d, overrides={"PP_FIXED": {"a0": 2}})
    assert "PP_FIXED" not in [c["method_id"] for c in plan["configurations"]]
    assert any(q.startswith("PP_FIXED is available but not included") for q in plan["review_questions"])
    assert PlanningToolbox(ds, dataset_dir=d).validate_plan(plan)["ok"]



# ------------------------------------------------------------------------------------------- review fixes (2026-11-18)
def test_an_override_rewrites_the_label_and_the_configuration_id():
    """The example plan names its own values (pp_a0_0.5, "Power prior a0 = 0.5"); an override must not keep them."""
    ds, d = load("synthetic_pscl_imbalanced_v1")
    plan = comparison_plan(ds, dataset_dir=d, overrides={"PP_FIXED": {"a0": 0.3}, "SAM": {"delta": 0.05},
                                                         "DISCOUNT_PRIOR": {"alpha_max": 0.5}})
    by = {c["method_id"]: c for c in plan["configurations"]}
    assert by["PP_FIXED"]["config_id"] == "pp_fixed" and "0.5" not in by["PP_FIXED"]["label"] and "a0 = 0.3" in by["PP_FIXED"]["label"]
    assert "delta = 0.05" in by["SAM"]["label"] and "0.15" not in by["SAM"]["label"]
    assert "register defaults" not in by["DISCOUNT_PRIOR"]["label"] and "alpha_max = 0.5" in by["DISCOUNT_PRIOR"]["label"]
    assert len({c["config_id"] for c in plan["configurations"]}) == len(plan["configurations"])
    assert PlanningToolbox(ds, dataset_dir=d).validate_plan(plan)["ok"]
    # an override equal to the example value changes nothing, and configurations without an override keep their names
    same = comparison_plan(ds, dataset_dir=d, overrides={"PP_FIXED": {"a0": 0.5}})
    plain = comparison_plan(ds, dataset_dir=d)
    names = lambda p: [(c["config_id"], c["label"]) for c in p["configurations"]]
    assert names(same) == names(plain)
    assert [n for n in names(plan) if n[0] not in ("pp_fixed", "sam", "discount_prior")] == \
           [n for n in names(plain) if not n[0].startswith(("pp_a0", "sam", "discount_prior"))]


def test_table_takes_no_numbers_from_a_result_that_is_not_ok(dataset):
    """The runner marks a schema-invalid result failed but leaves its estimates in place."""
    results = saved_results()
    rejected = dict(copy.deepcopy(next(r for r in results if r["config_id"] == "rmap")), status="failed",
                    error="result failed schema validation: estimates/p_control/mean: 1.7 is greater than the maximum of 1")
    results = [rejected if r["config_id"] == "rmap" else r for r in results]
    row = {r["config_id"]: r for r in comparison_table(results, example_plan(dataset, include_sensitivity=False), dataset)}["rmap"]
    assert row["status"] == "failed" and row["error"].startswith("result failed schema validation")
    for key in ("control", "effect", "decision_probability", "decision_direction", "weight", "borrowed_fraction",
                "prior_ess_elir", "prior_predictive_p", "position_between_anchors"):
        assert row[key] is None, key


def test_the_table_carries_the_decision_rule_as_evaluated(dataset):
    rows = comparison_table(saved_results(), example_plan(dataset, include_sensitivity=False), dataset)
    r0 = saved_results()[0]["decision_probabilities"][0]
    assert (rows[0]["decision_quantity"], rows[0]["decision_direction"], rows[0]["decision_threshold"]) == \
           (r0["quantity"], r0["direction"], r0["threshold"])
    import importlib.util
    spec = importlib.util.spec_from_file_location("demo_compare_all", Path(__file__).resolve().parents[1] / "scripts" / "demo_compare_all.py")
    demo = importlib.util.module_from_spec(spec); spec.loader.exec_module(demo)
    assert demo.decision_heading(rows) == "P(risk_difference > 0)"
    lower = [dict(r, decision_quantity="mean_difference", decision_direction="less") for r in rows]
    assert demo.decision_heading(lower) == "P(mean_difference < 0)" and "P(mean_difference < 0)" in demo.results_md(lower)
    assert demo.decision_heading([dict(r, decision_direction=None) for r in rows]) == "P(decision rule)"
