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
from dynborrow.engine.runner import expand_configurations
from dynborrow.screening import (ANCHORS, DEFAULT_GRIDS, _auc, _smd, assess_covariates, comparison_plan, comparison_table,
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
    assert "may be biased" in rows["SAM"]["covariate_note"]
    # PP_FIXED and NPP (hdbayes, their default engine) fit the covariates on binary and continuous endpoints
    assert rows["PP_FIXED"]["uses_covariates"] and rows["PP_FIXED"]["covariate_note"].startswith("priority")
    assert rows["NPP"]["uses_covariates"] and rows["NPP"]["covariate_note"].startswith("priority")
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
    # the anchors, PP_FIXED, NPP, RMAP and COMMENSURATE: covariates optional, the data have them
    assert out["verdict"] == "substantial" and out["covariate_aware_methods"] == ["NO_BORROW", "FULL_POOL", "PP_FIXED", "NPP", "RMAP", "PSCL", "PS_SAM", "PS_PP", "COMMENSURATE", "LEAP", "PS_COMMENSURATE"]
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
    """Survival NPP runs on records (hdbayes) and on interval summaries (quadrature, the log HR from the working model):
    in the plan either way. An override the gates refuse (hdbayes named on interval summaries) leaves it listed, not run,
    with the gates' reason in the review questions."""
    for name in ("synthetic_pskm_v1", "synthetic_survival_v1"):
        ds, d = load(name)
        assert "NPP" in [c["method_id"] for c in comparison_plan(ds, dataset_dir=d)["configurations"]]
    plan = comparison_plan(ds, dataset_dir=d, overrides={"NPP": {"engine": "hdbayes"}})
    assert "NPP" not in [c["method_id"] for c in plan["configurations"]]
    assert any(q.startswith("NPP is available but not included") and "interval summaries only" in q for q in plan["review_questions"])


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
    md = demo.results_md(rows)
    assert "| prior ESS (patients) |" in md and "borrowed fraction" not in md
    assert "not comparable across methods" in md and "| own weight |" in md      # weights sit in their own table
    assert demo.decision_heading([dict(r, decision_direction=None) for r in rows]) == "P(decision rule)"


# ------------------------------------------------------------------------------------------- parameter grids (2026-11-18)
ALL_EXAMPLES = sorted(q.stem for q in DATA.glob("*.json"))


@pytest.mark.parametrize("name", ALL_EXAMPLES)
def test_a_gridded_plan_passes_the_gates_and_names_every_added_value(name):
    ds, d = load(name)
    plan = comparison_plan(ds, dataset_dir=d, grids=True)
    assert PlanningToolbox(ds, dataset_dir=d).validate_plan(plan)["ok"]
    by_id = {c["config_id"]: c for c in plan["configurations"]}
    gridded = {by_id[g["base_config_id"]]["method_id"]: g for g in plan["sensitivity"]}
    assert set(gridded) <= set(DEFAULT_GRIDS) and gridded                 # every example has at least PP_FIXED
    for mid, g in gridded.items():
        assert g["base_config_id"] == mid.lower() and g["param"] == DEFAULT_GRIDS[mid]["param"] and len(g["values"]) == 2
        assert any(q.startswith(f"{mid}: also run at {g['param']} = ") for q in plan["review_questions"])
    ids = [c["config_id"] for c in expand_configurations(plan)]
    assert len(ids) == len(set(ids)) == len(plan["configurations"]) + 2 * len(gridded)


def test_grid_values_are_absolute_or_multiples_of_the_plan_value():
    ds, d = load("synthetic_pscl_imbalanced_v1")
    plan = comparison_plan(ds, dataset_dir=d, grids=True)
    grids = {g["base_config_id"]: g["values"] for g in plan["sensitivity"]}
    base = {c["config_id"]: c["params"] for c in plan["configurations"]}
    assert grids["pp_fixed"] == [0.25, 0.75] and grids["rmap"] == [0.1, 0.5] and grids["test_then_pool"] == [0.01, 0.1]
    assert grids["sam"] == [0.075, 0.225] and base["sam"]["delta"] == 0.15           # 0.5 and 1.5 times the margin
    assert grids["pscl"] == [20, 60] and base["pscl"]["total_borrow"] == 40          # patients stay whole numbers
    assert all(isinstance(v, int) for v in grids["pscl"])
    assert {"npp", "discount_prior", "commensurate"}.isdisjoint(grids)                # borrowing learned from the data: no grid
    # the plan's own value moves the multiples with it
    moved = comparison_plan(ds, dataset_dir=d, grids=True, clinical_margin=0.1)
    assert {g["base_config_id"]: g["values"] for g in moved["sensitivity"]}["sam"] == [0.05, 0.15]


def test_the_grids_option_replaces_and_removes_grids():
    ds, d = load("synthetic_conflict_v1")
    plan = comparison_plan(ds, dataset_dir=d, grids={"PP_FIXED": {"param": "a0", "values": [0.1, 0.5, 0.9]}, "RMAP": None})
    grids = {g["base_config_id"]: g for g in plan["sensitivity"]}
    assert grids["pp_fixed"]["values"] == [0.1, 0.9]                      # 0.5 is the plan's own value, not run twice
    assert "rmap" not in grids and "sam" in grids
    rmap = next(c for c in plan["configurations"] if c["method_id"] == "RMAP")
    assert rmap["config_id"] == "rmap" and rmap["label"].startswith("Robust MAP (w_robust")   # untouched without a grid
    assert PlanningToolbox(ds, dataset_dir=d).validate_plan(plan)["ok"]
    # a grid for a method that is not in the plan is named; a malformed grid is an error, not a silent default
    stray = comparison_plan(ds, dataset_dir=d, grids={"PSCL": {"param": "total_borrow", "values": [10]}})
    assert any(q.startswith("PSCL: the grid given for it is not used") for q in stray["review_questions"])
    with pytest.raises(ValueError, match="grid for SAM must be"):
        comparison_plan(ds, dataset_dir=d, grids={"SAM": {"values": [0.1]}})


def test_a_grid_value_the_method_refuses_is_left_out_and_named():
    ds, d = load("synthetic_conflict_v1")
    plan = comparison_plan(ds, dataset_dir=d, grids={"PP_FIXED": {"param": "a0", "values": [0.25, 1.5]}})
    assert next(g for g in plan["sensitivity"] if g["base_config_id"] == "pp_fixed")["values"] == [0.25]
    assert any(q.startswith("PP_FIXED: grid value a0 = 1.5 left out") for q in plan["review_questions"])
    assert PlanningToolbox(ds, dataset_dir=d).validate_plan(plan)["ok"]
    # nothing left of the grid: the configuration keeps the example plan's name
    none_left = comparison_plan(ds, dataset_dir=d, grids={"PP_FIXED": {"param": "a0", "values": [1.5, 2]}})
    pp = next(c for c in none_left["configurations"] if c["method_id"] == "PP_FIXED")
    assert pp["config_id"] == "pp_a0_0.5" and not any(g["base_config_id"] == pp["config_id"] for g in none_left["sensitivity"])
    assert PlanningToolbox(ds, dataset_dir=d).validate_plan(none_left)["ok"]


def test_continuous_ps_sam_delta_is_the_clinical_margin_and_gets_a_grid():
    """PS_SAM 1.2: continuous delta is required; the plan gives the clinical margin, which the grid scales."""
    ds, d = load("synthetic_pscl_continuous_imbalanced_v1")
    plan = comparison_plan(ds, dataset_dir=d, grids=True)
    m = plan["estimand"]["clinical_margin"]
    assert next(g for g in plan["sensitivity"] if g["base_config_id"] == "ps_sam")["values"] == pytest.approx([0.5 * m, 1.5 * m])
    assert not any(q.startswith("PS_SAM: no parameter grid") for q in plan["review_questions"])
    with_delta = comparison_plan(ds, dataset_dir=d, grids=True, overrides={"PS_SAM": {"delta": 2.0}})
    assert next(g for g in with_delta["sensitivity"] if g["base_config_id"] == "ps_sam")["values"] == [1.0, 3.0]


@pytest.mark.parametrize("name", ["synthetic_conflict_v1", "synthetic_pscl_imbalanced_v1", "rbest_crohn", "synthetic_survival_v1"])
def test_without_the_option_the_plan_has_no_grid_and_keeps_its_names(name):
    ds, d = load(name)
    plain = comparison_plan(ds, dataset_dir=d)
    assert plain["sensitivity"] == [] and not any("grid" in q for q in plain["review_questions"])
    off = comparison_plan(ds, dataset_dir=d, grids=False)
    for p in (plain, off):
        p["request"].pop("received_at", None)
    assert plain == off


def all_saved_results():
    run = EXAMPLES_DIR / "runs" / "synthetic_concordant_v1"
    return [json.loads(p.read_text()) for p in sorted(run.glob("*.result.json"))]


def test_table_puts_a_grid_next_to_its_base_in_the_order_of_the_value(dataset):
    """The saved example run has the base a0 = 0.5 and its grid 0.25, 0.75."""
    plan = example_plan(dataset, include_sensitivity=True)
    assert plan["sensitivity"] == [{"base_config_id": "pp_a0_0.5", "param": "a0", "values": [0.25, 0.75]}]
    rows = comparison_table(all_saved_results(), plan, dataset)
    assert [r["config_id"] for r in rows] == ["no_borrow", "full_pool", "pp_a0_0.5__a0_0p25", "pp_a0_0.5", "pp_a0_0.5__a0_0p75",
                                              "npp", "rmap", "sam"]
    pp = [r for r in rows if r["method_id"] == "PP_FIXED"]
    assert [(r["grid_param"], r["grid_value"], r["base_config_id"], r["role"]) for r in pp] == [
        ("a0", 0.25, "pp_a0_0.5", "sensitivity"), ("a0", 0.5, None, "primary"), ("a0", 0.75, "pp_a0_0.5", "sensitivity")]
    assert [r["borrowed_fraction"] for r in pp] == sorted(r["borrowed_fraction"] for r in pp)       # more a0, more borrowing
    assert all(r["status"] == "ok" and r["control"]["point"] is not None for r in rows)
    assert all(r["grid_param"] is None and r["base_config_id"] is None for r in rows if r["method_id"] != "PP_FIXED")
    by_id = {r["config_id"]: r for r in all_saved_results()}
    assert pp[0]["control"]["point"] == by_id["pp_a0_0.5__a0_0p25"]["estimates"]["p_control"]["mean"]


def test_a_grid_split_over_two_entries_lists_each_configuration_once(dataset):
    """A valid plan may give one parameter's grid as separate sensitivity entries (found in the Codex review, 2026-11-18)."""
    plan = example_plan(dataset, include_sensitivity=True)
    plan["sensitivity"] = [{"base_config_id": "pp_a0_0.5", "param": "a0", "values": [0.75]},
                           {"base_config_id": "pp_a0_0.5", "param": "a0", "values": [0.25]},
                           {"base_config_id": "pp_a0_0.5", "param": "a0", "values": [0.25]}]
    rows = comparison_table(all_saved_results(), plan, dataset)
    ids = [r["config_id"] for r in rows]
    assert ids == ["no_borrow", "full_pool", "pp_a0_0.5__a0_0p25", "pp_a0_0.5", "pp_a0_0.5__a0_0p75", "npp", "rmap", "sam"]
    assert len(ids) == len(set(ids))


def test_a_grid_value_without_a_result_is_a_row_that_was_not_run(dataset):
    plan = example_plan(dataset, include_sensitivity=True)
    rows = {r["config_id"]: r for r in comparison_table(saved_results(), plan, dataset)}      # saved_results() has no grid results
    assert rows["pp_a0_0.5__a0_0p25"]["status"] == "not run" and rows["pp_a0_0.5__a0_0p25"]["effect"] is None
    assert rows["pp_a0_0.5__a0_0p25"]["grid_value"] == 0.25 and rows["pp_a0_0.5"]["status"] == "ok"


def test_dashboard_views_of_the_screen_and_the_table(dataset):
    from dynborrow.app import views
    rows = comparison_table(all_saved_results(), example_plan(dataset, include_sensitivity=True), dataset)
    df = views.comparison_display(rows)
    assert list(df.columns) == ["method", "parameter", "control response rate", "risk difference (treatment − control)",
                                "P(risk_difference > 0)", "prior ESS (patients)", "uses covariates"]
    pp = df[df["parameter"] != "—"]
    assert pp["parameter"].tolist() == ["a0 = 0.25", "a0 = 0.5  (plan value)", "a0 = 0.75"]
    assert pp["method"].nunique() == 1                                    # the grid values sit under the base's name
    assert df.loc[df["method"] == "No borrowing", "prior ESS (patients)"].item() == "0.0"
    full = next(r for r in rows if r["method_id"] == "FULL_POOL")
    assert df.loc[df["method"] == "Full pooling", "prior ESS (patients)"].item() == f"{full['prior_ess_elir']:.1f}"
    # the sentence under the table gives the two ends of the scale, which are the two anchors' own values
    from dynborrow.screening import prior_ess_note, prior_ess_unit
    note = prior_ess_note(rows)
    assert f"{full['prior_ess_elir']:.1f} with all {full['historical_total']:g} historical control patients at full weight" in note
    assert "0.0 with no borrowing" in note and "the vague prior included, in patients" in note
    assert full["prior_ess_full_pooling"] == full["prior_ess_elir"] and full["prior_ess_vague"] == 0
    events = [dict(r, control_quantity="rmst_control") for r in rows]
    assert prior_ess_unit(events) == "events" and "prior ESS (events)" in views.comparison_display(events).columns
    assert "effective number of events (ENE)" in prior_ess_note(events) and "historical control events at full weight" in prior_ess_note(events)
    assert "effective sample size (ELIR)" in note
    assert "in patients" in prior_ess_note([dict(r, prior_ess_vague=None) for r in rows]) and "with no borrowing" not in prior_ess_note([dict(r, prior_ess_vague=None) for r in rows])
    failed = [dict(r, status="failed", error="no R", control=None, effect=None) if r["config_id"] == "rmap" else r for r in rows]
    shown = views.comparison_display(failed)
    assert shown.loc[shown["method"].str.startswith("Robust MAP"), "control response rate"].item() == "failed"
    assert views.comparison_display([]).empty
    ds, d = load("synthetic_pscl_imbalanced_v1")
    cov = assess_covariates(ds, d)
    t = views.screening_tables({"covariates": cov, "methods": method_overview(ds, dataset_dir=d, covariates=cov)})
    assert t["balance"]["covariate"].tolist() == ["x1", "x2", "x3", "x4"] and set(t["balance"]["imbalance"]) == {"substantial"}
    m = t["methods"].set_index("method")
    assert m.loc["PSCL", "this dataset"] == "runs" and m.loc["PSCL", "note"].startswith("priority")
    assert m.loc["SURV_EXNEX", "this dataset"] == "not available" and "endpoint" in m.loc["SURV_EXNEX", "note"]
    none = views.screening_tables({"covariates": assess_covariates(dataset), "methods": method_overview(dataset)})
    assert none["balance"].empty and not none["methods"].empty


def test_the_explanation_describes_a_grid_result_with_the_value_it_ran_with(dataset):
    """results_facts used to give a grid result no role, label or parameters."""
    from dynborrow.agent.explain import results_facts
    plan = example_plan(dataset, include_sensitivity=True)
    facts = {c["config_id"]: c for c in results_facts(plan, all_saved_results(), dataset)["configurations"]}
    grid = facts["pp_a0_0.5__a0_0p25"]
    assert grid["role"] == "sensitivity" and grid["params"] == {"a0": 0.25, "engine": "analytic"} and "a0 = 0.25" in grid["label"]
    assert facts["pp_a0_0.5"]["role"] == "primary" and facts["pp_a0_0.5"]["params"] == {"a0": 0.5, "engine": "analytic"}


# ------------------------------------------------------------------------------------------- review questions (2026-11-18)
def test_continuous_ps_sam_delta_is_an_example_value_never_none():
    """PS_SAM 1.2: continuous PS-SAM takes the clinical margin as delta, shown as a platform example value like SAM's.
    Before 1.2 the plan left it unset (the question once read "is set to None (platform example value)")."""
    ds, d = load("synthetic_pscl_continuous_imbalanced_v1")
    questions = comparison_plan(ds, dataset_dir=d)["review_questions"]
    ps_sam = [q for q in questions if q.startswith("PS_SAM: ")]
    assert len(ps_sam) == 1 and "is set to 3.295 (platform example value)" in ps_sam[0]
    assert not any("None" in q for q in questions)
    assert any(q.startswith("SAM: ") and "is set to 3.295 (platform example value)" in q for q in questions)   # a set value is still shown
    # a value the analyst gives is no question at all, as before
    given = comparison_plan(ds, dataset_dir=d, overrides={"PS_SAM": {"delta": 2.0}})["review_questions"]
    assert not any(q.startswith("PS_SAM: clinical margin") for q in given)
    # binary PS-SAM takes the plan's margin: an example value, shown as one
    ds, d = load("synthetic_pscl_imbalanced_v1")
    assert any(q.startswith("PS_SAM: ") and "is set to 0.15 (platform example value)" in q
               for q in comparison_plan(ds, dataset_dir=d)["review_questions"])


@pytest.mark.parametrize("name, rule", [
    ("synthetic_conflict_v1", "Decision rule superiority: risk_difference > 0 at the probability cut-off 0.975 (platform example value)"),
    ("rbest_crohn", "Decision rule superiority: mean_difference < 0 at the probability cut-off 0.975 (platform example value)"),
    ("synthetic_survival_v1", "Decision rule rmst_superiority: rmst_difference > 0 at the probability cut-off 0.975 (platform example value)")])
def test_the_example_decision_rule_is_a_review_question(name, rule):
    """The plan carries the platform's example rule; its cut-off is the analyst's choice like every other example value."""
    ds, d = load(name)
    plan = comparison_plan(ds, dataset_dir=d)
    asked = [q for q in plan["review_questions"] if q.startswith("Decision rule ")]
    assert len(asked) == sum(1 for r in plan["decision_rules"] if r.get("probability") is not None) == 1
    assert asked[0].startswith(rule)
    assert PlanningToolbox(ds, dataset_dir=d).validate_plan(plan)["ok"]


@pytest.mark.parametrize("name", ["synthetic_pscl_continuous_imbalanced_v1", "synthetic_survival_v1"])
def test_comparison_plan_takes_a_cutoff_for_every_endpoint(name):
    d = EXAMPLES_DIR / "datasets"
    ds = json.loads((d / f"{name}.json").read_text())
    reg = MethodRegister()
    base, cut = comparison_plan(ds, reg, d), comparison_plan(ds, reg, d, decision_probability=0.99)
    rules = [r for r in cut["decision_rules"] if r.get("probability") is not None]
    assert rules and all(r["probability"] == 0.99 for r in rules)
    strip = lambda p: [{k: v for k, v in r.items() if k != "probability"} for r in p["decision_rules"]]
    assert strip(base) == strip(cut)                       # only the cut-off changes, not the side or the quantity
    with pytest.raises(ValueError):
        comparison_plan(ds, reg, d, decision_probability=0.4)


def test_optional_covariate_flag_follows_what_the_fit_did():
    # COMMENSURATE's covariates are optional: before a result the flag follows the request; after a successful fit it
    # follows the engine's diagnostics, so a summary-only reference fit (rstan, quadrature) or psborrow2's fallback to
    # the summary data is read as unadjusted even on data with covariates
    from dynborrow.screening import _row_uses_covariates, fitted_covariates
    ds, d = load("synthetic_pscl_imbalanced_v1")
    reg = MethodRegister()
    cfg = {"config_id": "c", "method_id": "COMMENSURATE", "params": {}}
    with_cov = {"status": "ok", "borrowing": {"conflict_diagnostics": {"covariates": [{"covariate": "x1"}]}}}
    without = {"status": "ok", "borrowing": {"conflict_diagnostics": {"tau_posterior_median": 1.0}}}
    assert fitted_covariates(with_cov) is True and fitted_covariates(without) is False and fitted_covariates({}) is None
    assert _row_uses_covariates(reg, cfg, None, ds) is True                       # asked: adjust defaults to true
    assert _row_uses_covariates(reg, cfg, with_cov, ds) is True
    assert _row_uses_covariates(reg, cfg, without, ds) is False                   # the fit used no covariates
    assert _row_uses_covariates(reg, dict(cfg, params={"adjust": False}), None, ds) is False
    assert _row_uses_covariates(reg, {"config_id": "p", "method_id": "PSCL", "params": {}}, without, ds) is True
    # PP_FIXED / NPP: a stored result is adjusted only when the engine it used is hdbayes; the reference engines
    # (PP_FIXED analytic or BayesPPD, NPP quadrature, BayesPPD or NPP) are never adjusted, whatever the configuration
    # asked for or the diagnostics say
    hd = dict(with_cov, engine={"name": "hdbayes", "package": "hdbayes"})
    for mid, refs in (("PP_FIXED", ("analytic", "BayesPPD")), ("NPP", ("quadrature", "BayesPPD", "NPP"))):
        c = {"config_id": "x", "method_id": mid, "params": {"engine": "hdbayes"}}
        assert _row_uses_covariates(reg, c, hd, ds) is True
        for ref in refs:
            assert _row_uses_covariates(reg, c, dict(with_cov, engine={"name": ref}), ds) is False
    cds, _ = load("synthetic_pscl_continuous_imbalanced_v1")
    c = {"config_id": "x", "method_id": "NPP", "params": {"engine": "hdbayes"}}
    assert _row_uses_covariates(reg, c, hd, cds) is True
    assert _row_uses_covariates(reg, c, dict(with_cov, engine={"name": "quadrature"}), cds) is False
