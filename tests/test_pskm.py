"""PSKM (propensity-score-stratified Kaplan-Meier, survival): register, gates, compare-all and Studio handling, and one
round trip through the R engine with the result schema checked. The engine's numbers are checked against psrwe in
engines/tests/testthat/test-pskm.R. docs/design/PSKM.md lists the decisions these tests pin."""
import copy
import json

import pytest

from dynborrow import EXAMPLES_DIR
from dynborrow.app import studio_support as S
from dynborrow.engine.runner import ExecutionRefused, run_plan
from dynborrow.plans import pscl_default_total_borrow
from dynborrow.provenance import dataset_hash
from dynborrow.register import MethodRegister
from dynborrow.screening import comparison_plan

DATASETS = EXAMPLES_DIR / "datasets"
REG = MethodRegister()


def _ds(name: str = "synthetic_pskm_v1") -> dict:
    return json.loads((DATASETS / f"{name}.json").read_text())


def _plan(ds: dict, params: dict, rules: list | None = None, t_star=None) -> dict:
    return {
        "schema_version": "0.1", "plan_id": "test-pskm",
        "request": {"text": "PSKM on the example", "received_at": "2026-12-20T00:00:00"},
        "dataset_ref": {"dataset_id": ds["dataset_id"], "data_hash": dataset_hash(ds, DATASETS)},
        "estimand": {"quantities": ["rmst_control", "rmst_treatment", "rmst_difference", "survival_control", "survival_treatment"],
                     "treatment_prior": {"dist": "gamma", "shape": 0.001, "rate": 0.001},
                     "control_vague_prior": {"dist": "gamma", "shape": 0.001, "rate": 0.001}, "clinical_margin": None, "t_star": t_star},
        "configurations": [
            {"config_id": "no_borrow", "method_id": "NO_BORROW", "role": "anchor_no_borrowing", "params": {"engine": "analytic"}, "label": "No borrowing"},
            {"config_id": "pskm", "method_id": "PSKM", "role": "primary", "params": params, "label": "PSKM"}],
        "decision_rules": rules if rules is not None else
        [{"name": "rmst_superiority", "quantity": "rmst_difference", "direction": "greater", "threshold": 0.0, "probability": 0.975}],
        "execution": {"seed": 20261220, "n_draws": 20000, "credible_level": 0.95},
        "status": "confirmed", "missing_specifications": [], "unsupported_requests": [],
        "agent": {"backend": "test", "model": "none", "prompt_version": "0"},
    }


def test_register_entry_pins_the_decisions():
    m = REG.get("PSKM")
    assert m.status == "ready" and m.endpoints == ["survival"]
    full = REG.validate_params("PSKM", {"total_borrow": 40, "tau": 12}, "survival")
    assert full == {"total_borrow": 40, "tau": 12, "n_strata": 5, "test_sides": "one_sided"}     # K = 5, one-sided default
    for missing in ({"total_borrow": 40}, {"tau": 12}):                                         # tau and A have no default
        with pytest.raises(Exception, match="required property"):
            REG.validate_params("PSKM", missing, "survival")
    with pytest.raises(Exception):
        REG.validate_params("PSKM", {"total_borrow": 40, "tau": 12, "test_sides": "both"}, "survival")


def test_compatibility_needs_covariates_and_participant_level_external_studies():
    ok = next(r for r in REG.compatibility(_ds()) if r["method_id"] == "PSKM")
    assert ok["compatible"], ok["reasons"]
    old = next(r for r in REG.compatibility(_ds("synthetic_survival_v1")) if r["method_id"] == "PSKM")
    assert not old["compatible"]
    assert any("covariates" in x for x in old["reasons"]) and any("interval summaries only: H2, H3" in x for x in old["reasons"])
    binary = next(r for r in REG.compatibility(_ds("synthetic_pscl_balanced_v1")) if r["method_id"] == "PSKM")
    assert not binary["compatible"]


def test_starting_A_is_80_percent_of_current_controls_capped_at_the_external_controls():
    ds = _ds()
    assert pscl_default_total_borrow(ds) == 64                        # 0.8 x 80 current controls, 300 external
    few = copy.deepcopy(ds); few["historical"][0]["n"] = 30
    assert pscl_default_total_borrow(few) == 30


def test_compare_all_waits_for_tau_and_prefills_A():
    ds = _ds()
    plan = comparison_plan(ds, REG, DATASETS)
    assert "PSKM" not in {c["method_id"] for c in plan["configurations"]}
    assert any(q.startswith("PSKM is available but not included") and "tau" in q and "no default" in q for q in plan["review_questions"])
    plan = comparison_plan(ds, REG, DATASETS, overrides={"PSKM": {"tau": 12}})
    c = next(c for c in plan["configurations"] if c["method_id"] == "PSKM")
    assert c["params"] == {"total_borrow": 64, "tau": 12}
    assert any(q.startswith("PSKM: number of external patients") and "64" in q for q in plan["review_questions"])
    plan = comparison_plan(ds, REG, DATASETS, overrides={"PSKM": {"tau": 12, "total_borrow": 30}})
    c = next(c for c in plan["configurations"] if c["method_id"] == "PSKM")
    assert c["params"]["total_borrow"] == 30 and not any(q.startswith("PSKM: number") for q in plan["review_questions"])
    plan = comparison_plan(ds, REG, DATASETS, overrides={"PSKM": {"tau": 40}})        # beyond follow-up: left out with the reason
    assert "PSKM" not in {c["method_id"] for c in plan["configurations"]}
    assert any("beyond the follow-up" in q for q in plan["review_questions"])
    assert plan["estimand"]["t_star"] is None


def test_compare_all_puts_every_method_at_PSKM_tau():
    plan = comparison_plan(_ds(), REG, DATASETS, overrides={"PSKM": {"tau": 12}})
    assert plan["estimand"]["t_star"] == 12.0                         # RMST and survival of every row at the same time point
    assert any(q.startswith("t* = 12: the time point you set for PSKM") for q in plan["review_questions"])
    ds = _ds(); ds["endpoint"]["time_breaks"] = [0, 3, 6, 9, 12, 18, 24]      # tau within follow-up, beyond the last break
    plan = comparison_plan(ds, REG, DATASETS, overrides={"PSKM": {"tau": 26}})
    assert "PSKM" not in {c["method_id"] for c in plan["configurations"]} and plan["estimand"]["t_star"] is None
    assert any(q.startswith("PSKM is available but not included:") and "tau = 26 is beyond 24" in q for q in plan["review_questions"])
    from dynborrow.agent.tools import PlanningToolbox
    assert PlanningToolbox(ds, REG, dataset_dir=DATASETS).validate_plan(plan)["problems"] == []
    # given directly (agent, CLI), tau beyond the last break is refused, grid values too
    tb = PlanningToolbox(ds, REG, dataset_dir=DATASETS)
    assert any("PSKM tau = 26 is beyond 24" in p for p in tb.validate_plan(_plan(ds, {"total_borrow": 64, "tau": 26}))["problems"])
    g = dict(_plan(ds, {"total_borrow": 64, "tau": 12}, t_star=12), sensitivity=[{"base_config_id": "pskm", "param": "tau", "values": [26]}])
    assert any("pskm (grid): PSKM tau = 26 is beyond 24" in p for p in tb.validate_plan(g)["problems"])


def test_ps_histogram_without_stratum_boundaries():
    from dynborrow.app.views import ps_hist_fig
    diag = {"ps_histogram": {"breaks": [0, 0.5, 1], "current_control": [1, 2], "external_trimmed": [3, 0]},
            "strata": [{"stratum": 1, "n_external": 1}]}
    assert len(ps_hist_fig(diag).data) == 2


def test_every_entry_compares_PSKM_at_the_plan_t_star(tmp_path):
    """tau and t* must agree: drafting sets t* = tau; a plan given to the runner with another t* (set or default), or a
    tau grid, is refused before anything runs."""
    ds = _ds()
    with pytest.raises(ExecutionRefused, match=r"PSKM tau = 12 differs from the plan's t\* = 27.6378\d* \(default\)"):
        run_plan(_plan(ds, {"total_borrow": 64, "tau": 12}), ds, REG, out_root=tmp_path, dataset_dir=DATASETS)
    with pytest.raises(ExecutionRefused, match=r"differs from the plan's t\* = 18 \(estimand.t_star\)"):
        run_plan(_plan(ds, {"total_borrow": 64, "tau": 12}, t_star=18), ds, REG, out_root=tmp_path, dataset_dir=DATASETS)
    grid = dict(_plan(ds, {"total_borrow": 64, "tau": 12}, t_star=12), sensitivity=[{"base_config_id": "pskm", "param": "tau", "values": [6]}])
    with pytest.raises(ExecutionRefused, match=r"PSKM time points differ \(12, 6\)"):
        run_plan(grid, ds, REG, out_root=tmp_path, dataset_dir=DATASETS)
    from dynborrow.agent.tools import PlanningToolbox
    v = PlanningToolbox(ds, REG, dataset_dir=DATASETS).validate_plan(_plan(ds, {"total_borrow": 64, "tau": 12}))
    assert v["ok"], v["problems"]
    assert v["normalised_plan"]["estimand"]["t_star"] == 12.0                    # the draft is aligned
    for bad in ("not-set", [12]):                                                  # malformed tau: a problem, not an exception
        v = PlanningToolbox(ds, REG, dataset_dir=DATASETS).validate_plan(_plan(ds, {"total_borrow": 64, "tau": bad}))
        assert not v["ok"] and any("tau" in p for p in v["problems"])
    odd = _plan(ds, {"total_borrow": 64, "tau": 12}); odd["configurations"][0]["params"] = [1]   # malformed container
    assert not PlanningToolbox(ds, REG, dataset_dir=DATASETS).validate_plan(odd)["ok"]
    nt = _plan(ds, {"total_borrow": 64, "tau": 13.164399999}, t_star=13.1644)
    with pytest.raises(ExecutionRefused, match=r"tau = 13.164399999 differs from the plan's t\* = 13.1644 "):
        run_plan(nt, ds, REG, out_root=tmp_path, dataset_dir=DATASETS)
    near = dict(_plan(ds, {"total_borrow": 64, "tau": 13.1644}, t_star=13.1644),
                sensitivity=[{"base_config_id": "pskm", "param": "tau", "values": [13.164399999]}])
    with pytest.raises(ExecutionRefused, match=r"time points differ \(13.1644, 13.164399999\)"):                       # nearly equal is not equal at an event time
        run_plan(near, ds, REG, out_root=tmp_path, dataset_dir=DATASETS)


def test_unmeasured_overlap_is_not_a_pass():
    from dynborrow.app import studio_results as SR
    res = {"config_id": "pskm", "method_id": "PSKM", "status": "ok",
           "borrowing": {"ps_diagnostics": {"overlap_measured": False, "trimming": {"n_external": 1, "n_trimmed": 0},
                                            "strata": [{"stratum": 1, "n_external": 1}], "thresholds": {"min_external_per_stratum": 10}}}}
    rows = [{"config_id": "pskm", "method_id": "PSKM", "status": "ok", "uses_covariates": True}]
    out = SR.run_checks(None, None, rows, [res], REG)
    ov = next(c for c in out["checks"] if c["key"] == "overlap")
    assert ov["status"] != "Pass" and "no overlap could be measured" in " ".join(ov.get("items", [])) + ov.get("line", "")


def test_covariates_cannot_be_record_columns():
    ds = _ds(); ds["participant_level"]["columns"]["covariates"] = ["age_std", "time"]
    row = next(r for r in REG.compatibility(ds) if r["method_id"] == "PSKM")
    assert not row["compatible"] and any("covariate time is also a record column" in x for x in row["reasons"])


def test_outcome_check_and_confirmation_follow_the_plan():
    ds = _ds()
    default, at12 = S.outcome_check(ds), S.outcome_check(ds, t_star=12)
    assert "RMST up to 27.6" in default["tiles"][0]["sub"] and "RMST up to 12" in at12["tiles"][0]["sub"]
    assert default["headline"] != at12["headline"]
    w = S.ps_fit_words(["NO_BORROW", "PSKM", "PS_SAM"])
    assert "PSKM: trial membership (both current arms vs the external controls)" in w and "PS-SAM: current controls vs external controls" in w
    assert S.ps_fit_words(["NO_BORROW", "SAM"]) is None


def test_tau_hint_never_shows_a_value_above_the_follow_up():
    for x in (27.6378, 123.45678, 0.000012345, 5.0, 99999.99):
        assert float(S.floor_text(x)) <= x and float(S.floor_text(x)) > 0
    assert S.floor_text(123.45678) == "123.456" and S.floor_text(27.6378) == "27.6378"
    assert S.floor_text(1.13) == "1.13" and float(S.floor_text(13.107299999999999)) <= 13.107299999999999


def test_tau_limit_is_the_follow_up_and_the_last_time_break():
    ds = _ds(); ds["endpoint"]["time_breaks"] = [0, 3, 6, 9, 12, 18, 24]
    assert "at most 24:" in S.value_hint("PSKM", "tau", ds)
    assert "at most 24" in S.check_value("PSKM", "tau", 26, REG, "survival", dataset=ds)
    assert S.check_value("PSKM", "tau", 24, REG, "survival", dataset=ds) is None


def test_no_grid_on_PSKM_tau_in_a_comparison():
    plan = comparison_plan(_ds(), REG, DATASETS, overrides={"PSKM": {"tau": 12}}, grids={"PSKM": {"param": "tau", "values": [6, 26]}})
    assert [c["params"]["tau"] for c in plan["configurations"] if c["method_id"] == "PSKM"] == [12]
    assert not any(g["base_config_id"].startswith("pskm") for g in plan.get("sensitivity", []))
    assert any(q.startswith("PSKM: no grid on tau") for q in plan["review_questions"])
    with pytest.raises(ValueError, match="grid for PSKM must be"):                     # a malformed grid keeps the usual error
        comparison_plan(_ds(), REG, DATASETS, overrides={"PSKM": {"tau": 12}}, grids={"PSKM": [6, 12]})
    plan = comparison_plan(_ds(), REG, DATASETS, overrides={"PSKM": {"tau": 12}}, grids=True)          # the default grid is on A
    g = next(g for g in plan["sensitivity"] if g["base_config_id"] == "pskm")
    assert g["param"] == "total_borrow" and g["values"] == [32, 96]


def test_studio_lists_PSKM_with_an_empty_required_tau_field():
    ds = _ds()
    assert "PSKM" in S.required_methods(ds, REG)
    vals, src = S.initial_values(comparison_plan(ds, REG, DATASETS), ds)
    assert vals["PSKM"] == {"tau": None} and src["PSKM"] == "required"
    assert "estimand" in S.value_source_note("required", "PSKM", "survival")
    assert "months" in S.value_hint("PSKM", "tau", ds) and "at most 27.6378:" in S.value_hint("PSKM", "tau", ds)
    assert S.check_value("PSKM", "tau", 12, REG, "survival") is None              # A is the plan's, not this field's
    assert "less than or equal to the minimum" in S.check_value("PSKM", "tau", 0, REG, "survival")
    assert S.check_value("PSKM", "tau", None, REG, "survival") == "Enter a value."
    assert "PSKM" in S.starting_set(["SURV_EXNEX", "PSKM"], ds, "adjust") and "PSKM" not in S.starting_set(["SURV_EXNEX", "PSKM"], ds, "ignore")


def test_gate_refuses_PSKM_without_what_it_needs(tmp_path):
    ds = _ds()
    with pytest.raises(ExecutionRefused, match="tau = 40"):
        run_plan(_plan(ds, {"total_borrow": 64, "tau": 40}), ds, REG, out_root=tmp_path, dataset_dir=DATASETS)
    assert any("beyond the follow-up" in x for x in __import__("dynborrow.survival", fromlist=["x"]).survival_param_issues(
        "PSKM", {"total_borrow": 64, "tau": 40}, ds))
    with pytest.raises(Exception, match="required property"):
        run_plan(_plan(ds, {"total_borrow": 64}), ds, REG, out_root=tmp_path, dataset_dir=DATASETS)
    no_n = copy.deepcopy(ds); del no_n["historical"][0]["n"]
    row = next(r for r in REG.compatibility(no_n) if r["method_id"] == "PSKM")
    assert not row["compatible"] and any("number of patients (n)" in x for x in row["reasons"])


@pytest.mark.parametrize("sides", ["one_sided", "two_sided"])
def test_round_trip_and_verdict(sides, tmp_path):
    ds = _ds()
    rules = [{"name": "rmst_superiority", "quantity": "rmst_difference", "direction": "greater", "threshold": 0.0, "probability": 0.975},
             {"name": "hazard_reduction", "quantity": "log_hr", "direction": "less", "threshold": 0.0}]
    rec = run_plan(_plan(ds, {"total_borrow": 64, "tau": 12, "test_sides": sides}, rules, t_star=12), ds, REG, out_root=tmp_path, dataset_dir=DATASETS)
    by = {r["config_id"]: r for r in rec.results}
    assert all(r["status"] == "ok" for r in rec.results), [r.get("error") for r in rec.results]
    r = by["pskm"]
    for q in ("rmst_control", "rmst_treatment", "rmst_difference", "survival_control", "survival_treatment", "survival_difference"):
        assert r["estimates"][q]["interval"]["type"] == "jackknife_confidence" and r["estimates"][q]["basis"] == "ps_stratified_km"
    tests = {t["statistic"]: t for t in r["survival"]["tests"]}
    assert set(tests) == {"rmst_difference", "survival_difference", "logrank"}
    want = ("one-sided", 0.025) if sides == "one_sided" else ("two-sided", 0.05)
    assert all((t["sides"], t["alpha"]) == want for t in tests.values())
    assert r["survival"]["t_star"] == 12 and r["survival"]["log_hr"]["computed"] is False
    assert r["borrowing"]["weight"] == pytest.approx({**r["borrowing"]["weight"], "value": 64.0})
    assert [d["quantity"] for d in r["frequentist_decisions"]] == ["rmst_difference"]
    rows = [{"config_id": c, "method_id": by[c]["method_id"], "status": "ok", "decision_probability": None} for c in ("pskm",)]
    v = S.verdicts(rows, rec.results, _plan(ds, {}, rules))[0]
    z = tests["rmst_difference"]["z"]
    assert v["kind"] == "p_value" and v["meets"] == (z > 1.959963984540054)     # same threshold for benefit either way
    assert v["sides"] == want[0] and v["level"] == pytest.approx(want[1])
    assert S.p_words(v).startswith(want[0] + " p ")
    line = S.survival_tests_line(r)
    assert line.startswith("At τ = 12, jackknife SE: RMST difference") and "survival difference" in line and "log-rank O − E" in line
    assert S.survival_tests_line(by["no_borrow"]) is None


def test_verdict_uses_the_engine_test_of_the_same_rule():
    """A report-only rule on the same quantity must not lend its p-value to the decision rule."""
    res = {"config_id": "pskm", "method_id": "PSKM", "status": "ok", "estimates": {"rmst_difference": {"estimate": 1.2, "se": 0.5}},
           "frequentist_decisions": [
               {"name": "any_gain", "quantity": "rmst_difference", "direction": "greater", "threshold": 0.0, "p_value": 0.008,
                "statistic": 2.4, "sides": "two-sided"},
               {"name": "margin", "quantity": "rmst_difference", "direction": "greater", "threshold": 1.0, "p_value": 0.689,
                "statistic": 0.4, "sides": "two-sided"}]}
    report = {"name": "any_gain", "quantity": "rmst_difference", "direction": "greater", "threshold": 0.0}
    decide = {"name": "margin", "quantity": "rmst_difference", "direction": "greater", "threshold": 1.0, "probability": 0.975}
    assert S.frequentist_p(res, decide)[0] == 0.689 and S.frequentist_p(res, report)[0] == 0.008
    rows = [{"config_id": "pskm", "method_id": "PSKM", "status": "ok", "decision_probability": None}]
    v = S.verdicts(rows, [res], {"decision_rules": [report, decide]})[0]
    assert v["value"] == 0.689 and v["meets"] is False and v["sides"] == "two-sided"
    same_name = {**res, "frequentist_decisions": [{**res["frequentist_decisions"][0], "name": "benefit", "quantity": "survival_control"},
                                                  {**res["frequentist_decisions"][1], "name": "benefit"}]}
    assert S.frequentist_p(same_name, {**decide, "name": "benefit"})[0] == 0.689      # a repeated name does not pick the wrong test


def test_schema_tells_a_computed_test_from_an_untested_one():
    import jsonschema
    from dynborrow.schemas import load_schema
    item = load_schema("result")
    def tests_item(o):
        if isinstance(o, dict):
            if "tests" in o.get("properties", {}):
                return o["properties"]["tests"]["items"]
            for v in o.values():
                r = tests_item(v)
                if r: return r
    sch = tests_item(item)
    base = {"statistic": "logrank", "estimate": 0.0, "se": 0.0, "sides": "one-sided", "alpha": 0.025}
    jsonschema.validate({**base, "rejects": False, "note": "not tested"}, sch)
    jsonschema.validate({**base, "se": 1.0, "z": 2.5, "p_value": 0.006, "rejects": True}, sch)
    for bad in ({**base, "se": 1.0, "rejects": True}, {**base, "rejects": True, "note": "not tested"},
                {**base, "z": 0.0, "p_value": 0.5, "rejects": False, "note": "x"}):
        with pytest.raises(jsonschema.ValidationError):
            jsonschema.validate(bad, sch)


def test_time_points_shown_as_entered():
    from dynborrow.app import studio_results as SR
    assert SR.primary_label("PSKM", {"tau": 13.164399999, "total_borrow": 64}).startswith("PSKM (τ 13.164399999")
    assert S.time_text(12.0) == "12" and S.time_text(13.164399999) == "13.164399999"
    line = S.survival_tests_line({"survival": {"t_star": 13.164399999, "tests": [
        {"statistic": "rmst_difference", "estimate": 0.3, "se": 0.4, "sides": "one_sided", "alpha": 0.025, "rejects": False, "z": 0.75, "p_value": 0.23}]}})
    assert "τ = 13.164399999" in line


def test_agent_gets_the_example_total_borrow_without_computing_it():
    from dynborrow.agent.tools import PlanningToolbox
    from dynborrow.plans import pscl_default_total_borrow
    ds = _ds(); a = pscl_default_total_borrow(ds)
    rows = PlanningToolbox(ds, REG, dataset_dir=DATASETS).list_methods()["executable_and_compatible"]
    assert next(r for r in rows if r["method_id"] == "PSKM")["example_values"] == {"total_borrow": a}
    q = next(q for q in comparison_plan(ds, REG, DATASETS)["review_questions"] if q.startswith("PSKM is available but not included"))
    assert f"use total_borrow = {a} (the platform's example for these data)" in q
    q = next(q for q in comparison_plan(ds, REG, DATASETS, overrides={"PSKM": {"total_borrow": 30}})["review_questions"]
             if q.startswith("PSKM is available but not included"))
    assert "total_borrow" not in q                               # the analyst's own A: no example offered
