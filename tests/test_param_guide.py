"""Parameter guide: the register's param_guide texts, the allowed-range and value wording, and the rows built for a plan."""
import json

import pytest

from dynborrow import EXAMPLES_DIR
from dynborrow.engine.runner import run_plan
from dynborrow.param_guide import allowed_text, parameter_guide, show_value
from dynborrow.plans import example_plan
from dynborrow.provenance import plan_hash
from dynborrow.register import MethodRegister
from dynborrow.screening import comparison_plan

DATA = EXAMPLES_DIR / "datasets"
REG = MethodRegister()


def load(name):
    return json.loads((DATA / f"{name}.json").read_text())


def all_properties(method):
    props = dict((method.params_schema or {}).get("properties") or {})
    for schema in (method.raw.get("params_schema_by_endpoint") or {}).values():
        props.update(schema.get("properties") or {})
    return props


# ------------------------------------------------------------------------------------------- the register texts
def test_every_guide_text_belongs_to_a_real_parameter_and_every_required_one_has_a_text():
    with_guide = 0
    for method in REG.methods.values():
        guide, props = method.param_guide, all_properties(method)
        assert set(guide) <= set(props), (method.method_id, set(guide) - set(props))
        if method.status != "ready":
            continue
        with_guide += bool(guide)
        for endpoint in method.endpoints:
            required = (method.params_schema_for(endpoint) or {}).get("required") or []
            assert set(required) <= set(guide), (method.method_id, endpoint, set(required) - set(guide))
        for key, text in guide.items():
            assert text.endswith(".") and len(text) > 30 and '"' not in text, (method.method_id, key)
    assert with_guide == 23                      # every ready method (the anchors: engine, adjust, baseline_prior)


def test_only_numerical_settings_are_left_without_a_text():
    """The card files a parameter without guide text under numerical settings; anything that changes the model or the
    borrowing must have a text: a fixed tau, drop_external, fix_alpha, hyperpriors, and the engine choice, which for NPP
    with several historical studies is a different model (Codex review, 2026-11-18)."""
    numerical = {"mcmc", "grid_size", "p_hat_method", "number_mcmc", "stderr_method"}
    assert "different model" in REG.get("NPP").param_guide["engine"]
    for method in REG.methods.values():
        if method.status == "ready":
            assert set(all_properties(method)) - set(method.param_guide) <= numerical, method.method_id
    ds = load("synthetic_conflict_v1")
    for e in parameter_guide(comparison_plan(ds, dataset_dir=DATA), ds, REG):
        assert set(e["technical"]) <= numerical, e["method_id"]


def test_the_guide_is_not_part_of_what_the_planning_agent_reads():
    """get_method_doc is unchanged: the guide is for the dashboard, and the benchmark rounds stay comparable."""
    assert REG.get("SAM").param_guide and "param_guide" not in REG.get("SAM").doc()


# ------------------------------------------------------------------------------------------- wording
def test_values_and_allowed_ranges_read_like_statistics_not_json():
    assert show_value({"dist": "beta", "a": 1, "b": 1}) == "Beta(1, 1)"
    assert show_value({"b": 5, "dist": "beta", "a": 1}) == "Beta(1, 5)" and show_value({"sd": 10, "mean": 0}) == "N(0, 10)"   # by name, not by key order
    assert show_value({"rate": 2, "shape": 1, "dist": "gamma"}) == "Gamma(1, 2)"
    assert show_value({"dist": "beta", "a": 1}) == '{"a": 1, "dist": "beta"}'            # not a complete prior: shown as it is
    assert show_value({"dist": "HalfNormal", "scale": 0.5}) == "HalfNormal(0.5)"
    assert show_value({"dist": "gamma", "shape": 0.001, "rate": 0.001}) == "Gamma(0.001, 0.001)"
    assert show_value({"mean": 0, "sd": 10}) == "N(0, 10)" and show_value([0.1, 0.9]) == "[0.1, 0.9]" and show_value(True) == "true"
    assert show_value(0.5) == "0.5" and show_value(40) == "40" and show_value("pooled_beta") == "pooled_beta"
    props = lambda mid, ep: REG.get(mid).params_schema_for(ep)["properties"]
    assert allowed_text(props("PP_FIXED", "binary")["a0"]) == "number in [0, 1], or a list with one value each"
    assert allowed_text(props("SAM", "binary")["delta"]) == "number in (0, 1]" and allowed_text(props("SAM", "continuous")["delta"]) == "number > 0"
    assert allowed_text(props("NPP", "binary")["a0_prior"]) == "Beta(a, b) with a > 0, b > 0"
    assert allowed_text(props("RMAP", "binary")["tau_prior"]) == "HalfNormal(scale) with scale > 0"
    assert allowed_text(props("RMAP", "binary")["robust_mean"]) == "fixed at 0.5"
    assert allowed_text(props("RMAP", "binary")["n_components"]) == "whole number in [1, 4]"
    assert allowed_text(props("RMAP", "continuous")["beta_prior"]) == \
        "N(mean, sd) with mean: a number or historical_mean, sd: a number > 0 or unit_information or wide"
    assert allowed_text(props("PS_SAM", "binary")["trim"]) == "2 values, each a number in [0, 1]"
    assert "allocation" not in props("PSCL", "binary")
    assert allowed_text(props("PSCL", "binary")["total_borrow"]) == "number >= 0"
    assert allowed_text(props("COMMENSURATE", "binary")["tau_prior"]) == "Gamma(shape, rate) with shape > 0, rate > 0"


# ------------------------------------------------------------------------------------------- rows for a plan
def rows_of(guide):
    return {(e["method_id"], r["param"]): r for e in guide for r in e["rows"]}


def test_guide_of_a_gridded_compare_all_plan():
    ds = load("synthetic_pscl_imbalanced_v1")
    plan = comparison_plan(ds, dataset_dir=DATA, grids=True)
    guide = parameter_guide(plan, ds, REG)
    assert [e["method_id"] for e in guide] == [c["method_id"] for c in plan["configurations"] if c["method_id"] not in ("NO_BORROW", "FULL_POOL")]
    r = rows_of(guide)
    a0 = r[("PP_FIXED", "a0")]
    assert (a0["value"], a0["source"], a0["default"], a0["grid"], a0["needs_value"]) == ("0.5", "set in the plan", "required, no default", [0.25, 0.75], False)
    assert a0["effect"].startswith("Weight of the historical likelihood")
    w = r[("RMAP", "robust_weight")]
    assert (w["value"], w["source"], w["default"], w["allowed"], w["grid"]) == ("0.2", "set in the plan", "0.2", "number in [0, 1]", [0.1, 0.5])
    assert (r[("RMAP", "beta_prior_sd")]["value"], r[("RMAP", "beta_prior_sd")]["source"]) == ("2", "register default")
    assert r[("PSCL", "total_borrow")]["grid"] == [20, 60] and r[("TEST_THEN_POOL", "alpha_test")]["source"] == "register default"
    odds = r[("SAM", "prior_odds")]                                   # optional, no register default: the engine's rule applies
    assert (odds["value"], odds["source"], odds["default"]) == ("not set", "engine default", "engine default")
    by_method = {e["method_id"]: e for e in guide}
    assert by_method["NPP"]["technical"] == ["grid_size", "mcmc"] and by_method["TEST_THEN_POOL"]["technical"] == []
    assert r[("PP_FIXED", "engine")]["value"] == "hdbayes" and r[("PP_FIXED", "engine")]["allowed"] == "one of: hdbayes, analytic, BayesPPD"
    assert by_method["PP_FIXED"]["config_id"] == "pp_fixed"
    # the parameters this plan touches come first
    assert [x["param"] for x in by_method["RMAP"]["rows"]][:2] == ["tau_prior", "robust_weight"]
    assert [x["param"] for x in by_method["SAM"]["rows"]][:2] == ["delta", "informative_prior"]


def test_a_parameter_used_only_under_another_setting_is_listed_only_then():
    ds = load("synthetic_conflict_v1")
    plan = comparison_plan(ds, dataset_dir=DATA)
    # SAM 2.0: three historical studies, so the MAP prior is the default and its settings are in force
    r = rows_of(parameter_guide(plan, ds, REG))
    assert ("SAM", "tau_prior") in r and ("SAM", "beta_prior_sd") in r
    assert r[("SAM", "informative_prior")]["value"] == "map (two or more historical studies)"
    pooled = comparison_plan(ds, dataset_dir=DATA, overrides={"SAM": {"informative_prior": "pooled_beta"}})
    assert ("SAM", "tau_prior") not in rows_of(parameter_guide(pooled, ds, REG))
    one = load("synthetic_pscl_balanced_v1")                                            # one study: the study itself
    r1 = rows_of(parameter_guide(comparison_plan(one, dataset_dir=DATA), one, REG))
    assert ("SAM", "tau_prior") not in r1 and r1[("SAM", "informative_prior")]["value"] == "the historical study itself (one study)"
    asked_map = comparison_plan(one, dataset_dir=DATA, overrides={"SAM": {"informative_prior": "map"}})
    r2 = rows_of(parameter_guide(asked_map, one, REG))                                   # map with one study: the study itself
    assert ("SAM", "tau_prior") not in r2 and "the study itself is used" in r2[("SAM", "informative_prior")]["value"]


def test_continuous_ps_sam_delta_is_set_in_the_plan():
    ds = load("synthetic_pscl_continuous_imbalanced_v1")
    r = rows_of(parameter_guide(comparison_plan(ds, dataset_dir=DATA, overrides={"RMAP": {"beta_prior": {"mean": "historical_mean"}}}), ds, REG))
    delta = r[("PS_SAM", "delta")]   # PS_SAM 1.2: required, the plan's clinical margin (before: the engine's 0.2 x sd)
    assert (delta["value"], delta["source"], delta["default"]) == ("3.295", "set in the plan", "required, no default")
    assert r[("RMAP", "tau_prior")]["value"].endswith("not used: one historical study") and r[("RMAP", "robust_n")]["value"] == "1"
    assert ("RMAP", "beta_prior") in r and ("RMAP", "beta_prior_sd") not in r           # the continuous schema, not the binary one


@pytest.mark.parametrize("field", ["SAM.delta", "configurations[SAM].params.delta", "delta of the SAM prior"])
def test_a_method_held_back_for_a_missing_value_gets_its_guide(field, dataset):
    """The planning agent leaves the method out of the plan and asks; the guide then shows what the value means."""
    plan = example_plan(dataset, include_sensitivity=False)
    plan["configurations"] = [c for c in plan["configurations"] if c["method_id"] != "SAM"]
    plan["missing_specifications"] = [{"field": field, "question": "Which clinical margin should the SAM prior use?", "blocking": True}]
    guide = parameter_guide(plan, dataset, REG)
    sam = guide[-1]
    assert sam["method_id"] == "SAM" and sam["config_id"] is None
    delta = sam["rows"][0]
    assert (delta["param"], delta["value"], delta["source"], delta["needs_value"], delta["allowed"]) == ("delta", "—", "needs your value", True, "number in (0, 1]")
    assert "more decisive in both directions" in delta["effect"] and "prior_odds / (1 + prior_odds)" in delta["effect"]
    assert [e["method_id"] for e in guide].count("SAM") == 1
    assert not any(x["needs_value"] for e in guide[:-1] for x in e["rows"])


def test_every_value_a_plan_asks_for_is_marked_whatever_the_setting(dataset):
    """Several missing specifications for one method all count, and a value that is asked for is listed even when it is
    'used only when' another setting holds (Codex review, 2026-11-18)."""
    plan = example_plan(dataset, include_sensitivity=False)
    plan["configurations"] = [c for c in plan["configurations"] if c["method_id"] not in ("SAM", "RMAP")]
    plan["missing_specifications"] = [
        {"field": "RMAP.tau_prior", "question": "Which between-study SD prior should the robust MAP prior use?", "blocking": True},
        {"field": "RMAP.robust_weight", "question": "Which robust weight should RMAP use?", "blocking": True},
        {"field": "SAM.tau_prior", "question": "SAM with a MAP informative prior needs the between-study SD prior.", "blocking": True}]
    guide = {e["method_id"]: {x["param"]: x for x in e["rows"]} for e in parameter_guide(plan, dataset, REG)}
    assert guide["RMAP"]["tau_prior"]["needs_value"] and guide["RMAP"]["robust_weight"]["needs_value"]
    assert guide["RMAP"]["robust_weight"]["value"] == "—" and not guide["RMAP"]["n_components"]["needs_value"]
    assert guide["SAM"]["tau_prior"]["needs_value"] and guide["SAM"]["tau_prior"]["allowed"] == "HalfNormal(scale) with scale > 0"
    assert guide["SAM"]["delta"]["needs_value"]                       # required and the method is not in the plan
    # several historical studies: the MAP prior is SAM's default (1.5), so its intercept SD is in force, at its default
    assert guide["SAM"]["beta_prior_sd"]["source"] == "register default" and not guide["SAM"]["beta_prior_sd"]["needs_value"]
    # a method that is in the plan and has an open value: the value is marked there
    kept = example_plan(dataset, include_sensitivity=False)
    kept["missing_specifications"] = [{"field": "RMAP.beta_prior_sd", "question": "Which intercept prior SD for RMAP?", "blocking": False}]
    rmap = next(e for e in parameter_guide(kept, dataset, REG) if e["method_id"] == "RMAP")
    assert rmap["config_id"] == "rmap" and {x["param"]: x["needs_value"] for x in rmap["rows"]}["beta_prior_sd"]
    assert rmap["rows"][0]["param"] in ("robust_weight", "tau_prior", "beta_prior_sd")


def test_guide_handles_plans_without_methods_and_the_survival_endpoint(dataset):
    assert parameter_guide({"configurations": [{"config_id": "no_borrow", "method_id": "NO_BORROW", "params": {}}]}, dataset, REG) == []
    ds = load("synthetic_survival_v1")
    r = rows_of(parameter_guide(comparison_plan(ds, dataset_dir=DATA, grids=True), ds, REG))
    assert r[("SURV_EXNEX", "ex_probability")]["grid"] == [0.2, 0.8] and r[("SURV_EXNEX", "nex_sd")]["value"] == "1"
    assert r[("SURV_EXNEX", "nex_mean")]["value"] == "not set"


# ------------------------------------------------------------------------------------------- the texts against the engines
def test_the_stated_directions_hold_on_the_engines(tmp_path):
    """A guard for the sentences that say which way a parameter moves the borrowing (analytic engines, a few seconds).
    SAM's delta is the one that is not monotone: more borrowing when the data agree, less when they conflict."""
    pooled = {"informative_prior": "pooled_beta"}      # SAM's closed form (several studies take the MAP prior by default)
    grid = [("PP_FIXED", "a0", [0.25, 0.75], {"engine": "analytic"}),
            ("SAM", "delta", [0.075, 0.225, 0.005, {"delta": 0.005, "prior_odds": 0.1, **pooled}], pooled),
            ("SAM", "prior_odds", [0.1, 10], {"delta": 0.15, **pooled}),
            ("TEST_THEN_POOL", "alpha_test", [0.01, 0.3], {}), ("DISCOUNT_PRIOR", "weibull_scale", [0.07, 0.27], {})]
    weight = {}
    for name in ("synthetic_concordant_v1", "synthetic_conflict_v1"):
        ds = load(name)
        plan = example_plan(ds, include_sensitivity=False, dataset_dir=DATA)
        plan["configurations"] = [c for c in plan["configurations"] if c["method_id"] in ("NO_BORROW", "FULL_POOL")]
        for mid, param, values, fixed in grid:
            for i, v in enumerate(values):
                plan["configurations"].append({"config_id": f"{mid.lower()}__{param}_{i}", "method_id": mid, "role": "comparator",
                                               "params": v if isinstance(v, dict) else {**fixed, param: v}, "label": "check", "rationale": "check",
                                               **({"method_version": REG.get(mid).version} if mid == "TEST_THEN_POOL" else {})})
        plan["status"] = "confirmed"
        plan["confirmation"] = {"confirmed_by": "test", "confirmed_at": "2026-11-18T00:00:00", "plan_hash": plan_hash(plan)}
        rec = run_plan(plan, ds, REG, out_root=tmp_path, workers=4, dataset_dir=DATA)
        assert all(r["status"] == "ok" for r in rec.results), [r.get("error") for r in rec.results if r["status"] != "ok"]
        for r in rec.results:
            if "__" in r["config_id"]:
                weight[(name[10:-3], r["config_id"])] = r["borrowing"]["weight"]["value"]
    lo, hi = lambda ds, key: weight[(ds, key + "_0")], lambda ds, key: weight[(ds, key + "_1")]
    for ds in ("concordant", "conflict"):
        assert lo(ds, "pp_fixed__a0") < hi(ds, "pp_fixed__a0")                              # a larger a0 borrows more
        assert lo(ds, "sam__prior_odds") < hi(ds, "sam__prior_odds")                        # prior odds below 1 borrow less
        assert lo(ds, "test_then_pool__alpha_test") >= hi(ds, "test_then_pool__alpha_test")  # a larger level pools less often
        assert lo(ds, "discount_prior__weibull_scale") >= hi(ds, "discount_prior__weibull_scale")   # a larger scale borrows less
    assert lo("concordant", "sam__delta") < hi("concordant", "sam__delta")                  # data agree: a larger delta borrows more
    assert lo("conflict", "sam__delta") > hi("conflict", "sam__delta")                      # data conflict: a larger delta borrows less
    assert lo("conflict", "test_then_pool__alpha_test") == 1 and hi("conflict", "test_then_pool__alpha_test") == 0
    # a very small delta: the weight goes to prior_odds / (1 + prior_odds), 1/2 only at unit odds
    for ds in ("concordant", "conflict"):
        assert abs(weight[(ds, "sam__delta_2")] - 0.5) < 0.05 and abs(weight[(ds, "sam__delta_3")] - 0.1 / 1.1) < 0.02


def test_sam_map_defaults_are_named():
    """SAM 2.0 with several studies fits a MAP prior: the guide names the engine's tau prior and component defaults."""
    ds = load("synthetic_concordant_v1")
    r = rows_of(parameter_guide(comparison_plan(ds, dataset_dir=DATA), ds, REG))
    assert r[("SAM", "tau_prior")]["value"] == "HalfNormal(1) on the logit scale"
    assert r[("SAM", "n_components")]["value"] == "4"


def test_one_study_map_settings_are_marked_unused():
    """RMAP and SAM use one historical study directly: no heterogeneity prior and no mixture, whatever the default."""
    one = load("synthetic_pscl_balanced_v1")
    plan = comparison_plan(one, dataset_dir=DATA, overrides={"RMAP": {"tau_prior": {"dist": "HalfNormal", "scale": 0.5}}})
    r = rows_of(parameter_guide(plan, one, REG))
    assert r[("RMAP", "tau_prior")]["value"].endswith("not used: one historical study")
    assert r[("RMAP", "n_components")]["value"] == "4, not used: one historical study"


def test_one_study_unused_map_settings_keep_their_source_and_open_questions():
    """With one historical study, an unused MAP setting keeps its register / engine source, and one the plan asks for
    still needs a value (the runner blocks on it)."""
    one = load("synthetic_pscl_balanced_v1")
    plan = example_plan(one, include_sensitivity=False)
    plan["configurations"] = [c for c in plan["configurations"] if c["method_id"] != "RMAP"]
    r = rows_of(parameter_guide(comparison_plan(one, dataset_dir=DATA), one, REG))
    assert r[("RMAP", "n_components")]["source"] == "register default" and r[("RMAP", "n_components")]["value"] == "4, not used: one historical study"
    plan["missing_specifications"] = [{"field": "RMAP.tau_prior", "question": "Which between-study SD prior?", "blocking": True}]
    g = {e["method_id"]: {x["param"]: x for x in e["rows"]} for e in parameter_guide(plan, one, REG)}
    assert g["RMAP"]["tau_prior"]["needs_value"] and g["RMAP"]["tau_prior"]["value"] == "—; not used: one historical study"
