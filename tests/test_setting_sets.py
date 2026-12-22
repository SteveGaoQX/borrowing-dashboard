"""Several settings changed together ("try several settings" on a Studio method page): the plan's `sets` form of a
sensitivity entry, its expansion and table rows, compare-all's `sets` grids, and the Studio helpers that build them."""
import json

import pytest

from dynborrow import EXAMPLES_DIR
from dynborrow.app import studio_support as S
from dynborrow.engine.runner import expand_configurations, sensitivity_changes, sensitivity_name
from dynborrow.param_guide import parameter_guide
from dynborrow.register import MethodRegister
from dynborrow.schemas import SchemaError, check_plan
from dynborrow.screening import comparison_plan, comparison_table

R = MethodRegister()
DATA = EXAMPLES_DIR / "datasets"


def _ds(name):
    return json.loads((DATA / f"{name}.json").read_text())


def _guided(mid):
    return list(R.get(mid).param_guide)


SAM_SETS = [{"delta": 0.05, "prior_odds": 0.3}, {"delta": 0.2, "prior_odds": 0.3}]


def _sam_plan(sets=SAM_SETS):
    ds = _ds("demo1_borrowing_helps")
    return ds, comparison_plan(ds, dataset_dir=DATA, exclude=["PP_FIXED", "NPP", "RMAP", "COMMENSURATE", "DISCOUNT_PRIOR", "TEST_THEN_POOL"],
                               overrides={"SAM": {"delta": 0.1}},
                               grids={**{m: None for m in ("PP_FIXED", "RMAP", "TEST_THEN_POOL", "PSCL", "PS_SAM", "SURV_EXNEX")},
                                      "SAM": {"sets": sets}})


def test_sets_expand_into_one_configuration_each():
    ds, plan = _sam_plan()
    check_plan(plan)
    sens = [s for s in plan["sensitivity"] if s["base_config_id"] == "sam"]
    assert sens == [{"base_config_id": "sam", "sets": SAM_SETS}]
    assert sensitivity_changes(sens[0]) == SAM_SETS and sensitivity_name(sens[0]) == "delta, prior_odds"
    extra = [c for c in expand_configurations(plan) if c["role"] == "sensitivity"]
    assert [c["params"]["delta"] for c in extra] == [0.05, 0.2] and all(c["params"]["prior_odds"] == 0.3 for c in extra)
    assert len({c["config_id"] for c in extra}) == 2 and all(c["config_id"].startswith("sam__set") for c in extra)
    assert all("delta = " in c["label"] and "prior_odds = 0.3" in c["label"] for c in extra)
    assert any("also run with 2 other sets" in q for q in plan["review_questions"])
    # the one-parameter form still expands as before
    one = {"configurations": plan["configurations"], "sensitivity": [{"base_config_id": "sam", "param": "delta", "values": [0.3]}]}
    assert [c["config_id"] for c in expand_configurations(one)][-1] == "sam__delta_0p3"


def test_sets_schema_forms():
    _, plan = _sam_plan()
    both = json.loads(json.dumps(plan)); both["sensitivity"][0]["param"] = "delta"
    with pytest.raises(SchemaError):
        check_plan(both)
    empty = json.loads(json.dumps(plan)); empty["sensitivity"][0]["sets"] = [{}]
    with pytest.raises(SchemaError):
        check_plan(empty)
    twice = json.loads(json.dumps(plan)); twice["sensitivity"][0]["sets"] = [SAM_SETS[0], dict(SAM_SETS[0])]
    with pytest.raises(SchemaError, match="listed twice"):
        check_plan(twice)


def test_sets_that_change_nothing_or_are_refused_are_left_out():
    ds, plan = _sam_plan([{"delta": 0.1}, {"delta": 0.05, "prior_odds": 0.3}, {"delta": 0.05, "prior_odds": 0.3}, {"delta": -1}])
    sens = next(s for s in plan["sensitivity"] if s["base_config_id"] == "sam")
    assert sens["sets"] == [{"delta": 0.05, "prior_odds": 0.3}]
    assert any(q.startswith("SAM: settings delta = -1 left out") for q in plan["review_questions"])
    with pytest.raises(ValueError):
        comparison_plan(ds, dataset_dir=DATA, grids={"SAM": {"sets": [{}]}})


def test_table_rows_carry_each_sets_values():
    ds, plan = _sam_plan()
    results = [{"config_id": c["config_id"], "method_id": c["method_id"], "status": "failed"} for c in expand_configurations(plan)]
    rows = [r for r in comparison_table(results, plan, ds, R) if r["method_id"] == "SAM"]
    assert [r["base_config_id"] for r in rows] == [None, "sam", "sam"]
    assert rows[0]["grid_settings"] == {"delta": 0.1, "prior_odds": None}
    assert [r["grid_settings"] for r in rows[1:]] == SAM_SETS
    guide = next(e for e in parameter_guide(plan, ds, R) if e["method_id"] == "SAM")
    grid = {r["param"]: r["grid"] for r in guide["rows"]}
    assert grid["delta"] == [0.05, 0.2] and grid["prior_odds"] == [0.3]


def test_axis_options_follow_the_settings_in_force():
    keys = [o["key"] for o in S.axis_options("SAM", {"delta": 0.1}, R, "binary", _guided("SAM"))]
    assert S.axis_key("delta", []) in keys and S.axis_key("prior_odds", []) in keys
    assert not any(k.startswith("tau_prior") for k in keys)             # MAP settings only with the map prior
    keys = [o["key"] for o in S.axis_options("SAM", {"informative_prior": "map"}, R, "binary", _guided("SAM"))]
    assert any(k.startswith("tau_prior") for k in keys)
    # SAM 2.0, with the dataset: the MAP settings are in force by default with several studies, never with one
    several, one = _ds("synthetic_concordant_v1"), _ds("synthetic_pscl_balanced_v1")
    tau = lambda p, d: any(o["key"].startswith("tau_prior") for o in S.axis_options("SAM", p, R, "binary", _guided("SAM"), d))
    assert tau({"delta": 0.1}, several) and not tau({"delta": 0.1, "informative_prior": "pooled_beta"}, several)
    assert not tau({"delta": 0.1, "informative_prior": "map"}, one)
    assert S.setting_in_force("SAM", "n_components", {}, R, "binary", several)
    # the engine's MAP defaults count as the method's own settings; a MAP setting next to the pooled prior is left out
    ax = {o["param"]: o for o in S.axis_options("SAM", {"delta": 0.1}, R, "binary", _guided("SAM"), several)}
    nc = S.setting_sets("SAM", {"delta": 0.1}, [{"key": ax["n_components"]["key"], "raw": "4, 3"}], R, "binary", _guided("SAM"), several)
    assert nc["same"] == 1 and nc["sets"] == [{"n_components": 3}]
    both = S.setting_sets("SAM", {"delta": 0.1}, [{"key": ax["informative_prior"]["key"], "raw": "map, pooled_beta"},
                                                 {"key": ax["n_components"]["key"], "raw": "2, 3"}], R, "binary", _guided("SAM"), several)
    assert all(s.get("informative_prior") != "pooled_beta" for s in both["sets"]) and any("not used" in p for p in both["left_out"])
    assert both["problems"] == [] and len(both["sets"]) == 2                  # left-out combinations do not block the others
    same = S.setting_sets("SAM", {"delta": 0.1}, [{"key": ax["informative_prior"]["key"], "raw": "map"},
                                                 {"key": ax["n_components"]["key"], "raw": "4"}], R, "binary", _guided("SAM"), several)
    assert same["same"] == 1 and same["sets"] == []
    rmap = {o["key"]: o for o in S.axis_options("RMAP", {}, R, "binary", _guided("RMAP"))}
    assert rmap['tau_prior|["scale"]']["label"].endswith(": scale")
    assert not any(k.startswith("engine") for k in rmap)


def test_axis_values_are_checked_against_the_range():
    field = {"kind": "number", "min": 0, "max": 1, "min_open": False, "max_open": False}
    assert S.parse_axis_values(field, "0.1, 0.5;0.9 0.5") == ([0.1, 0.5, 0.9], None)
    assert S.parse_axis_values(field, "0.1, 1.5")[1] == "1.5: Enter a number at most 1."
    assert S.parse_axis_values(field, "0.1, x")[1] == "'x' is not a number."
    assert S.parse_axis_values(field, "")[1] == "Enter at least one value."
    assert S.parse_axis_values(field, "nan")[1] == "'nan' is not a number."
    assert "At most" in S.parse_axis_values(field, "0.1 0.2 0.3 0.4 0.5 0.6")[1]
    assert S.parse_axis_values({"kind": "integer", "min": 1, "max": None}, "2, 3")[0] == [2, 3]
    assert S.parse_axis_values({"kind": "integer", "min": 1, "max": None}, "2.5")[1] == "2.5: Enter a whole number."
    choice = {"kind": "choice", "options": ["pooled_beta", "map"]}
    assert S.parse_axis_values(choice, "MAP, pooled_beta")[0] == ["map", "pooled_beta"]
    assert "not one of" in S.parse_axis_values(choice, "mixture")[1]
    assert S.parse_axis_values({"kind": "yesno"}, "yes no")[0] == [True, False]


def test_setting_sets_are_every_combination():
    axes = [{"key": S.axis_key("delta", []), "raw": "0.05, 0.1, 0.2"}, {"key": S.axis_key("prior_odds", []), "raw": "0.3, 0.5"}]
    t = S.setting_sets("SAM", {"delta": 0.1}, axes, R, "binary", _guided("SAM"))
    assert len(t["sets"]) == 6 and not t["problems"]
    assert {"delta": 0.1, "prior_odds": 0.3} in t["sets"]
    # a combination equal to the method's own settings runs once, as the method's own
    t = S.setting_sets("SAM", {"delta": 0.1}, axes[:1], R, "binary", _guided("SAM"))
    assert t["sets"] == [{"delta": 0.05}, {"delta": 0.2}] and t["same"] == 1
    # a setting inside a prior keeps the prior's other numbers
    # (the register's binary default is HalfNormal(1), so two other scales)
    t = S.setting_sets("RMAP", {}, [{"key": 'tau_prior|["scale"]', "raw": "0.25, 2"}], R, "binary", _guided("RMAP"))
    assert t["sets"] == [{"tau_prior": {"dist": "HalfNormal", "scale": 0.25}}, {"tau_prior": {"dist": "HalfNormal", "scale": 2.0}}]
    t = S.setting_sets("RMAP", {}, [{"key": 'tau_prior|["scale"]', "raw": "0.25, 1"}], R, "binary", _guided("RMAP"))
    assert t["sets"] == [{"tau_prior": {"dist": "HalfNormal", "scale": 0.25}}] and t["same"] == 1
    # the same setting twice, a value out of range, too many combinations
    assert S.setting_sets("SAM", {}, [axes[0], axes[0]], R, "binary", _guided("SAM"))["problems"] == ["Choose two different settings."]
    bad = S.setting_sets("SAM", {}, [{"key": S.axis_key("delta", []), "raw": "-1"}], R, "binary", _guided("SAM"))
    assert bad["sets"] == [] and bad["axes"][0]["problem"]
    many = S.setting_sets("SAM", {}, [{"key": S.axis_key("delta", []), "raw": "0.01 0.02 0.03 0.04 0.06"},
                                      {"key": S.axis_key("prior_odds", []), "raw": "0.2 0.3 0.4"}], R, "binary", _guided("SAM"))
    assert many["sets"] == [] and "at most 12" in many["problems"][0]


def test_setting_sets_reject_ranges_and_register_refusals():
    lower = 'trim|[0]'
    own = {"delta": 0.1, "trim": [0.1, 0.9]}
    assert lower in [o["key"] for o in S.axis_options("PS_SAM", own, R, "binary", _guided("PS_SAM"))]
    t = S.setting_sets("PS_SAM", own, [{"key": lower, "raw": "0.05, 0.95"}], R, "binary", _guided("PS_SAM"))
    assert t["sets"] == [{"trim": [0.05, 0.9]}]
    assert t["problems"] == ["PS trim: lower 0.95: The lower end must be below the upper end."]
    # the register's own refusal of the whole set (PS-SAM needs its margin) is named, not run
    t = S.setting_sets("PS_SAM", {"trim": [0.1, 0.9]}, [{"key": lower, "raw": "0.05"}], R, "binary", _guided("PS_SAM"))
    assert t["sets"] == [] and "delta" in t["problems"][0]


def test_run_options_and_signature_carry_the_sets():
    sets = {"SAM": SAM_SETS, "RMAP": [{"robust_weight": 0.5}]}
    opts = S.run_options(["SAM", "RMAP", "PP_FIXED"], ["SAM"], {"SAM": {"delta": 0.1}}, 0.975, sets=sets)
    assert opts["grids"]["SAM"] == {"sets": SAM_SETS} and "RMAP" not in [m for m, g in opts["grids"].items() if g]
    assert all(opts["grids"][m] is None for m in ("PP_FIXED", "TEST_THEN_POOL"))     # no platform grids
    assert "grids" not in S.run_options(["SAM"], ["SAM"], {}, 0.975, sets={})
    a = S.run_signature(["SAM"], {}, 0.975, None, 0.025)
    assert a == S.run_signature(["SAM"], {}, 0.975, None, 0.025, {})
    assert a != S.run_signature(["SAM"], {}, 0.975, None, 0.025, {"SAM": SAM_SETS})
    assert S.show_axis_value(None) == "default" and S.show_axis_value(0.5) == "0.5" and S.show_axis_value(True) == "yes"


def test_checks_cover_the_analyses_at_other_settings():
    """A fit at other settings that did not converge fails the run's convergence check and is named with its settings."""
    from dynborrow.app import studio_results as SR

    def mcmc(cid, rhat):
        return {"config_id": cid, "method_id": "COMMENSURATE", "status": "ok", "warnings": [],
                "borrowing": {"conflict_diagnostics": {"max_rhat": rhat, "divergent_transitions": 0}},
                "estimates": {"p_control": {"basis": "mcmc"}}}
    rows = [{"config_id": "c", "method_id": "COMMENSURATE", "status": "ok"},
            {"config_id": "c__set1_x", "method_id": "COMMENSURATE", "status": "ok", "base_config_id": "c",
             "grid_settings": {"tau_prior": {"dist": "gamma", "shape": 1, "rate": 0.01}}}]
    out = SR.run_checks(None, None, rows, [mcmc("c", 1.001), mcmc("c__set1_x", 1.2)])
    conv = next(c for c in out["checks"] if c["key"] == "convergence")
    assert conv["status"] == "Fail" and "c__set1_x" in out["failed"] and "c" not in out["failed"]
    assert any("Commensurate" in i and "(" in i and "R-hat" in i for i in conv["items"])
    ok = SR.run_checks(None, None, rows, [mcmc("c", 1.001), mcmc("c__set1_x", 1.002)])
    assert next(c for c in ok["checks"] if c["key"] == "convergence")["line"] == "2 MCMC analyses within the R-hat limit."


def test_a_set_never_keeps_a_stale_value_in_its_label():
    ds = _ds("demo1_borrowing_helps")
    plan = comparison_plan(ds, dataset_dir=DATA, grids={**{m: None for m in ("RMAP", "SAM", "TEST_THEN_POOL", "PSCL", "PS_SAM", "SURV_EXNEX")},
                                                        "PP_FIXED": {"sets": [{"a0": 0.25}]}})
    pp = next(c for c in plan["configurations"] if c["method_id"] == "PP_FIXED")
    assert pp["config_id"] == "pp_fixed" and "0.5" not in pp["label"]
    extra = next(c for c in expand_configurations(plan) if c["role"] == "sensitivity" and c["method_id"] == "PP_FIXED")
    assert extra["label"].count("a0") == 1 and "a0 = 0.25" in extra["label"]


def test_benchmark_scoring_reads_a_one_parameter_set_as_its_grid():
    import importlib.util
    from dynborrow import REPO_ROOT
    spec = importlib.util.spec_from_file_location("bench_score", REPO_ROOT / "benchmark" / "score.py")
    mod = importlib.util.module_from_spec(spec); spec.loader.exec_module(mod)
    _, plan = _sam_plan([{"delta": 0.05}, {"delta": 0.2}])
    out = mod.score_plan(plan, {"sensitivity": [{"method_id": "SAM", "param": "delta", "values": [0.05, 0.2]}]})
    assert out["checks"]["sensitivity:delta"] is True
    _, joint = _sam_plan()                       # two parameters at once: not a one-parameter grid, scored as missing
    assert mod.score_plan(joint, {"sensitivity": [{"method_id": "SAM", "param": "delta", "values": [0.05, 0.2]}]})["checks"]["sensitivity:delta"] is False


def test_studio_fixes_2026_12_21():
    """PSKM's tau is one time point per comparison, so it is not offered as a 'try several' axis; the bootstrap notes
    follow n_boot; a sensitivity problem that names its values still counts as that configuration's problem."""
    ds = _ds("synthetic_pskm_v1")
    assert "tau" not in {a["param"] for a in S.axis_options("PSKM", {"tau": 12, "total_borrow": 64}, R, "survival", _guided("PSKM"))}
    assert "200 resamples" in S.plan_guide("TAN_TWO_STEP", ds, None, {"n_boot": 200})["note"]
    assert "200 full refits" in S.plan_guide("CWPP", ds, None, {"n_boot": 200})["note"]


def test_summary_data_offers_only_what_the_direct_calculation_reads():
    """demo 2 has summary data only: NPP and COMMENSURATE are computed directly, without covariates, and a treatment
    prior not centred at 0 is refused on the page, not first when the plan runs."""
    d, p = _ds("demo2_external_worse"), _ds("demo3_external_better")

    def names(mid, data):
        return {o["param"] for o in S.axis_options(mid, {}, R, "binary", _guided(mid), data)}
    assert names("NPP", d) == {"a0_prior"}
    assert not names("COMMENSURATE", d) & {"adjust", "covariate_prior_scale"} and "tau_prior" in names("COMMENSURATE", d)
    assert "adjust" in names("NPP", p) and {"adjust", "covariate_prior_scale"} <= names("COMMENSURATE", p)
    moved = {"trt_prior": {"mean": 1, "sd": 10}}
    assert "mean must be 0" in S.check_settings("COMMENSURATE", moved, R, "binary", d)
    assert S.check_settings("COMMENSURATE", moved, R, "binary", p) is None
    assert S.check_settings("NPP", {"a0_prior": {"dist": "beta", "a": 2, "b": 1}}, R, "binary", d) is None
