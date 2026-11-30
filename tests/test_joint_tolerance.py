"""benchmark/param_sensitivity/joint_summarize.py, tolerable drift and window rules: the widest symmetric window whose
two-sided same-drift paired rise over no borrowing stays within the budget, the worst-vs-worst check and its flag, the
whole-grid columns, the realistic-range table, several summaries read together, the window rules, and the real smoke
output (tests/fixtures/joint_pp_smoke_oc_summary.csv.gz: the pilot's code and collector, 2 replicates per cell)."""
import csv
import gzip
import importlib.util
import json
import math
import sys

import pytest

from dynborrow import REPO_ROOT

_spec = importlib.util.spec_from_file_location("ps_joint_tolerance", REPO_ROOT / "benchmark" / "param_sensitivity" / "joint_summarize.py")
J = importlib.util.module_from_spec(_spec)
sys.modules[_spec.name] = J
_spec.loader.exec_module(J)

D = (-10.0, -5.0, 0.0, 5.0, 10.0)
NB_NULL = {-10.0: 0.02, -5.0: 0.025, 0.0: 0.025, 5.0: 0.03, 10.0: 0.04}      # no borrowing's own type I varies with the drift
NB_POW = {-10.0: 0.40, -5.0: 0.35, 0.0: 0.30, 5.0: 0.25, 10.0: 0.20}


def _cells_rows(config, method, null, power, history="h1", n_control="20", params=None, se=0.01, diff_se=0.005):
    out = []
    for eff, rates, nb in (("0.0", null, NB_NULL), ("0.4", power, NB_POW)):
        for d in D:
            out.append({"history": history, "n_control": n_control, "design": "homog3", "experiment": "conditional", "config": config,
                        "method": method, "effect_sd": eff, "drift_scale": "pp", "drift_pp": str(d), "hist_shift_sd": str(d / 100 / 0.4583),
                        "rejection_rate": str(rates[d]), "rejection_rate_mc_se": str(se), "rejection_diff_vs_reference": str(rates[d] - nb[d]),
                        "rejection_diff_mc_se": str(diff_se), "reference_config": "no_borrow", "reps": "500", "attempted": "500",
                        "mean_borrowed_patients": "0", "borrowed_patients_mc_se": "0", "params": json.dumps(params or {})})
    return out


def _grid():
    """X: rises 4.5 points at -10 against a no-borrowing 2.0 there, so same-drift (A) and worst-vs-worst (B) disagree.
    Y: inflated on the history-better side only (+4 at +5), so the two-sided budget and the left-only rise disagree.
    Z: fails at drift 0. Q: SAM at prior odds 0.3, outside Steve's range, but the most powerful."""
    p = lambda b: {d: b + 0.05 for d in D} | {0.0: b}
    rows = _cells_rows("no_borrow", "NO_BORROW", NB_NULL, NB_POW)
    rows += _cells_rows("sam_d0.2sd_q1", "SAM", {-10.0: 0.065, -5.0: 0.045, 0.0: 0.03, 5.0: 0.035, 10.0: 0.04}, p(0.42))
    rows += _cells_rows("sam_d0.5sd_q1", "SAM", {-10.0: 0.02, -5.0: 0.025, 0.0: 0.025, 5.0: 0.07, 10.0: 0.04}, p(0.38))
    rows += _cells_rows("sam_d0.05sd_q3", "SAM", {d: 0.06 for d in D}, p(0.55))
    rows += _cells_rows("sam_d0.1sd_q0.3", "SAM", {d: 0.026 for d in D}, p(0.60))
    return rows


def _tol(rows=None, ranges=None, methods=None):
    return J.summarize_tolerance(rows or _grid(), "toy", "pp", list(D), ranges, methods)


def _row(tol, config, budget):
    return next(r for r in tol if r["config"] == config and r["budget"] == budget)


def test_tolerable_window_is_two_sided_same_drift_paired():
    tol, _ = _tol()
    x = _row(tol, "sam_d0.2sd_q1", 0.025)
    # A: rises 0.5 / 0.5 / 0 / 2.0 / 4.5 points at 0 / 5 / -5 / -10: holds to w = 5, fails at w = 10 (grid points, no interpolation)
    assert (x["tolerable_w"], x["first_failing_w"], x["holds_to_grid_edge"]) == (5.0, 10.0, False)
    assert x["tolerable_rise"] == pytest.approx(0.02) and x["tolerable_rise_drift"] == -5.0 and x["tolerable_rise_se"] == pytest.approx(0.005)
    assert x["failing_rise"] == pytest.approx(0.045) and x["failing_rise_drift"] == -10.0
    # B (check): worst minus worst, 6.5 - 4.0 = 2.5 points at w = 10, within +2.5: it would keep the whole grid, flagged
    assert x["check_b_tolerable_w"] == 10.0 and x["check_b_first_failing_w"] is None and x["b_picks_different_w"] is True
    assert x["check_b_value"] == pytest.approx(0.025) and x["check_b_value_se"] == pytest.approx(math.hypot(0.01, 0.01))
    assert (x["check_b_type1_worst"], x["check_b_type1_worst_drift"], x["check_b_nb_worst"], x["check_b_nb_worst_drift"]) == \
        (pytest.approx(0.065), -10.0, pytest.approx(0.04), 10.0)
    assert _row(tol, "sam_d0.2sd_q1", 0.01)["tolerable_w"] == 0.0 and _row(tol, "sam_d0.2sd_q1", 0.05)["holds_to_grid_edge"] is True
    # Y: inflated only when the history is better: +4 points at +5 fails the two-sided check at w = 5
    y = _row(tol, "sam_d0.5sd_q1", 0.025)
    assert (y["tolerable_w"], y["first_failing_w"], y["failing_rise_drift"]) == (0.0, 5.0, 5.0)
    z = _row(tol, "sam_d0.05sd_q3", 0.025)
    assert z["tolerable_w"] is None and z["first_failing_w"] == 0.0 and z["note"] == "fails at drift 0"
    nb = _row(tol, "no_borrow", 0.01)
    assert nb["tolerable_w"] == 10.0 and nb["holds_to_grid_edge"] and nb["tolerable_rise"] == 0.0 and nb["tolerable_rise_se"] == 0.0
    assert {r["primary"] for r in tol if r["budget"] in (0.025, 0.05)} == {True} and {r["primary"] for r in tol if r["budget"] == 0.01} == {False}
    assert list(tol[0]) == list(J.TOLERABLE_COLUMNS)


def test_budgets_and_frontier_use_the_two_sided_rise():
    settings, budgets, _, _ = J.summarize_joint_pp(_grid(), "toy", (10.0,), D)
    y = next(r for r in settings if r["config"] == "sam_d0.5sd_q1")
    assert y["left_type1_rise"] == pytest.approx(0.0) and y["type1_rise"] == pytest.approx(0.04) and y["type1_rise_drift"] == 5.0
    assert y["type1_worst"] == pytest.approx(0.07) and y["left_worst_type1"] == pytest.approx(0.025)
    b = {x["budget"]: x for x in budgets if x["method"] == "SAM"}
    # within +2.5 two-sided only no borrowing (SAM's zero end) and q0.3 qualify; Y's left side alone would have passed
    assert b[0.025]["best_config"] == "sam_d0.1sd_q0.3" and b[0.025]["type1_rise"] == pytest.approx(0.006)
    keys = list(b[0.025])
    assert keys.index("type1_worst") == keys.index("type1_rise") + 1 and keys.index("left_worst_type1") == keys.index("left_type1_rise") + 1


def test_outside_the_window_columns_cover_the_whole_grid():
    tol, _ = _tol()
    x = _row(tol, "sam_d0.2sd_q1", 0.025)
    assert x["grid_worst_type1"] == pytest.approx(0.065) and x["grid_worst_type1_drift"] == -10.0
    assert x["grid_lowest_power_right"] == pytest.approx(0.42) and x["grid_lowest_power_right_drift"] == 0.0   # 0.47 at +5 and +10
    settings, _, _, _ = J.summarize_joint_pp(_grid(), "toy", (5.0,), D)
    s5 = next(r for r in settings if r["config"] == "sam_d0.2sd_q1")
    assert s5["type1_worst"] == pytest.approx(0.045) and s5["grid_worst_type1"] == pytest.approx(0.065)   # beyond the 5-point window


def test_realistic_ranges_flag_and_keep_settings_and_rank_only_those_in_range():
    ranges = J.load_ranges()
    marks = {v["mark"] for m in ranges.values() for v in m.values() if isinstance(v, dict)}
    assert marks <= {"Steve", "paper draft", "draft", "set by the use case"} and ranges["SAM"]["prior_odds"] == {"min": 0.75, "mark": "Steve"}
    assert ranges["RMAP"]["tau_scale"] == {"min": 0.0, "max": 1.0, "mark": "set by the use case"}
    assert ranges["PP_FIXED"]["default"] == {"a0": 0.5, "mark": "Steve"}
    ok = lambda m, c, design="homog3", params=None: J.in_realistic_range(m, c, J.range_parameters(m, c, design, params), ranges)
    assert ok("SAM", "sam_d0.2sd_q1") and ok("SAM", "sam_d0.35sd_q0.75") and not ok("SAM", "sam_d0.2sd_q0.3") and ok("SAM", "no_borrow")
    assert ok("TEST_THEN_POOL", "ttp_a0.2_fisher") and ok("TEST_THEN_POOL", "ttp_a0.05_chisq") and not ok("TEST_THEN_POOL", "ttp_a0.3_chisq")
    assert ok("TEST_THEN_POOL", "ttp_a1")                                          # the zero end: not borrowing is always a choice
    assert ok("NPP", "npp_m0.5_c2") and not ok("NPP", "npp_m0.1_c10") and not ok("NPP", "npp_m0.5_c10")   # Beta(1, 9); Beta(5, 5)
    assert ok("RMAP", "rmap_t0.5_w0.2") and ok("RMAP", "rmap_t1_w0.5") and ok("RMAP", "rmap_t0.01_w0.5") and not ok("RMAP", "rmap_t1_w0.05")
    assert not ok("RMAP", "rmap_t0.01_w0.8")                                              # weight above 0.5
    assert ok("COMMENSURATE", "commensurate_T100_g0.3") and not ok("COMMENSURATE", "commensurate_T30_g1") and ok("COMMENSURATE", "commensurate_noext")
    assert ok("PP_FIXED", "pp_m12") and ok("PP_FIXED", "pp_a0_0.5") and ok("DISCOUNT_PRIOR", "discount_a0.1_s0.05_k1")   # no range given
    assert J.range_parameters("PP_FIXED", "pp_m30", "homog3")["a0"] == pytest.approx(0.1)
    assert J.range_parameters("PP_FIXED", "pp_m30", None, json.dumps({"a0": 0.1}))["a0"] == 0.1
    # out-of-range settings keep their rows, but rank nowhere: SAM's most powerful setting (q 0.3) is out
    settings, budgets, _, cert = J.summarize_joint_pp(_grid(), "toy", (10.0,), D, ranges=ranges)
    q03 = next(r for r in settings if r["config"] == "sam_d0.1sd_q0.3")
    assert q03["in_realistic_range"] is False and q03["status"] == "ok" and not q03["on_frontier"]
    b = {x["budget"]: x for x in budgets if x["method"] == "SAM"}
    # within +2.5 only SAM's zero end qualifies in range; within +5 the most powerful in range is delta 0.05 at odds 3
    assert b[0.025]["best_config"] == "no_borrow" and b[0.05]["best_config"] == "sam_d0.05sd_q3" and b[0.05]["n_in_range"] == 4
    assert "sam_d0.1sd_q0.3" not in {r["config"] for r in cert}
    tol, _ = _tol(ranges=ranges)
    assert _row(tol, "sam_d0.1sd_q0.3", 0.025)["in_realistic_range"] is False and _row(tol, "sam_d0.1sd_q0.3", 0.025)["tolerable_w"] == 10.0
    assert J.default_config("SAM", {r["config"] for r in _grid()}, "homog3", ranges) == "sam_d0.2sd_q1"   # delta 0.2 SD, odds 1
    assert J.default_config("PP_FIXED", {"pp_m12", "pp_a0_0.5"}, "homog3", ranges) == "pp_a0_0.5"
    assert J.default_config("NPP", {"npp_m0.5_c2", "npp_m0.1_c10"}, "homog3", ranges) == "npp_m0.5_c2"
    assert J.default_config("RMAP", {"rmap_t0.5_w0.2"}, "homog3", ranges) is None                     # HN(1), w 0.2 not simulated


def test_window_rules_tightest_median_and_effect_fractions():
    """Three methods' defaults hold to 0, 5 and 10 points at +2.5: tightest 0, median 5; a quarter and a half of the effect
    (4.58 and 9.17 points) use the grid windows 2.5... here 0 and 5. Each method's pick is its best in-range setting there."""
    rows = _grid()
    rows += _cells_rows("pp_a0_0.5", "PP_FIXED", {d: 0.025 + (0.0 if d >= -5 else 0.03) for d in D} | {5.0: 0.03, 10.0: 0.04},
                        {d: 0.36 for d in D}, params={"a0": 0.5})
    rows += _cells_rows("ttp_a0.05_chisq", "TEST_THEN_POOL", {d: v + 0.001 for d, v in NB_NULL.items()}, {d: 0.33 for d in D})
    ranges = J.load_ranges()
    tol, rules = _tol(rows, ranges, ["SAM", "PP_FIXED", "TEST_THEN_POOL"])
    w = {r["method"]: r["default_tolerable_w"] for r in rules if r["budget"] == 0.025 and r["rule"] == "median_default"}
    assert w == {"SAM": 5.0, "PP_FIXED": 5.0, "TEST_THEN_POOL": 10.0}
    rule = {(r["rule"], r["method"]): r for r in rules if r["budget"] == 0.025}
    assert rule[("tightest_default", "SAM")]["rule_window"] == 5.0 and rule[("median_default", "SAM")]["rule_window"] == 5.0
    assert rule[("quarter_effect", "SAM")]["rule_window"] == pytest.approx(18.3303 / 4, abs=1e-3) and rule[("quarter_effect", "SAM")]["grid_window"] == 0.0
    assert rule[("half_effect", "SAM")]["grid_window"] == 5.0
    # SAM at w = 5 within +2.5: the default (delta 0.2, odds 1) is the best in-range setting; q 0.3 is out of range
    assert rule[("median_default", "SAM")]["pick_config"] == "sam_d0.2sd_q1" and rule[("median_default", "SAM")]["pick_type1_rise"] == pytest.approx(0.02)
    assert rule[("quarter_effect", "SAM")]["pick_config"] == "sam_d0.2sd_q1"
    assert rule[("median_default", "TEST_THEN_POOL")]["pick_config"] == "ttp_a0.05_chisq" and rule[("median_default", "PP_FIXED")]["pick_config"] == "pp_a0_0.5"
    assert all(r["pick_power_drift0"] is not None for r in rules if r["pick_config"])
    assert {r["sets_window"] for r in rules if r["method"] == "PP_FIXED"} == {False} and {r["method_class"] for r in rules if r["method"] == "PP_FIXED"} == {"static"}
    assert set(J.WINDOW_RULE_COLUMNS) == set(rules[0])


def test_static_methods_are_reported_but_do_not_set_the_window_unless_asked():
    """The fixed power prior at its default a0 0.5 fails at drift 0 here: by default it does not shrink the window (it is
    static), with --include-static it would leave the tightest rule without a window."""
    rows = _grid() + _cells_rows("pp_a0_0.5", "PP_FIXED", {d: 0.06 for d in D}, {d: 0.5 for d in D}, params={"a0": 0.5})
    rows += _cells_rows("full_pool", "FULL_POOL", {d: 0.2 for d in D}, {d: 0.6 for d in D})
    ranges = J.load_ranges()
    assert {m: J.method_class(m, ranges) for m in J.METHODS} == {m: J.method_class(m, None) for m in J.METHODS}   # YAML = built-in
    assert [m for m in J.METHODS if J.method_class(m, ranges) == "static"] == ["FULL_POOL", "PP_FIXED"]
    tol, rules = _tol(rows, ranges)
    pp = _row(tol, "pp_a0_0.5", 0.025)
    assert pp["method_class"] == "static" and pp["window_role"] == "static: reported, not used to set the window" and pp["note"] == "fails at drift 0"
    assert _row(tol, "sam_d0.2sd_q1", 0.025)["window_role"] == "dynamic: its default can set the window"
    assert _row(tol, "no_borrow", 0.025)["method_class"] == "reference"
    tight = [r for r in rules if r["rule"] == "tightest_default" and r["budget"] == 0.025]
    assert {r["rule_window"] for r in tight} == {5.0} and {r["method"] for r in tight} == {"SAM", "PP_FIXED", "FULL_POOL"}
    assert {r["method"]: r["sets_window"] for r in tight} == {"SAM": True, "PP_FIXED": False, "FULL_POOL": False}
    tol2, rules2 = J.summarize_tolerance(rows, "toy", "pp", list(D), ranges, None, None, include_static=True)
    tight2 = [r for r in rules2 if r["rule"] == "tightest_default" and r["budget"] == 0.025]
    assert {r["rule_window"] for r in tight2} == {None} and "PP_FIXED: its default pp_a0_0.5 holds no window" in tight2[0]["note"]
    assert _row(tol2, "pp_a0_0.5", 0.025)["window_role"] == "static: included in the window rules (--include-static)"


def test_robust_map_is_read_by_tau_scale_with_its_informative_ess(tmp_path):
    """Robust MAP at tau HalfNormal(1) (the literature default) sets the window on its own; the other tau scales get their
    own rows, and every robust MAP row carries its informative component's ESS from the prefit report."""
    h = "homog3_k01"                                                        # a bank history: 31/100, 30/100, 38/100
    rows = [r for r in _grid() if r["config"] in ("no_borrow", "sam_d0.2sd_q1")]
    rows = [dict(r, history=h) for r in rows]
    rows += _cells_rows("rmap_t1_w0.2", "RMAP", {-10.0: 0.03, -5.0: 0.03, 0.0: 0.03, 5.0: 0.04, 10.0: 0.08}, {d: 0.4 for d in D}, history=h)
    rows += _cells_rows("rmap_t0.01_w0.5", "RMAP", {d: 0.1 for d in D} | {0.0: 0.03}, {d: 0.6 for d in D}, history=h)
    rows += _cells_rows("rmap_w1", "RMAP", NB_NULL, NB_POW, history=h)
    report = tmp_path / "map_priors.json"
    report.write_text(json.dumps({"priors": [
        {"endpoint": "binomial", "studies": {"H": 3, "x": [31, 30, 38], "n": [100, 100, 100]}, "settings": {"tau_prior": {"dist": "HalfNormal", "scale": 0.01}},
         "fit": {"ess_elir": 303.1}},
        {"endpoint": "binomial", "studies": {"H": 3, "x": [31, 30, 38], "n": [100, 100, 100]}, "settings": {"tau_prior": {"dist": "HalfNormal", "scale": 1}},
         "fit": {"ess_elir": 41.7}}]}))
    ess = J.load_map_ess([report])
    tol, rules = J.summarize_tolerance(rows, "toy", "pp", list(D), J.load_ranges(), None, None, map_ess=ess)
    w = _row(tol, "rmap_t0.01_w0.5", 0.025)
    assert (w["method_variant"], w["tau_scale"], w["informative_ess"], w["label"]) == ("tau_scale 0.01", 0.01, 303.1, "wow_mix50")
    assert w["in_realistic_range"] is True and w["tolerable_w"] == 0.0 and w["first_failing_w"] == 5.0
    one = _row(tol, "rmap_t1_w0.2", 0.025)
    assert (one["tau_scale"], one["informative_ess"], one["tolerable_w"]) == (1.0, 41.7, 5.0)
    assert _row(tol, "rmap_w1", 0.025)["method_variant"] == "" and _row(tol, "rmap_w1", 0.025)["informative_ess"] is None
    tight = {(r["method"], r["method_variant"]): r for r in rules if r["rule"] == "tightest_default" and r["budget"] == 0.025}
    assert set(tight) == {("SAM", ""), ("RMAP", "tau_scale 0.01"), ("RMAP", "tau_scale 1")}
    assert tight[("RMAP", "tau_scale 1")]["sets_window"] and not tight[("RMAP", "tau_scale 0.01")]["sets_window"]
    assert tight[("RMAP", "tau_scale 0.01")]["default_config"] == "rmap_t0.01_w0.2" or tight[("RMAP", "tau_scale 0.01")]["default_config"] is None
    assert tight[("RMAP", "tau_scale 1")]["default_config"] == "rmap_t1_w0.2" and tight[("RMAP", "tau_scale 1")]["rule_window"] == 5.0
    assert tight[("RMAP", "tau_scale 0.01")]["informative_ess"] == 303.1
    # under the median rule (w = 5) the tau 0.01 settings do not qualify within +2.5; the zero end does
    med = next(r for r in rules if r["rule"] == "median_default" and r["budget"] == 0.025 and r["method_variant"] == "tau_scale 0.01")
    assert med["pick_config"] == "rmap_w1"


def test_engine_commits_are_never_mixed():
    a = [{"config": "x", "engine_commit": "711db472"}, {"config": "y", "engine_commit": "711db47"}]
    assert J.engine_commit_of(a) == "711db472" and {r["engine_commit"] for r in a} == {"711db472"}
    pilot = [{"config": "x"}, {"config": "y", "engine_commit": ""}]
    assert J.engine_commit_of(pilot, "711db47") == "711db47" and J.engine_commit_of([{"config": "z"}]) is None
    with pytest.raises(SystemExit, match="different engine commits"):
        J.engine_commit_of([{"engine_commit": "711db472"}, {"engine_commit": "e48a535f"}])
    with pytest.raises(SystemExit, match="different engine commits"):
        J.engine_commit_of([{"engine_commit": "e48a535f"}], "711db47")
    with pytest.raises(SystemExit, match="pass --engine-commit"):
        J.engine_commit_of([{"engine_commit": "711db472"}, {"config": "q"}])


def test_the_collector_records_the_engine_commit():
    spec = importlib.util.spec_from_file_location("collect_oc_engine", REPO_ROOT / "scripts" / "collect_oc.py")
    C = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(C)
    d = {"scenario": {"scenario_id": "s1", "design": {"engine_commit": "711db472"}}, "provenance": {}}
    assert C.engine_commit_of(d) == {"engine_commit": "711db472", "engine_commit_source": "bundle"}
    C.ENGINE_COMMIT = "711db47"
    assert C.engine_commit_of(d) == {"engine_commit": "711db47", "engine_commit_source": "collector"}
    d["provenance"]["engine_commit"] = "e48a535f"
    with pytest.raises(SystemExit, match="engine commit e48a535f"):
        C.engine_commit_of(d)
    C.ENGINE_COMMIT = None
    assert C.engine_commit_of({"scenario": {"scenario_id": "s2", "design": {}}}) == {"engine_commit": None, "engine_commit_source": None}


def test_summaries_read_together_must_share_their_replicates(tmp_path):
    rows = _grid()
    addon = [dict(r) for r in rows if r["config"] in ("no_borrow", "sam_d0.2sd_q1")] + _cells_rows("sam_d0.2sd_q0.75", "SAM", NB_NULL, NB_POW)
    both = J.combine_summaries([rows, addon])
    assert len(both) == len(rows) + 10 and len({(r["config"], r["effect_sd"], r["drift_pp"]) for r in both}) == len(both)
    bad = [dict(r) for r in addon]
    bad[0]["rejection_rate"] = "0.5"
    with pytest.raises(SystemExit, match="not the same scenarios, seeds and replicates"):
        J.combine_summaries([rows, bad])


def test_the_smoke_output_end_to_end(tmp_path, monkeypatch, capsys):
    """The real smoke output (the pilot's code and collector; hetero5 history 1, n_c 20, 2 replicates, 11 settings):
    every table is written, and the numbers that do not depend on noise hold."""
    src = tmp_path / "oc_summary.csv"
    src.write_bytes(gzip.decompress((REPO_ROOT / "tests" / "fixtures" / "joint_pp_smoke_oc_summary.csv.gz").read_bytes()))
    out = tmp_path / "o"
    monkeypatch.setattr(sys, "argv", ["joint_summarize.py", str(src), "--grid", "smoke", "--out", str(out), "--no-heatmaps", "--engine-commit", "711db472"])
    J.main()
    assert json.loads((out / "smoke_joint_header.json").read_text())["engine_commit"] == "711db472" and "engines 711db472" in capsys.readouterr().out
    assert {r["engine_commit"] for r in csv.DictReader(open(out / "smoke_joint_settings.csv"))} == {"711db472"}
    tol = list(csv.DictReader(open(out / "smoke_joint_tolerable.csv")))
    rules = list(csv.DictReader(open(out / "smoke_joint_window_rules.csv")))
    assert list(tol[0]) == list(J.TOLERABLE_COLUMNS) and list(rules[0]) == list(J.WINDOW_RULE_COLUMNS)
    nb = [r for r in tol if r["config"] == "no_borrow" and r["method"] == "NO_BORROW"]
    assert {(float(r["tolerable_w"]), r["holds_to_grid_edge"]) for r in nb} == {(20.0, "True")}  # its rise over itself is 0
    by = {(r["config"], r["budget"]): r for r in tol if r["method"] != "NO_BORROW"}
    assert by[("sam_d0.2sd_q0.3", "0.025")]["in_realistic_range"] == "False" and by[("ttp_a0.2_chisq", "0.025")]["in_realistic_range"] == "True"
    assert by[("rmap_t0.25_w0.2", "0.025")]["in_realistic_range"] == "True" and by[("rmap_t0.25_w0.2", "0.025")]["method_variant"] == "tau_scale 0.25"
    assert by[("pp_m12", "0.025")]["window_role"] == "static: reported, not used to set the window"
    assert all(float(r["grid_worst_type1"]) >= 0 for r in tol) and {r["scale"] for r in tol} == {"pp"}
    assert {r["rule"] for r in rules} == {"tightest_default", "median_default", "quarter_effect", "half_effect"}
    quarter = [r for r in rules if r["rule"] == "quarter_effect"]
    assert {r["grid_window"] for r in quarter} == {"2.5"}                              # 4.58 points: the grid's 2.5-point window
    # an add-on run's summary read together with it: the shared no_borrow cells must agree
    addon = tmp_path / "addon.csv"
    with open(src, newline="") as fh:
        rows = [r for r in csv.DictReader(fh) if r["config"] == "no_borrow"]
    with open(addon, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
    monkeypatch.setattr(sys, "argv", ["joint_summarize.py", str(src), str(addon), "--grid", "smoke2", "--out", str(out), "--no-heatmaps",
                                      "--engine-commit", "711db472"])
    J.main()
    assert (out / "smoke2_joint_tolerable.csv").read_text() == (out / "smoke_joint_tolerable.csv").read_text().replace("smoke,", "smoke2,")


# ---- Codex round 1 on the tolerable drift --------------------------------------------------------------------------------
SD = (-0.5, -0.25, 0.0, 0.25, 0.5)


def _sd_rows(config, method, null, power, design="homog3r_p05", history="homog3r_p05_k01", scale="log-odds"):
    eff = ts_effect(design)
    out = []
    for e, rates in (("0.0", null), (str(eff), power)):
        for d in SD:
            if rates.get(d) is None:
                continue
            nb = 0.025 if e == "0.0" else 0.5
            out.append({"history": history, "n_control": "50", "design": design, "experiment": "conditional", "config": config, "method": method,
                        "effect_sd": e, "hist_shift_sd": str(d), "drift_scale": scale, "rejection_rate": str(rates[d]), "rejection_rate_mc_se": "0.01",
                        "rejection_diff_vs_reference": str(rates[d] - nb), "rejection_diff_mc_se": "0.005", "reference_config": "no_borrow",
                        "reps": "500", "attempted": "500", "mean_borrowed_patients": "0", "borrowed_patients_mc_se": "0", "params": "{}"})
    return out


def ts_effect(design):
    return J.ts.effect_sd_of(design)


def _flat(v):
    return {d: v for d in SD}


def test_rare_family_effect_rules_use_its_own_effect_in_log_odds_units():
    """The rare family drifts in logit shifts of ln 4: the effect-fraction rules use the design's effect as a log odds ratio
    at its p0, in units of ln 4, and the rows say the scale is logodds."""
    rows = _sd_rows("no_borrow", "NO_BORROW", _flat(0.025), _flat(0.5)) + _sd_rows("sam_d0.2sd_q1", "SAM", _flat(0.03), _flat(0.6))
    assert J.drift_scale_of(rows) == "logodds"
    tol, rules = J.summarize_tolerance(rows, "rare", J.drift_scale_of(rows), list(SD), J.load_ranges())
    p0, rd = 0.05, J.ts.effect_sd_of("homog3r_p05") * J.ts.sd_ref_of("homog3r_p05")
    eff = (math.log((p0 + rd) / (1 - p0 - rd)) - math.log(p0 / (1 - p0))) / math.log(4)
    q = next(r for r in rules if r["rule"] == "quarter_effect" and r["method"] == "SAM" and r["budget"] == 0.025)
    h = next(r for r in rules if r["rule"] == "half_effect" and r["method"] == "SAM" and r["budget"] == 0.025)
    assert q["scale"] == "logodds" and q["rule_window"] == pytest.approx(eff / 4) and h["rule_window"] == pytest.approx(eff / 2)
    assert (q["grid_window"], h["grid_window"]) == (0.0, 0.25) and "in units of ln 4" in q["note"] and eff == pytest.approx(0.8213, abs=1e-3)
    assert {r["scale"] for r in tol} == {"logodds"}
    # a common design read on the log-odds scale, or a rare one on SD_REF units: no effect-fraction window, with a note
    assert J.effect_in_drift_units("logodds", "homog3")[0] is None and J.effect_in_drift_units("sd", "homog3r_p05")[0] is None
    assert J.effect_in_drift_units("sd", "homog3") == (0.4, "") and J.effect_in_drift_units("pp", None)[0] == pytest.approx(18.3303, abs=1e-3)


def test_an_out_of_range_default_sets_no_window():
    """Commensurate's default T 100 has tau_mean 100 x 0.0475 = 4.75 at p0 0.05, outside 20-100: it may not set the window."""
    rows = _sd_rows("no_borrow", "NO_BORROW", _flat(0.025), _flat(0.5))
    rows += _sd_rows("commensurate_T100_g1", "COMMENSURATE", {-0.5: 0.2, -0.25: 0.03, 0.0: 0.03, 0.25: 0.03, 0.5: 0.03}, _flat(0.7))
    rows += _sd_rows("sam_d0.2sd_q1", "SAM", _flat(0.03), _flat(0.6))
    ranges = J.load_ranges()
    assert J.default_config("COMMENSURATE", {"commensurate_T100_g1"}, "homog3r_p05", ranges) == "commensurate_T100_g1"   # it matches
    _, rules = J.summarize_tolerance(rows, "rare", "logodds", list(SD), ranges)
    c = {r["rule"]: r for r in rules if r["method"] == "COMMENSURATE" and r["budget"] == 0.025}
    assert c["tightest_default"]["default_config"] is None and c["tightest_default"]["default_tolerable_w"] is None
    assert all("COMMENSURATE: no in-range default (its default commensurate_T100_g1 is outside the realistic range here)" in r["note"] for r in c.values())
    # SAM alone sets the window: it holds to 0.5, so commensurate's 0.25 does not shrink it
    assert c["tightest_default"]["rule_window"] == 0.5 and c["median_default"]["rule_window"] == 0.5
    assert c["tightest_default"]["n_candidates"] == 0                                    # its one setting is out of range too


def test_the_tolerable_drift_and_grid_columns_use_the_whole_declared_grid(tmp_path, monkeypatch):
    """--window narrows the window metrics only: the tolerable-drift scan and every grid_* value use the whole grid."""
    spec = importlib.util.spec_from_file_location("tjs_rows", REPO_ROOT / "tests" / "test_joint_summarize.py")
    T = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(T)
    rows = T._grid()
    settings, _, _ = J.summarize_joint(rows, "toy", 0.25, list(T.DRIFTS))
    m12 = next(r for r in settings if r["config"] == "pp_m12")
    assert m12["type1_worst"] == pytest.approx(0.05) and m12["grid_worst_type1"] == pytest.approx(0.09) and m12["grid_worst_type1_drift"] == -0.5
    src = tmp_path / "oc.csv"
    with open(src, "w", newline="") as fh:
        keys = sorted({k for r in rows for k in r})
        w = csv.DictWriter(fh, fieldnames=keys); w.writeheader(); w.writerows(rows)
    monkeypatch.setattr(sys, "argv", ["joint_summarize.py", str(src), "--grid", "sd", "--out", str(tmp_path / "o"), "--no-heatmaps",
                                      "--window", "0.25", "--drifts=" + ",".join(str(d) for d in T.DRIFTS), "--ranges", "none"])
    J.main()
    tol = [r for r in csv.DictReader(open(tmp_path / "o" / "sd_joint_tolerable.csv")) if r["config"] == "pp_m12" and r["budget"] == "0.05"]
    # pp_m12 rises 6.5 points at -0.5 against no borrowing: within +5 it holds to 0.25 and fails at 0.5, the grid's edge
    assert (float(tol[0]["tolerable_w"]), float(tol[0]["first_failing_w"]), tol[0]["holds_to_grid_edge"]) == (0.25, 0.5, "False")
    assert float(tol[0]["grid_worst_type1"]) == pytest.approx(0.09)


def test_the_whole_grid_lowest_power_needs_every_effect_cell():
    rows = [r for r in _grid() if not (r["config"] == "sam_d0.2sd_q1" and r["effect_sd"] == "0.4" and r["drift_pp"] == "10.0")]
    tol, _ = _tol(rows)
    x = _row(tol, "sam_d0.2sd_q1", 0.025)
    assert x["grid_lowest_power_right"] is None and x["grid_lowest_power_right_drift"] is None
    assert x["grid_missing"] == "partial: the effect at +10" and x["grid_worst_type1"] == pytest.approx(0.065)
    blank = [dict(r, rejection_rate="") if r["config"] == "sam_d0.2sd_q1" and r["effect_sd"] == "0.0" and r["drift_pp"] == "5.0" else r for r in _grid()]
    y = _row(_tol(blank)[0], "sam_d0.2sd_q1", 0.025)
    assert y["grid_worst_type1"] is None and y["grid_missing"] == "partial: the null at +5"
    assert _row(_tol()[0], "sam_d0.2sd_q1", 0.025)["grid_missing"] == ""
