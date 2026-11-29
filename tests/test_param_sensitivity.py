"""benchmark/param_sensitivity/summarize.py: per-parameter tables from an oc_summary, checked on a small hand-made grid
and on the three grids in examples/oc_full."""
import csv
import importlib.util
import math
import sys

import pytest

from dynborrow import REPO_ROOT

_spec = importlib.util.spec_from_file_location("ps_summarize", REPO_ROOT / "benchmark" / "param_sensitivity" / "summarize.py")
S = importlib.util.module_from_spec(_spec)
sys.modules[_spec.name] = S          # dataclasses look the module up
_spec.loader.exec_module(S)

DRIFTS = (-0.5, 0.0, 0.5)


def _row(config, eff, drift, rate, se=0.01, diff=None, diff_se=None, method="X", history="h1", n_control="20"):
    return {"history": history, "n_control": n_control, "config": config, "method": method, "effect_sd": str(eff),
            "hist_shift_sd": str(drift), "rejection_rate": str(rate), "rejection_rate_mc_se": str(se),
            "rejection_diff_vs_reference": "" if diff is None else str(diff),
            "rejection_diff_mc_se": "" if diff_se is None else str(diff_se), "reference_config": "no_borrow", "reps": "2000"}


def _grid():
    """No borrowing at 2.5% / 30%; a fixed power prior ladder a0 = 0 (identical to no borrowing), 0.1, 0.5; a test-then-pool
    ladder whose never-pool end (alpha = 1) is its own analysis with 5% type I error."""
    nb = {d: 0.025 for d in DRIFTS}
    rows = [_row("no_borrow", 0.0, d, nb[d], diff=0, diff_se=0) for d in DRIFTS] + [_row("no_borrow", 0.4, 0.0, 0.30, diff=0, diff_se=0)]
    pp = {"pp_a0_0": ({-0.5: 0.025, 0.0: 0.025, 0.5: 0.025}, 0.30),
          "pp_a0_0.1": ({-0.5: 0.06, 0.0: 0.02, 0.5: 0.01}, 0.40),
          "pp_a0_0.5": ({-0.5: 0.20, 0.0: 0.02, 0.5: 0.005}, 0.55)}
    for c, (t1, pw) in pp.items():
        rows += [_row(c, 0.0, d, t1[d], diff=t1[d] - nb[d], diff_se=0.005, method="PP_FIXED") for d in DRIFTS]
        rows.append(_row(c, 0.4, 0.0, pw, diff=pw - 0.30, diff_se=0.01, method="PP_FIXED"))
    ttp = {"ttp_a1": ({-0.5: 0.05, 0.0: 0.04, 0.5: 0.05}, 0.33), "ttp_a0.5": ({-0.5: 0.065, 0.0: 0.04, 0.5: 0.05}, 0.45)}
    for c, (t1, pw) in ttp.items():
        rows += [_row(c, 0.0, d, t1[d], diff=t1[d] - nb[d], diff_se=0.005, method="TEST_THEN_POOL") for d in DRIFTS]
        rows.append(_row(c, 0.4, 0.0, pw, diff=pw - 0.30, diff_se=0.01, method="TEST_THEN_POOL"))
    return rows


def test_ladder_rows_worst_type1_gains_and_steps():
    rows, budgets = S.summarize(_grid(), "toy")
    pp = [r for r in rows if r["method"] == "PP_FIXED"]
    assert [r["value"] for r in pp] == [0.0, 0.1, 0.5]                               # less to more borrowing
    r = pp[2]
    assert r["status"] == "ok" and r["reference"] == "no_borrow"
    assert r["type1_worst"] == pytest.approx(0.20) and r["type1_worst_drift"] == -0.5 and r["type1_drift0"] == pytest.approx(0.02)
    assert r["power_gain"] == pytest.approx(0.25) and r["type1_increase_max"] == pytest.approx(0.175)
    # step from a0 = 0.1: the largest same-drift type I change (at -0.5) and the power change
    assert r["step_type1_change_max"] == pytest.approx(0.14) and r["step_type1_change_drift"] == -0.5
    assert r["step_power_change"] == pytest.approx(0.15) and pp[0]["step_type1_change_max"] is None
    b = {(x["method"], x["budget"]): x for x in budgets}
    assert b[("PP_FIXED", 0.05)]["best_value"] == 0.1 and b[("PP_FIXED", 0.05)]["power_gain"] == pytest.approx(0.10)
    assert b[("PP_FIXED", 0.05)]["type1_increase_max"] == pytest.approx(0.035) and b[("PP_FIXED", 0.05)]["type1_increase_drift"] == -0.5
    assert b[("PP_FIXED", 0.025)]["best_value"] == 0.0                                 # +3.5 points at a0 = 0.1: over budget
    assert b[("PP_FIXED", 0.01)]["n_within"] == 1


def test_a_frequentist_ladder_is_measured_from_its_own_zero_end():
    rows, budgets = S.summarize(_grid(), "toy")
    ttp = {r["value"]: r for r in rows if r["method"] == "TEST_THEN_POOL"}
    assert ttp[0.5]["reference"] == "ttp_a1"
    assert ttp[0.5]["type1_increase_max"] == pytest.approx(0.015) and ttp[0.5]["type1_increase_drift"] == -0.5
    assert ttp[0.5]["power_gain"] == pytest.approx(0.12)
    assert ttp[0.5]["power_gain_se"] == pytest.approx(math.hypot(0.01, 0.01))         # independent-settings approximation
    assert ttp[0.5]["nb_type1_increase_max"] == pytest.approx(0.04)                    # against no borrowing: the test's own 5% shows
    assert ttp[0.5]["reference_type1_worst"] == pytest.approx(0.05)
    # the reference against itself: exactly 0 with SE 0 (round 1: it printed +0.0 (2.9))
    assert ttp[1.0]["power_gain"] == 0.0 and ttp[1.0]["power_gain_se"] == 0.0 and ttp[1.0]["type1_increase_max_se"] == 0.0
    b = {x["budget"]: x for x in budgets if x["method"] == "TEST_THEN_POOL"}
    assert b[0.025]["best_value"] == 0.5 and b[0.025]["power_gain"] == pytest.approx(0.12) and b[0.025]["reference"] == "ttp_a1"
    assert b[0.01]["best_value"] == 1.0


def test_incomplete_settings_are_kept_flagged_and_never_chosen():
    # a missing null cell, and a missing paired difference, each make the setting incomplete (round 1: the max was taken
    # over the remaining drifts, so a setting over budget could look within it)
    rows = [r for r in _grid() if not (r["config"] == "pp_a0_0.1" and r["hist_shift_sd"] == "0.5" and r["effect_sd"] == "0.0")]
    for r in rows:
        if r["config"] == "pp_a0_0.5" and r["hist_shift_sd"] == "-0.5" and r["effect_sd"] == "0.0":
            r["rejection_diff_vs_reference"] = ""
    out, budgets = S.summarize(rows, "toy")
    st = {r["value"]: r for r in out if r["method"] == "PP_FIXED"}
    assert st[0.1]["status"] == "incomplete" and "null at drift 0.5" in st[0.1]["missing"]
    assert st[0.5]["status"] == "incomplete" and "paired difference against no borrowing at drift -0.5" in st[0.5]["missing"]
    b = {x["budget"]: x for x in budgets if x["method"] == "PP_FIXED"}
    assert b[0.05]["best_value"] == 0.0 and b[0.05]["n_incomplete"] == 2
    with pytest.raises(ValueError, match="duplicate"):
        S.summarize(_grid() + [_grid()[0]], "toy")


def test_declared_drifts_flag_a_drift_missing_everywhere():
    rows = [r for r in _grid() if r["hist_shift_sd"] != "0.5"]
    out, _ = S.summarize(rows, "toy", drifts=[-0.5, 0.0, 0.5])
    assert all(r["status"] == "incomplete" for r in out)
    out, _ = S.summarize(rows, "toy")                                             # without the declaration nothing can tell
    assert any(r["status"] == "ok" for r in out)


def test_window_limits_the_worst_drift():
    rows, _ = S.summarize(_grid(), "toy", window=0.25)
    r = next(r for r in rows if r["config"] == "pp_a0_0.5")
    assert r["type1_worst"] == pytest.approx(0.02) and r["type1_worst_drift"] == 0.0


def test_ladders_cover_every_setting_of_the_platform_grids():
    """Every configuration of the three grids is on some ladder, or is a known non-ladder setting (the anchors, the
    trial-only threshold family, the zero-borrowing ends)."""
    outside = __import__("re").compile(r"no_borrow|full_pool|nb_p[\d.]+|discount_amax0|commensurate_noext")
    for grid in ("continuous_calib_v1", "track_s_binary_pilot", "covariate_calib_v1"):
        with open(REPO_ROOT / "examples" / "oc_full" / grid / "oc_summary.csv", newline="") as fh:
            configs = {r["config"] for r in csv.DictReader(fh)}
        on = set()
        for ladder in S.LADDERS:
            for members in S.ladder_members(ladder, configs).values():
                on |= {c for _, c in members}
        missed = sorted(c for c in configs - on if not outside.fullmatch(c))
        assert missed == [], (grid, missed)


def test_sam_delta_is_not_labelled_monotone_and_ps_sam_default_is_primary():
    sam = next(l for l in S.LADDERS if l.method == "SAM" and l.primary)
    assert sam.order == "none"
    rows, _ = S.summarize(S.read_rows(REPO_ROOT / "examples" / "oc_full" / "covariate_calib_v1" / "oc_summary.csv"), "cov")
    prim = {r["parameter"] for r in rows if r["method"] == "PS_SAM" and r["primary"]}
    assert prim == {"delta in SD units (trim [0.1, 0.9], vague part: plan default, prior odds 1)"}
    assert {r["parameter"] for r in rows if r["method"] == "PS_SAM" and "unit information" in r["parameter"]}   # _ui covered


def test_continuous_grid_matches_hand_computed_values():
    """SAM delta 0.05 SD on the single-study history, 20 current controls (read directly from the summary rows)."""
    rows, _ = S.summarize(S.read_rows(REPO_ROOT / "examples" / "oc_full" / "continuous_calib_v1" / "oc_summary.csv"), "c")
    r = next(r for r in rows if r["history"] == "single1" and r["n_control"] == "20" and r["config"] == "sam_d0.05sd"
             and r["parameter"].startswith("delta"))
    assert r["type1_drift0"] == pytest.approx(0.016) and r["type1_worst"] == pytest.approx(0.1005)
    assert r["type1_worst_drift"] == -0.375 and r["power_drift0"] == pytest.approx(0.474) and r["power_gain"] == pytest.approx(0.1575)


def test_files_without_a_reference_column_are_checked_against_the_no_borrowing_rates():
    rows = _grid()
    for r in rows:
        r.pop("reference_config")
    out, _ = S.summarize(rows, "toy")
    assert all(r["status"] == "ok" for r in out)
    for r in rows:
        if r["config"] == "pp_a0_0.1" and r["hist_shift_sd"] == "0.0" and r["effect_sd"] == "0.0":
            r["rejection_diff_vs_reference"] = "0.5"                  # not this rate minus no borrowing's
    out, _ = S.summarize(rows, "toy")
    assert next(r for r in out if r["config"] == "pp_a0_0.1")["status"] == "incomplete"


def test_an_incomplete_own_end_keeps_the_reference_and_marks_the_ladder():
    rows = [r for r in _grid() if not (r["config"] == "ttp_a1" and r["effect_sd"] == "0.4")]
    out, budgets = S.summarize(rows, "toy")
    ttp = [r for r in out if r["method"] == "TEST_THEN_POOL"]
    assert {r["reference"] for r in ttp} == {"ttp_a1"}                         # round 2: it fell back to no borrowing
    assert ttp[1]["status"] == "reference incomplete" and "ttp_a1" in ttp[1]["missing"]
    assert all(b["best_config"] is None for b in budgets if b["method"] == "TEST_THEN_POOL")


def test_the_step_is_only_against_the_immediately_previous_value():
    rows = [r for r in _grid() if not (r["config"] == "pp_a0_0.1" and r["effect_sd"] == "0.4")]
    out, _ = S.summarize(rows, "toy")
    r = next(r for r in out if r["config"] == "pp_a0_0.5")
    assert r["status"] == "ok" and r["step_type1_change_max"] is None and r["step_power_change"] is None


def test_blank_no_borrowing_rate_and_all_incomplete_groups_do_not_crash():
    rows = _grid()
    for r in rows:
        r.pop("reference_config")
        if r["config"] == "no_borrow" and r["hist_shift_sd"] == "0.0" and r["effect_sd"] == "0.0":
            r["rejection_rate"] = ""
    out, budgets = S.summarize(rows, "toy")
    assert all(r["status"] != "ok" for r in out)
    assert "No complete setting" in S.report_section(out, budgets, "toy", ("h1", "20"), "toy group")

