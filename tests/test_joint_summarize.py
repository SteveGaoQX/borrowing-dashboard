"""benchmark/param_sensitivity/joint_summarize.py: the joint grids' settings, frontier, budget read-offs, borrowed patients
and half-borrowing drifts, heat maps and the certification list, checked on a small hand-made grid."""
import importlib.util
import json
import math
import sys

import pytest

from dynborrow import REPO_ROOT

_spec = importlib.util.spec_from_file_location("ps_joint_summarize", REPO_ROOT / "benchmark" / "param_sensitivity" / "joint_summarize.py")
J = importlib.util.module_from_spec(_spec)
sys.modules[_spec.name] = J
_spec.loader.exec_module(J)

DRIFTS = (-0.5, -0.25, 0.0, 0.25, 0.5)
NB_T1, NB_POWER = 0.025, 0.30


def _rows(config, method, t1, power, borrowed=None, history="h1", n_control="20", se=0.01):
    """One setting's cells: the null at DRIFTS (t1: a number or {drift: rate}), the power at drift 0, the paired differences
    against no borrowing (rate minus no borrowing's), borrowed patients ({drift: value} or a number)."""
    t1 = t1 if isinstance(t1, dict) else {d: t1 for d in DRIFTS}
    bp = borrowed if isinstance(borrowed, dict) or borrowed is None else {d: borrowed for d in DRIFTS}
    base = {"history": history, "n_control": n_control, "design": "homog3", "experiment": "conditional", "config": config, "method": method,
            "reference_config": "no_borrow",
            "reps": "500", "rejection_rate_mc_se": str(se), "rejection_diff_mc_se": "0.005", "borrowed_patients_mc_se": "0.1"}
    out = [{**base, "effect_sd": "0.0", "hist_shift_sd": str(d), "rejection_rate": str(t1[d]), "rejection_diff_vs_reference": str(t1[d] - NB_T1),
            "mean_borrowed_patients": "" if bp is None else str(bp[d])} for d in DRIFTS]
    out.append({**base, "effect_sd": "0.4", "hist_shift_sd": "0.0", "rejection_rate": str(power), "rejection_diff_vs_reference": str(power - NB_POWER),
                "mean_borrowed_patients": "" if bp is None else str(bp[0.0])})
    return out


def _grid():
    rows = _rows("no_borrow", "NO_BORROW", NB_T1, NB_POWER, 0.0) + _rows("nb_p0.95", "NO_BORROW", 0.045, 0.38, 0.0)
    rows += _rows("sam_d0.2sd_q0.3", "SAM", {-0.5: 0.06, -0.25: 0.05, 0.0: 0.03, 0.25: 0.02, 0.5: 0.015}, 0.45,
                  {-0.5: 2.0, -0.25: 6.0, 0.0: 20.0, 0.25: 12.0, 0.5: 4.0})
    rows += _rows("sam_d0.05sd_q1", "SAM", {-0.5: 0.08, -0.25: 0.05, 0.0: 0.03, 0.25: 0.02, 0.5: 0.01}, 0.40, 10.0)   # dominated
    rows += _rows("sam_d0.5sd_q0.01", "SAM", 0.026, 0.31, 1.0)
    rows += _rows("commensurate_noext", "COMMENSURATE", 0.07, 0.40, -2.0) + _rows("commensurate_T10_g1", "COMMENSURATE", 0.075, 0.50, 8.0)
    rows += _rows("pp_m0", "PP_FIXED", NB_T1, NB_POWER, 0.0) + _rows("pp_m12", "PP_FIXED", {-0.5: 0.09, -0.25: 0.05, 0.0: 0.02, 0.25: 0.01, 0.5: 0.01}, 0.55, 12.0)
    rows += _rows("ttp_a1", "TEST_THEN_POOL", 0.05, 0.33, 0.0) + _rows("ttp_a0.2_chisq", "TEST_THEN_POOL", 0.065, 0.45, 150.0)
    rows += _rows("ttp_a0.2_fisher", "TEST_THEN_POOL", 0.06, 0.44, 140.0)
    for t in (0.25, 0.5):
        for w in (0.2, 0.5):
            rows += _rows(f"rmap_t{t:g}_w{w:g}", "RMAP", 0.03 + 0.1 * (1 - w) * t, 0.33 + 0.2 * (1 - w) * t, 20 * (1 - w) / t)
    rows += _rows("rmap_w1", "RMAP", NB_T1, NB_POWER, 0.0) + _rows("discount_amax0", "DISCOUNT_PRIOR", NB_T1, NB_POWER, 0.0)
    for a in (0.5, 1):
        for s in (0.1, 0.2):
            for k in (1, 3):
                rows += _rows(f"discount_a{a:g}_s{s:g}_k{k:g}", "DISCOUNT_PRIOR", 0.03 + 0.02 * a * s * k, 0.35 + 0.1 * a * s * k, 300 * a / k)
    return rows


def _by(settings):
    return {(r["method"], r["config"]): r for r in settings}


def test_settings_references_zero_ends_and_metrics():
    settings, budgets, cert = J.summarize_joint(_grid(), "toy")
    by = _by(settings)
    assert {m for m, _ in by} == {"NO_BORROW", "SAM", "COMMENSURATE", "PP_FIXED", "TEST_THEN_POOL", "RMAP", "DISCOUNT_PRIOR"}
    sam = by[("SAM", "sam_d0.2sd_q0.3")]
    assert sam["status"] == "ok" and sam["reference"] == "no_borrow" and sam["p_delta_sd"] == 0.2 and sam["p_prior_odds"] == 0.3
    assert sam["type1_worst"] == pytest.approx(0.06) and sam["type1_worst_drift"] == -0.5 and sam["power_drift0"] == pytest.approx(0.45)
    assert sam["power_gain"] == pytest.approx(0.15) and sam["type1_increase_max"] == pytest.approx(0.035) and sam["type1_increase_drift"] == -0.5
    # SAM and NPP reach no borrowing only in the limit: the no-borrowing analysis joins SAM's settings as its zero end
    assert by[("SAM", "no_borrow")]["zero_end"] and not sam["zero_end"] and by[("RMAP", "rmap_w1")]["zero_end"]
    # every method is measured against no borrowing at the same drift, paired; a zero end that is another analysis is
    # only a diagnostic (diag_ columns, unpaired on an SD-unit grid)
    com = by[("COMMENSURATE", "commensurate_T10_g1")]
    assert com["reference"] == "no_borrow" and com["power_gain"] == pytest.approx(0.20) and com["type1_increase_max"] == pytest.approx(0.05)
    assert com["power_gain_se"] == pytest.approx(0.005) and com["reference_type1_worst"] == pytest.approx(0.025)
    assert com["diag_own_end"] == "commensurate_noext" and com["diag_own_end_type1_worst"] == pytest.approx(0.07)
    assert com["diag_own_end_power_drift0"] == pytest.approx(0.40) and com["diag_power_gain_vs_own_end"] == pytest.approx(0.10)
    assert com["diag_type1_increase_max_vs_own_end"] == pytest.approx(0.005) and com["diag_power_gain_vs_own_end_se"] == pytest.approx(math.hypot(0.01, 0.01))
    fis = by[("TEST_THEN_POOL", "ttp_a0.2_fisher")]
    assert fis["reference"] == "no_borrow" and fis["diag_own_end"] == "ttp_a1" and sam["diag_own_end"] is None
    # NO_BORROW: the trial-only threshold family against the 0.975 rule
    assert by[("NO_BORROW", "nb_p0.95")]["power_gain"] == pytest.approx(0.08) and by[("NO_BORROW", "no_borrow")]["zero_end"]


def test_borrowed_patients_and_half_borrowing_drift():
    by = _by(J.summarize_joint(_grid(), "toy")[0])
    sam = by[("SAM", "sam_d0.2sd_q0.3")]
    # over no borrowing at the same drift (0 in a real run, with SE 0; here 0 with SE 0.1, so the SEs add)
    assert sam["borrowed_drift0"] == pytest.approx(20.0) and sam["borrowed_drift0_se"] == pytest.approx(math.hypot(0.1, 0.1))
    # negative side: 6 < 10 at -0.25; interpolated between (0, 20) and (-0.25, 6) at 0.25 x 10 / 14
    assert sam["half_borrowing_drift_neg"] == 0.25 and sam["half_borrowing_drift_neg_interp"] == pytest.approx(0.25 * 10 / 14)
    # positive side: 12 is still above half at 0.25, 4 at 0.5: between them at 0.25 + 0.25 x (12 - 10) / 8
    assert sam["half_borrowing_drift_pos"] == 0.5 and sam["half_borrowing_drift_pos_interp"] == pytest.approx(0.3125)
    # over no borrowing: the commensurate setting holds 8 at every drift (10 over its own end, whose flat logit prior is
    # 2 below Beta(1, 1): a diagnostic), and never backs off
    com = by[("COMMENSURATE", "commensurate_T10_g1")]
    assert com["borrowed_drift0"] == pytest.approx(8.0) and com["borrowed_drift0_se"] == pytest.approx(math.hypot(0.1, 0.1))
    assert com["diag_borrowed_drift0_vs_own_end"] == pytest.approx(10.0)
    assert com["half_borrowing_drift_neg"] is None and com["half_borrowing_note_neg"] == "not below half within the window"
    assert by[("PP_FIXED", "pp_m12")]["half_borrowing_note_pos"] == "not below half within the window"
    assert by[("SAM", "no_borrow")]["borrowed_drift0"] == 0.0 and by[("SAM", "no_borrow")]["half_borrowing_note_neg"].startswith("under 0.5")
    # no borrowed patients in the summary (an older grid): the metrics still work, the borrowing columns say why they are empty
    rows = _grid()
    for r in rows:
        r["mean_borrowed_patients"] = ""
    by2 = _by(J.summarize_joint(rows, "toy")[0])
    assert by2[("SAM", "sam_d0.2sd_q0.3")]["status"] == "ok" and by2[("SAM", "sam_d0.2sd_q0.3")]["borrowed_drift0"] is None
    assert by2[("SAM", "sam_d0.2sd_q0.3")]["half_borrowing_note_pos"] == "no borrowed patients at drift 0 in the summary"


def test_frontier_budgets_and_certification_list():
    settings, budgets, cert = J.summarize_joint(_grid(), "toy")
    by = _by(settings)
    front = {c for (m, c), r in by.items() if m == "SAM" and r["on_frontier"]}
    assert front == {"no_borrow", "sam_d0.5sd_q0.01", "sam_d0.2sd_q0.3"}                       # sam_d0.05sd_q1 is dominated
    b = {(x["method"], x["budget"]): x for x in budgets}
    assert b[("SAM", 0.01)]["best_config"] == "sam_d0.5sd_q0.01" and b[("SAM", 0.01)]["power_gain"] == pytest.approx(0.01)
    assert b[("SAM", 0.025)]["best_config"] == "sam_d0.5sd_q0.01"                                 # +3.5 points: over budget
    assert b[("SAM", 0.05)]["best_config"] == "sam_d0.2sd_q0.3" and b[("SAM", 0.05)]["n_within"] == 3   # over all settings, not a ladder
    assert b[("SAM", 0.05)]["type1_increase_drift"] == -0.5 and b[("SAM", 0.05)]["n_settings"] == 4
    # against no borrowing the commensurate settings cost 4.5 and 5 points (its own end is already 4.5 above): nothing
    # within +1 or +2.5, T = 10 within +5
    assert b[("COMMENSURATE", 0.01)]["best_config"] is None and b[("COMMENSURATE", 0.025)]["best_config"] is None
    assert b[("COMMENSURATE", 0.05)]["best_config"] == "commensurate_T10_g1" and b[("COMMENSURATE", 0.05)]["reference"] == "no_borrow"
    assert b[("COMMENSURATE", 0.05)]["type1_worst"] == pytest.approx(0.075)                  # the absolute worst type I beside the cost
    sam_cert = [r for r in cert if r["method"] == "SAM"]
    assert [r["config"] for r in sam_cert] == ["no_borrow", "sam_d0.5sd_q0.01", "sam_d0.2sd_q0.3"] and [r["frontier_rank"] for r in sam_cert] == [1, 2, 3]
    assert all(r["design"] == "homog3" and r["experiment"] == "conditional" and r["history"] == "h1" and r["n_control"] == "20" for r in cert)
    # a frontier setting above the type I limit stays out of the list
    _, _, cert2 = J.summarize_joint(_grid(), "toy", frontier_max_type1=0.05)
    assert not [r for r in cert2 if r["method"] == "COMMENSURATE"] and [r["config"] for r in cert2 if r["method"] == "SAM"] == ["no_borrow", "sam_d0.5sd_q0.01"]


def test_spread_keeps_both_ends_and_spaces_the_rest():
    pts = [{"type1_worst": x, "power_drift0": x} for x in (0.02, 0.021, 0.022, 0.023, 0.03, 0.04, 0.05, 0.06, 0.07, 0.08, 0.09, 0.10)]
    got = [p["type1_worst"] for p in J.spread(pts, 8)]
    assert len(got) == 8 and got[0] == 0.02 and got[-1] == 0.10 and got == sorted(got)
    assert got.count(0.021) + got.count(0.022) + got.count(0.023) <= 1                       # the cluster near 0.02 is thinned
    assert J.spread(pts[:5], 8) == pts[:5]


def test_incomplete_settings_are_kept_and_never_chosen():
    rows = [r for r in _grid() if not (r["config"] == "sam_d0.2sd_q0.3" and r["hist_shift_sd"] == "0.25")]
    settings, budgets, cert = J.summarize_joint(rows, "toy", drifts=list(DRIFTS))
    r = _by(settings)[("SAM", "sam_d0.2sd_q0.3")]
    assert r["status"] == "incomplete" and "null at drift 0.25" in r["missing"] and not r["on_frontier"]
    assert all(x["best_config"] != "sam_d0.2sd_q0.3" for x in budgets) and all(x["config"] != "sam_d0.2sd_q0.3" for x in cert)


def test_heatmaps_per_method_with_facets(tmp_path):
    settings, _, _ = J.summarize_joint(_grid(), "toy")
    paths = J.plot_heatmaps(settings, "toy", ("h1", "20"), tmp_path)
    names = {p.name for p in paths}
    for m in ("RMAP", "SAM", "DISCOUNT_PRIOR", "COMMENSURATE", "TEST_THEN_POOL"):
        assert {f"heat_toy_{m}_h1_20_type1.png", f"heat_toy_{m}_h1_20_power.png"} <= names
    assert not any("PP_FIXED" in n or "NO_BORROW" in n for n in names)                         # one parameter: no heat map
    assert all(p.stat().st_size > 5000 for p in paths)


def test_cli_declares_the_window_drifts(tmp_path, monkeypatch, capsys):
    import csv
    rows = [r for r in _grid() if r["hist_shift_sd"] in ("-0.5", "0.0", "0.5")]      # 3 of the 9 window drifts simulated
    path = tmp_path / "oc_summary.csv"
    with open(path, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
    monkeypatch.setattr(sys, "argv", ["joint_summarize.py", str(path), "--grid", "toy", "--out", str(tmp_path / "o"), "--no-heatmaps"])
    J.main()
    settings = list(csv.DictReader(open(tmp_path / "o" / "toy_joint_settings.csv")))
    assert settings and all(r["status"] == "incomplete" for r in settings)               # the missing drifts are caught
    monkeypatch.setattr(sys, "argv", ["joint_summarize.py", str(path), "--grid", "toy", "--out", str(tmp_path / "o2"), "--no-heatmaps",
                                      "--drifts=-0.5,0,0.5"])
    J.main()
    settings = list(csv.DictReader(open(tmp_path / "o2" / "toy_joint_settings.csv")))
    assert any(r["status"] == "ok" for r in settings) and (tmp_path / "o2" / "toy_joint_frontier.csv").exists()
    assert "settings in the certification list" in capsys.readouterr().out


def test_a_reference_against_itself_is_zero_with_se_zero():
    by = _by(J.summarize_joint(_grid(), "toy")[0])
    for key in (("SAM", "no_borrow"), ("NO_BORROW", "no_borrow")):
        assert by[key]["config"] == by[key]["reference"]
        assert by[key]["borrowed_drift0"] == 0.0 and by[key]["borrowed_drift0_se"] == 0.0, key   # round 1: it kept the setting's own SE
    for key in (("COMMENSURATE", "commensurate_noext"), ("TEST_THEN_POOL", "ttp_a1")):      # the own end against itself, diagnostic
        assert by[key]["config"] == by[key]["diag_own_end"] and by[key]["diag_borrowed_drift0_vs_own_end"] == 0.0
        assert by[key]["diag_type1_increase_max_vs_own_end"] == 0.0 and by[key]["diag_type1_increase_max_vs_own_end_se"] == 0.0
    assert by[("COMMENSURATE", "commensurate_T10_g1")]["borrowed_drift0_se"] == pytest.approx(math.hypot(0.1, 0.1))


def test_a_list_of_one_keeps_the_most_powerful_and_fewer_is_refused(tmp_path, monkeypatch):
    _, _, cert = J.summarize_joint(_grid(), "toy", frontier_max=1)                 # round 1: ZeroDivisionError
    assert [r["config"] for r in cert if r["method"] == "SAM"] == ["sam_d0.2sd_q0.3"]   # the highest power under the cap
    assert all(sum(1 for r in cert if r["method"] == m) == 1 for m in {r["method"] for r in cert})
    pts = [{"type1_worst": t, "power_drift0": p} for t, p in ((0.02, 0.30), (0.04, 0.38), (0.06, 0.45))]
    assert J.spread(pts, 1) == [pts[-1]] and J.spread(pts, 2) == [pts[0], pts[-1]]
    for bad in (0, -1):
        with pytest.raises(ValueError, match="at least"):
            J.summarize_joint(_grid(), "toy", frontier_max=bad)
        with pytest.raises(ValueError, match="at least"):
            J.spread(pts, bad)
    monkeypatch.setattr(sys, "argv", ["joint_summarize.py", "x.csv", "--grid", "toy", "--out", str(tmp_path), "--frontier-max", "0"])
    with pytest.raises(SystemExit):                                                  # refused by the argument parser
        J.main()


def test_the_list_carries_the_screening_map_priors():
    rows = _grid()
    for r in rows:
        if r["method"] == "RMAP":
            r["map_priors_digest"], r["map_cache"] = "d1", "/job/map_cache.rds"
    _, _, cert = J.summarize_joint(rows, "toy")
    assert {(r["screen_map_priors_digest"], r["screen_map_cache"]) for r in cert} == {("d1", "/job/map_cache.rds")}
    # results that held different MAP priors, or a result without a digest: no single provenance, left empty
    for change in ({"map_priors_digest": "d2"}, {"map_priors_digest": ""}):
        rows2 = [dict(r) for r in rows]
        next(r for r in rows2 if r["method"] == "RMAP").update(change)
        _, _, cert2 = J.summarize_joint(rows2, "toy")
        assert {r["screen_map_priors_digest"] for r in cert2} == {""}


# ---- percentage-point scale: left (history worse) and right (history better) reported separately ------------------------
PPD = (-10.0, -5.0, 0.0, 5.0, 10.0)


def _pp_grid():
    """Rates by drift in points for the null and the effect; borrowed patients by drift; test-then-pool's alpha 0.2 chi-square
    setting has its paired differences against ttp_a1 (the simulator's paired column), the Fisher one does not."""
    const = lambda v: {d: v for d in PPD}
    nb_null, nb_pow = const(0.025), {-10.0: 0.40, -5.0: 0.35, 0.0: 0.30, 5.0: 0.25, 10.0: 0.20}
    a1_null, a1_pow = const(0.05), const(0.33)
    spec = {  # config: (method, null, power, borrowed, paired against ttp_a1)
        "no_borrow": ("NO_BORROW", nb_null, nb_pow, const(0.0), False),
        "full_pool": ("FULL_POOL", {-10.0: 0.30, -5.0: 0.12, 0.0: 0.03, 5.0: 0.005, 10.0: 0.001}, {-10.0: 0.95, -5.0: 0.85, 0.0: 0.65, 5.0: 0.40, 10.0: 0.15}, const(300.0), False),
        "pp_m0": ("PP_FIXED", nb_null, nb_pow, const(0.0), False),
        "pp_m12": ("PP_FIXED", {-10.0: 0.06, -5.0: 0.04, 0.0: 0.025, 5.0: 0.015, 10.0: 0.01}, {-10.0: 0.55, -5.0: 0.45, 0.0: 0.38, 5.0: 0.30, 10.0: 0.17}, const(12.0), False),
        "sam_d0.2sd_q0.3": ("SAM", {-10.0: 0.03, -5.0: 0.045, 0.0: 0.025, 5.0: 0.02, 10.0: 0.025}, {-10.0: 0.42, -5.0: 0.44, 0.0: 0.40, 5.0: 0.28, 10.0: 0.19},
                            {-10.0: 2.0, -5.0: 6.0, 0.0: 20.0, 5.0: 12.0, 10.0: 4.0}, False),
        "ttp_a1": ("TEST_THEN_POOL", a1_null, a1_pow, const(0.0), True),
        "ttp_a0.2_chisq": ("TEST_THEN_POOL", {-10.0: 0.07, -5.0: 0.09, 0.0: 0.05, 5.0: 0.03, 10.0: 0.04}, {-10.0: 0.50, -5.0: 0.52, 0.0: 0.48, 5.0: 0.30, 10.0: 0.25}, const(150.0), True),
        "ttp_a0.2_fisher": ("TEST_THEN_POOL", {-10.0: 0.05, -5.0: 0.06, 0.0: 0.05, 5.0: 0.05, 10.0: 0.05}, {-10.0: 0.50, -5.0: 0.50, 0.0: 0.45, 5.0: 0.32, 10.0: 0.30}, const(140.0), False),
    }
    rows = []
    for config, (method, null, pw, bp, paired) in spec.items():
        for eff, rates, nb, a1 in (("0.0", null, nb_null, a1_null), ("0.4", pw, nb_pow, a1_pow)):
            for d in PPD:
                rows.append({"history": "h1", "n_control": "20", "design": "homog3", "experiment": "conditional", "config": config, "method": method,
                             "effect_sd": eff, "drift_scale": "pp", "drift_pp": str(d), "hist_shift_sd": str(d / 100 / 0.4583),
                             "rejection_rate": str(rates[d]), "rejection_rate_mc_se": "0.01", "rejection_diff_vs_reference": str(rates[d] - nb[d]),
                             "rejection_diff_mc_se": "0.005", "reference_config": "no_borrow", "reps": "500",
                             "mean_borrowed_patients": str(bp[d]), "borrowed_patients_mc_se": "0.1",
                             "paired": json.dumps([{"reference": "ttp_a1", "rejection_diff": rates[d] - a1[d], "rejection_diff_mc_se": 0.004}]) if paired else ""})
    return rows


def _pp(windows=(5.0, 10.0), **kw):
    return J.summarize_joint_pp(_pp_grid(), "toy", windows, PPD, **kw)


def _at(settings, config, window, method=None):
    return next(r for r in settings if r["config"] == config and r["window"] == window and (method is None or r["method"] == method))


def test_pp_left_and_right_sides_by_hand():
    settings, budgets, wide, cert = _pp()
    r = _at(settings, "pp_m12", 10.0)
    assert r["status"] == "ok" and r["reference"] == "no_borrow" and r["drifts"] == "-10,-5,0,5,10"
    assert r["left_worst_type1"] == pytest.approx(0.06) and r["left_worst_drift"] == -10.0
    assert r["left_type1_rise"] == pytest.approx(0.035) and r["left_type1_rise_drift"] == -10.0 and r["left_rise_paired"] is True
    assert r["power_drift0"] == pytest.approx(0.38) and r["power_gain0"] == pytest.approx(0.08) and r["power_gain0_se"] == pytest.approx(0.005)
    assert r["right_lowest_power"] == pytest.approx(0.17) and r["right_lowest_power_drift"] == 10.0
    assert r["right_power_loss"] == pytest.approx(0.03) and r["right_power_loss_drift"] == 10.0 and r["right_loss_paired"] is True
    w5 = _at(settings, "pp_m12", 5.0)                                               # the narrower window sees only -5 .. +5
    assert w5["left_worst_type1"] == pytest.approx(0.04) and w5["left_type1_rise"] == pytest.approx(0.015) and w5["left_type1_rise_drift"] == -5.0
    assert w5["right_lowest_power"] == pytest.approx(0.30) and w5["right_power_loss"] == pytest.approx(-0.05) and w5["right_power_loss_drift"] == 5.0
    sam = _at(settings, "sam_d0.2sd_q0.3", 10.0)                                    # not monotone: the worst type I sits inside the window
    assert sam["left_worst_type1"] == pytest.approx(0.045) and sam["left_worst_drift"] == -5.0 and sam["right_power_loss"] == pytest.approx(0.01)
    assert sam["borrowed_drift0"] == pytest.approx(20.0) and sam["half_borrowing_drift_neg"] == 5.0 and sam["half_borrowing_drift_neg_interp"] == pytest.approx(5 * 10 / 14)
    assert sam["half_borrowing_drift_pos"] == 10.0 and sam["half_borrowing_drift_pos_interp"] == pytest.approx(6.25)
    assert _at(settings, "sam_d0.2sd_q0.3", 5.0)["half_borrowing_note_pos"] == "not below half within the window"
    fp = _at(settings, "full_pool", 10.0)
    assert fp["method"] == "FULL_POOL" and fp["left_type1_rise"] == pytest.approx(0.275) and fp["right_power_loss"] == pytest.approx(0.05)
    # test-then-pool against no borrowing, paired (the simulator's default reference) ...
    chi = _at(settings, "ttp_a0.2_chisq", 10.0)
    assert chi["reference"] == "no_borrow" and chi["left_type1_rise"] == pytest.approx(0.065) and chi["left_type1_rise_drift"] == -5.0
    assert chi["left_rise_paired"] is True and chi["left_type1_rise_se"] == pytest.approx(0.005) and chi["power_gain0"] == pytest.approx(0.18)
    assert chi["right_power_loss"] == pytest.approx(-0.05) and chi["right_loss_paired"] is True
    # ... and from its own never-pool end only as a diagnostic: paired from the simulator's paired column, or unpaired
    assert chi["diag_own_end"] == "ttp_a1" and chi["diag_left_type1_rise_vs_own_end"] == pytest.approx(0.04)
    assert chi["diag_left_rise_vs_own_end_paired"] is True and chi["diag_left_type1_rise_vs_own_end_se"] == pytest.approx(0.004)
    assert chi["diag_power_gain0_vs_own_end"] == pytest.approx(0.15) and chi["diag_right_power_loss_vs_own_end"] == pytest.approx(0.08)
    assert chi["diag_right_power_loss_vs_own_end_drift"] == 10.0 and chi["diag_right_loss_vs_own_end_paired"] is True
    assert chi["diag_own_end_left_worst_type1"] == pytest.approx(0.05) and chi["diag_own_end_power_drift0"] == pytest.approx(0.33)
    fis = _at(settings, "ttp_a0.2_fisher", 10.0)
    assert fis["left_type1_rise"] == pytest.approx(0.035) and fis["left_rise_paired"] is True and fis["right_power_loss"] == pytest.approx(-0.07)
    assert fis["diag_left_type1_rise_vs_own_end"] == pytest.approx(0.01) and fis["diag_left_rise_vs_own_end_paired"] is False
    assert fis["diag_left_type1_rise_vs_own_end_se"] == pytest.approx(math.hypot(0.01, 0.01)) and fis["diag_right_power_loss_vs_own_end"] == pytest.approx(0.03)
    a1 = _at(settings, "ttp_a1", 10.0)
    assert a1["left_type1_rise"] == pytest.approx(0.025) and a1["power_gain0"] == pytest.approx(0.03)   # the Wald end is 2.5 points up
    assert (a1["diag_left_type1_rise_vs_own_end"], a1["diag_left_type1_rise_vs_own_end_se"], a1["diag_right_power_loss_vs_own_end"]) == (0.0, 0.0, 0.0)


def test_pp_budgets_primary_side_by_side_with_one_point_extra():
    _, budgets, wide, _ = _pp()
    b = {(x["method"], x["window"], x["budget"]): x for x in budgets}
    assert b[("PP_FIXED", 10.0, 0.025)]["best_config"] == "pp_m0" and b[("PP_FIXED", 10.0, 0.05)]["best_config"] == "pp_m12"
    five = b[("PP_FIXED", 10.0, 0.05)]                                               # the chosen setting's right-side cost next to it
    assert five["power_gain0"] == pytest.approx(0.08) and five["right_power_loss"] == pytest.approx(0.03) and five["right_power_loss_drift"] == 10.0
    assert b[("PP_FIXED", 5.0, 0.025)]["best_config"] == "pp_m12" and b[("PP_FIXED", 5.0, 0.01)]["best_config"] == "pp_m0"
    assert b[("SAM", 10.0, 0.025)]["best_config"] == "sam_d0.2sd_q0.3" and b[("SAM", 10.0, 0.01)]["best_config"] == "no_borrow"
    assert {x["primary"] for x in budgets if x["budget"] in (0.025, 0.05)} == {True} and {x["primary"] for x in budgets if x["budget"] == 0.01} == {False}
    w = next(x for x in wide if x["method"] == "PP_FIXED" and x["window"] == 10.0)
    keys = list(w)
    first = lambda prefix: next(i for i, k in enumerate(keys) if k.startswith(prefix))
    assert first("b2.5_") < first("b5_") < first("extra_b1_")                     # +2.5 and +5 side by side, +1 after them
    assert w["b2.5_best_config"] == "pp_m0" and w["b5_best_config"] == "pp_m12" and w["b5_right_power_loss"] == pytest.approx(0.03)
    assert w["extra_b1_best_config"] == "pp_m0" and w["n_settings"] == 2


def test_pp_frontier_with_the_right_side_loss_and_the_list():
    settings, _, _, cert = _pp()
    front = {(r["method"], r["config"]) for r in settings if r["window"] == 10.0 and r["on_frontier"]}
    assert ("TEST_THEN_POOL", "ttp_a0.2_fisher") in front and ("TEST_THEN_POOL", "ttp_a0.2_chisq") in front
    assert {c for m, c in front if m == "PP_FIXED"} == {"pp_m0", "pp_m12"}
    assert all(r["right_power_loss"] is not None for r in settings if r["on_frontier"])
    lst = [r for r in cert if r["window"] == 10.0 and r["method"] == "PP_FIXED"]
    assert [r["config"] for r in lst] == ["pp_m0", "pp_m12"] and {r["drift_scale"] for r in cert} == {"pp"}
    assert lst[1]["right_power_loss"] == pytest.approx(0.03) and lst[1]["left_worst_type1"] == pytest.approx(0.06)
    with pytest.raises(ValueError, match="positive"):
        _pp(windows=(0.0, 10.0))
    rows = [r for r in _pp_grid() if not (r["config"] == "pp_m12" and r["drift_pp"] == "10.0" and r["effect_sd"] == "0.4")]
    s2, _, _, _ = J.summarize_joint_pp(rows, "toy", (5.0, 10.0), PPD)
    assert _at(s2, "pp_m12", 10.0)["status"] == "incomplete" and "the effect at +10 points" in _at(s2, "pp_m12", 10.0)["missing"]
    assert _at(s2, "pp_m12", 5.0)["status"] == "ok"                                 # the 5-point window does not need it


def test_pp_command_line_files_and_heat_maps(tmp_path, monkeypatch, capsys):
    import csv
    path = tmp_path / "oc_summary.csv"
    rows = _pp_grid()
    with open(path, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
    out = tmp_path / "o"
    monkeypatch.setattr(sys, "argv", ["joint_summarize.py", str(path), "--grid", "toy", "--out", str(out), "--windows", "5,10",
                                      "--drifts=-10,-5,0,5,10", "--heatmap-windows", "10"])
    J.main()
    for f in ("settings", "budgets", "budgets_wide", "frontier", "frontier_points"):
        assert (out / f"toy_joint_{f}.csv").stat().st_size > 0, f
    pts = list(csv.DictReader(open(out / "toy_joint_frontier_points.csv")))
    assert pts and all(p["right_power_loss"] != "" for p in pts)
    names = {p.name for p in out.glob("heat_*.png")}
    assert {f"heat_toy_TEST_THEN_POOL_h1_20_w10_{m}.png" for m in ("type1", "power", "right_loss")} <= names   # type I on both sides
    assert not any("_w5_" in n for n in names) and "percentage points" in capsys.readouterr().out
    mixed = rows + [dict(rows[0], drift_scale="", drift_pp="", config="nb_p0.95")]
    with open(path, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0])); w.writeheader(); w.writerows(mixed)
    with pytest.raises(SystemExit, match="one drift scale"):
        J.main()


def test_budgets_are_against_no_borrowing_not_the_inflated_own_end():
    """Test-then-pool's never-pool end (a Wald test) is 2.5 points above no borrowing on the left side in the toy grid. Against
    no borrowing (the primary budget) its settings cost more than against that end, so the budgets choose differently; the
    own-end numbers stay as diagnostics. Each budget row carries the absolute worst type I error beside the rise."""
    settings, budgets, wide, _ = _pp()
    b = {(x["method"], x["window"], x["budget"]): x for x in budgets}
    assert b[("TEST_THEN_POOL", 10.0, 0.01)]["best_config"] is None                     # every setting costs more than 1 point
    assert b[("TEST_THEN_POOL", 10.0, 0.025)]["best_config"] == "ttp_a1"                # the Wald end itself: +2.5 points
    assert b[("TEST_THEN_POOL", 10.0, 0.05)]["best_config"] == "ttp_a0.2_fisher"
    five = b[("TEST_THEN_POOL", 10.0, 0.05)]
    assert (five["reference"], five["left_type1_rise"], five["left_worst_type1"], five["power_gain0"]) == ("no_borrow", pytest.approx(0.035),
                                                                                                         pytest.approx(0.06), pytest.approx(0.15))
    keys = list(five)
    assert keys.index("left_worst_type1") == keys.index("left_type1_rise") + 1
    w = next(x for x in wide if x["method"] == "TEST_THEN_POOL" and x["window"] == 10.0)
    wk = list(w)
    assert wk.index("b5_left_worst_type1") == wk.index("b5_left_type1_rise") + 1 and w["b5_left_worst_type1"] == pytest.approx(0.06)
    # what the budgets would pick against the own end, from the diagnostic columns: another setting at every budget
    ttp = [r for r in settings if r["method"] == "TEST_THEN_POOL" and r["window"] == 10.0 and r["status"] == "ok"]
    def own_pick(budget):
        within = [r for r in ttp if r["diag_left_type1_rise_vs_own_end"] <= budget + 1e-12]
        return max(within, key=lambda r: r["diag_power_gain0_vs_own_end"])["config"] if within else None
    assert (own_pick(0.01), own_pick(0.025), own_pick(0.05)) == ("ttp_a0.2_fisher", "ttp_a0.2_fisher", "ttp_a0.2_chisq")
    assert [b[("TEST_THEN_POOL", 10.0, x)]["best_config"] for x in (0.01, 0.025, 0.05)] != [own_pick(x) for x in (0.01, 0.025, 0.05)]
    # the SD-unit summary follows the same rule: against no borrowing +2.5 keeps the Wald end, against the end it would not
    sd = _by(J.summarize_joint(_grid(), "toy")[0])
    sdb = {(x["method"], x["budget"]): x for x in J.summarize_joint(_grid(), "toy")[1]}
    assert sdb[("TEST_THEN_POOL", 0.025)]["best_config"] == "ttp_a1" and sdb[("TEST_THEN_POOL", 0.025)]["reference"] == "no_borrow"
    chi_sd = sd[("TEST_THEN_POOL", "ttp_a0.2_chisq")]
    assert chi_sd["diag_type1_increase_max_vs_own_end"] == pytest.approx(0.015) and chi_sd["type1_increase_max"] == pytest.approx(0.04)


def test_reads_the_collectors_oc_summary(tmp_path, monkeypatch):
    """An oc_summary.csv written the way scripts/collect_oc.py writes it (track_s_row on simulate.R's results, pandas
    to_csv), for a percentage-point bundle: the summariser reads its columns (paired differences, the paired column's
    JSON, borrowed patients, the drift scale) and gets the primary and diagnostic numbers right."""
    import csv
    import pandas as pd
    from dynborrow.sim import track_s_binary as ts
    spec = importlib.util.spec_from_file_location("collect_oc_j", REPO_ROOT / "scripts" / "collect_oc.py")
    collect = importlib.util.module_from_spec(spec); spec.loader.exec_module(collect)
    bank = {"homog3": ts.load_bank(REPO_ROOT, "homog3")}
    specs, _, _ = ts.joint_pp_screening_bundle(bank, 1, "conditional", (20,), 500, ["no_borrow", "ttp_a1", "ttp_a0.2_chisq"])
    nb = lambda d, e: (0.30 - 0.005 * d) if e else 0.025
    rate = {"no_borrow": nb, "ttp_a1": lambda d, e: nb(d, e) + (0.03 if e else 0.025),
            "ttp_a0.2_chisq": lambda d, e: (nb(d, e) + 0.15 - 0.01 * max(d, 0)) if e else 0.05 + 0.003 * max(-d, 0)}
    rows = []
    for sp in specs:
        d, e = sp["design"]["drift_pp"], sp["design"]["effect_sd"] > 0
        res = []
        for c in sp["configurations"]:
            r = rate[c["config_id"]](d, e)
            res.append({"config_id": c["config_id"], "method_id": c["method_id"], "params": c["params"], "reps": 500, "fitted": 500, "failed": 0,
                        "rejection_rate": r, "rejection_mc_se": 0.01, "rejection_is": "power" if e else "type_I_error",
                        "rejection_diff_vs_reference": r - nb(d, e), "rejection_diff_mc_se": 0.005, "mean_borrowed_patients": 0.0,
                        "borrowed_patients_mc_se": 0.0, "paired_differences": [{"reference": "ttp_a1", "paired_n": 500,
                                                                                 "rejection_diff": r - rate["ttp_a1"](d, e), "rejection_diff_mc_se": 0.004}],
                        "seconds": 1.0})
        out = {"scenario": {k: v for k, v in sp.items() if k != "configurations"}, "endpoint": "binary", "history_mode": "fixed",
               "truth": {"true_effect": sp["p_treatment"] - sp["p_control"], "rule": {"probability": 0.975}}, "reference_config": "no_borrow",
               "results": res}
        rows += [collect.track_s_row(out, r) for r in res]
    path = tmp_path / "oc_summary.csv"
    pd.DataFrame(rows).to_csv(path, index=False)                                     # as collect_oc.py main() writes it
    monkeypatch.setattr(sys, "argv", ["joint_summarize.py", str(path), "--grid", "pilot", "--out", str(tmp_path / "o"), "--no-heatmaps"])
    J.main()
    got = {(r["config"], float(r["window"])): r for r in csv.DictReader(open(tmp_path / "o" / "pilot_joint_settings.csv"))}
    chi = got[("ttp_a0.2_chisq", 20.0)]
    assert chi["status"] == "ok" and chi["reference"] == "no_borrow" and float(chi["left_type1_rise"]) == pytest.approx(0.085)
    assert float(chi["left_worst_type1"]) == pytest.approx(0.11) and chi["left_rise_paired"] == "True"
    assert float(chi["diag_left_type1_rise_vs_own_end"]) == pytest.approx(0.06) and chi["diag_left_rise_vs_own_end_paired"] == "True"
    assert float(chi["power_gain0"]) == pytest.approx(0.15) and float(chi["diag_power_gain0_vs_own_end"]) == pytest.approx(0.12)
    assert float(got[("ttp_a0.2_chisq", 7.5)]["left_type1_rise"]) == pytest.approx(0.025 + 0.003 * 7.5)
    assert (tmp_path / "o" / "pilot_joint_budgets_wide.csv").stat().st_size > 0


DIAG_VALUES_SD = ("diag_own_end_type1_worst", "diag_own_end_power_drift0", "diag_type1_increase_max_vs_own_end",
                  "diag_type1_increase_max_vs_own_end_se", "diag_type1_increase_vs_own_end_drift", "diag_power_gain_vs_own_end",
                  "diag_power_gain_vs_own_end_se")
PRIMARY_SD = ("status", "type1_worst", "type1_worst_drift", "power_drift0", "type1_increase_max", "type1_increase_drift", "power_gain",
              "borrowed_drift0", "on_frontier")


def _blank(rows, config, effect, drift_key, drift, fields=("rejection_rate", "rejection_rate_mc_se", "rejection_diff_vs_reference")):
    for r in rows:
        if r["config"] == config and r["effect_sd"] == effect and r[drift_key] == drift:
            for f in fields:
                r[f] = ""
    return rows


def test_sd_diagnostics_never_break_on_a_missing_rate():
    """Codex round 1 on 4019080a: a blank null rate for commensurate_T10_g1 made the own-end diagnostic subtract None (a
    TypeError for the whole summary). The row is incomplete, as without the diagnostics; its diag_ values stay empty and
    every other row is unchanged."""
    base = _by(J.summarize_joint(_grid(), "toy")[0])
    got = _by(J.summarize_joint(_blank(_grid(), "commensurate_T10_g1", "0.0", "hist_shift_sd", "-0.5"), "toy")[0])
    t10 = got[("COMMENSURATE", "commensurate_T10_g1")]
    assert t10["status"] == "incomplete" and "null at drift -0.5" in t10["missing"] and t10["diag_own_end"] == "commensurate_noext"
    assert all(t10[k] is None for k in DIAG_VALUES_SD[2:])                         # the setting's cells are missing
    assert t10["diag_own_end_type1_worst"] == pytest.approx(0.07)                  # the own end's own numbers are still there
    for key, r in base.items():
        if key != ("COMMENSURATE", "commensurate_T10_g1"):
            assert {k: got[key].get(k) for k in PRIMARY_SD} == {k: r.get(k) for k in PRIMARY_SD}, key
    # a blank cell of the own end: the other settings keep their primary numbers and status, their diag_ values stay empty
    got2 = _by(J.summarize_joint(_blank(_grid(), "commensurate_noext", "0.0", "hist_shift_sd", "-0.5"), "toy")[0])
    t10 = got2[("COMMENSURATE", "commensurate_T10_g1")]
    assert {k: t10.get(k) for k in PRIMARY_SD} == {k: base[("COMMENSURATE", "commensurate_T10_g1")].get(k) for k in PRIMARY_SD}
    assert t10["status"] == "ok" and all(t10[k] is None for k in DIAG_VALUES_SD)
    assert got2[("COMMENSURATE", "commensurate_noext")]["status"] == "incomplete"
    # an SE alone missing (the rate is there): the primary row is complete as before, the unpaired diagnostic is not computed
    got3 = _by(J.summarize_joint(_blank(_grid(), "ttp_a0.2_chisq", "0.0", "hist_shift_sd", "0.5", ("rejection_rate_mc_se",)), "toy")[0])
    chi = got3[("TEST_THEN_POOL", "ttp_a0.2_chisq")]
    assert chi["status"] == "ok" and chi["type1_increase_max"] == base[("TEST_THEN_POOL", "ttp_a0.2_chisq")]["type1_increase_max"]
    assert chi["diag_type1_increase_max_vs_own_end"] is None and chi["diag_own_end_type1_worst"] == pytest.approx(0.05)


def test_pp_diagnostics_never_break_on_a_missing_rate():
    """The same on the percentage-point scale: a blank null rate of a test-then-pool setting, or of its own end, leaves the
    primary numbers as they are without the diagnostics and only the diag_ values empty; an unreadable paired column falls
    back to the unpaired approximation."""
    diag = ("diag_left_type1_rise_vs_own_end", "diag_power_gain0_vs_own_end", "diag_right_power_loss_vs_own_end")
    primary = ("status", "left_worst_type1", "left_type1_rise", "power_drift0", "power_gain0", "right_lowest_power", "right_power_loss", "on_frontier")
    base, _, _, _ = _pp()
    rows = _blank(_pp_grid(), "ttp_a0.2_chisq", "0.0", "drift_pp", "-5.0", ("rejection_rate", "rejection_rate_mc_se", "rejection_diff_vs_reference", "paired"))
    got, _, _, _ = J.summarize_joint_pp(rows, "toy", (5.0, 10.0), PPD)
    for w in (5.0, 10.0):
        chi = _at(got, "ttp_a0.2_chisq", w)
        assert chi["status"] == "incomplete" and all(chi[k] is None for k in diag) and chi["diag_own_end"] == "ttp_a1"
        for r in base:
            if r["window"] == w and r["config"] != "ttp_a0.2_chisq":
                g = _at(got, r["config"], w, r["method"])
                assert {k: g.get(k) for k in primary} == {k: r.get(k) for k in primary}, (r["config"], w)
    got2, _, _, _ = J.summarize_joint_pp(_blank(_pp_grid(), "ttp_a1", "0.0", "drift_pp", "-5.0"), "toy", (5.0, 10.0), PPD)
    fis, fis0 = _at(got2, "ttp_a0.2_fisher", 10.0), _at(base, "ttp_a0.2_fisher", 10.0)
    assert {k: fis.get(k) for k in primary} == {k: fis0.get(k) for k in primary} and fis["status"] == "ok"
    assert all(fis[k] is None for k in diag) and fis["diag_own_end_left_worst_type1"] is None and _at(got2, "ttp_a1", 10.0)["status"] == "incomplete"
    rows3 = _pp_grid()
    for r in rows3:
        if r["config"] == "ttp_a0.2_chisq":
            r["paired"] = "not json"
    chi3 = _at(J.summarize_joint_pp(rows3, "toy", (10.0,), PPD)[0], "ttp_a0.2_chisq", 10.0)
    assert chi3["diag_left_type1_rise_vs_own_end"] == pytest.approx(0.04) and chi3["diag_left_rise_vs_own_end_paired"] is False
