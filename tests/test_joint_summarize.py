"""benchmark/param_sensitivity/joint_summarize.py: the joint grids' settings, frontier, budget read-offs, borrowed patients
and half-borrowing drifts, heat maps and the certification list, checked on a small hand-made grid."""
import importlib.util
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
    # a zero end that is another analysis is the reference (unpaired SE), as in summarize.py
    com = by[("COMMENSURATE", "commensurate_T10_g1")]
    assert com["reference"] == "commensurate_noext" and com["power_gain"] == pytest.approx(0.10) and com["type1_increase_max"] == pytest.approx(0.005)
    assert com["power_gain_se"] == pytest.approx(math.hypot(0.01, 0.01)) and com["reference_type1_worst"] == pytest.approx(0.07)
    assert by[("TEST_THEN_POOL", "ttp_a0.2_fisher")]["reference"] == "ttp_a1"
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
    # over the reference: the commensurate setting holds 8 - (-2) = 10 at every drift, and never backs off
    com = by[("COMMENSURATE", "commensurate_T10_g1")]
    assert com["borrowed_drift0"] == pytest.approx(10.0) and com["borrowed_drift0_se"] == pytest.approx(math.hypot(0.1, 0.1))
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
    assert b[("COMMENSURATE", 0.01)]["best_config"] == "commensurate_T10_g1" and b[("COMMENSURATE", 0.01)]["reference"] == "commensurate_noext"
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
    for key in (("COMMENSURATE", "commensurate_noext"), ("TEST_THEN_POOL", "ttp_a1"), ("SAM", "no_borrow"), ("NO_BORROW", "no_borrow")):
        assert by[key]["config"] == by[key]["reference"]
        assert by[key]["borrowed_drift0"] == 0.0 and by[key]["borrowed_drift0_se"] == 0.0, key   # round 1: it kept the setting's own SE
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
