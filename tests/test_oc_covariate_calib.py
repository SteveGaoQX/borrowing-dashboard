"""Covariate methods at a matched type I error (scripts/calibrate_oc_covariate.py, examples/oc_full/covariate_calib_v1):
the task table, the fixed history and the drift / effect algebra measured from it, common random numbers across
scenarios, the ladders against the register, the committed results and calibration, and a small end-to-end run (fixed
history appended by the R simulator; PSCL decided by the Wald form of the rule)."""
import importlib.util
import json
import shutil

import numpy as np
import pandas as pd
import pytest

from dynborrow import REPO_ROOT
from dynborrow.register import MethodRegister
from dynborrow.sim.participants import simulate_participants

DEST = REPO_ROOT / "examples" / "oc_full" / "covariate_calib_v1"


@pytest.fixture(scope="module")
def cc():
    spec = importlib.util.spec_from_file_location("calibrate_oc_covariate", REPO_ROOT / "scripts" / "calibrate_oc_covariate.py")
    mod = importlib.util.module_from_spec(spec); spec.loader.exec_module(mod)
    return mod


def test_task_table(cc):
    tasks = cc.tasks()
    assert len(tasks) == 2 * 2 * (9 + 1) * 5 == 200 and len({t["task_id"] for t in tasks}) == 200
    assert {t["family"] for t in tasks[160:]} == {"pscl_fine"} and "pscl_fine" not in {t["family"] for t in tasks[:160]}   # task numbers kept
    assert {t["drift"] for t in tasks if t["effect_sd"] == 0} == set(cc.DRIFTS) and max(map(abs, cc.DRIFTS)) == 0.5
    assert {(t["drift"], t["effect_sd"]) for t in tasks if t["effect_sd"] > 0} == {(0.0, 0.4)}


def test_drift_and_effect_are_measured_from_the_fixed_history(cc):
    for ep, hs in cc.HISTORIES.items():
        for name in hs:
            h = cc.history(ep, name)
            assert h["n"] == 300 and (h["rows"].source == "historical").all() and h["rows"].equals(cc.history.__wrapped__(ep, name)["rows"])
            for s in cc.DRIFTS:
                sc = cc.scenario(ep, name, s, 0.0)
                assert (h["anchor"] - sc["true_control"]) / h["sd"] == pytest.approx(s, abs=1e-9) and sc["true_effect"] == 0
            pw = cc.scenario(ep, name, 0.0, cc.EFFECT_SD)
            assert pw["true_effect"] / h["sd"] == pytest.approx(cc.EFFECT_SD, abs=1e-9)
            if ep == "continuous":   # realised intercept: the history's mean residual under the true slopes
                lin = h["rows"][["x1", "x2", "x3", "x4"]].to_numpy() @ np.asarray(h["base"].beta)
                assert h["intercept"] == pytest.approx(float(np.mean(h["rows"].outcome - lin)))
                assert h["sd"] == pytest.approx(7.1079, abs=1e-4)


def test_common_random_numbers_across_scenarios(cc):
    """Replicate r has the same current-trial covariates (and, for continuous, the same residuals) at every drift and
    effect: only the intercept and the treatment shift move."""
    a = simulate_participants(cc.scenario("continuous", "imbalanced", -0.5, 0.0)["scenario_obj"], cc.REP_SEED0["continuous"] + 7)
    b = simulate_participants(cc.scenario("continuous", "imbalanced", 0.25, 0.4)["scenario_obj"], cc.REP_SEED0["continuous"] + 7)
    cur = (a.source == "current")
    assert a.loc[cur, ["x1", "x2", "x3", "x4", "arm"]].equals(b.loc[cur, ["x1", "x2", "x3", "x4", "arm"]])
    sa = cc.scenario("continuous", "imbalanced", -0.5, 0.0)["scenario_obj"]; sb = cc.scenario("continuous", "imbalanced", 0.25, 0.4)["scenario_obj"]
    shift = np.where(a.loc[cur, "arm"] == "treatment", sb.b0 + sb.gamma - sa.b0, sb.b0 - sa.b0)
    assert np.allclose(b.loc[cur, "outcome"] - a.loc[cur, "outcome"], shift, atol=2e-6)


def test_ladders_are_valid_register_parameters(cc):
    reg = MethodRegister()
    for ep, hs in cc.HISTORIES.items():
        for name in hs:
            ps = cc.configurations(ep, name, "ps_sam"); pscl = cc.configurations(ep, name, "pscl")
            assert [x["method_id"] for x in pscl] == ["NO_BORROW"] + ["PSCL"] * len(cc.PSCL_A)
            n_ps = len(cc.PS_SAM_DELTA_SD) * len(cc.TRIMS) * (2 if ep == "continuous" else 1)
            assert [x["method_id"] for x in ps] == ["NO_BORROW", "FULL_POOL"] + ["PS_SAM"] * n_ps
            odds = [x for fam in ("ps_sam_odds_t10", "ps_sam_odds_t01") for x in cc.configurations(ep, name, fam) if x["method_id"] == "PS_SAM"]
            assert len(odds) == len(cc.ODDS_DELTA_SD) * len(cc.ODDS) * len(cc.TRIMS) * (2 if ep == "continuous" else 1)
            assert {x["params"]["prior_odds"] for x in odds} == set(cc.ODDS) and all(x["config_id"].endswith(f"_o{x['params']['prior_odds']:g}") for x in odds)
            ids = [x["config_id"] for fam in cc.ALL_FAMILIES for x in cc.configurations(ep, name, fam) if x["config_id"] != "no_borrow"]
            assert len(ids) == len(set(ids))                                   # every setting in exactly one family
            for x in ps + pscl + odds:
                reg.validate_params(x["method_id"], x["params"], ep)
            deltas = sorted({x["params"]["delta"] for x in ps if x["method_id"] == "PS_SAM"})
            assert deltas == pytest.approx([k * cc.history(ep, name)["sd"] for k in cc.PS_SAM_DELTA_SD], abs=1e-8)   # stored to 8 decimals


def test_committed_results_and_calibration(cc):
    tab = pd.read_csv(DEST / "oc_summary.csv")
    per = {"binary": 2 + 7 * 2 + 11 + 4 * 4 * 2 + 6, "continuous": 2 + 7 * 2 * 2 + 11 + 4 * 4 * 2 * 2 + 6}   # no_borrow once per scenario
    assert len(tab) == sum(2 * 10 * n for n in per.values()) and set(tab.reps) == {2000} and (tab.fitted + tab.failed == tab.reps).all()
    assert not tab.duplicated(["history", "hist_shift_sd", "effect_sd", "config"]).any()
    assert (tab[tab.method == "PSCL"].rejection_rule.str.startswith("one-sided Wald")).all() and tab.rejection_rate_fitted.notna().all()
    cal = pd.read_csv(DEST / "calibration.csv")
    assert (tab.no_decision == tab.reps - tab.decisions).all() and tab.rejection_rate.notna().all()
    nd = tab[tab.no_decision > 0]                                            # PSCL continuous: a stratum with one treated patient
    assert set(nd.method) <= {"PSCL"} and (nd.rejection_rate <= nd.rejection_rate_fitted).all()
    ref = tab[tab.config == "no_borrow"].set_index(["history", "hist_shift_sd", "effect_sd"]).rejection_rate   # gains: same rule
    gain = tab.rejection_rate - ref.loc[list(zip(tab.history, tab.hist_shift_sd, tab.effect_sd))].values
    assert (gain - tab.rejection_diff_vs_reference).abs().max() < 2e-6
    assert set(cal.history) == {f"{ep}_{h}" for ep in cc.HISTORIES for h in cc.HISTORIES[ep]} and set(cal.method) == {"NO_BORROW", "PSCL", "PS_SAM"}
    for _, r in cal.iterrows():
        rows = tab[(tab.history == r.history) & (tab.config == r.config) & (tab.effect_sd == 0)]
        assert len(rows) == 9 and rows.rejection_rate.max() == pytest.approx(r.max_type1)
        assert (r.status == "meets the cap") == (r.max_type1 <= 0.05)
    lrt = pd.read_csv(DEST / "calibration_without_odds.csv"); odd = pd.read_csv(DEST / "calibration_ps_sam_odds_default.csv")
    assert not lrt.config.str.contains(r"_o[0-9.]+$").any() and odd.config.str.fullmatch(r"ps_sam_d[0-9.]+sd_t10(_o[0-9.]+)?").all()
    c10 = pd.read_csv(DEST / "calibration_cap0.1.csv")
    assert set(c10.history) == set(cal.history) and (c10[c10.status == "meets the cap"].max_type1 <= 0.10).all()
    val = pd.read_csv(DEST / "validation.csv"); pairs = pd.read_csv(DEST / "validation_pairs.csv")
    assert set(val.history) == set(cal.history)
    assert set(map(tuple, cal[cal.method != "NO_BORROW"][["history", "config"]].values)) <= set(map(tuple, val[["history", "config"]].values))
    assert (pairs.paired_n == 2000).all() and len(pairs) >= 4


def test_calibration_file_selectors(cc):
    """Which settings each calibration file chooses from, on a synthetic table (no simulation needed)."""
    ids = {ep: [x for fam in cc.ALL_FAMILIES for x in cc.configurations(ep, "balanced", fam)] for ep in cc.HISTORIES}
    rows = []
    for ep, cfgs in ids.items():
        for x in {c["config_id"]: c for c in cfgs}.values():
            for d in cc.DRIFTS:
                rows.append({"history": f"{ep}_balanced", "n_control": 50, "current_sd": "sampled", "hist_shift_sd": d, "effect_sd": 0.0,
                             "config": x["config_id"], "method": x["method_id"], "rejection_rate": 0.01, "rejection_rate_mc_se": 0.002,
                             "rejection_diff_vs_reference": 0.0, "rejection_diff_mc_se": 0.0})
            rows.append(dict(rows[-1], hist_shift_sd=0.0, effect_sd=0.4, rejection_rate=0.5 + 0.001 * len(rows) % 0.3))
    tab = pd.DataFrame(rows); out = cc.calibration_tables(tab)
    n = lambda f, ep, m: int(out[f][(out[f].history == f"{ep}_balanced") & (out[f].method == m)].settings_tried.iloc[0])
    for ep, k in (("binary", 1), ("continuous", 2)):
        assert n("calibration.csv", ep, "PS_SAM") == 7 * 2 * k + 4 * 4 * 2 * k and n("calibration.csv", ep, "PSCL") == 11 + 6
        assert n("calibration_without_odds.csv", ep, "PS_SAM") == 7 * 2 * k
        assert n("calibration_ps_sam_delta_only.csv", ep, "PS_SAM") == 7 and n("calibration_ps_sam_odds_default.csv", ep, "PS_SAM") == 7 + 16


def test_eligibility_needs_every_decision_and_anchor_copies_agree(cc):
    t = cc.tasks()[0]; oc = {"cell": {"truth": {"true_effect": 0.0, "true_control": 0.4}, "code_commit": "abc"}}
    base = {"config_id": "ps_sam_d0.2sd_t10", "method_id": "PS_SAM", "params": {}, "reps": 2000, "rejection_rate": 0.03}
    assert cc.summary_row(t, oc, dict(base, fitted=2000, failed=0))["rejection_rate"] == 0.03
    for r, n in ((dict(base, fitted=1990, failed=10), 1990), (dict(base, fitted=2000, failed=0, metric_n={"rejection": 1999}), 1999)):
        row = cc.summary_row(t, oc, r)      # a replicate without a decision counts as not rejected
        assert row["rejection_rate"] == pytest.approx(0.03 * n / 2000) and row["rejection_rate_fitted"] == 0.03 and row["no_decision"] == 2000 - n
    a = {"rejection_rate": 0.025, "bias": 0.001, "coverage": 0.95, "fitted": 2000}
    cc.check_anchor_pair(a, dict(a))
    with pytest.raises(ValueError):
        cc.check_anchor_pair(a, dict(a, rejection_rate=0.026))
    with pytest.raises(ValueError):
        cc._root(lambda c: c - 100.0)          # an unattainable target is an error, not a boundary value
    cc.check_commits({"abc1234"}); cc.check_commits({"bc7ff4c", "bc7ff4c+dirty"})   # the one documented exception
    for bad in ({"abc1234", "def5678"}, {"abc1234+dirty"}, {None}, {"unknown"}):
        with pytest.raises(SystemExit):
            cc.check_commits(bad)


def test_saved_decisions_must_reproduce_the_summary(cc):
    row = {"decisions": 4, "rejection_rate": 0.5}
    assert list(cc.check_saved_decisions(pd.Series([0.99, 0.1, 0.98, 0.2]), row)) == [1, 0, 1, 0]
    assert list(cc.check_saved_decisions(pd.Series([0.99, 0.1, np.nan, 0.2]), {"decisions": 3, "rejection_rate": 0.25})) == [1, 0, 0, 0]
    for prob, r in ((pd.Series([0.99, 0.1, np.nan, np.nan]), row),            # fewer decisions than the summary says
                    (pd.Series([np.nan] * 4), row),                              # none at all
                    (pd.Series([0.99, 0.1, 0.1, 0.2]), row),                     # the rate differs
                    (pd.Series([0.99, 0.1, 0.98, 0.2]), {"decisions": 4, "rejection_rate": None})):
        with pytest.raises(ValueError):
            cc.check_saved_decisions(prob, r)


@pytest.mark.skipif(shutil.which("Rscript") is None, reason="needs R")
def test_small_end_to_end_run(cc, tmp_path):
    tasks = cc.tasks()
    for tid in ("continuous_imbalanced_s-0.25_e0_pscl", "binary_imbalanced_s+0_e0.4_ps_sam"):
        i = next(i for i, t in enumerate(tasks) if t["task_id"] == tid)
        assert cc.run_task(i, tmp_path, 3, reps_out=True) == 0
        oc = json.loads((tmp_path / f"{tid}.oc.json").read_text())
        cc.check_result(tasks[i], oc, 3)
        reps = pd.read_csv(tmp_path / f"{tid}.reps.csv.gz")
        wald = reps[reps.config_id.str.startswith("pscl")]
        assert ((wald.prob > 0.975) == (wald.lo > 0)).all()       # the Wald form of the rule: prob > 0.975 iff lower bound > 0
        for r in oc["results"]:
            assert r["fitted"] == 3 and r["failed"] == 0 and r["rejection_rate"] is not None
            if r["method_id"] == "PSCL":
                assert r["rejection_rule"].startswith("one-sided Wald")
            if r["method_id"] == "PS_SAM":   # the fixed history: 300 external controls in every replicate
                assert 0 < r["mean_kish_ess"] <= 300
        with pytest.raises(ValueError):
            cc.check_result(tasks[i], dict(oc, cell=dict(oc["cell"], drift_sd=0.125)), 3)
