"""Certification contract (scripts/certify_calibration.py; docs/design/BENCHMARK_TRACK_S_BINARY.md) on synthetic CSVs:
Clopper-Pearson bounds and their duality, the replicate plan against the numbers of the second Codex design round, the
freeze record, certified / uncertified / incomplete / not frozen, failed fits counted against the procedure, stress points
outside pass / fail, the joint statement, the evaluation's paired gains and the certification bundle."""
import importlib.util
import json
import os
import shutil

import pandas as pd
import pytest
from scipy import stats

from dynborrow import REPO_ROOT
from dynborrow.sim import track_s_binary as ts


def _script(name: str):
    spec = importlib.util.spec_from_file_location(name, REPO_ROOT / "scripts" / f"{name}.py")
    mod = importlib.util.module_from_spec(spec); spec.loader.exec_module(mod)
    return mod


cc = _script("certify_calibration")
PLANNED = (-0.5, 0.0, 0.5)   # the drifts of the synthetic screening rows (the real grid plans the 9 window drifts)


def test_bounds_and_duality():
    a = 0.05 / 17
    assert cc.N_G == 17
    assert cc.cp_upper(450, 10000, a) == pytest.approx(0.0510, abs=5e-4)          # Codex round 2: 450 / 10,000 -> about 0.0510
    assert cc.cp_upper(0, 500, a) == pytest.approx(1 - a ** (1 / 500))             # x = 0: closed form
    assert cc.cp_upper(5, 5, a) == 1.0
    for x, n in ((3, 200), (40, 1000), (90, 2000)):
        u = cc.cp_upper(x, n, a)
        assert stats.binom.cdf(x, n, u) == pytest.approx(a, rel=1e-6)            # P_U(X <= x) = alpha
    # pass probability: certifies exactly when the bound is <= cap
    n, p = 3000, 0.03
    x_max = max(x for x in range(n) if cc.cp_upper(x, n, a) <= 0.05)
    assert cc.pass_probability(n, p, 0.05, a) == pytest.approx(stats.binom.cdf(x_max, n, p))


def test_replicate_plan_matches_the_review():
    n = cc.reps_needed(0.045, 0.05, 17)                                            # Codex round 2: roughly 28,000
    assert 24_000 <= n <= 32_000 and n % 100 == 0
    assert cc.pass_probability(n, 0.045, 0.05, 0.05 / 17) >= 0.9 > cc.pass_probability(n - 2000, 0.045, 0.05, 0.05 / 17)
    assert cc.reps_needed(0.04, 0.05, 17) < n and cc.reps_needed(0.05, 0.05, 17) is None
    # whole-grid sizing of the protocol (section 5): all 17 points at cap - 0.2 cap, the 17 failure probabilities
    # summing to at most 0.10: about 24,600 / 12,100 / 7,400 at caps 0.025 / 0.05 / 0.08
    for cap, ref in ((0.025, 24_600), (0.05, 12_100), (0.08, 7_400)):
        m = cc.reps_needed(0.8 * cap, cap, 17, at_risk=17)
        assert abs(m - ref) <= 0.03 * ref, (cap, m)
        assert 17 * (1 - cc.pass_probability(m, 0.8 * cap, cap, 0.05 / 17)) <= 0.10
    pl = cc.plan([0.05])
    assert set(pl.slack) == {0.005, 0.01, 0.015} and len(pl) == 6 and pl.reps_for_90pct.notna().all()


def _cert_rows(spec):
    """spec: {(config, drift): (attempted, failed, rejection_rate)} for history h1, n_c 20; stress drift -0.75."""
    rows = []
    for (cfg, d), (att, fail, rate) in spec.items():
        rows.append(dict(stage="certify", role="stress" if abs(d) > 0.5 else "acceptance", history="h1", n_control=20, config=cfg, method="X",
                         hist_shift_sd=d, attempted=att, failed=fail, reps=att - fail, metric_n=None, rejection_rate=rate))
    return pd.DataFrame(rows)


def _frozen(rows):
    base = dict(cap=0.05, slack=0.01, history="h1", n_control=20, rule_probability=0.975, screening_status="meets the cap",
                screening_max_type1=0.03, screening_power=0.4)
    return pd.DataFrame([{**base, **r} for r in rows])


def test_certificates():
    G = ts.G_DRIFTS
    spec = {}
    for d in G:
        spec[("good", d)] = (2000, 0, 0.01)                                         # bound about 0.017: certified
        spec[("bad", d)] = (2000, 0, 0.06 if d == -0.5 else 0.01)                  # one point over the cap
        if d != 0.25:
            spec[("short", d)] = (2000, 0, 0.01)                                    # one point missing
        spec[("flaky", d)] = (2000, 60 if d == 0 else 0, 0.03)                     # 60 failed fits at drift 0 count against it
    spec[("good", -0.75)] = (2000, 0, 0.30)                                         # a stress point far over the cap: not pass / fail
    cert = _cert_rows(spec)
    fz = _frozen([dict(method="SAM", role="borrowing method", config=c, config_run=c, frozen=True) for c in ("good", "bad", "short", "flaky")]
                 + [dict(method="NPP", role="borrowing method", config="npp_b5", config_run=None, frozen=False, screening_status="no setting met the cap")])
    out, pts = cc.certify(cert, fz)
    st = out.set_index("config").status
    assert st["good"] == "certified at cap 0.05 on G" and st["bad"] == "uncertified" and st["short"].startswith("incomplete (16 of 17")
    assert st["npp_b5"] == "not frozen (no setting met the cap)"
    g = out.set_index("config").loc["good"]
    assert g["stress-0.75_rate"] == pytest.approx(0.30) and g["stress-0.75_upper_bound"] > 0.3 and g.points_over_cap == 0
    assert g.max_upper_bound == pytest.approx(cc.cp_upper(20, 2000, 0.05 / 17)) and g.n_points == 17 and g.reps == 2000
    b = out.set_index("config").loc["bad"]
    assert b.points_over_cap == 1 and b.max_bound_drift == -0.5 and b.max_rate == pytest.approx(0.06)
    # failed fits: x = rejections among the fitted + every failed replicate, out of all attempted
    f = pts[(pts.config == "flaky") & (pts.hist_shift_sd == 0)].iloc[0]
    assert f.decisions == 1940 and f.rejections == round(0.03 * 1940) and f.against == f.rejections + 60
    assert f.upper_bound == pytest.approx(cc.cp_upper(int(f.against), 2000, 0.05 / 17))
    assert out.set_index("config").loc["flaky"].status == "uncertified"           # 118 / 2000 is over 0.05 once the failures count
    # joint statement: Bonferroni over the distinct procedures with complete points x 17
    j = out.set_index("config").loc["good"].joint_status
    assert j.startswith("certified jointly (4 procedures")
    assert pd.isna(out.set_index("config").loc["short"].joint_status)


def _screen():
    t = importlib.util.spec_from_file_location("tsb", REPO_ROOT / "tests" / "test_track_s_binary.py")
    mod = importlib.util.module_from_spec(t); t.loader.exec_module(mod)
    return mod._screen_rows()


def test_freeze_and_frozen_map():
    fz = cc.freeze(_screen(), [0.05, 0.08], 0.01, required_drifts=PLANNED)
    at05 = fz[fz.cap == 0.05].set_index("role")
    assert at05.loc["R1", "config_run"] == "no_borrow" and at05.loc["R1", "frozen"]
    assert at05.loc["R2", "config_run"] == "nb_p0.96"
    by = fz[(fz.cap == 0.05) & (fz.role == "borrowing method")].set_index("method")
    assert by.loc["SAM", "config"] == "sam_zero_limit" and by.loc["SAM", "config_run"] == "no_borrow" and by.loc["PP_FIXED", "config_run"] == "pp_a0_0"
    m = cc.frozen_map(fz)
    assert list(m) == [("homog3_k01", 20)]
    assert set(m[("homog3_k01", 20)]["configs"]) == {"no_borrow", "nb_p0.96", "nb_p0.93", "pp_a0_0", "pp_a0_0.1", "sam_b"}
    assert m[("homog3_k01", 20)]["paired_references"] == ["no_borrow", "nb_p0.96", "nb_p0.93"]


def test_certification_bundle_from_frozen_settings():
    banks = {d: ts.load_bank(REPO_ROOT, d) for d in ("homog3",)}
    specs, refused = ts.certification_bundle(banks, {("homog3_k01", 20): {"configs": ["pp_a0_0", "nb_p0.96"], "paired_references": ["no_borrow", "nb_p0.96"]}},
                                             "conditional", 300, 200)
    cert = [s for s in specs if s["design"]["stage"] == "certify"]; ev = [s for s in specs if s["design"]["stage"] == "evaluate"]
    assert sorted(s["design"]["hist_shift_sd"] for s in cert if s["design"]["role"] == "acceptance") == sorted(ts.G_DRIFTS)
    assert [s["design"]["hist_shift_sd"] for s in cert if s["design"]["role"] == "stress"] == [-0.75]      # +0.75 SD is not a probability
    assert len(refused) == 1 and refused[0]["drift_sd"] == 0.75 and refused[0]["reason"].startswith("invalid probability")
    assert {s["design"]["hist_shift_sd"] for s in ev} == set(ts.WINDOW_DRIFTS) and all(s["design"]["effect_sd"] == ts.EFFECT_SD for s in ev)
    assert all(s["seed"] == ts.spec_seed("certify", "homog3", 1) and s["reps"] == 300 for s in cert)
    assert all(s["seed"] == ts.spec_seed("evaluate", "homog3", 1) and s["reps"] == 200 and s["paired_references"] == ["no_borrow", "nb_p0.96"] for s in ev)
    assert all([c["config_id"] for c in s["configurations"]] == ["no_borrow", "nb_p0.96", "pp_a0_0"] for s in specs)
    assert next(c for c in specs[0]["configurations"] if c["config_id"] == "nb_p0.96")["rule"] == {"probability": 0.96}
    # a history whose window is unavailable in the target experiment is skipped and recorded, the others still certified
    low = {"k": 30, "history_id": "homog3_k30", "seed": 0, "studies": [{"study_id": f"H{i}", "n": 100, "x": 24} for i in (1, 2, 3)]}
    bank = {"homog3": {"design": "homog3", "K": 2, "histories": [banks["homog3"]["histories"][0], low]}}
    fz = {("homog3_k01", 20): {"configs": ["pp_a0_0"]}, ("homog3_k30", 20): {"configs": ["pp_a0_0"]}}
    sp2, ref2 = ts.certification_bundle(bank, fz, "conditional", 10, 10)
    assert {s["design"]["bank"]["history_id"] for s in sp2} == {"homog3_k01"}
    assert {r["status"] for r in ref2 if r["history"] == "homog3_k30"} == {"window unavailable in the conditional experiment"}
    sp3, _ = ts.certification_bundle(bank, fz, "repeated", 10, 10)               # the population anchor's window is available
    assert {s["design"]["bank"]["history_id"] for s in sp3} == {"homog3_k01", "homog3_k30"}


def test_evaluation_gains():
    fz = cc.freeze(_screen(), [0.05], 0.01, required_drifts=PLANNED)
    rows = []
    for cfg, rate, diff, paired in (("no_borrow", 0.30, 0.0, [{"reference": "no_borrow", "rejection_diff": 0.0, "rejection_diff_mc_se": 0.0},
                                                             {"reference": "nb_p0.96", "rejection_diff": -0.06, "rejection_diff_mc_se": 0.005}]),
                                    ("nb_p0.96", 0.36, 0.06, [{"reference": "no_borrow", "rejection_diff": 0.06, "rejection_diff_mc_se": 0.005},
                                                            {"reference": "nb_p0.96", "rejection_diff": 0.0, "rejection_diff_mc_se": 0.0}]),
                                    ("pp_a0_0", 0.30, 0.0, [{"reference": "no_borrow", "rejection_diff": 0.0, "rejection_diff_mc_se": 0.0},
                                                          {"reference": "nb_p0.96", "rejection_diff": -0.06, "rejection_diff_mc_se": 0.005}])):
        for d in ts.WINDOW_DRIFTS:
            rows.append(dict(stage="evaluate", scenario=f"e{d}", history="homog3_k01", n_control=20, config=cfg, hist_shift_sd=d, attempted=500,
                             rejection_rate=rate if d == 0 else rate - 0.05, rejection_rate_mc_se=0.02, rejection_diff_vs_reference=diff,
                             rejection_diff_mc_se=0.01, reference_config="no_borrow", paired=json.dumps(paired)))
    ev0 = cc.evaluate(pd.DataFrame(rows), fz)
    fam = ev0[ev0.role == "borrowing method"]
    assert (fam.family_size == 2).all()                                            # SAM's limit and PP's limit, both with a gain over R2
    assert fam.gain_vs_r2_lower95_simultaneous.astype(float).tolist() == pytest.approx([-0.06 - stats.norm.ppf(1 - 0.025) * 0.005] * 2)
    assert set(fam.claim) == {"no claim"} and ev0[ev0.role != "borrowing method"].claim.isna().all()
    # claims follow the simultaneous bound, over every budget of the report at once
    two = pd.concat([fz, fz.assign(cap=0.08)], ignore_index=True)
    rows2 = pd.DataFrame(rows)
    ev2 = cc.evaluate(rows2, two)
    assert (ev2[ev2.role == "borrowing method"].family_size == 4).all()     # 2 settings x 2 budgets in one family
    big = [dict(r, paired=json.dumps([{"reference": "no_borrow", "rejection_diff": 0.0, "rejection_diff_mc_se": 0.0},
                                      {"reference": "nb_p0.96", "rejection_diff": g, "rejection_diff_mc_se": 0.005}]))
           for r, g in zip(rows, [0.0] * 9 + [0.0] * 9 + [0.07] * 9)]
    ev3 = cc.evaluate(pd.DataFrame(big), fz).set_index("config")
    assert ev3.loc["pp_a0_0", "claim"] == "gain of at least 0.05" and ev3.loc["sam_zero_limit", "claim"] == "no claim"
    ev = ev0.set_index(["role", "config"])
    sam = ev.loc[("borrowing method", "sam_zero_limit")]
    assert sam.power_drift0 == 0.30 and sam.gain_vs_r1 == 0.0 and sam.gain_vs_r2 == pytest.approx(-0.06) and sam.r2_config == "nb_p0.96"
    assert ev.loc[("R2", "nb_p0.96")].gain_vs_r2 == 0.0 and ev.loc[("R2", "nb_p0.96")].gain_vs_r1 == pytest.approx(0.06)
    assert sam.mean_power_window == pytest.approx(0.30 - 0.05 * 8 / 9) and sam.drifts_evaluated == 9
    bad = pd.DataFrame(rows).assign(reference_config="pp_a0_0")
    with pytest.raises(SystemExit, match="default paired reference"):
        cc.evaluate(bad, fz)


def test_failure_paths_do_not_crash():
    # every fit failed at one point: no rate there, bound 1, uncertified (not a crash)
    spec = {("dead", d): (500, 500 if d == 0 else 0, float("nan") if d == 0 else 0.01) for d in ts.G_DRIFTS}
    out, pts = cc.certify(_cert_rows(spec), _frozen([dict(method="SAM", role="borrowing method", config="dead", config_run="dead", frozen=True)]))
    r = out.iloc[0]
    assert r.status == "uncertified" and r.max_upper_bound == 1.0 and r.max_rate == pytest.approx(0.01)
    # a budget with no qualifying R2 member: evaluation still has its gain columns, empty; the window needs all 9 drifts
    fz = cc.freeze(_screen(), [0.02], 0.0, required_drifts=PLANNED)
    assert not fz[fz.role == "R2"].frozen.any()
    rows = [dict(stage="evaluate", scenario="e", history="homog3_k01", n_control=20, config="no_borrow", hist_shift_sd=d, attempted=500, reps=500,
                 metric_n=None, rejection_rate=0.3, rejection_rate_mc_se=0.02, rejection_diff_vs_reference=0.0, rejection_diff_mc_se=0.0,
                 paired_n=500, reference_config="no_borrow", paired=None) for d in ts.WINDOW_DRIFTS[:5]]
    ev = cc.evaluate(pd.DataFrame(rows), fz)
    assert {"gain_vs_r2", "r2_config"} <= set(ev.columns) and ev.gain_vs_r2.isna().all()
    r1 = ev[ev.role == "R1"].iloc[0]
    assert not r1.window_complete and pd.isna(r1.mean_power_window) and r1.drifts_evaluated == 5 and r1.decisions_drift0 == 500


def test_specs_cli_records_the_freeze_and_never_overwrites(tmp_path, monkeypatch):
    import shutil, sys
    root = tmp_path / "repo"; grid = root / "examples" / "oc_full"
    shutil.copytree(REPO_ROOT / "examples" / "oc_full" / "history_bank", grid / "history_bank")
    (grid / "scr").mkdir()
    sc = _screen().assign(stage="screen")
    sc["config"] = sc.config.replace({"sam_a": "sam_d0.5sd", "sam_b": "sam_d0.35sd"})   # ladder ids: the freeze records each setting in full
    full = []
    for d in ts.WINDOW_DRIFTS:                                                    # the planned window: copy the -0.5 rows to every drift
        part = sc[(sc.effect_sd == 0) & (sc.hist_shift_sd == -0.5)].assign(hist_shift_sd=d)
        full.append(part)
    full.append(sc[sc.effect_sd > 0])
    pd.concat(full).to_csv(grid / "scr" / "oc_summary.csv", index=False)
    monkeypatch.setattr(cc, "REPO_ROOT", root)
    out = tmp_path / "job" / "specs"
    argv = ["certify_calibration.py", "specs", "scr", "cert", "--out", str(out), "--caps", "0.05,0.08", "--slack-fraction", "0.2", "--reps", "50", "--eval-reps", "40"]
    monkeypatch.setattr(sys, "argv", argv)
    cc.main()
    fz = pd.read_csv(grid / "cert" / "frozen.csv"); man = json.loads((grid / "cert" / "freeze.json").read_text())
    assert set(fz.slack) == {0.01, 0.016} and set(fz.tuned_on) == {"conditional (realized history only)"} and set(fz.certified_in) == {"conditional"}
    assert man["slack_fraction"] == 0.2 and man["caps"] == [0.05, 0.08] and len(man["specs_sha256"]) == 64 and man["map_cache"] is None
    froze = fz[fz.frozen]
    # the setting as run: the method's own, except a zero limit that is the no-borrowing analysis (sam_zero_limit runs no_borrow)
    assert all(json.loads(s)["method_id"] == (m if not c.endswith("_zero_limit") else "NO_BORROW") for s, m, c in zip(froze.setting, froze.method, froze.config))
    assert json.loads(froze[froze.config == "nb_p0.96"].setting.iloc[0])["rule"] == {"probability": 0.96}
    specs = [json.loads(x) for x in (out / "specs.jsonl").read_text().splitlines()]
    assert {s["design"]["stage"] for s in specs} == {"certify", "evaluate"} and {s["reps"] for s in specs if s["design"]["stage"] == "certify"} == {50}
    with pytest.raises(SystemExit, match="never overwritten"):
        cc.main()
    monkeypatch.setattr(sys, "argv", argv[:3] + ["cert2"] + argv[4:] + ["--experiment", "repeated"])
    with pytest.raises(SystemExit, match="new job folder"):                         # a job folder holds one freeze's specs
        cc.main()
    monkeypatch.setattr(sys, "argv", argv[:3] + ["cert2", "--out", str(tmp_path / "job2" / "specs")] + argv[6:] + ["--experiment", "repeated"])
    cc.main()
    assert set(pd.read_csv(grid / "cert2" / "frozen.csv").certified_in) == {"repeated"}


def test_window_needs_a_finite_rate_at_every_drift_and_identity_checks():
    fz = cc.freeze(_screen(), [0.05], 0.01, required_drifts=PLANNED)
    rows = [dict(stage="evaluate", scenario="e", history="homog3_k01", n_control=20, config="no_borrow", hist_shift_sd=d, attempted=500, reps=500,
                 metric_n=None, rejection_rate=float("nan") if d == 0.25 else 0.3, rejection_rate_mc_se=0.02, rejection_diff_vs_reference=0.0,
                 rejection_diff_mc_se=0.0, paired_n=500, reference_config="no_borrow", paired=None) for d in ts.WINDOW_DRIFTS]
    r1 = cc.evaluate(pd.DataFrame(rows), fz).set_index("role").loc["R1"]
    assert not r1.window_complete and pd.isna(r1.mean_power_window) and r1.drifts_evaluated == 9
    # identity: the run's parameters and threshold must be the frozen ones, the MAP cache the recorded one
    fz = fz.assign(setting=[json.dumps({"method_id": "NO_BORROW", "params": {}}) if c == "no_borrow" else None for c in fz.config_run])
    run = pd.DataFrame([dict(history="homog3_k01", n_control=20, config="no_borrow", method="NO_BORROW", params="{}", rule_probability=0.975, map_cache=None)])
    cc.check_identity(run, fz, {})
    with pytest.raises(SystemExit, match="threshold differs"):
        cc.check_identity(run.assign(rule_probability=0.95), fz, {})
    with pytest.raises(SystemExit, match="parameters differ"):
        cc.check_identity(run.assign(params='{"a0": 0.1}'), fz, {})
    fz2 = fz.assign(setting=[json.dumps({"method_id": "DISCOUNT_PRIOR", "params": {"weibull_scale": 2.0}}) if c == "no_borrow" else None for c in fz.config_run])
    cc.check_identity(run.assign(params='{"weibull_scale": 2}'), fz2, {})          # R writes 2.0 as 2: the same value
    rm = pd.concat([run, pd.DataFrame([dict(history="homog3_k01", n_control=20, config="rmap_w0.3", method="RMAP", params="{}", rule_probability=0.975,
                                            map_cache="/a.rds", map_priors_digest="d1")])])
    man = {"map_cache": "/a.rds", "map_priors_digest": "d1"}
    with pytest.raises(SystemExit, match="frozen cache"):
        cc.check_identity(rm, fz, dict(man, map_cache="/b.rds"))
    cc.check_identity(rm, fz, man)
    for missing in (None, float("nan")):                                          # a run without MAP_CACHE refits: refused
        with pytest.raises(SystemExit, match="frozen cache"):
            cc.check_identity(rm.assign(map_cache=missing), fz, man)
    with pytest.raises(SystemExit, match="frozen cache"):
        cc.check_identity(rm, fz, {})                                             # robust MAP results but no cache in the freeze
    # the same path, other contents (a cache regenerated with another seed): refused by the digest of the priors held
    with pytest.raises(SystemExit, match="not the frozen ones"):
        cc.check_identity(rm.assign(map_priors_digest="d2"), fz, man)
    with pytest.raises(SystemExit, match="not the frozen ones"):
        cc.check_identity(rm, fz, {"map_cache": "/a.rds"})                        # no digest anywhere: refused
    cc.check_identity(rm, fz, {"map_cache": "/a.rds"}, screen_digest="d1")      # an older freeze: the screening grid's digest
    sc = pd.DataFrame([dict(method="RMAP", map_priors_digest="d1"), dict(method="RMAP", map_priors_digest="d1"), dict(method="SAM", map_priors_digest=None)])
    assert cc.screening_map_digest(sc) == "d1"
    with pytest.raises(SystemExit, match="one recorded set"):
        cc.screening_map_digest(sc.assign(map_priors_digest=["d1", "d2", None]))


def test_retuned_r2_is_frozen_certified_and_claims_pool_budgets(tmp_path, monkeypatch):
    import sys
    g = ts.r2_grid(0.003)
    assert max(g) == 0.99 and min(g) >= 0.88 and all(round(a - b, 6) == 0.003 for a, b in zip(g, g[1:]))   # never outside the ladder
    assert len(ts.r2_grid(0.001)) == 111 and ts.r2_grid(0.001)[-1] == 0.88
    with pytest.raises(ValueError):
        ts.r2_grid(0)
    assert ts.resolve_config("nb_s0.961") == {"config_id": "nb_s0.961", "method_id": "NO_BORROW", "params": {"engine": "analytic"}, "rule": {"probability": 0.961}}
    assert ts.resolve_config("pp_a0_0")["params"] == {"a0": 0, "engine": "analytic"}
    for bad in ("nb_s0.5", "nope"):
        with pytest.raises(KeyError):
            ts.resolve_config(bad)
    # the freeze reselects R2 on the grid from the stored scores: here every new member rejects nothing under the null
    # and everything at the effect, so R2 becomes a retuned member, and the certification bundle can rebuild it
    sc = _screen().copy()
    sc["scenario"] = [f"s{d}_{e}" for d, e in zip(sc.hist_shift_sd, sc.effect_sd)]
    scen = sc[sc.config == "no_borrow"][["scenario", "effect_sd"]]
    scores = pd.DataFrame([dict(scenario=s, stage="screen", config="no_borrow", rep=i, prob=0.999 if e > 0 else 0.5)
                           for s, e in zip(scen.scenario, scen.effect_sd) for i in range(1, 51)])
    nb = sc.method == "NO_BORROW"                          # the stored members' rates are the scores' (the consistency check)
    sc.loc[nb, "rejection_rate"] = [1.0 if e > 0 else 0.0 for e in sc[nb].effect_sd]
    sc["attempted"] = 50
    fz = cc.freeze(sc.assign(stage="screen"), [0.05], 0.01, required_drifts=PLANNED, scores=scores, r2_step=0.01)
    r2 = fz[fz.role == "R2"].iloc[0]
    assert r2.settings_tried == 4 + 9                       # the 9 grid thresholds not already stored joined the candidates
    r2 = r2.copy(); r2["config_run"] = "nb_s0.94"
    with pytest.raises(SystemExit, match="reps_scores"):
        cc.freeze(sc, [0.05], 0.01, required_drifts=PLANNED, r2_step=0.01)
    banks = {"homog3": ts.load_bank(REPO_ROOT, "homog3")}
    specs, _ = ts.certification_bundle(banks, {("homog3_k01", 20): {"configs": [r2.config_run], "paired_references": [r2.config_run]}}, "conditional", 10, 10)
    built = next(c for c in specs[0]["configurations"] if c["config_id"] == r2.config_run)
    assert built["rule"]["probability"] == float(r2.config_run[4:])
    # claims over separately run budget grids form one family
    grid = tmp_path / "examples" / "oc_full"
    for name, cap, gains in (("c05", 0.05, [0.07, 0.01]), ("c08", 0.08, [0.07, 0.07])):
        (grid / name).mkdir(parents=True)
        pd.DataFrame([dict(cap=cap, history="h", n_control=20, role="borrowing method", method="SAM", config=f"x{i}", gain_vs_r2=gg, gain_vs_r2_mc_se=0.005)
                      for i, gg in enumerate(gains)] + [dict(cap=cap, history="h", n_control=20, role="R2", method="NO_BORROW", config="nb_p0.96",
                                                            gain_vs_r2=0.0, gain_vs_r2_mc_se=0.0)]).to_csv(grid / name / "evaluation.csv", index=False)
    monkeypatch.setattr(cc, "REPO_ROOT", tmp_path)
    monkeypatch.setattr(sys, "argv", ["certify_calibration.py", "claims", "c05", "c08", "--out", "joint"])
    cc.main()
    j = pd.read_csv(grid / "joint" / "claims.csv")
    b = j[j.role == "borrowing method"]
    assert (b.family_size == 4).all() and j[j.role == "R2"].claim.isna().all()
    z = stats.norm.ppf(1 - 0.05 / 4)
    assert b.gain_vs_r2_lower95_simultaneous.tolist() == pytest.approx([g - z * 0.005 for g in (0.07, 0.01, 0.07, 0.07)])
    assert b.claim.tolist() == ["gain of at least 0.05", "no claim", "gain of at least 0.05", "gain of at least 0.05"]


def test_frontier_list_to_certification_bundle(tmp_path, monkeypatch):
    import sys
    rows = [dict(design="homog3", experiment="conditional", history="homog3_k01", n_control=20, method=m, config=c)
            for m, c in (("SAM", "sam_d0.2sd_q0.3"), ("COMMENSURATE", "commensurate_T10_g0.3"), ("NO_BORROW", "nb_p0.95"))]
    rows += [dict(design="hetero5", experiment="conditional", history="hetero5_k01", n_control=50, method=m, config=c,
                  screen_map_priors_digest="d1", screen_map_cache="/job/map_cache.rds")
             for m, c in (("PP_FIXED", "pp_m12"), ("RMAP", "rmap_t0.25_w0.2"))]
    lst = tmp_path / "toy_joint_frontier.csv"; pd.DataFrame(rows).to_csv(lst, index=False)
    out = tmp_path / "job" / "specs"
    run = lambda *extra: (monkeypatch.setattr(sys, "argv", ["certify_calibration.py", "frontier-specs", str(lst), "--out", str(out), *extra]), cc.main())
    with pytest.raises(SystemExit, match="map-cache"):                              # a robust MAP setting keeps the screened MAP prior
        run()
    cache = tmp_path / "map_cache.rds"; cache.write_bytes(b"cache")
    # a cache whose MAP priors are not the screening run's (a refit: same histories and settings, another seed) is refused
    # before any spec is written (Codex round 1: the engine's cache key leaves the fit seed out, so it was accepted)
    monkeypatch.setattr(cc, "map_cache_digest", lambda path: "d2")
    with pytest.raises(SystemExit, match="not the ones the screening run used"):
        run("--map-cache", str(cache))
    assert not (out / "specs.jsonl").exists()
    monkeypatch.setattr(cc, "map_cache_digest", lambda path: "d1")
    run("--map-cache", str(cache), "--reps", "300", "--eval-reps", "200")
    specs = [json.loads(x) for x in (out / "specs.jsonl").read_text().splitlines()]
    by = {}
    for s in specs:
        by.setdefault((s["design"]["bank"]["history_id"], s["n_control"]), []).append(s)
    assert set(by) == {("homog3_k01", 20), ("hetero5_k01", 50)}
    h = by[("homog3_k01", 20)]
    assert [c["config_id"] for c in h[0]["configurations"]] == ["no_borrow", "commensurate_T10_g0.3", "commensurate_noext", "nb_p0.95", "sam_d0.2sd_q0.3"]
    assert len([s for s in h if s["design"]["stage"] == "certify"]) == len(ts.G_DRIFTS) + 1     # G and the -0.75 stress point
    ev = [s for s in h if s["design"]["stage"] == "evaluate"]
    assert len(ev) == len(ts.WINDOW_DRIFTS) and all(s["paired_references"] == ["no_borrow", "commensurate_noext"] and s["reps"] == 200 for s in ev)
    k = by[("hetero5_k01", 50)]
    assert [c["config_id"] for c in k[0]["configurations"]] == ["no_borrow", "pp_m12", "rmap_t0.25_w0.2"]
    assert k[0]["configurations"][1]["params"]["a0"] == pytest.approx(12 / 300)
    assert {s["seed"] for s in k if s["design"]["stage"] == "certify"} == {ts.spec_seed("certify", "hetero5", 1)}
    assert all(s["design"]["config_set"] == "joint" and s["design"]["experiment"] == "conditional" for s in specs)
    rec = json.loads((out / "frontier_freeze.json").read_text())
    assert rec["certified_in"] == "conditional" and rec["screened_in"] == ["conditional"] and rec["map_cache_sha256"] and rec["reps_certify"] == 300
    assert rec["map_priors_digest"] == rec["screen_map_priors_digest"] == "d1" and rec["screen_map_cache"] == ["/job/map_cache.rds"]
    assert rec["settings"]["homog3_k01 n_c 20"]["paired_references"] == ["no_borrow", "commensurate_noext"]
    assert (out / "index.txt").read_text().split() == [s["scenario_id"] for s in specs]
    with pytest.raises(SystemExit, match="new job folder"):                         # never over an earlier bundle
        run("--map-cache", str(cache))
    pd.DataFrame(rows + [dict(rows[0], config="pp_a0_0.1", method="PP_FIXED")]).to_csv(lst, index=False)
    with pytest.raises(SystemExit, match="unknown joint configuration pp_a0_0.1"):
        run("--map-cache", str(cache), "--force")
    pd.DataFrame(rows + [dict(rows[0], experiment="repeated")]).to_csv(lst, index=False)
    with pytest.raises(SystemExit, match="one screening experiment"):
        run("--map-cache", str(cache), "--force")
    # a list from the percentage-point scale: its certification set is not built, so it is refused, never certified in SD units
    pd.DataFrame([dict(r, drift_scale="pp", window=15) for r in rows]).to_csv(lst, index=False)
    with pytest.raises(SystemExit, match="percentage-point"):
        run("--map-cache", str(cache), "--force")
    # a robust MAP setting without the screening digest (a list from an older summary, or a run without one MAP cache)
    pd.DataFrame([dict(r, screen_map_priors_digest=None) for r in rows]).to_csv(lst, index=False)
    with pytest.raises(SystemExit, match="do not carry one screening MAP-prior digest"):
        run("--map-cache", str(cache), "--force")


@pytest.mark.skipif(shutil.which("Rscript") is None and not os.environ.get("DYNBORROW_RSCRIPT"), reason="needs R")
def test_frontier_certification_refuses_a_refitted_map_cache(tmp_path, monkeypatch):
    """End to end with R: two prefit caches of the same history and MAP settings, seeds 101 and 303. A screening spec
    run with the first records collect_oc's digest of its MAP priors; map_cache_digest() gives the same digest from the
    first file and another from the refit, so frontier-specs accepts the first and refuses the second."""
    import subprocess, sys
    collect = importlib.util.module_from_spec(spec := importlib.util.spec_from_file_location("collect_oc_t", REPO_ROOT / "scripts" / "collect_oc.py"))
    spec.loader.exec_module(collect)
    rscript = os.environ.get("DYNBORROW_RSCRIPT") or shutil.which("Rscript")
    bank = {"homog3": ts.load_bank(REPO_ROOT, "homog3")}
    light = {"chains": 2, "iter": 800, "warmup": 300}
    specs, _, prefit = ts.joint_screening_bundle(bank, 1, "conditional", (20,), 2, ["no_borrow", "rmap_t0.25_w0.2"])
    for s in specs + prefit:                                                         # light MCMC for the MAP fit
        for c in s["configurations"]:
            if c["method_id"] == "RMAP":
                c["params"]["mcmc"] = light
    ts.write_bundle(tmp_path, prefit, "prefit_specs.jsonl")
    env = dict(os.environ, BORROWENGINES_ROOT=str(REPO_ROOT / "engines"))
    r = lambda *a: subprocess.run([rscript, *map(str, a)], cwd=REPO_ROOT / "engines", env=env, capture_output=True, text=True, check=True)
    for seed in (101, 303):
        r("exec/prefit_map.R", "--specs", tmp_path / "prefit_specs.jsonl", "--out", tmp_path / f"c{seed}.rds", "--report", tmp_path / f"r{seed}.json", "--seed", seed)
    one = next(s for s in specs if s["design"]["role"] == "power")
    (tmp_path / "one.spec.json").write_text(json.dumps(one))
    r("exec/simulate.R", "--spec", tmp_path / "one.spec.json", "--out", tmp_path / "one.oc.json", "--map-cache", tmp_path / "c101.rds")
    run_digest = collect.map_priors_digest(json.loads((tmp_path / "one.oc.json").read_text()))
    assert run_digest and cc.map_cache_digest(tmp_path / "c101.rds") == run_digest != cc.map_cache_digest(tmp_path / "c303.rds")
    lst = tmp_path / "list.csv"
    pd.DataFrame([dict(design="homog3", experiment="conditional", history="homog3_k01", n_control=20, method="RMAP", config="rmap_t0.25_w0.2",
                       screen_map_priors_digest=run_digest)]).to_csv(lst, index=False)
    go = lambda cache, out: (monkeypatch.setattr(sys, "argv", ["certify_calibration.py", "frontier-specs", str(lst), "--out", str(out),
                                                              "--map-cache", str(cache), "--reps", "10", "--eval-reps", "10"]), cc.main())
    with pytest.raises(SystemExit, match="not the ones the screening run used"):
        go(tmp_path / "c303.rds", tmp_path / "refit")
    go(tmp_path / "c101.rds", tmp_path / "same")
    assert json.loads((tmp_path / "same" / "frontier_freeze.json").read_text())["map_priors_digest"] == run_digest
