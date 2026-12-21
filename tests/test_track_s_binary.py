"""Track S, binary endpoint (docs/design/BENCHMARK_TRACK_S_BINARY.md): the history bank, the two experiments' anchors and
drift algebra, the declared domain (refuse, never clip), the seed streams, the ladders with their zero-borrowing limits
and the trial-only threshold family, the screening bundle, the selection at any budget with slack and both references,
and the collector's Track-S rows and cost ledger."""
import importlib.util
import json
import sys

import numpy as np
import pandas as pd
import pytest

from dynborrow import REPO_ROOT
from dynborrow.register import MethodRegister
from dynborrow.sim import track_s_binary as ts


def _script(name: str):
    spec = importlib.util.spec_from_file_location(name, REPO_ROOT / "scripts" / f"{name}.py")
    mod = importlib.util.module_from_spec(spec); spec.loader.exec_module(mod)
    return mod


@pytest.fixture(scope="module")
def banks():
    return {d: ts.load_bank(REPO_ROOT, d) for d in ts.DESIGNS}


def test_committed_bank_is_reproducible_and_recorded(banks):
    for d, b in banks.items():
        assert b == json.loads(json.dumps(ts.bank_manifest(d, b["K"])))          # regenerated from the recorded seeds, identical
        assert b["K"] == ts.K_BANK == len(b["histories"]) and b["design"] == d
        for h in b["histories"]:
            assert h["seed"] == ts.BANK_SEED_BASE + 1000 * ts.DESIGN_INDEX[d] + h["k"] and h["history_id"] == f"{d}_k{h['k']:02d}"
            rs = np.random.RandomState(h["seed"])                                  # the recorded rule, by hand
            assert [s["x"] for s in h["studies"]] == [int(rs.binomial(n, p)) for _, n, p in ts.DESIGNS[d]["studies"]]
            assert [(s["study_id"], s["n"]) for s in h["studies"]] == [(sid, n) for sid, n, _ in ts.DESIGNS[d]["studies"]]
            assert h["pooled_rate"] == pytest.approx(sum(s["x"] for s in h["studies"]) / sum(s["n"] for s in h["studies"]))
        assert b["population_model"]["pooled_rate"] == pytest.approx(ts.p0_of(d))
    assert len({h["seed"] for b in banks.values() for h in b["histories"]}) == len(ts.DESIGNS) * ts.K_BANK
    # the five-study designs: the same 300 patients and the same range of study rates as homog3 / hetero3
    for five, three in (("homog5", "homog3"), ("hetero5", "hetero3")):
        st5, st3 = ts.DESIGNS[five]["studies"], ts.DESIGNS[three]["studies"]
        assert len(st5) == 5 and ts.history_total(five) == ts.history_total(three) == 300
        assert (min(p for *_, p in st5), max(p for *_, p in st5)) == (min(p for *_, p in st3), max(p for *_, p in st3))
    assert list(ts.DESIGNS)[:3] == list(ts.CALIBRATION_DESIGNS) and set(ts.JOINT_DESIGNS) | set(ts.RARE_DESIGNS) == set(ts.DESIGNS)
    assert {ts.family_of(d) for d in ts.JOINT_DESIGNS} == {"common"} and {ts.family_of(d) for d in ts.RARE_DESIGNS} == {"rare"}
    # a history whose window leaves the domain is counted, never redrawn (hetero3_k20, pooled rate 0.247, in the committed bank)
    un = {d: b["summary"]["conditional_window_unavailable"] for d, b in banks.items() if ts.family_of(d) == "common"}
    for d, ids in un.items():
        for hid in ids:
            h = next(x for x in banks[d]["histories"] if x["history_id"] == hid)
            assert not h["experiments"]["conditional"]["window_available"] and h["pooled_rate"] <= ts.DOMAIN[0] + 0.5 * ts.SD_REF + 1e-9
    assert all(not b["summary"]["repeated_window_unavailable"] for b in banks.values())   # the population anchor's window is inside


def test_bank_script_check_mode(monkeypatch):
    bank = _script("make_history_bank")
    monkeypatch.setattr(sys, "argv", ["make_history_bank.py", "--check"])
    bank.main()                                                                    # unchanged: no exception


def test_anchors_drift_algebra_and_domain(banks):
    h = banks["hetero3"]["histories"][0]
    assert ts.anchor_rate("hetero3", h, "conditional") == pytest.approx(ts.realized_rate(h))
    assert ts.anchor_rate("hetero3", h, "repeated") == pytest.approx(0.30)
    assert ts.SD_REF == pytest.approx(np.sqrt(0.21))
    r = ts.true_rates("hetero3", 0.30, -0.5, 0.4)
    assert r["current control"] == pytest.approx(0.30 + 0.5 * ts.SD_REF) and r["current treatment"] == pytest.approx(r["current control"] + 0.4 * ts.SD_REF)
    assert {k: v for k, v in r.items() if k.startswith("historical")} == {"historical population H1": 0.25, "historical population H2": 0.30, "historical population H3": 0.35}
    assert ts.refusal(ts.true_rates("homog3", 0.30, 0.75, 0.0)).startswith("invalid probability: current control")
    assert ts.refusal({"a": 0.015}).startswith("outside the declared domain") and ts.refusal({"a": 0.5}) is None
    assert ts.refusal({"a": 0.02}) is not None and ts.refusal({"a": 0.98}) is not None   # strictly inside
    spec = ts.scenario_spec("hetero3", h, "conditional", 20, 0.25, 0.0, "screen", "window", 10, [ts.calibration_configurations()[0]])
    assert spec["p_control"] == pytest.approx(ts.realized_rate(h) - 0.25 * ts.SD_REF) and spec["p_treatment"] == spec["p_control"]
    assert spec["design"]["anchor_rate"] == pytest.approx(ts.realized_rate(h)) and spec["design"]["experiment"] == "conditional"
    assert spec["historical"] == h["studies"] and spec["history_mode"] == "fixed" and list(spec)[0] == "scenario_id"
    rep = ts.scenario_spec("hetero3", h, "repeated", 20, 0.25, 0.4, "screen", "power", 10, [ts.calibration_configurations()[0]])
    assert rep["p_control"] == pytest.approx(0.30 - 0.25 * ts.SD_REF) and rep["design"]["anchor"] == ts.EXPERIMENTS["repeated"]
    with pytest.raises(ValueError, match="invalid probability"):
        ts.scenario_spec("homog3", h, "repeated", 20, 0.75, 0.0, "certify", "stress", 10, [])
    # a fabricated history at pooled rate 0.24: its conditional window crosses the domain, so the whole history is skipped
    low = {"k": 30, "history_id": "homog3_k30", "seed": 0, "studies": [{"study_id": f"H{i}", "n": 100, "x": 24} for i in (1, 2, 3)]}
    st = ts.window_status("homog3", low, "conditional")
    assert not st["window_available"] and all(r["drift_sd"] > 0 for r in st["refused"]) and ts.window_status("homog3", low, "repeated")["window_available"]
    specs, refused, _ = ts.screening_bundle({"homog3": {"design": "homog3", "K": 1, "histories": [low]}}, 1, "conditional", (20,), 10)
    assert specs == [] and {r["history"] for r in refused} == {"homog3_k30"} and refused[0]["status"] == "conditional window unavailable"


def test_seed_streams_are_disjoint():
    # every (stage, design, history) block of data seeds and its engine seeds, for every design of both layouts
    ranges = []
    for stage in ts.STREAMS:
        for d in ts.DESIGNS:
            for k in range(1, ts.K_MAX + 1):
                lo = ts.spec_seed(stage, d, k) * 1000 + 1
                hi = ts.spec_seed(stage, d, k) * 1000 + ts.max_reps(d)
                ranges += [(lo, hi), (lo + ts.ENGINE_SEED_OFFSET, hi + ts.ENGINE_SEED_OFFSET)]
    ranges.sort()
    assert all(a[1] < b[0] for a, b in zip(ranges, ranges[1:])) and ranges[-1][1] < 2 ** 31 - 1   # no overlap, no wrap
    # the original layout holds the first four designs, unchanged: spec seed = stream + 1000 (50 d + k - 1)
    for stage, base in ts.STREAMS.items():
        for d in list(ts.DESIGNS)[:ts.ORIGINAL_LAYOUT_DESIGNS]:
            assert ts.spec_seed(stage, d, 7) == base + 1000 * (50 * ts.DESIGN_INDEX[d] + 6) and ts.max_reps(d) == ts.MAX_REPS
    assert ts.spec_seed("screen", "homog3", 1) == 100_000 and ts.spec_seed("evaluate", "single1", 30) == 500_000 + 1000 * 129
    # the extended layout: stream + 100 slot, 100,000 replicates per history, data seeds 700,000,001 .. 1,000,000,000
    assert ts.DESIGN_INDEX["hetero5"] == ts.ORIGINAL_LAYOUT_DESIGNS and ts.spec_seed("screen", "hetero5", 1) == 700_000
    assert ts.spec_seed("certify", "hetero5", 2) == 800_100 and ts.max_reps("hetero5") == ts.MAX_REPS_EXT
    ext = [r for r in ranges if 700_000_000 < r[0] <= 1_000_000_000]
    assert ext and max(r[1] for r in ext) <= 1_000_000_000
    # one history's slots never touch the next history's: seed * 1000 + i, i <= max_reps
    assert ts.spec_seed("screen", "homog3", 2) * 1000 - ts.spec_seed("screen", "homog3", 1) * 1000 >= ts.MAX_REPS
    assert ts.spec_seed("screen", "hetero5", 2) * 1000 - ts.spec_seed("screen", "hetero5", 1) * 1000 >= ts.MAX_REPS_EXT
    with pytest.raises(ValueError):
        ts.slot("homog3", ts.K_MAX + 1)
    with pytest.raises(ValueError, match="reps"):
        ts.scenario_spec("homog3", ts.draw_history("homog3", 1), "repeated", 20, 0.0, 0.0, "screen", "window", ts.MAX_REPS + 1, [])
    with pytest.raises(ValueError, match="reps"):
        ts.scenario_spec("hetero5", ts.draw_history("hetero5", 1), "repeated", 20, 0.0, 0.0, "screen", "window", ts.MAX_REPS_EXT + 1, [])


def test_ladders_zero_limits_and_register():
    cs = ts.calibration_configurations()
    ids = [c["config_id"] for c in cs]
    assert ids[0] == "no_borrow" and len(ids) == len(set(ids)) == 100
    by = {m: [c for c in cs if c["method_id"] == m] for m in ts.ZERO_LIMITS}
    for m, lim in ts.ZERO_LIMITS.items():
        if lim == "no_borrow":
            assert m in ts.ZERO_LIMIT_ALIASES
        else:
            assert by[m][-1]["config_id"] == lim                                  # the ladder ends in its zero-borrowing limit
    assert by["PP_FIXED"][-1]["params"] == {"a0": 0, "engine": "analytic"} and by["RMAP"][-1]["params"]["robust_weight"] == 1
    assert by["TEST_THEN_POOL"][-1]["params"]["alpha_test"] == 1 and by["DISCOUNT_PRIOR"][-1]["params"]["alpha_max"] == 0
    assert by["COMMENSURATE"][-1]["params"]["drop_external"] is True and by["COMMENSURATE"][-1]["params"]["tau_fixed"] == 1
    nb = [c for c in cs if c["method_id"] == "NO_BORROW"]
    assert [c.get("rule", {}).get("probability", 0.975) for c in nb] == [0.975] + [t for t in ts.R2_THRESHOLDS if t != 0.975]
    assert max(ts.R2_THRESHOLDS) == 0.99 and min(ts.R2_THRESHOLDS) == 0.88 and 0.975 in ts.R2_THRESHOLDS
    sam = [c for c in by["SAM"] if "prior_odds" in c["params"]]
    assert len(by["SAM"]) == 23 and len(sam) == 16
    reg = MethodRegister()
    for c in cs:                                                                   # every setting is a valid plan parameter set
        reg.validate_params(c["method_id"], c["params"])
    v = ts.P_POP * (1 - ts.P_POP)
    t10 = next(c for c in cs if c["config_id"] == "commensurate_T10")["params"]["tau_prior"]
    assert t10["shape"] / t10["rate"] == pytest.approx(10 * v)                    # prior mean = 10 patients' precision on the logit scale


def test_screening_bundle_and_grid_script(banks, tmp_path, monkeypatch):
    banks = {d: banks[d] for d in ts.CALIBRATION_DESIGNS}          # the --calibration default
    specs, refused, prefit = ts.screening_bundle(banks, 3, "conditional", (20, 50), 500)
    assert len(specs) == 3 * 3 * 2 * (len(ts.WINDOW_DRIFTS) + 1) and refused == [] and len(prefit) == 9
    null = [s for s in specs if s["design"]["effect_sd"] == 0]
    assert {s["design"]["hist_shift_sd"] for s in null} == set(ts.WINDOW_DRIFTS)
    assert {s["design"]["hist_shift_sd"] for s in specs if s["design"]["effect_sd"] > 0} == {0.0}
    assert all(s["seed"] == ts.spec_seed("screen", s["design"]["bank"]["design"], s["design"]["bank"]["k"]) for s in specs)
    assert all(s["engine_seed_offset"] == ts.ENGINE_SEED_OFFSET and s["reps"] == 500 for s in specs)
    assert all({c["method_id"] for c in p["configurations"]} == {"RMAP"} and len(p["configurations"]) == 1 for p in prefit)
    grid = _script("make_oc_grid")
    out = tmp_path / "specs"
    monkeypatch.setattr(sys, "argv", ["make_oc_grid.py", "--calibration", "--k", "3", "--reps", "500", "--out", str(out)])
    grid.main()
    lines = (out / "specs.jsonl").read_text().splitlines()
    assert [json.loads(x) for x in lines] == json.loads(json.dumps(specs)) and (out / "index.txt").read_text().split() == [s["scenario_id"] for s in specs]
    assert pd.read_csv(out / "refused.csv").empty and len((out / "prefit_specs.jsonl").read_text().splitlines()) == 9
    assert grid.calibration_configurations is ts.calibration_configurations


def _screen_rows():
    """A tiny screening summary: one history, n_c 20; drifts -0.5 / 0 / 0.5 under the null, power at 0."""
    rows = []
    def add(cfg, method, t1, pw, prob=0.975):
        for d, r in ((-0.5, t1), (0.0, t1 / 2), (0.5, 0.005)):
            rows.append(dict(track="S", stage="screen", endpoint="binary", experiment="conditional", design="homog3", history="homog3_k01", n_control=20,
                             config=cfg, method=method, rule_probability=prob, effect_sd=0.0, hist_shift_sd=d, rejection_rate=r, rejection_rate_mc_se=0.005,
                             rejection_diff_vs_reference=0.0, rejection_diff_mc_se=0.0))
        rows.append(dict(track="S", stage="screen", endpoint="binary", experiment="conditional", design="homog3", history="homog3_k01", n_control=20,
                         config=cfg, method=method, rule_probability=prob, effect_sd=0.4, hist_shift_sd=0.0, rejection_rate=pw, rejection_rate_mc_se=0.01,
                         rejection_diff_vs_reference=pw - 0.30, rejection_diff_mc_se=0.01))
    add("no_borrow", "NO_BORROW", 0.024, 0.30)
    add("nb_p0.96", "NO_BORROW", 0.038, 0.36, 0.96)
    add("nb_p0.95", "NO_BORROW", 0.046, 0.40, 0.95)
    add("nb_p0.93", "NO_BORROW", 0.066, 0.46, 0.93)
    add("sam_a", "SAM", 0.045, 0.42)
    add("sam_b", "SAM", 0.070, 0.55)
    add("pp_a0_0.1", "PP_FIXED", 0.060, 0.50)
    add("pp_a0_0", "PP_FIXED", 0.024, 0.30)
    return pd.DataFrame(rows)


def test_selection_budget_slack_zero_limits_and_references():
    cal = _script("calibrate_oc")
    df = _screen_rows(); planned = (-0.5, 0.0, 0.5)
    def pick(cap, slack):
        ch = cal.calibrate(df, cap, 0.5, planned, slack, ts.ZERO_LIMIT_ALIASES, references=True)
        return ch.set_index("method")
    a = pick(0.05, 0.0)
    assert a.loc["SAM", "config"] == "sam_a" and a.loc["NO_BORROW", "config"] == "nb_p0.95" and a.loc["PP_FIXED", "config"] == "pp_a0_0"
    assert a.loc["SAM", "settings_tried"] == 3                                     # sam_a, sam_b and the zero limit (no_borrow's rows)
    assert a.loc["SAM", "config_run"] == "sam_a" and a.loc["NO_BORROW", "rule_probability"] == 0.95
    assert (a.r1_power == 0.30).all() and (a.r2_config == "nb_p0.95").all() and (a.r2_status == "meets the cap").all()
    assert a.loc["SAM", "gain_vs_r2"] == pytest.approx(0.02) and a.loc["SAM", "power_gain_vs_no_borrow"] == pytest.approx(0.12)
    assert a.loc["NO_BORROW", "role"] == "trial-only reference R2" and a.loc["SAM", "role"] == "borrowing method"
    b = pick(0.05, 0.01)                                                           # slack: qualify only up to 0.04
    assert b.loc["SAM", "config"] == "sam_zero_limit" and b.loc["SAM", "config_run"] == "no_borrow" and b.loc["NO_BORROW", "config"] == "nb_p0.96"
    assert b.loc["SAM", "gain_vs_r2"] == pytest.approx(0.30 - 0.36)
    c = pick(0.08, 0.01)                                                           # another budget from the same stored results
    assert c.loc["SAM", "config"] == "sam_b" and c.loc["NO_BORROW", "config"] == "nb_p0.93" and c.loc["PP_FIXED", "config"] == "pp_a0_0.1"
    d = pick(0.025, 0.0)
    assert d.loc["NO_BORROW", "config"] == "no_borrow" and d.loc["SAM", "config"] == "sam_zero_limit"
    e = pick(0.02, 0.0)                                                            # nothing qualifies, R2 included: no gain over R2 is reported
    assert (e.status == "no setting met the cap").all() and e.gain_vs_r2.isna().all()
    # tolerance of the cap - slack comparison: 0.07 is 0.08 - 0.01 even in binary floating point
    edge = df.copy(); edge.loc[(edge.config == "sam_b") & (edge.hist_shift_sd == -0.5) & (edge.effect_sd == 0), "rejection_rate"] = 35 / 500
    assert cal.calibrate(edge, 0.08, 0.5, planned, 0.01, ts.ZERO_LIMIT_ALIASES).set_index("method").loc["SAM", "config"] == "sam_b"
    assert cal.planned_drifts(0.5, "binary") == ts.WINDOW_DRIFTS


def test_collector_track_s_rows_and_ledger():
    collect = _script("collect_oc")
    h = ts.draw_history("homog3", 1)
    cfgs = [ts.calibration_configurations()[0], {"config_id": "nb_p0.95", "method_id": "NO_BORROW", "params": {"engine": "analytic"}, "rule": {"probability": 0.95}}]
    spec = ts.scenario_spec("homog3", h, "conditional", 20, -0.25, 0.0, "certify", "acceptance", 100, cfgs, ["nb_p0.95"])
    d = {"scenario": {k: v for k, v in spec.items() if k != "configurations"}, "endpoint": "binary", "history_mode": "fixed",
         "truth": {"true_effect": 0.0, "rule": {"probability": 0.975}}, "reference_config": "no_borrow",
         "results": [{"config_id": "no_borrow", "method_id": "NO_BORROW", "reps": 100, "fitted": 100, "failed": 0, "rejection_rate": 0.03,
                      "rejection_mc_se": 0.017, "rejection_is": "type_I_error", "seconds": 0.2, "mean_borrowed_patients": 1e-14,
                      "borrowed_patients_mc_se": 0.0,
                      "paired_differences": [{"reference": "nb_p0.95", "paired_n": 100, "rejection_diff": -0.02, "rejection_diff_mc_se": 0.01}]},
                     {"config_id": "nb_p0.95", "method_id": "NO_BORROW", "rule_probability": 0.95, "reps": 100, "fitted": 99, "failed": 1,
                      "rejection_rate": 0.05, "rejection_mc_se": 0.02, "rejection_is": "type_I_error", "seconds": 0.3}]}
    rows = [collect.track_s_row(d, r) for r in d["results"]]
    assert [r["rule_probability"] for r in rows] == [0.975, 0.95] and rows[0]["history"] == "homog3_k01" and rows[0]["stage"] == "certify"
    assert rows[0]["hist_shift_sd"] == -0.25 and rows[0]["role"] == "acceptance" and rows[1]["attempted"] == 100 and rows[1]["reps"] == 99
    assert json.loads(rows[0]["paired"])[0]["reference"] == "nb_p0.95" and rows[1]["paired"] is None
    assert rows[0]["mean_borrowed_patients"] == 1e-14 and rows[0]["borrowed_patients_mc_se"] == 0.0 and rows[1]["mean_borrowed_patients"] is None
    assert rows[0]["map_priors_digest"] is None                                   # no MAP priors held
    d2 = dict(d, map_priors=[{"fit_seed": 101, "weight": [1.0], "par1": [30.0], "par2": [70.0]}])
    dig = collect.map_priors_digest(d2)
    assert len(dig) == 16 and dig == collect.map_priors_digest(json.loads(json.dumps(d2))) and dig != collect.map_priors_digest(
        dict(d, map_priors=[{"fit_seed": 102, "weight": [1.0], "par1": [30.0], "par2": [70.0]}]))
    led = collect.cost_ledger(pd.DataFrame(rows))
    assert len(led) == 1 and led.fits.iloc[0] == 200 and led.engine_seconds_per_1000_fits.iloc[0] == pytest.approx(2.5) and led.configurations.iloc[0] == 2


def test_replicate_scores_and_r2_retuned_without_refitting():
    import gzip, io as _io
    collect, cal = _script("collect_oc"), _script("calibrate_oc")
    rng = np.random.default_rng(3)
    p = np.round(rng.uniform(0.85, 1.0, 200) * 4000) / 4000                      # posterior probabilities on the 1 / 4000 lattice
    p[5] = np.nan                                                                 # a replicate without a decision
    reps = pd.DataFrame({"rep": np.tile(np.arange(1, 201), 2), "config_id": ["no_borrow"] * 200 + ["pp_a0_0.1"] * 200,
                         "est": 0.0, "prob": np.concatenate([p, p])})
    raw = gzip.compress(reps.to_csv(index=False).encode())
    res = {"s1": {"scenario": {"design": {"track": "S", "stage": "screen", "hist_shift_sd": -0.5}}, "results": []},
           "e0": {"scenario": {"design": {"track": "S", "stage": "evaluate", "hist_shift_sd": 0.0}},
                  "results": [{"config_id": "no_borrow"}, {"config_id": "pp_a0_0.1"}]},
           "e1": {"scenario": {"design": {"track": "S", "stage": "evaluate", "hist_shift_sd": 0.25}}, "results": []},
           "c1": {"scenario": {"design": {"track": "S", "stage": "certify", "hist_shift_sd": 0.0}}, "results": []}}
    sc = collect.track_s_scores(res, {"s1": raw, "e0": raw, "e1": raw, "c1": raw})
    assert set(sc[sc.stage == "screen"].config) == {"no_borrow"} and len(sc[sc.scenario == "s1"]) == 200
    assert set(sc[sc.stage == "evaluate"].config) == {"no_borrow", "pp_a0_0.1"} and set(sc.scenario) == {"s1", "e0"}   # drift 0 only; no certification
    assert collect.track_s_scores({"x": {"scenario": {"design": {}}}}, {"x": raw}) is None
    # R2 at further thresholds from the stored scores: the simulator's definitions, decisions only
    summ = pd.DataFrame([dict(scenario="s1", track="S", stage="screen", history="h", n_control=20, config="no_borrow", method="NO_BORROW",
                              rule_probability=0.975, effect_sd=0.0, hist_shift_sd=-0.5, attempted=200, rejection_rate=np.mean(p[~np.isnan(p)] > 0.975))])
    for stale in (summ.assign(attempted=500), summ.assign(rejection_rate=0.5)):        # scores of another run are refused
        with pytest.raises(SystemExit, match="do not reproduce"):
            cal.r2_from_scores(stale, sc, [0.95])
    out = cal.r2_from_scores(summ, sc, [0.975, 0.95, 0.9125])
    new = out[out.config != "no_borrow"].set_index("config")
    assert list(new.index) == ["nb_s0.95", "nb_s0.9125"]                            # 0.975 is already a member: not duplicated
    q = p[~np.isnan(p)]
    assert new.loc["nb_s0.95", "rejection_rate"] == pytest.approx(np.mean(q > 0.95))
    assert new.loc["nb_s0.9125", "rejection_diff_vs_reference"] == pytest.approx(np.mean((q > 0.9125).astype(float) - (q > 0.975)))
    assert (new.method == "NO_BORROW").all() and (new.history == "h").all() and new.loc["nb_s0.95", "rule_probability"] == 0.95
    with pytest.raises(SystemExit, match="no stored scores"):
        cal.r2_from_scores(pd.concat([summ, summ.assign(scenario="s2")]), sc, [0.95])
    for empty in (sc.iloc[0:0], sc[sc.stage == "evaluate"]):                      # no screening scores: refused, never a silent fallback
        with pytest.raises(SystemExit, match="no stored scores"):
            cal.r2_from_scores(summ, empty, [0.95])


def test_collect_add_merges_replicate_scores(tmp_path):
    import gzip, io as _io, tarfile as _tf
    collect = _script("collect_oc")
    sc = {"scenario_id": "s1", "design": {"track": "S", "stage": "screen", "hist_shift_sd": -0.5}}
    def job(name, configs, probs):
        j = tmp_path / name; (j / "specs").mkdir(parents=True); (j / "specs" / "index.txt").write_text("s1\n")
        oc = json.dumps({"scenario": sc, "reference_config": "no_borrow", "provenance": {},
                         "results": [{"config_id": c, "method_id": "X", "seconds": 1} for c in configs]}).encode()
        reps = gzip.compress(pd.DataFrame({"rep": [1, 2] * len(configs), "config_id": [c for c in configs for _ in (1, 2)],
                                           "est": 0.0, "prob": probs}).to_csv(index=False).encode())
        with _tf.open(j / "task_1.tar.gz", "w:gz") as t:
            for n, b in (("s1.oc.json", oc), ("s1.reps.csv.gz", reps)):
                info = _tf.TarInfo(n); info.size = len(b); t.addfile(info, _io.BytesIO(b))
        return str(j)
    dest = tmp_path / "grid"; dest.mkdir()
    collect.fetch(job("a", ["no_borrow"], [0.9, 0.99]), "local", dest)
    first = pd.read_csv(dest / "reps_scores.csv.gz"); assert len(first) == 2
    collect.fetch(job("b", ["no_borrow", "pp"], [0.9, 0.99, 0.5, 0.6]), "local", dest, add=True)   # the same no_borrow replicates
    assert len(pd.read_csv(dest / "reps_scores.csv.gz")) == 2                     # screening keeps no_borrow only; no duplicates
    before = (dest / "oc_results.tar.gz").read_bytes(), (dest / "reps_scores.csv.gz").read_bytes()
    with pytest.raises(SystemExit, match="scores differ"):
        collect.fetch(job("c", ["no_borrow"], [0.8, 0.99]), "local", dest, add=True)
    assert ((dest / "oc_results.tar.gz").read_bytes(), (dest / "reps_scores.csv.gz").read_bytes()) == before   # nothing replaced


def test_collecting_results_without_scores_removes_older_scores(tmp_path):
    import io as _io, tarfile as _tf
    collect = _script("collect_oc")
    job = tmp_path / "job"; (job / "specs").mkdir(parents=True); (job / "specs" / "index.txt").write_text("s1\n")
    with _tf.open(job / "task_1.tar.gz", "w:gz") as t:
        data = b"{}"; info = _tf.TarInfo("s1.oc.json"); info.size = len(data); t.addfile(info, _io.BytesIO(data))
    dest = tmp_path / "grid"; dest.mkdir(); (dest / "reps_scores.csv.gz").write_bytes(b"old")
    collect.fetch(str(job), "local", dest)
    assert (dest / "oc_results.tar.gz").exists() and not (dest / "reps_scores.csv.gz").exists()


def test_ladder_outcomes_are_reported_not_repaired():
    cal = _script("calibrate_oc")
    df = _screen_rows(); planned = (-0.5, 0.0, 0.5)
    pick = lambda cap, slack, d=df: cal.calibrate(d, cap, 0.5, planned, slack, ts.ZERO_LIMIT_ALIASES, references=True).set_index("method").ladder_outcome
    assert pick(0.05, 0.0)["PP_FIXED"] == "chosen at the zero-borrowing end of the ladder"
    assert pick(0.08, 0.0)["PP_FIXED"] == "every setting qualifies (domain boundary reached)"
    odd = df.copy(); odd.loc[(odd.config == "pp_a0_0") & (odd.hist_shift_sd == -0.5) & (odd.effect_sd == 0), "rejection_rate"] = 0.09
    # the synthetic power-prior ladder is a subset (0.1 and 0): its most-borrowing setting tried is not the declared end
    assert pick(0.08, 0.0, odd)["PP_FIXED"] == "chosen at the most-borrowing setting tried (ladder truncated)"
    top = pd.concat([odd, odd[odd.config == "pp_a0_0.1"].assign(config="pp_a0_0.5")])   # the declared first setting, best power
    top.loc[(top.config == "pp_a0_0.5") & (top.effect_sd > 0), "rejection_rate"] = 0.9
    assert pick(0.08, 0.0, top)["PP_FIXED"] == "chosen at the most-borrowing end of the ladder"
    low = df[df.config != "pp_a0_0"]                                                # the declared zero limit not run
    assert pick(0.08, 0.0, low)["PP_FIXED"] == "every setting qualifies (domain boundary reached)"
    two = pd.concat([low, low[low.config == "pp_a0_0.1"].assign(config="pp_a0_0.5", rejection_rate=0.2)])
    assert pick(0.08, 0.0, two)["PP_FIXED"] == "chosen at the least-borrowing setting tried (ladder truncated)"
    mid = pd.concat([df, df[df.config == "pp_a0_0.1"].assign(config="pp_a0_0.5", rejection_rate=0.2)])
    assert pick(0.08, 0.0, mid)["PP_FIXED"] == "interior"
    assert set(pick(0.02, 0.0)) == {"no qualifying setting"}
    assert pick(0.025, 0.0)["NO_BORROW"] == "chosen at the highest threshold of the ladder" and pick(0.05, 0.0)["NO_BORROW"] == "interior"


def test_joint_configurations_ids_parameters_and_register():
    ids = ts.joint_config_ids()
    assert ids[0] == "no_borrow" and len(ids) == len(set(ids)) == 222
    reg = MethodRegister()
    cal = ts.configurations_by_id()
    for d in ts.JOINT_DESIGNS + ts.RARE_DESIGNS:
        cs = ts.joint_configurations(d)
        assert [c["config_id"] for c in cs] == ids
        for c in cs:
            reg.validate_params(c["method_id"], c["params"])                          # every setting is a valid plan parameter set
            method, p = ts.joint_parameters(c["config_id"])                            # the id reads back to its values
            assert method == c["method_id"] and ts.joint_config(c["config_id"], d) == c
            if c["config_id"] in cal and d in ts.JOINT_DESIGNS:                        # an id both sets hold is the same setting
                assert cal[c["config_id"]] == c
    by = {}
    for c in ts.joint_configurations("hetero5"):
        by.setdefault(c["method_id"], []).append(c)
    sizes = {m: len(v) for m, v in by.items()}
    assert sizes == {"NO_BORROW": 23, "FULL_POOL": 1, "PP_FIXED": 10, "NPP": 20, "RMAP": 29, "SAM": 30, "DISCOUNT_PRIOR": 73,
                     "COMMENSURATE": 19, "TEST_THEN_POOL": 17}
    assert by["FULL_POOL"][0] == {"config_id": "full_pool", "method_id": "FULL_POOL", "params": {"engine": "analytic"}}
    # power prior: a0 x 300 historical patients = the borrowed patients in the id
    pp = {ts.joint_parameters(c["config_id"])[1]["borrowed_patients"]: c["params"]["a0"] for c in by["PP_FIXED"]}
    assert sorted(pp) == [0, 1, 2, 3, 5, 8, 12, 20, 30, 50] and all(a0 * 300 == pytest.approx(m) for m, a0 in pp.items())
    # NPP: Beta(m c, (1 - m) c), prior mean m and a + b = c
    for c in by["NPP"]:
        p = ts.joint_parameters(c["config_id"])[1]; a, b = c["params"]["a0_prior"]["a"], c["params"]["a0_prior"]["b"]
        assert a / (a + b) == pytest.approx(p["a0_mean"]) and a + b == pytest.approx(p["a0_concentration"])
    assert {(ts.joint_parameters(c["config_id"])[1]["tau_scale"], c["params"]["tau_prior"]["scale"]) for c in by["RMAP"]} == \
        {(s, s) for s in (0.125, 0.25, 0.5, 1.0)}
    assert next(c for c in by["RMAP"] if c["config_id"] == "rmap_w1")["params"] == {"robust_weight": 1, "tau_prior": ts.RMAP_TAU, "n_components": 3}
    # SAM: delta in SD_REF units, every prior odds explicit (odds 1 = the likelihood-ratio weight)
    s = next(c for c in by["SAM"] if c["config_id"] == "sam_d0.35sd_q1")["params"]
    assert s == {"delta": round(0.35 * ts.SD_REF, 6), "informative_prior": "pooled_beta", "prior_odds": 1.0}
    # discount prior: all three knobs, and its zero end
    d = next(c for c in by["DISCOUNT_PRIOR"] if c["config_id"] == "discount_a0.25_s0.6_k10")["params"]
    assert (d["alpha_max"], d["weibull_scale"], d["weibull_shape"]) == (0.25, 0.6, 10)
    # commensurate: Gamma(shape, shape / (T v)) keeps the prior mean at T patients' worth of precision whatever the shape
    v = ts.P_POP * (1 - ts.P_POP)
    for c in by["COMMENSURATE"]:
        if c["config_id"] != "commensurate_noext":
            p = ts.joint_parameters(c["config_id"])[1]; tp = c["params"]["tau_prior"]
            assert tp["shape"] == p["gamma_shape"] and tp["shape"] / tp["rate"] == pytest.approx(p["T"] * v, rel=1e-8)
    # shape 1 is the ladder's commensurate prior at the same T, value for value
    assert ts.joint_config("commensurate_T10_g1", "homog3") == {**cal["commensurate_T10"], "config_id": "commensurate_T10_g1"}
    # test-then-pool: both tests at every alpha below 1; alpha 1 (never pools) once
    assert {(c["params"]["alpha_test"], c["params"]["test"]) for c in by["TEST_THEN_POOL"]} == \
        {(a, t) for a in (0.05, 0.1, 0.2, 0.3, 0.5, 0.7, 0.8, 0.9) for t in ("chisq", "fisher")} | {(1, "chisq")}
    for m, z in ts.JOINT_ZERO_ENDS.items():
        assert z in ids and (z == "no_borrow" or ts.joint_parameters(z)[0] == m)
    with pytest.raises(ValueError):
        ts.joint_parameters("pp_x0.1")
    assert ts.joint_parameters("pp_a0_0.1") == ("PP_FIXED", {"a0": 0.1})                 # the add-on's a0 ids
    with pytest.raises(KeyError):
        ts.resolve_joint_config("pp_m7", "homog3")                                    # well formed, but not a declared setting
    assert ts.resolve_joint_config("nb_s0.9612", "homog3")["rule"] == {"probability": 0.9612}


def test_joint_screening_bundle_grid_script_and_cost(banks, tmp_path, monkeypatch, capsys):
    jb = {d: banks[d] for d in ts.JOINT_DESIGNS}
    specs, refused, prefit = ts.joint_screening_bundle(jb, 2, "conditional", (20, 50), 500)
    assert len(specs) == 5 * 2 * 2 * (len(ts.WINDOW_DRIFTS) + 1) and refused == [] and len(prefit) == 10
    assert all(len(s["configurations"]) == 222 and s["configurations"][0]["config_id"] == "no_borrow" for s in specs)
    assert all(s["design"]["config_set"] == "joint" for s in specs + prefit)
    # the same scenarios and seeds as the calibration bundle: identical datasets for a setting both sets hold
    cal, _, cal_prefit = ts.screening_bundle({"homog3": banks["homog3"]}, 2, "conditional", (20, 50), 500)
    joint_h = [s for s in specs if s["design"]["bank"]["design"] == "homog3"]
    strip = lambda s: {k: v for k, v in s.items() if k not in ("configurations", "design")}
    assert [strip(s) for s in joint_h] == [strip(s) for s in cal]
    # one MAP prefit per history and tau scale (the cache is keyed by the MAP settings, not the robust weight)
    for p in prefit:
        assert sorted(c["params"]["tau_prior"]["scale"] for c in p["configurations"]) == [0.125, 0.25, 0.5, 1.0]
    assert [c["config_id"] for c in ts.map_prefit_configs(ts.calibration_configurations())] == ["rmap_w0.05"]
    assert [c["config_id"] for c in cal_prefit[0]["configurations"]] == ["rmap_w0.05"]   # the calibration prefit as before
    # PP a0 follows the design's total size; a subset keeps no_borrow
    sub, _, sub_prefit = ts.joint_screening_bundle({"single1": banks["single1"]}, 1, "repeated", (20,), 10, ["no_borrow", "pp_m30"])
    assert [c["params"] for c in sub[0]["configurations"]] == [{"engine": "analytic"}, {"a0": 0.1, "engine": "analytic"}] and sub_prefit == []
    with pytest.raises(SystemExit, match="keep no_borrow"):
        ts.joint_screening_bundle({"single1": banks["single1"]}, 1, "repeated", (20,), 10, ["pp_m30"])
    # the grid script: same bundle, a register check, a cost estimate from the pilot's ledger
    grid = _script("make_oc_grid")
    out = tmp_path / "joint"
    monkeypatch.setattr(sys, "argv", ["make_oc_grid.py", "--joint", "--drift-scale", "sd", "--out", str(out)])
    grid.main()
    written = [json.loads(x) for x in (out / "specs.jsonl").read_text().splitlines()]
    head = grid.git_head()
    assert head and {s["design"].pop("engine_commit") for s in written} == {head}       # stamped with the engines it is for
    assert written == json.loads(json.dumps(specs)) and json.loads((out / "bundle_meta.json").read_text())["engine_commit"] == head
    assert len((out / "prefit_specs.jsonl").read_text().splitlines()) == 10 and pd.read_csv(out / "refused.csv").empty
    cost = pd.read_csv(out / "cost_estimate.csv")
    assert cost.fits.sum() == 200 * 222 * 500 and set(cost.method) == set(ts.JOINT_GRID) | {"NO_BORROW", "FULL_POOL"}
    led = pd.read_csv(REPO_ROOT / ts.COST_LEDGER)
    led = led[(led.stage == "screen") & (led.method == "COMMENSURATE") & (led.n_control == 50)]
    c50 = cost[(cost.method == "COMMENSURATE") & (cost.n_control == 50)].iloc[0]
    assert c50.seconds_per_1000_fits == pytest.approx(1000 * led.engine_seconds.sum() / led.fits.sum(), abs=0.01)
    assert c50.engine_hours == pytest.approx(c50.fits * c50.seconds_per_1000_fits / 1000 / 3600, abs=0.01)
    assert "22,200,000 fits" in capsys.readouterr().out
    # an n_c the ledger lacks takes its nearest n_c
    far = ts.engine_cost_estimate([dict(specs[0], n_control=100)], led.assign(stage="screen").to_dict("records"))
    assert {r["ledger_n_control"] for r in far if r["method"] == "COMMENSURATE"} == {50}
    monkeypatch.setattr(sys, "argv", ["make_oc_grid.py", "--joint", "--calibration", "--out", str(out)])
    with pytest.raises(SystemExit, match="choose one"):
        grid.main()


def test_addon_bundle_pairs_with_the_pilot_and_records_its_engines(banks, tmp_path, monkeypatch, capsys):
    """make_oc_grid.py --joint --methods addon: Steve's points (SAM prior odds 0.5 / 0.75 at every delta, the power prior at
    a0 = 0.2, 0.3, 0.5, robust MAP at tau HalfNormal(0.01) with weights 0.2 / 0.5 / 0.8, wow_mix50 at 0.5) on exactly the
    pilot's scenarios, seeds and replicates, for the pilot's engines (711db47)."""
    ids = ts.joint_addon_config_ids()
    assert ids[0] == "no_borrow" and len(ids) == 1 + 5 * 2 + 3 + 3 and not set(ids[1:]) & set(ts.joint_config_ids())
    cfg = {c["config_id"]: c for c in ts.joint_addon_configurations("homog3")}
    assert cfg["pp_a0_0.3"] == {"config_id": "pp_a0_0.3", "method_id": "PP_FIXED", "params": {"a0": 0.3, "engine": "analytic"}}   # a0 itself, not patients
    assert cfg["sam_d0.2sd_q0.75"]["params"] == {"delta": round(0.2 * ts.SD_REF, 6), "informative_prior": "pooled_beta", "prior_odds": 0.75}
    assert cfg["rmap_t0.01_w0.5"]["params"] == {"robust_weight": 0.5, "tau_prior": {"dist": "HalfNormal", "scale": 0.01}, "n_components": 3}
    assert ts.CONFIG_LABELS["rmap_t0.01_w0.5"] == "wow_mix50" and ts.resolve_joint_config("pp_a0_0.5", "single1")["params"] == {"a0": 0.5, "engine": "analytic"}
    common = {d: banks[d] for d in ts.JOINT_DESIGNS}
    pilot, _, _ = ts.joint_pp_screening_bundle(common, 2, "conditional", None, 500, methods=ts.joint_methods("pilot"))
    add, refused, prefit = ts.joint_pp_screening_bundle(common, 2, "conditional", None, 500, config_set="addon")
    strip = lambda s: {k: v for k, v in s.items() if k not in ("configurations", "paired_references")}
    assert refused == [] and len(add) == len(pilot) == 520 and [strip(s) for s in add] == [strip(s) for s in pilot]
    assert all([c["config_id"] for c in s["configurations"]] == ids for s in add)
    assert len(prefit) == 10 and {c["config_id"] for p in prefit for c in p["configurations"]} == {"rmap_t0.01_w0.2"}
    grid = _script("make_oc_grid")
    out = tmp_path / "addon"
    monkeypatch.setattr(sys, "argv", ["make_oc_grid.py", "--joint", "--methods", "addon", "--engine-commit", "711db472", "--out", str(out)])
    grid.main()
    text = capsys.readouterr().out
    written = [json.loads(x) for x in (out / "specs.jsonl").read_text().splitlines()]
    assert {s["design"].pop("engine_commit") for s in written} == {"711db472"} and written == json.loads(json.dumps(add))
    meta = json.loads((out / "bundle_meta.json").read_text())
    assert (meta["engine_commit"], meta["config_set"], meta["specs"], meta["prefit_specs"], meta["fits"]) == ("711db472", "addon", 520, 10, 520 * 17 * 500)
    cost = pd.read_csv(out / "cost_estimate.csv")
    by = cost.groupby("method").fits.sum().to_dict()
    assert by == {"NO_BORROW": 260_000, "SAM": 2_600_000, "PP_FIXED": 780_000, "RMAP": 780_000}
    assert meta["engine_hours_estimate"] == pytest.approx(cost.engine_hours.sum(), abs=0.01) and "4,420,000 fits" in text
    assert "for the engines at 711db472" in text


def test_certification_bundle_resolves_joint_settings(banks):
    fz = {("hetero5_k01", 20): {"configs": ["pp_m8", "rmap_t0.25_w0.3", "commensurate_noext", "commensurate_T3_g0.3"],
                                "paired_references": ["no_borrow", "commensurate_noext"]}}
    specs, refused = ts.certification_bundle({"hetero5": banks["hetero5"]}, fz, "conditional", 2000, 2000, resolve=ts.resolve_joint_config,
                                             design_note={"config_set": "joint"})
    assert refused == [r for r in refused if r["drift_sd"] == 0.75] and len(refused) == 1
    cert = [s for s in specs if s["design"]["stage"] == "certify"]; ev = [s for s in specs if s["design"]["stage"] == "evaluate"]
    assert len(cert) == len(ts.G_DRIFTS) + 1 and len(ev) == len(ts.WINDOW_DRIFTS)
    assert all(s["seed"] == ts.spec_seed("certify", "hetero5", 1) and s["reps"] == 2000 for s in cert)
    assert all(s["seed"] == ts.spec_seed("evaluate", "hetero5", 1) and s["paired_references"] == ["no_borrow", "commensurate_noext"] for s in ev)
    cfg = {c["config_id"]: c for c in specs[0]["configurations"]}
    assert list(cfg)[0] == "no_borrow" and cfg["pp_m8"]["params"]["a0"] == pytest.approx(8 / 300)
    assert cfg["rmap_t0.25_w0.3"]["params"]["tau_prior"]["scale"] == 0.25 and all(s["design"]["config_set"] == "joint" for s in specs)
    with pytest.raises(KeyError):                                                    # ladder ids are not resolved as joint ones
        ts.certification_bundle({"hetero5": banks["hetero5"]}, {("hetero5_k01", 20): {"configs": ["pp_a0_0.1"]}}, "conditional", 10, 10,
                                resolve=ts.resolve_joint_config)


def test_rare_event_family(banks, tmp_path, monkeypatch):
    """Control rates 0.05 / 0.10: drift on the log-odds scale (the window = odds ratio 2 .. 1/2), the 50%-power effect,
    the family's own domain and units; the common family's functions and constants unchanged."""
    from statistics import NormalDist
    d = "hetero3r_p05"
    assert ts.DESIGN_INDEX[d] >= ts.ORIGINAL_LAYOUT_DESIGNS and ts.p0_of(d) == 0.05 and ts.history_total(d) == 600
    assert [p for *_, p in ts.DESIGNS[d]["studies"]] == pytest.approx([0.0375, 0.05, 0.0625])
    assert ts.sd_ref_of(d) == pytest.approx(np.sqrt(0.05 * 0.95)) and ts.variance_unit_of(d) == pytest.approx(0.0475)
    # drift: logit(p_c) = logit(anchor) - drift ln 4, so +-0.5 is an odds ratio of 1/2 and 2
    odds = lambda p: p / (1 - p)
    for drift, ratio in ((0.5, 0.5), (-0.5, 2.0), (0.25, 2 ** -0.5)):
        r = ts.true_rates(d, 0.06, drift, 0.0)
        assert odds(r["current control"]) / odds(0.06) == pytest.approx(ratio)
    # effect: 50% power for the one-sided Wald test without borrowing at n_c 50, n_t 100 (normal approximation)
    z = NormalDist().inv_cdf(0.975)
    for design, p0 in (("single1r_p05", 0.05), ("homog3r_p10", 0.10)):
        rd = ts.effect_sd_of(design) * ts.sd_ref_of(design)
        assert rd == pytest.approx(ts.rare_effect_rd(p0)) and rd == pytest.approx(z * np.sqrt((p0 + rd) * (1 - p0 - rd) / 100 + p0 * (1 - p0) / 50), rel=1e-9)
        r = ts.true_rates(design, p0, -0.375, ts.effect_sd_of(design))
        assert r["current treatment"] - r["current control"] == pytest.approx(rd)        # the same risk difference at every drift
    assert ts.rare_effect_rd(0.05) == pytest.approx(0.0911, abs=1e-4) and ts.rare_effect_rd(0.10) == pytest.approx(0.1158, abs=1e-4)
    # the family's own domain; the common default is unchanged
    low = ts.true_rates(d, 0.025, 0.5, 0.0)
    assert ts.refusal(low) is not None and ts.refusal(low, ts.domain_of(d)) is None and ts.domain_of("homog3") == ts.DOMAIN
    assert all(not b["summary"]["conditional_window_unavailable"] for x, b in banks.items() if ts.family_of(x) == "rare")
    # joint grids in the family's units: SAM delta x sqrt(p0 (1 - p0)), commensurate v = p0 (1 - p0), power prior over 600
    c = {x["config_id"]: x for x in ts.joint_configurations(d)}
    assert c["sam_d0.2sd_q0.3"]["params"]["delta"] == round(0.2 * np.sqrt(0.0475), 6)
    tp = c["commensurate_T10_g3"]["params"]["tau_prior"]
    assert tp["shape"] / tp["rate"] == pytest.approx(10 * 0.0475) and c["pp_m30"]["params"]["a0"] == pytest.approx(0.05)
    # the screening bundle: n_c 50 and 100, the extended seed layout, the log-odds drift recorded
    specs, refused, prefit = ts.joint_screening_bundle({d: banks[d]}, 2, "conditional", None, 500)
    assert refused == [] and len(specs) == 2 * 2 * 10 and len(prefit) == 2 and {s["n_control"] for s in specs} == {50, 100}
    assert all(s["n_treatment"] == 2 * s["n_control"] and s["seed"] == ts.spec_seed("screen", d, s["design"]["bank"]["k"]) for s in specs)
    w = next(s for s in specs if s["design"]["hist_shift_sd"] == -0.5 and s["design"]["effect_sd"] == 0)
    assert w["design"]["family"] == "rare" and w["design"]["drift_log_odds"] == pytest.approx(-np.log(2))
    assert odds(w["p_control"]) / odds(w["design"]["anchor_rate"]) == pytest.approx(2.0, rel=1e-6)
    pw = next(s for s in specs if s["design"]["role"] == "power")
    assert pw["p_treatment"] - pw["p_control"] == pytest.approx(ts.rare_effect_rd(0.05), abs=1e-9) and pw["design"]["effect_rd"] == pytest.approx(ts.rare_effect_rd(0.05))
    rep = ts.joint_screening_bundle({d: banks[d]}, 1, "repeated", None, 10)[0][0]
    assert rep["design"]["anchor"] == "population pooled control rate of the design (0.05)" and rep["design"]["anchor_rate"] == pytest.approx(0.05)
    # certification: both stress points exist at these rates, the family's effect in the evaluation
    cert, ref = ts.certification_bundle({d: banks[d]}, {(f"{d}_k01", 50): {"configs": ["sam_d0.2sd_q0.3"]}}, "conditional", 100, 100,
                                        resolve=ts.resolve_joint_config)
    assert ref == [] and sorted(s["design"]["hist_shift_sd"] for s in cert if s["design"]["role"] == "stress") == [-0.75, 0.75]
    assert {round(s["design"]["effect_sd"], 9) for s in cert if s["design"]["stage"] == "evaluate"} == {round(ts.effect_sd_of(d), 9)}
    # the one-parameter ladders are set in the common family's units: refused for a rare design
    with pytest.raises(SystemExit, match="common-rate family"):
        ts.screening_bundle({d: banks[d]}, 1, "conditional", (50,), 10)
    grid = _script("make_oc_grid")
    out = tmp_path / "rare"
    monkeypatch.setattr(sys, "argv", ["make_oc_grid.py", "--joint", "--family", "rare", "--out", str(out)])
    grid.main()
    cost = pd.read_csv(out / "cost_estimate.csv")
    assert cost.fits.sum() == 6 * 2 * 2 * 10 * 222 * 500 and set(cost.n_control) == {50, 100} and set(cost.ledger_n_control) == {50}
    monkeypatch.setattr(sys, "argv", ["make_oc_grid.py", "--calibration", "--designs", "homog3r_p10", "--out", str(out)])
    with pytest.raises(SystemExit, match="common-rate family"):
        grid.main()


def test_calibration_bundle_is_byte_identical_to_main(tmp_path, monkeypatch):
    """The one-parameter ladders' screening bundle, written by main b4b223e (--calibration --k 2 --reps 10): its files'
    SHA-256 digests. Every change on the joint grids must leave this path byte for byte as it was. The one exception is
    COMMENSURATE's engine, written out as rstan in every configuration (the register default is psborrow2), PP_FIXED's
    engine, written out as analytic (the register default is hdbayes since PP_FIXED 2.0), NPP's engine, written out as
    quadrature (the binary default is hdbayes since NPP 3.0), the anchors' engine, written out as analytic (the default
    is hdbayes since NO_BORROW / FULL_POOL 2.0), and RMAP's n_components, written
    out as 3 (the default before RMAP 1.4): with those keys taken out again, specs.jsonl is main's byte for byte."""
    import hashlib
    grid = _script("make_oc_grid")
    monkeypatch.setattr(sys, "argv", ["make_oc_grid.py", "--calibration", "--k", "2", "--reps", "10", "--out", str(tmp_path)])
    grid.main()
    specs = [json.loads(line) for line in (tmp_path / "specs.jsonl").read_text().splitlines()]
    com = [c for s in specs for c in s["configurations"] if c["method_id"] == "COMMENSURATE"]
    assert com and all(c["params"].pop("engine") == "rstan" for c in com)
    pp = [c for s in specs for c in s["configurations"] if c["method_id"] == "PP_FIXED"]
    assert pp and all(c["params"].pop("engine") == "analytic" for c in pp)
    npp = [c for s in specs for c in s["configurations"] if c["method_id"] == "NPP"]
    assert npp and all(c["params"].pop("engine") == "quadrature" for c in npp)
    anchors = [c for s in specs for c in s["configurations"] if c["method_id"] in ("NO_BORROW", "FULL_POOL")]
    assert anchors and all(c["params"].pop("engine") == "analytic" for c in anchors)
    rmap = [c for s in specs for c in s["configurations"] if c["method_id"] == "RMAP"]
    assert rmap and all(c["params"].pop("n_components") == 3 for c in rmap)
    prefit = [json.loads(line) for line in (tmp_path / "prefit_specs.jsonl").read_text().splitlines()]
    pre = [c for s in prefit for c in s["configurations"]]                 # the MAP prefits carry the same settings,
    assert pre and all(c["params"].pop("n_components") == 3 for c in pre)  # so their cache keys match the fits'
    (tmp_path / "prefit_specs.jsonl").write_text("".join(json.dumps(s, separators=(",", ":")) + "\n" for s in prefit))
    (tmp_path / "specs.jsonl").write_text("".join(json.dumps(s, separators=(",", ":")) + "\n" for s in specs))
    main_sha = {"specs.jsonl": "9302c897846c637cb6747c32b8e772a335df3c49f9ee3add3eacddada93ac11f",
                "prefit_specs.jsonl": "51d3c1d1efcabb6f0beb1963d2ef9b36a1bb8a01968cd5a080d2d5b35f4dd995",
                "index.txt": "66247c05e69e6324127b6d38d80901de16fb617a6acddd0fce842e41ee3aa3c0",
                "refused.csv": "ac9fc0c47eada07e1894017a7bd2d08be2ac99894e40966740e19053ca9fe6c0"}
    assert {f: hashlib.sha256((tmp_path / f).read_bytes()).hexdigest() for f in main_sha} == main_sha


def test_percentage_point_drift_truth(banks):
    """p_c = anchor - d / 100 exactly, d = the history's advantage (positive = history better), the effect 0.4 SD_REF above
    it; hist_shift_sd keeps its meaning (the same drift in SD_REF units)."""
    assert ts.JOINT_PP_DRIFTS == (-20, -15, -10, -7.5, -5, -2.5, 0, 2.5, 5, 7.5, 10, 15, 20) and ts.PP_WINDOWS == (7.5, 15, 20)
    assert ts.EFFECT_PP == pytest.approx(18.3303, abs=1e-4)
    h = banks["hetero5"]["histories"][0]
    for design, hist, exp in (("homog3", banks["homog3"]["histories"][0], "repeated"), ("hetero5", h, "conditional")):
        anchor = ts.anchor_rate(design, hist, exp)
        for d in (-20, -7.5, 0, 2.5, 20):
            for e in (0.0, ts.EFFECT_SD):
                sp = ts.scenario_spec_pp(design, hist, exp, 20, d, e, "screen", "power" if e else "window", 10, [ts.joint_config("no_borrow", design)])
                assert sp["p_control"] == round(anchor - d / 100, 10) and sp["p_treatment"] == round(anchor - d / 100 + e * ts.SD_REF, 10)
                assert sp["design"]["drift_scale"] == "pp" and sp["design"]["drift_pp"] == d and sp["design"]["hist_shift_sd"] == pytest.approx(d / 100 / ts.SD_REF)
                assert sp["design"]["effect_pp"] == pytest.approx(100 * e * ts.SD_REF) and list(sp)[0] == "scenario_id"
    assert ts.scenario_spec_pp("homog3", banks["homog3"]["histories"][0], "repeated", 20, 7.5, 0.0, "screen", "window", 10, [])["scenario_id"] == \
        "screen_homog3_k01_repe_nc20_eff0.0_ppp07.5"
    low = {"k": 30, "history_id": "homog3_k30", "seed": 0, "studies": [{"study_id": f"H{i}", "n": 100, "x": 21} for i in (1, 2, 3)]}
    with pytest.raises(ValueError, match="outside the declared domain"):         # 0.21 - 0.20 = 0.01 < 0.02: refused, never clipped
        ts.scenario_spec_pp("homog3", low, "conditional", 20, 20, 0.0, "screen", "window", 10, [])
    st = ts.pp_window_status("homog3", low, "conditional")
    assert not st["window_available"] and {r["drift_pp"] for r in st["refused"]} == {20.0}
    with pytest.raises(ValueError, match="log-odds"):
        ts.true_rates_pp("homog3r_p05", 0.05, 5, 0.0)
    # every bank history of the common-rate designs, both experiments: no scenario of the grid leaves the domain
    assert [(d, x["history_id"], e) for d in ts.JOINT_DESIGNS for x in banks[d]["histories"] for e in ts.EXPERIMENTS
            if not ts.pp_window_status(d, x, e)["window_available"]] == []


def test_percentage_point_bundle_power_at_every_drift_and_the_pilot_methods(banks, tmp_path, monkeypatch, capsys):
    assert ts.joint_methods("pilot") == ts.PILOT_METHODS and ts.joint_methods("all") is None and ts.joint_methods(None) is None
    assert ts.joint_methods("NO_BORROW,SAM") == ("NO_BORROW", "SAM")
    for bad, msg in (("SAM", "keep NO_BORROW"), ("NO_BORROW,FOO", "unknown methods")):
        with pytest.raises(ValueError, match=msg):
            ts.joint_methods(bad)
    pilot = ts.joint_configurations("homog5", ts.joint_methods("pilot"))
    assert {c["method_id"] for c in pilot} == set(ts.PILOT_METHODS) and len(pilot) == 130 and pilot[0]["config_id"] == "no_borrow"
    assert "full_pool" in {c["config_id"] for c in pilot} and not {"COMMENSURATE", "DISCOUNT_PRIOR"} & {c["method_id"] for c in pilot}
    reg = MethodRegister()
    for c in pilot:
        reg.validate_params(c["method_id"], c["params"])
    jb = {d: banks[d] for d in ("homog3", "hetero5")}
    specs, refused, prefit = ts.joint_pp_screening_bundle(jb, 2, "conditional", None, 500, methods=ts.joint_methods("pilot"))
    assert refused == [] and len(specs) == 2 * 2 * 2 * 26 and len(prefit) == 4 and len({s["scenario_id"] for s in specs}) == len(specs)
    cells = {}
    for s in specs:
        cells.setdefault((s["design"]["bank"]["history_id"], s["n_control"]), set()).add((s["design"]["drift_pp"], s["design"]["effect_sd"]))
    for got in cells.values():                                                    # the null and the effect at all 13 drifts
        assert got == {(d, e) for d in ts.JOINT_PP_DRIFTS for e in (0.0, ts.EFFECT_SD)}
    assert all(s["seed"] == ts.spec_seed("screen", s["design"]["bank"]["design"], s["design"]["bank"]["k"]) for s in specs)
    assert all(s["paired_references"] == ["ttp_a1"] and [c["config_id"] for c in s["configurations"]] == [c["config_id"] for c in pilot] for s in specs)
    assert all(s["design"]["config_set"] == "joint" and s["design"]["drift_scale"] == "pp" for s in specs + prefit)
    # drift 0 is the SD-unit grid's drift 0: the same seed and truth, so the same datasets
    sd_specs = ts.joint_screening_bundle({"homog3": banks["homog3"]}, 1, "conditional", (20,), 500)[0]
    z_sd = next(s for s in sd_specs if s["design"]["hist_shift_sd"] == 0 and s["design"]["effect_sd"] == 0)
    z_pp = next(s for s in specs if s["design"]["bank"]["history_id"] == "homog3_k01" and s["n_control"] == 20 and s["design"]["drift_pp"] == 0
                and s["design"]["effect_sd"] == 0)
    assert (z_pp["seed"], z_pp["p_control"], z_pp["p_treatment"], z_pp["historical"]) == (z_sd["seed"], z_sd["p_control"], z_sd["p_treatment"], z_sd["historical"])
    with pytest.raises(SystemExit, match="log-odds"):
        ts.joint_pp_screening_bundle({"single1r_p05": banks["single1r_p05"]}, 1, "conditional", None, 10)
    # the grid script: percentage points are the common family's default; the pilot's counts and its cost
    grid = _script("make_oc_grid")
    out = tmp_path / "pilot"
    monkeypatch.setattr(sys, "argv", ["make_oc_grid.py", "--joint", "--methods", "pilot", "--out", str(out)])
    grid.main()
    assert len((out / "specs.jsonl").read_text().splitlines()) == 5 * 2 * 2 * 26 and pd.read_csv(out / "refused.csv").empty
    cost = pd.read_csv(out / "cost_estimate.csv")
    assert cost.fits.sum() == 520 * 130 * 500 and set(cost.method) == set(ts.PILOT_METHODS)
    fp = cost[cost.method == "FULL_POOL"]
    assert set(fp.ledger_method) == {"PP_FIXED"} and (fp.seconds_per_1000_fits == cost[cost.method == "PP_FIXED"].seconds_per_1000_fits.values).all()
    assert "33,800,000 fits" in capsys.readouterr().out
    for argv, msg in ((["--family", "rare", "--drift-scale", "pp"], "rare-event"), (["--drift-scale", "logodds"], "common-rate"),
                      (["--methods", "SAM"], "keep NO_BORROW"), (["--designs", "homog3,single1r_p05"], "one bundle per design family")):
        monkeypatch.setattr(sys, "argv", ["make_oc_grid.py", "--joint", *argv, "--out", str(tmp_path / "x")])
        with pytest.raises(SystemExit, match=msg):
            grid.main()
    # the SD-unit grid with the pilot's methods: the same filter
    monkeypatch.setattr(sys, "argv", ["make_oc_grid.py", "--joint", "--drift-scale", "sd", "--methods", "pilot", "--designs", "homog3", "--k", "1",
                                      "--out", str(tmp_path / "sd")])
    grid.main()
    sd = [json.loads(x) for x in (tmp_path / "sd" / "specs.jsonl").read_text().splitlines()]
    assert len(sd) == 20 and all(len(x["configurations"]) == 130 and "drift_scale" not in x["design"] for x in sd)


def test_collector_carries_the_drift_scale(banks):
    collect = _script("collect_oc")
    h = banks["homog3"]["histories"][0]
    sp = ts.scenario_spec_pp("homog3", h, "conditional", 20, -7.5, 0.0, "screen", "window", 10, [ts.joint_config("no_borrow", "homog3")])
    d = {"scenario": {k: v for k, v in sp.items() if k != "configurations"}, "truth": {"true_effect": 0.0, "rule": {"probability": 0.975}},
         "reference_config": "no_borrow", "results": [{"config_id": "no_borrow", "method_id": "NO_BORROW", "reps": 10, "fitted": 10, "failed": 0,
                                                       "rejection_rate": 0.1, "seconds": 0.1}]}
    row = collect.track_s_row(d, d["results"][0])
    assert row["drift_scale"] == "pp" and row["drift_pp"] == -7.5 and row["hist_shift_sd"] == pytest.approx(-0.075 / ts.SD_REF)
