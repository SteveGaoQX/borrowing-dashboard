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
        assert b["population_model"]["pooled_rate"] == pytest.approx(0.30)
    assert len({h["seed"] for b in banks.values() for h in b["histories"]}) == len(ts.DESIGNS) * ts.K_BANK
    # the five-study designs: the same 300 patients and the same range of study rates as homog3 / hetero3
    for five, three in (("homog5", "homog3"), ("hetero5", "hetero3")):
        st5, st3 = ts.DESIGNS[five]["studies"], ts.DESIGNS[three]["studies"]
        assert len(st5) == 5 and ts.history_total(five) == ts.history_total(three) == 300
        assert (min(p for *_, p in st5), max(p for *_, p in st5)) == (min(p for *_, p in st3), max(p for *_, p in st3))
    assert list(ts.DESIGNS)[:3] == list(ts.CALIBRATION_DESIGNS) and set(ts.JOINT_DESIGNS) == set(ts.DESIGNS)
    # a history whose window leaves the domain is counted, never redrawn (hetero3_k20, pooled rate 0.247, in the committed bank)
    un = {d: b["summary"]["conditional_window_unavailable"] for d, b in banks.items()}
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
    assert by["PP_FIXED"][-1]["params"] == {"a0": 0} and by["RMAP"][-1]["params"]["robust_weight"] == 1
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
    cfgs = [ts.calibration_configurations()[0], {"config_id": "nb_p0.95", "method_id": "NO_BORROW", "params": {}, "rule": {"probability": 0.95}}]
    spec = ts.scenario_spec("homog3", h, "conditional", 20, -0.25, 0.0, "certify", "acceptance", 100, cfgs, ["nb_p0.95"])
    d = {"scenario": {k: v for k, v in spec.items() if k != "configurations"}, "endpoint": "binary", "history_mode": "fixed",
         "truth": {"true_effect": 0.0, "rule": {"probability": 0.975}}, "reference_config": "no_borrow",
         "results": [{"config_id": "no_borrow", "method_id": "NO_BORROW", "reps": 100, "fitted": 100, "failed": 0, "rejection_rate": 0.03,
                      "rejection_mc_se": 0.017, "rejection_is": "type_I_error", "seconds": 0.2,
                      "paired_differences": [{"reference": "nb_p0.95", "paired_n": 100, "rejection_diff": -0.02, "rejection_diff_mc_se": 0.01}]},
                     {"config_id": "nb_p0.95", "method_id": "NO_BORROW", "rule_probability": 0.95, "reps": 100, "fitted": 99, "failed": 1,
                      "rejection_rate": 0.05, "rejection_mc_se": 0.02, "rejection_is": "type_I_error", "seconds": 0.3}]}
    rows = [collect.track_s_row(d, r) for r in d["results"]]
    assert [r["rule_probability"] for r in rows] == [0.975, 0.95] and rows[0]["history"] == "homog3_k01" and rows[0]["stage"] == "certify"
    assert rows[0]["hist_shift_sd"] == -0.25 and rows[0]["role"] == "acceptance" and rows[1]["attempted"] == 100 and rows[1]["reps"] == 99
    assert json.loads(rows[0]["paired"])[0]["reference"] == "nb_p0.95" and rows[1]["paired"] is None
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

