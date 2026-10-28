"""Continuous OC grid with fixed history (docs/design/OC_CONTINUOUS.md): the scenario table and its drift / effect
algebra, the spec bundle, the collector's rows and archive, the committed results, and the Simulations page's figure."""
import importlib.util
import io
import json
import sys
import tarfile

import pandas as pd
import pytest

from dynborrow import EXAMPLES_DIR, REPO_ROOT
from dynborrow.app import views

GRID_DIR = REPO_ROOT / "examples" / "oc_full" / "continuous_v1"


def _script(name: str):
    spec = importlib.util.spec_from_file_location(name, REPO_ROOT / "scripts" / f"{name}.py")
    mod = importlib.util.module_from_spec(spec); spec.loader.exec_module(mod)
    return mod


@pytest.fixture(scope="module")
def bundle(tmp_path_factory):
    grid = _script("make_oc_grid_continuous")
    out = tmp_path_factory.mktemp("specs")
    argv = sys.argv
    try:
        sys.argv = ["make_oc_grid_continuous.py", "--reps", "2000", "--out", str(out)]
        grid.main()
    finally:
        sys.argv = argv
    return grid, [json.loads(line) for line in (out / "specs.jsonl").read_text().splitlines()], (out / "index.txt").read_text().split()


def test_scenario_table_dimensions(bundle):
    grid, specs, index = bundle
    assert len(specs) == 4 * 13 * 2 * 2 + 13 * 2 * 2 == 260
    assert [s["scenario_id"] for s in specs] == index and len(set(index)) == 260
    main = [s for s in specs if s["current_sd"] == "sampled"]; known = [s for s in specs if s["current_sd"] == "true"]
    assert len(main) == 208 and {s["design"]["history"] for s in known} == {"homog3"} and all(s["scenario_id"].endswith("_knownsd") for s in known)
    assert {s["design"]["hist_shift_sd"] for s in specs} == set(grid.DRIFTS) and 0.0 in grid.DRIFTS
    assert min(grid.DRIFTS) == -max(grid.DRIFTS) == -1.0
    assert {s["n_control"] for s in specs} == {20, 50} and all(s["n_treatment"] == 2 * s["n_control"] for s in specs)
    assert {s["design"]["effect_sd"] for s in specs} == {0.0, 0.4}
    assert {s["seed"] for s in specs} == {2027} and {s["reps"] for s in specs} == {2000}     # one seed: common random numbers
    assert all(s["history_mode"] == "fixed" and s["execution"]["n_draws"] == 20000 and s["engine_seed_offset"] > 0 for s in specs)


def test_drift_and_effect_algebra(bundle):
    """s = b (m_H - mu_c) / sigma and mu_t - mu_c = b e sigma, with b = +1 (higher is better) or -1, m_H the
    precision-weighted pooled historical mean; the rule tests benefit in the endpoint's direction."""
    _, specs, _ = bundle
    for s in specs:
        h = s["historical"]; w = [x["n"] / x["sd"] ** 2 for x in h]
        m_h = sum(wi * x["mean"] for wi, x in zip(w, h)) / sum(w)
        b = 1.0 if s["endpoint"]["direction"] == "higher_is_better" else -1.0
        sigma = s["sd_control"]
        assert s["design"]["hist_mean"] == pytest.approx(m_h, abs=1e-8)
        assert b * (m_h - s["mean_control"]) / sigma == pytest.approx(s["design"]["hist_shift_sd"], abs=1e-9)
        assert s["mean_treatment"] - s["mean_control"] == pytest.approx(b * s["design"]["effect_sd"] * sigma, abs=1e-8)
        assert s["rule"]["direction"] == ("greater" if b > 0 else "less") and s["sd_treatment"] == sigma


def test_histories_and_configurations(bundle):
    grid, specs, _ = bundle
    hs = grid.histories()
    crohn = json.loads((EXAMPLES_DIR / "datasets" / "rbest_crohn.json").read_text())
    assert [(x["n"], x["mean"], x["sd"]) for x in hs["crohn"]["studies"]] == [(x["n"], x["mean"], x["sd"]) for x in crohn["historical"]]
    def cochran_q(st):
        w = [x["n"] / x["sd"] ** 2 for x in st]; m = sum(wi * x["mean"] for wi, x in zip(w, st)) / sum(w)
        return sum(wi * (x["mean"] - m) ** 2 for wi, x in zip(w, st))
    assert cochran_q(hs["homog3"]["studies"]) == pytest.approx(2.0) and cochran_q(hs["hetero3"]["studies"]) == pytest.approx(18.0)
    assert cochran_q(hs["crohn"]["studies"]) == pytest.approx(11.2673, abs=1e-4)
    assert grid.pooled_mean(hs["homog3"]["studies"]) == grid.pooled_mean(hs["hetero3"]["studies"]) == grid.pooled_mean(hs["single1"]["studies"]) == 50.0
    assert sum(x["n"] for x in hs["single1"]["studies"]) == sum(x["n"] for x in hs["homog3"]["studies"]) == 300 and len(hs["single1"]["studies"]) == 1
    ids = [c["config_id"] for c in specs[0]["configurations"]]
    assert ids == ["no_borrow", "full_pool", "pp_a0_0.25", "pp_a0_0.5", "rmap_w0.2", "rmap_w0.5", "rmap_w0.2_tau8", "rmap_w0.5_tau8", "sam_d0.25sd", "sam_d0.5sd",
                   "ttp_a0.05", "discount_weibull", "npp", "commensurate"]
    for s in specs:
        sigma = s["sd_control"]; by = {c["config_id"]: c["params"] for c in s["configurations"]}
        assert [c["config_id"] for c in s["configurations"]] == ids
        assert by["sam_d0.25sd"]["delta"] == pytest.approx(0.25 * sigma) and by["sam_d0.5sd"]["delta"] == pytest.approx(0.5 * sigma)
        assert by["rmap_w0.5"]["tau_prior"]["scale"] == pytest.approx(sigma / 2) and by["rmap_w0.5_tau8"]["tau_prior"]["scale"] == pytest.approx(sigma / 8)
        assert s["estimand"]["control_vague_prior"]["sd"] == 100 * sigma


def _oc(direction="lower_is_better", bias=-8.8):
    return {"endpoint": "continuous", "history_mode": "fixed", "truth": {"true_effect": -35.2}, "reference_config": "no_borrow",
            "provenance": {"timestamp": "2026-10-27T00:00:00"},
            "scenario": {"scenario_id": "x", "endpoint": {"type": "continuous", "direction": direction}, "n_control": 20, "n_treatment": 40,
                         "mean_control": -44.77, "sd_control": 88.0, "current_sd": "sampled",
                         "design": {"history": "crohn", "effect_sd": 0.4, "hist_shift_sd": -0.25, "hist_mean": -44.77}},
            "results": [{"config_id": "full_pool", "method_id": "FULL_POOL", "reps": 2000, "fitted": 2000, "failed": 0, "rejection_rate": 0.9,
                         "rejection_mc_se": 0.0067, "rejection_is": "power", "coverage": 0.8, "coverage_mc_se": 0.009, "bias": bias, "bias_mc_se": 0.3,
                         "rmse": 17.6, "rmse_mc_se": 0.2, "mean_interval_width": 44.0, "width_mc_se": 0.1, "mean_precision_gain": 671.0}]}


def test_collector_rows_standardise_in_the_benefit_direction(tmp_path):
    collect = _script("collect_oc")
    d = _oc()
    row = collect.continuous_row(d, d["results"][0])
    assert row["bias_sd"] == pytest.approx(0.1)            # lower is better: an estimate 8.8 below the truth favours the treatment
    assert row["rmse_sd"] == pytest.approx(0.2) and row["width_sd"] == pytest.approx(0.5) and row["rejection_rate_mc_se"] == 0.0067
    up = _oc("higher_is_better", 8.8)
    assert collect.continuous_row(up, up["results"][0])["bias_sd"] == pytest.approx(0.1)
    # results kept as one archive are read back in member order
    with tarfile.open(tmp_path / "oc_results.tar.gz", "w:gz") as t:
        for name in ("b.oc.json", "a.oc.json"):
            data = json.dumps(dict(d, scenario=dict(d["scenario"], scenario_id=name[0]))).encode()
            info = tarfile.TarInfo(name); info.size = len(data); t.addfile(info, io.BytesIO(data))
    assert [r["scenario"]["scenario_id"] for r in collect.load_results(tmp_path)] == ["a", "b"]


def test_collector_merges_runs_of_the_same_scenarios():
    collect = _script("collect_oc")
    a, b = _oc(), _oc()
    b["results"] = [dict(a["results"][0], seconds=9.9), dict(a["results"][0], config_id="npp", method_id="NPP")]
    m = collect.merge_runs(a, b, "x")
    assert [r["config_id"] for r in m["results"]] == ["full_pool", "npp"] and len(m["merged_runs"]) == 1
    bad = _oc(); bad["results"] = [dict(bad["results"][0], rejection_rate=0.5)]
    with pytest.raises(SystemExit, match="differs between the runs"):
        collect.merge_runs(_oc(), bad, "x")
    other_ref = dict(_oc(), reference_config="npp")            # a run without no_borrow pairs against its first configuration
    with pytest.raises(SystemExit, match="different paired references"):
        collect.merge_runs(_oc(), other_ref, "x")


def test_collector_refuses_an_incomplete_bundle_before_replacing_results(tmp_path):
    collect = _script("collect_oc")
    collect.check_complete(["a", "b"], ["b", "a"], False)
    with pytest.raises(SystemExit, match="1 of 2 scenarios have no result"):
        collect.check_complete(["a", "b"], ["a"], False)
    collect.check_complete(["a", "b"], ["a"], True)                      # --allow-incomplete: a warning only
    with pytest.raises(SystemExit, match="duplicate"):
        collect.check_complete(None, ["a", "a"], False)


def test_oc_figure_has_error_bars_for_both_endpoints():
    cont = pd.DataFrame({"config": ["a", "a", "b", "b"], "method": ["RMAP", "RMAP", "RMAP", "RMAP"], "hist_shift_sd": [-0.25, 0, -0.25, 0],
                         "rejection_rate": [0.05, 0.02, 0.04, 0.02], "rejection_rate_mc_se": [0.005, 0.003, 0.004, 0.003]})
    fig = views.oc_metric_fig(cont, "rejection_rate", "type I error", 0.025, x="hist_shift_sd", xtitle="drift (SDs)")
    assert [t.error_y.array is not None for t in fig.data] == [True, True] and fig.layout.xaxis.title.text == "drift (SDs)"
    assert fig.data[0].line.dash != fig.data[1].line.dash                     # two settings of one method: solid and dashed
    binary = pd.DataFrame({"config": ["nb"], "method": ["NO_BORROW"], "hist_shift": [0.0], "rejection_rate": [0.02], "rejection_mc_se": [0.004]})
    assert views.oc_metric_fig(binary, "rejection_rate", "type I error", 0.025).data[0].error_y.array is not None


def test_calibration_bundle_and_selection(tmp_path):
    grid = _script("make_oc_grid_continuous")
    argv = sys.argv
    try:
        sys.argv = ["make_oc_grid_continuous.py", "--calibration", "--reps", "2000", "--out", str(tmp_path)]
        grid.main()
    finally:
        sys.argv = argv
    specs = [json.loads(line) for line in (tmp_path / "specs.jsonl").read_text().splitlines()]
    assert len(specs) == 4 * 9 * 2 * 2 and all(abs(s["design"]["hist_shift_sd"]) <= 0.5 for s in specs)
    assert all(s["current_sd"] == "sampled" and s["design"]["calibration"] for s in specs)
    ids = [c["config_id"] for c in specs[0]["configurations"]]
    assert ids[0] == "no_borrow" and len(ids) == len(set(ids)) == 57
    assert {c["method_id"] for c in specs[0]["configurations"]} == {"NO_BORROW", "PP_FIXED", "RMAP", "SAM", "TEST_THEN_POOL", "DISCOUNT_PRIOR", "NPP", "COMMENSURATE"}
    # the selection: the highest power at drift 0 among the settings whose largest type I error over |drift| <= 0.5 is <= cap
    cal = _script("calibrate_oc")
    rows = []
    for cfg, t1, pw in (("no_borrow", 0.03, 0.32), ("sam_a", 0.04, 0.45), ("sam_b", 0.06, 0.60), ("sam_c", 0.05, 0.50)):
        method = "NO_BORROW" if cfg == "no_borrow" else "SAM"
        for d, r in ((-0.5, t1), (0.0, t1 / 2), (0.5, 0.01)):
            rows.append(dict(history="h", n_control=20, config=cfg, method=method, current_sd="sampled", effect_sd=0.0, hist_shift_sd=d,
                             rejection_rate=r, rejection_rate_mc_se=0.004, rejection_diff_vs_reference=0.0, rejection_diff_mc_se=0.0))
        rows.append(dict(history="h", n_control=20, config=cfg, method=method, current_sd="sampled", effect_sd=0.4, hist_shift_sd=0.0,
                         rejection_rate=pw, rejection_rate_mc_se=0.01, rejection_diff_vs_reference=pw - 0.32, rejection_diff_mc_se=0.01))
    planned = (-0.5, 0.0, 0.5)
    ch = cal.calibrate(pd.DataFrame(rows), cap=0.05, drift=0.5, required_drifts=planned).set_index("method")
    assert ch.loc["SAM", "config"] == "sam_c" and ch.loc["SAM", "settings_meeting_cap"] == 2 and ch.loc["NO_BORROW", "config"] == "no_borrow"
    assert ch.loc["SAM", "status"] == "meets the cap" and ch.loc["SAM", "settings_tried"] == 3
    # a setting with a missing null-drift cell cannot qualify, even if the cells it has look fine
    gap = pd.DataFrame([r for r in rows if not (r["config"] == "sam_b" and r["effect_sd"] == 0 and r["hist_shift_sd"] == -0.5)])
    gap.loc[gap.config == "sam_b", "rejection_rate"] = gap.loc[gap.config == "sam_b", "rejection_rate"].clip(upper=0.03)
    ch2 = cal.calibrate(gap, cap=0.05, drift=0.5, required_drifts=planned).set_index("method")
    assert ch2.loc["SAM", "config"] == "sam_c"
    # a whole missing scenario (every setting lacks drift -0.5) leaves nothing qualified: the planned drifts decide
    whole = pd.DataFrame([r for r in rows if not (r["effect_sd"] == 0 and r["hist_shift_sd"] == -0.5)])
    ch3 = cal.calibrate(whole, cap=0.05, drift=0.5, required_drifts=planned).set_index("method")
    assert set(ch3.status) == {"no complete results"} and (ch3.settings_meeting_cap == 0).all()
    assert cal.planned_drifts(0.5) == (-0.5, -0.375, -0.25, -0.125, 0.0, 0.125, 0.25, 0.375, 0.5)
    # an all-failed setting (no finite rate) does not stop the others; one without a power row stays in the inventory
    failed = pd.DataFrame(rows); failed.loc[failed.config == "sam_c", "rejection_rate"] = float("nan")
    ch4 = cal.calibrate(failed, cap=0.05, drift=0.5, required_drifts=planned).set_index("method")
    assert ch4.loc["SAM", "config"] == "sam_a" and ch4.loc["SAM", "settings_tried"] == 3
    nopower = pd.DataFrame([r for r in rows if not (r["config"] != "no_borrow" and r["effect_sd"] > 0)])
    ch5 = cal.calibrate(nopower, cap=0.05, drift=0.5, required_drifts=planned).set_index("method")
    assert ch5.loc["SAM", "status"] == "no setting met the cap" and ch5.loc["SAM", "config"] == "sam_a" and ch5.loc["SAM", "settings_tried"] == 3


@pytest.mark.skipif(not (GRID_DIR / "oc_summary.csv").exists(), reason="continuous_v1 results not collected yet")
def test_committed_continuous_results():
    df = pd.read_csv(GRID_DIR / "oc_summary.csv")
    assert df.scenario.nunique() == 260 and len(df) == 260 * 14 and int(df.failed.sum()) == 0
    assert (df.reps == 2000).all() and set(df.current_sd) == {"sampled", "true"}
    nb = df[(df.config == "no_borrow") & (df.current_sd == "true") & (df.rejection_is == "type_I_error")]
    assert ((nb.rejection_rate - 0.025).abs() <= 4 * nb.rejection_rate_mc_se + 1e-9).all()   # known SD, no borrowing: exactly 2.5%
    # every method but RMAP sees the history only through its pooled mean and total information (the NPP normalising
    # constant and the commensurate marginal likelihood drop the between-study dispersion)
    pooled_only = df[(df.history.isin(["homog3", "hetero3", "single1"])) & (df.current_sd == "sampled") & (~df.method.isin(["RMAP"]))]
    wide = pooled_only.pivot_table(index=["n_control", "effect_sd", "hist_shift_sd", "config"], columns="history", values="rejection_rate")
    assert (wide["homog3"] == wide["hetero3"]).all() and (wide["homog3"] == wide["single1"]).all()   # same pooled information, same replicates
    cal_path = REPO_ROOT / "examples" / "oc_full" / "continuous_calib_v1" / "calibration.csv"
    if cal_path.exists():
        cal = pd.read_csv(cal_path)
        assert set(cal.history) == set(df.history) and (cal[cal.settings_meeting_cap > 0].max_type1 <= 0.05).all()
    from dynborrow.app import app
    assert app.OC_C_DF is not None and set(app.OC_C_METRICS) <= set(df.columns) and set(app.OC_C_METRIC_NAMES) == set(app.OC_C_METRICS)
