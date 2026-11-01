"""Fair-start benchmark, participant-level track (docs/design/BENCHMARK_TRACK_P.md): the generator's benchmark options
(hidden covariate, drift shape, effect modifier, PS misspecification by the source distribution), the residual drift d
and the realized-history labels, feasibility, byte-for-byte reproduction of the existing datasets, and the benchmark-only
register entry ADJ_REG."""
import json
import math
from dataclasses import replace

import numpy as np
import pandas as pd
import pytest

from dynborrow import EXAMPLES_DIR
from dynborrow.register import MethodRegister
from dynborrow.schemas import check_dataset, participant_level_issues
from dynborrow.sim.participants import (CONTINUOUS_PSCL_SCENARIOS, FEASIBLE_RATE, HIDDEN, PSCL_SCENARIOS, BenchmarkScenario,
                                        ParticipantScenario, _as_benchmark, _linpred, _link, check_scenario_feasible,
                                        current_control_sd, feasible_drift_range, history_residual_sd, history_sampling_error,
                                        make_participant_dataset, residual_drift, scenario_rates, scenario_truth,
                                        simulate_participants, source_log_density_ratio, true_ps_logit, with_residual_drift)

DATASETS = EXAMPLES_DIR / "datasets"
CB = dict(outcome="continuous", b0=20.0, beta=(3.0, -2.0, 2.0, 1.5), gamma=3.0, sigma_e=6.0)


def _same(a, b, tol=1e-12) -> bool:
    """Equal JSON values, numbers to a relative tolerance (the quadrature truth was written on another machine: its last
    digit can differ with the platform's floating-point summation)."""
    if isinstance(a, dict) and isinstance(b, dict):
        return a.keys() == b.keys() and all(_same(a[k], b[k], tol) for k in a)
    if isinstance(a, list) and isinstance(b, list):
        return len(a) == len(b) and all(_same(x, y, tol) for x, y in zip(a, b))
    if isinstance(a, float) or isinstance(b, float):
        return abs(a - b) <= tol * max(1.0, abs(a), abs(b))
    return a == b


def test_existing_example_datasets_regenerate_byte_for_byte(tmp_path):
    """Every committed participant-level example (scripts/make_examples.py: seeds 3001 + i, 3101) is reproduced: the records
    byte for byte, the JSON except its creation date (truth numbers to 1e-12 relative)."""
    jobs = [(f"synthetic_pscl_{name}_v1", 3001 + i, sc, name) for i, (name, sc) in enumerate(PSCL_SCENARIOS.items())]
    jobs.append(("synthetic_pscl_continuous_imbalanced_v1", 3101, CONTINUOUS_PSCL_SCENARIOS["continuous_imbalanced"], "continuous_imbalanced"))
    for ds_id, seed, sc, scen in jobs:
        old = json.loads((DATASETS / f"{ds_id}.json").read_text())
        new = make_participant_dataset(ds_id, seed, sc, tmp_path, scenario=scen, title=old["title"])
        assert (tmp_path / f"{ds_id}.participants.csv").read_bytes() == (DATASETS / f"{ds_id}.participants.csv").read_bytes(), ds_id
        new = json.loads(json.dumps(new))
        for d in (old, new):
            d["provenance"].pop("created_at")
        # the binary examples were written before the continuous endpoint added `outcome` and `sigma_e` to the scenario
        # (2026-10-26) and were not regenerated; those two generator fields are the only other difference
        extra = set(new["provenance"]["generator"]["scenario"]) - set(old["provenance"]["generator"]["scenario"])
        assert extra <= {"outcome", "sigma_e"}, ds_id
        for k in extra:
            assert new["provenance"]["generator"]["scenario"].pop(k) == {"outcome": "binary", "sigma_e": 1.0}[k]
        assert _same(new, old), ds_id


@pytest.mark.parametrize("name", list(PSCL_SCENARIOS) + list(CONTINUOUS_PSCL_SCENARIOS))
def test_benchmark_defaults_reproduce_the_base_class(name):
    sc = {**PSCL_SCENARIOS, **CONTINUOUS_PSCL_SCENARIOS}[name]
    b = _as_benchmark(sc)
    for seed in (1, 2026):
        pd.testing.assert_frame_equal(simulate_participants(sc, seed), simulate_participants(b, seed))
    old, new = scenario_truth(sc), scenario_truth(b)
    for k, v in old.items():
        if isinstance(v, float):
            assert new[k] == pytest.approx(v, abs=1e-12), k
    assert new["residual_drift"]["d"] == pytest.approx(0.0, abs=1e-12) or sc.outcome_drift != 0


def test_hidden_covariate_is_used_but_never_handed_to_methods(tmp_path):
    sc = BenchmarkScenario(ext_shift=0.5, hidden_beta=1.0, hidden_ext_shift=-0.7, n_external=200)
    full = simulate_participants(sc, 9, include_hidden=True)
    assert HIDDEN in full.columns and HIDDEN not in simulate_participants(sc, 9).columns
    ext, cur = full[full.source == "historical"], full[full.source == "current"]
    assert ext[HIDDEN].mean() == pytest.approx(-0.7, abs=4 / math.sqrt(200)) and abs(cur[HIDDEN].mean()) < 4 / math.sqrt(150)
    ds = make_participant_dataset("hidden_test", 9, sc, tmp_path)
    assert HIDDEN not in pd.read_csv(tmp_path / "hidden_test.participants.csv").columns
    assert ds["participant_level"]["columns"]["covariates"] == ["x1", "x2", "x3", "x4"]
    check_dataset(ds, tmp_path); assert participant_level_issues(ds, tmp_path) == []
    rh = ds["provenance"]["truth"]["realized_history"]
    assert rh["oracle_residual_shift"] == pytest.approx(ds["provenance"]["truth"]["residual_drift"]["d"] + rh["mean_residual"])
    # common random numbers across hidden shifts at a fixed coefficient: the current trial is identical
    other = simulate_participants(replace(sc, hidden_ext_shift=0.3), 9, include_hidden=True)
    pd.testing.assert_frame_equal(full[full.source == "current"], other[other.source == "current"])
    with pytest.raises(ValueError):
        simulate_participants(BenchmarkScenario(), 1, include_hidden=True)
    with pytest.raises(ValueError):
        BenchmarkScenario(hidden_ext_shift=0.5)


def test_external_options_keep_the_current_trial_and_the_marginal_prevalence():
    base = BenchmarkScenario(ext_shift=0.5)
    a = simulate_participants(base, 4)
    for sc in (replace(base, ext_x1_mix=(0.35, 1.5, 1.0)), replace(base, ext_x1_x3_dep=1.0), replace(base, gamma_x1=0.0, drift_x1=0.7)):
        b = simulate_participants(sc, 4)
        pd.testing.assert_frame_equal(a[a.source == "current"], b[b.source == "current"])
    big = replace(base, ext_x1_x3_dep=1.0, n_treatment=2, n_control=2, n_external=200_000)
    h = simulate_participants(big, 5).query("source == 'historical'")
    p = base.external().prev[0]
    assert h.x3.mean() == pytest.approx(p, abs=4 * math.sqrt(p * (1 - p) / len(h)))
    assert np.corrcoef(h.x1, h.x3)[0, 1] > 0.2                                    # x3 depends on x1 externally


CASES = {
    "hidden_bin": BenchmarkScenario(ext_shift=0.5, hidden_beta=1.0, hidden_ext_shift=-0.7, drift_x1=0.4, gamma_x1=0.5),
    "mix_bin": BenchmarkScenario(ext_x1_mix=(0.35, 1.5, 1.0), outcome_drift=-0.5),
    "dep_cont": BenchmarkScenario(**CB, ext_shift=0.5, ext_x1_x3_dep=1.0, outcome_drift=-2.0),
    "hidden_cont": BenchmarkScenario(**CB, hidden_beta=3.0, hidden_ext_shift=-0.6, drift_x1=1.5, ext_x1_mix=(0.35, 1.5, 1.0)),
}


@pytest.mark.parametrize("name", list(CASES))
def test_residual_drift_matches_paired_monte_carlo_and_converges(name):
    sc = CASES[name]
    assert residual_drift(sc, 40)["d"] == pytest.approx(residual_drift(sc, 90)["d"], abs=1e-10)
    rng = np.random.default_rng(17); n = 300_000; c = sc.current
    x = [rng.normal(c.mean[0], c.sd[0], n), rng.normal(c.mean[1], c.sd[1], n), rng.binomial(1, c.prev[0], n), rng.binomial(1, c.prev[1], n)]
    z = rng.standard_normal(n); g = _link(sc)
    diff = g(_linpred(sc, *x, sc.hidden_ext_shift + z, "control", "historical")) - g(_linpred(sc, *x, z, "control", "current"))
    rd = residual_drift(sc)
    assert diff.mean() / rd["s_c"] == pytest.approx(rd["d"], abs=4 * diff.std() / math.sqrt(n) / rd["s_c"])
    if sc.outcome == "continuous":                                             # closed form
        assert rd["d"] == pytest.approx((sc.outcome_drift + sc.hidden_beta * sc.hidden_ext_shift) / current_control_sd(sc), abs=1e-12)
        assert rd["shape_sd"] == pytest.approx(abs(sc.drift_x1) / rd["s_c"], abs=1e-12)
    t = scenario_truth(sc); key = "historical_mean" if sc.outcome == "continuous" else "historical_p"
    y = simulate_participants(replace(sc, n_treatment=2, n_control=2, n_external=300_000), 23).query("source == 'historical'").outcome
    assert y.mean() == pytest.approx(t[key][0], abs=4 * y.std() / math.sqrt(len(y)))


def test_pure_covariate_shift_has_zero_drift_and_setting_d_works():
    for sc in (BenchmarkScenario(ext_shift=1.5, ext_scale=0.6), BenchmarkScenario(ext_x1_mix=(0.35, 1.5, 1.0)),
               BenchmarkScenario(**CB, ext_x1_x3_dep=1.0), BenchmarkScenario(hidden_beta=1.0)):
        rd = residual_drift(sc)
        assert rd["d"] == pytest.approx(0, abs=1e-12) and rd["shape_sd"] == pytest.approx(0, abs=1e-12)
    for sc, via in ((BenchmarkScenario(ext_shift=0.5, hidden_beta=1.0), "hidden_ext_shift"), (BenchmarkScenario(hidden_beta=-1.0), "hidden_ext_shift"),
                    (BenchmarkScenario(**CB, drift_x1=1.5), "outcome_drift"), (BenchmarkScenario(gamma_x1=0.5), "outcome_drift")):
        out = with_residual_drift(sc, -0.25, via)
        assert residual_drift(out)["d"] == pytest.approx(-0.25, abs=1e-8)
        assert scenario_truth(out)["p_control" if sc.outcome == "binary" else "mean_control"] == pytest.approx(
            scenario_truth(sc)["p_control" if sc.outcome == "binary" else "mean_control"], abs=1e-12)   # current population fixed
    with pytest.raises(ValueError):
        with_residual_drift(BenchmarkScenario(), -0.25, "hidden_ext_shift")


def test_feasibility_guard_and_drift_range():
    with pytest.raises(ValueError, match="historical_p = 0.00"):
        scenario_truth(BenchmarkScenario(outcome_drift=-6.0))
    legacy = ParticipantScenario(outcome_drift=-6.0)
    scenario_truth(legacy)                                                      # the legacy path does not check
    with pytest.raises(ValueError, match="external_transported_to_current"):
        check_scenario_feasible(legacy)
    sc = PSCL_SCENARIOS["balanced"]
    for move, fixed in (("external", ("p_control", "p_treatment")), ("current", ("historical_p", "external_transported_to_current"))):
        r = feasible_drift_range(sc, move)
        lo, hi = r["logit_interval"]
        base = BenchmarkScenario(**{f: getattr(sc, f) for f in sc.__dataclass_fields__})
        shift = (lambda t: replace(base, outcome_drift=t)) if move == "external" else (lambda t: replace(base, b0=base.b0 + t, outcome_drift=-t))
        rl, rh = scenario_rates(shift(lo)), scenario_rates(shift(hi))
        assert rl[r["binding_rate"][0]] == pytest.approx(FEASIBLE_RATE[0], abs=1e-6) and rh[r["binding_rate"][1]] == pytest.approx(FEASIBLE_RATE[1], abs=1e-6)
        for k in fixed:
            assert rl[k] == pytest.approx(scenario_rates(sc)[k], abs=1e-12)
        assert r["sd_units_interval"][0] == pytest.approx(r["risk_scale_interval"][0] / r["reference_sd"])
    with pytest.raises(ValueError):
        feasible_drift_range(CONTINUOUS_PSCL_SCENARIOS["continuous_balanced"])


@pytest.mark.parametrize("sc", [BenchmarkScenario(ext_x1_mix=(0.35, 1.5, 1.0)), BenchmarkScenario(ext_shift=0.5, ext_x1_x3_dep=1.0),
                                BenchmarkScenario(ext_shift=0.5, ext_scale=1.3)])
def test_true_propensity_score_is_the_density_ratio(sc):
    """exp(log f_C - log f_E) reweights external records to the current covariate distribution: its external mean is 1 and
    the weighted external moments (x1, x1^2, x1 x3, x3) equal the current ones; the true log odds are not linear in x.
    (A narrower external spread, as in poor_overlap, gives weights of infinite variance, so it is not used here.)"""
    big = replace(sc, n_treatment=2, n_control=200_000, n_external=200_000)
    df = simulate_participants(big, 31)
    ext, cur = df[df.source == "historical"], df[(df.source == "current") & (df.arm == "control")]
    r = np.exp(source_log_density_ratio(sc, ext))
    assert r.mean() == pytest.approx(1.0, abs=0.03)
    for f in (lambda d: d.x1, lambda d: d.x1 ** 2, lambda d: d.x1 * d.x3, lambda d: d.x3):
        assert np.sum(r * f(ext)) / np.sum(r) == pytest.approx(f(cur).mean(), abs=0.03)
    lg = true_ps_logit(sc, df, 200_002, 200_000)
    X = np.column_stack([np.ones(len(df)), df[["x1", "x2", "x3", "x4"]].to_numpy()])
    resid = lg - X @ np.linalg.lstsq(X, lg, rcond=None)[0]
    assert resid.std() > 0.05                                                  # nonlinear in the observed covariates


def test_history_labels():
    sc = CASES["mix_bin"]
    es = [history_sampling_error(sc, simulate_participants(sc, 100 + i).query("source == 'historical'")) for i in range(120)]
    e = np.array([x["mean_residual"] for x in es]); sd = history_residual_sd(sc, sc.n_external)
    assert abs(e.mean()) < 4 * sd / math.sqrt(len(e)) and 0.75 * sd < e.std(ddof=1) < 1.3 * sd
    assert all(x["oracle_residual_shift"] == pytest.approx(residual_drift(sc)["d"] + x["mean_residual"]) for x in es[:3])
    assert all(np.isfinite(x["transported_residual"]) for x in es)


def test_adj_reg_is_benchmark_only_and_its_parameters_are_read():
    assert "ADJ_REG" not in MethodRegister().ids()
    reg = MethodRegister(include_benchmark=True)
    m = reg.get("ADJ_REG")
    assert m.status == "ready" and m.raw["audience"] == "benchmark" and m.endpoints == ["binary", "continuous"]
    assert reg.validate_params("ADJ_REG", {}, "binary") == {"adjust": True, "external_weight": 0, "ps_weight": "none", "interactions": []}


def test_edge_cases_found_in_review(tmp_path):
    """Codex code review 2026-10-31: zero-weight quadrature cells under a strong dependence, and drift targets far from the
    old fixed root-search bracket."""
    strong = BenchmarkScenario(ext_x1_x3_dep=3.0)
    assert np.isfinite(history_residual_sd(strong, 300)) and np.isfinite(residual_drift(strong)["d"])
    ds = make_participant_dataset("strong_dep", 2, strong, tmp_path)
    assert "NaN" not in (tmp_path / "strong_dep.json").read_text()
    assert all(np.isfinite(v) for v in ds["provenance"]["truth"]["realized_history"].values() if isinstance(v, float))
    big = BenchmarkScenario(outcome="continuous", sigma_e=100.0)
    assert residual_drift(with_residual_drift(big, -0.5))["d"] == pytest.approx(-0.5, abs=1e-12)
    small = BenchmarkScenario(hidden_beta=0.02)                        # needs a shift far outside the old bracket [-25, 25]
    out = with_residual_drift(small, -0.5, "hidden_ext_shift")
    assert abs(out.hidden_ext_shift) > 25 and residual_drift(out)["d"] == pytest.approx(-0.5, abs=1e-8)
    hc = BenchmarkScenario(outcome="continuous", hidden_beta=-2.0)
    assert residual_drift(with_residual_drift(hc, 0.3, "hidden_ext_shift"))["d"] == pytest.approx(0.3, abs=1e-12)
    with pytest.raises(ValueError, match="not attainable"):
        with_residual_drift(BenchmarkScenario(), -5.0)                  # beyond any rate: p_C / s_C is about 0.8
