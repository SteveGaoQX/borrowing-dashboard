"""A3a survival extension: pending-mode gates, parameter parity and R round trip."""
import json
import math
from itertools import pairwise

import numpy as np
import pytest
from scipy.integrate import quad
from scipy.optimize import differential_evolution
from scipy.special import gammaln

from dynborrow import EXAMPLES_DIR
from dynborrow.engine.runner import ExecutionRefused, gate_plan, run_plan
from dynborrow.plans import example_plan
from dynborrow.register import MethodRegister, ParamError
from dynborrow.schemas import schema_errors
from dynborrow.survival import survival_param_issues

DATASETS = EXAMPLES_DIR / "datasets"


def _inputs(log_hr=False):
    ds = json.loads((DATASETS / "synthetic_survival_v1.json").read_text())
    plan = example_plan(ds, status="confirmed", dataset_dir=DATASETS)
    plan.pop("sensitivity", None)
    plan["configurations"] = [{"config_id": "eb_survival", "method_id": "EB_PP", "role": "primary",
                               "params": {}, "label": "Survival EB power prior"}]
    if not log_hr:
        plan["estimand"]["quantities"] = [q for q in plan["estimand"]["quantities"] if q != "log_hr"]
        plan["decision_rules"] = [{"name": "superiority", "quantity": "rmst_difference",
                                   "direction": "greater", "threshold": 0, "probability": .975}]
    plan["execution"]["n_draws"] = 40000
    return ds, plan


def test_survival_eb_register_pending_gate_and_parameters():
    ds, plan = _inputs()
    reg = MethodRegister()
    assert reg.get("EB_PP").status == "validation_pending"  # binary OC/adapter still outstanding
    with pytest.raises(ExecutionRefused, match="validation_pending"):
        gate_plan(plan, ds, reg, dataset_dir=DATASETS)
    notes = gate_plan(plan, ds, reg, allow_pending=True, dataset_dir=DATASETS)
    assert any("development mode" in n for n in notes)
    assert reg.validate_params("EB_PP", {}, "survival") == {
        "engine": "marginal_mle", "weight_mode": "combined", "grid_size": 257}
    for params in ({"engine": "quadrature"}, {"weight_mode": "separate"}, {"grid_size": 10}, {"a0": .5}):
        with pytest.raises(ParamError):
            reg.validate_params("EB_PP", params, "survival")
    from test_register_engine_parity import _engine_reads, _schema_params
    assert _engine_reads(("30_engine_eb_pp_survival.R", "engine_eb_pp_survival")) == _schema_params("EB_PP", "survival")
    empty = dict(ds, historical=[])
    assert "historical" in survival_param_issues("EB_PP", {}, empty)[0]


def _reference(ds, est):
    events = np.array([h["interval_events"] for h in ds["historical"]], dtype=float)
    exposure = np.array([h["interval_exposure"] for h in ds["historical"]], dtype=float)
    dc = np.array(ds["current"]["control"]["interval_events"])
    tc = np.array(ds["current"]["control"]["interval_exposure"])
    prior = est["control_vague_prior"]

    def logm(d):
        a = prior["shape"] + d @ events
        b = prior["rate"] + d @ exposure
        return float(np.sum(gammaln(a + dc)-gammaln(a)+a*np.log(b)-(a+dc)*np.log(b+tc)))

    fit = differential_evolution(lambda d: -logm(d), [(0, 1)]*len(events), seed=27,
                                 tol=1e-10, polish=True)
    a = prior["shape"]+fit.x @ events+dc
    b = prior["rate"]+fit.x @ exposure+tc
    breaks = np.array(ds["endpoint"]["time_breaks"])
    ts = est.get("t_star") or min(ds["current"]["control"]["max_followup"],
                                   ds["current"]["treatment"]["max_followup"], breaks[-1])

    def survival(t):
        lengths = np.maximum(0, np.minimum(t, breaks[1:])-breaks[:-1])
        return math.exp(float(np.sum(-a*np.log1p(lengths/b))))

    return {"log_marginal": logm(fit.x), "survival_control": survival(ts),
            "rmst_control": sum(quad(survival, lo, min(hi, ts), epsabs=1e-10)[0]
                                for lo, hi in pairwise(breaks) if lo < ts)}


@pytest.mark.parametrize("log_hr", [False, True])
def test_survival_eb_end_to_end_matches_independent_scipy(tmp_path, log_hr):
    ds, plan = _inputs(log_hr)
    ref = _reference(ds, plan["estimand"])
    rec = run_plan(plan, ds, MethodRegister(), out_root=tmp_path, dataset_dir=DATASETS, allow_pending=True)
    got = rec.results[0]
    assert got["status"] == "ok", got.get("error")
    assert not schema_errors(got, "result")
    assert got["borrowing"]["conflict_diagnostics"]["log_marginal"] == pytest.approx(ref["log_marginal"], abs=1e-6)
    for name in ("survival_control", "rmst_control"):
        value = got["estimates"][name]
        assert value["mean"] == pytest.approx(ref[name], abs=6*value["sd"]/math.sqrt(40000))
    assert got["survival"]["log_hr"]["computed"] is log_hr
    assert got["borrowing"]["weight"]["definition"] == "eb_marginal_mle_exposure_fraction"
    from dynborrow.agent.explain import quotables, results_facts
    label = quotables(results_facts(plan, rec.results, ds))["configurations/eb_survival/borrowing/weight/value"].text
    assert "exposure-weighted mean of the empirical-Bayes fitted historical discounts" in label
    assert all(0 <= d <= 1 for d in got["borrowing"]["conflict_diagnostics"]["delta_hat"])
    assert any("development mode" in note for note in rec.gate_notes)
