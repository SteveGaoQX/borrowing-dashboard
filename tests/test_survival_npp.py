"""A2 survival NPP registration, gates and Python -> R execution against scipy integration."""
import json
import math

import pytest
from scipy.integrate import quad
from scipy.special import betaln, expit, gammaln, log_expit

from dynborrow import EXAMPLES_DIR
from dynborrow.engine.runner import ExecutionRefused, gate_plan, run_plan
from dynborrow.plans import example_plan
from dynborrow.register import MethodRegister, ParamError
from dynborrow.schemas import schema_errors

DATASETS = EXAMPLES_DIR / "datasets"


def _inputs():
    ds = json.loads((DATASETS / "synthetic_survival_v1.json").read_text())
    plan = example_plan(ds, status="confirmed", dataset_dir=DATASETS)
    plan.pop("sensitivity", None)
    plan["estimand"]["quantities"] = ["rmst_control", "rmst_treatment", "rmst_difference",
                                         "survival_control", "survival_treatment"]
    plan["decision_rules"] = [{"name": "superiority", "quantity": "rmst_difference",
                               "direction": "greater", "threshold": 0, "probability": 0.975}]
    plan["configurations"] = [{"config_id": "npp_survival", "method_id": "NPP", "role": "primary",
                               "params": {}, "label": "Survival NPP"}]
    plan["execution"]["n_draws"] = 40000
    return ds, plan


def test_survival_npp_register_and_gate():
    ds, plan = _inputs()
    reg = MethodRegister()
    assert reg.validate_params("NPP", {}, "survival") == {
        "a0_prior": {"dist": "beta", "a": 1, "b": 1}, "engine": "quadrature", "grid_size": 2001}
    gate_plan(plan, ds, reg, dataset_dir=DATASETS)
    for p in ({"engine": "NPP"}, {"engine": "BayesPPD"}, {"grid_size": 200},
              {"a0_prior": {"dist": "beta", "a": 0, "b": 1}}):
        with pytest.raises(ParamError):
            reg.validate_params("NPP", p, "survival")
    from test_register_engine_parity import _engine_reads, _schema_params
    assert _engine_reads(("28_engine_npp_survival.R", "engine_npp_quadrature_survival")) == _schema_params("NPP", "survival")


@pytest.mark.parametrize("in_rule", [False, True])
def test_survival_npp_refuses_log_hr_before_execution(in_rule):
    ds, plan = _inputs()
    if in_rule:
        plan["decision_rules"][0]["quantity"] = "log_hr"
    else:
        plan["estimand"]["quantities"].append("log_hr")
    with pytest.raises(ExecutionRefused, match="NPP does not yet support log_hr"):
        gate_plan(plan, ds, MethodRegister(), dataset_dir=DATASETS)


def _reference(ds, est):
    """Adaptive scipy quadrature, independent of the R grid and helpers."""
    cc = ds["current"]["control"]
    k = len(cc["interval_events"])
    dh = [sum(h["interval_events"][j] for h in ds["historical"]) for j in range(k)]
    th = [sum(h["interval_exposure"][j] for h in ds["historical"]) for j in range(k)]
    sh = est["control_vague_prior"]["shape"]
    rt = est["control_vague_prior"]["rate"]
    breaks = ds["endpoint"]["time_breaks"]
    ts = est.get("t_star") or min(ds["current"]["control"]["max_followup"],
                                  ds["current"]["treatment"]["max_followup"], breaks[-1])

    def params(a):
        return [(sh+a*dh[j], rt+a*th[j], cc["interval_events"][j], cc["interval_exposure"][j])
                for j in range(k)]

    def lp(u):
        a = expit(u)
        return log_expit(u)+log_expit(-u)-betaln(1, 1) + sum(
            gammaln(A+d)-gammaln(A)+A*math.log(B)-(A+d)*math.log(B+e) for A, B, d, e in params(a))

    top = max(lp(u) for u in range(-34, 35))

    def integrate(f):
        return quad(lambda u: math.exp(lp(u)-top)*f(expit(u)), -34, 34, epsabs=1e-10, epsrel=1e-9)[0]

    def survival(a, t):
        return math.exp(sum(-(A+d)*math.log1p(max(0, min(t, breaks[j+1])-breaks[j])/(B+e))
                            for j, (A, B, d, e) in enumerate(params(a))))

    z = integrate(lambda a: 1)
    return {"a0": integrate(lambda a: a)/z,
            "survival_control": integrate(lambda a: survival(a, ts))/z,
            "rmst_control": integrate(lambda a: sum(
                quad(lambda t: survival(a, t), lo, min(hi, ts), epsabs=1e-9)[0]
                for lo, hi in zip(breaks, breaks[1:]) if lo < ts))/z}


def test_survival_npp_end_to_end_matches_scipy(tmp_path):
    ds, plan = _inputs()
    ref = _reference(ds, plan["estimand"])
    rec = run_plan(plan, ds, MethodRegister(), out_root=tmp_path, dataset_dir=DATASETS)
    result = rec.results[0]
    assert result["status"] == "ok", result.get("error")
    assert schema_errors(result, "result") == []
    assert result["borrowing"]["weight"]["value"] == pytest.approx(ref["a0"], abs=1e-6)
    assert not result["survival"]["log_hr"]["computed"]
    for name in ("survival_control", "rmst_control"):
        got = result["estimates"][name]
        assert got["mean"] == pytest.approx(ref[name], abs=6*got["sd"]/math.sqrt(40000))
    assert result["borrowing"]["comparison"]["borrowed_fraction"] == pytest.approx(ref["a0"], abs=1e-6)
    assert any("plug-in" in warning for warning in result["warnings"])
