"""A2 survival NPP registration and gates; Python -> R execution of the previous engine (quadrature, kept as a reference
since NPP 2.0) against scipy integration. The default hdbayes engine: engines/tests/testthat/test-survival-power-prior-hdbayes.R."""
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


def _inputs(engine="quadrature", name="synthetic_survival_v1"):
    ds = json.loads((DATASETS / f"{name}.json").read_text())
    plan = example_plan(ds, status="confirmed", dataset_dir=DATASETS)
    plan.pop("sensitivity", None)
    plan["estimand"]["quantities"] = ["rmst_control", "rmst_treatment", "rmst_difference",
                                         "survival_control", "survival_treatment"]
    plan["decision_rules"] = [{"name": "superiority", "quantity": "rmst_difference",
                               "direction": "greater", "threshold": 0, "probability": 0.975}]
    plan["configurations"] = [{"config_id": "npp_survival", "method_id": "NPP", "role": "primary",
                               "params": {"engine": engine} if engine else {}, "label": "Survival NPP"}]
    plan["execution"]["n_draws"] = 40000
    return ds, plan


def test_survival_npp_register_and_gate():
    ds, plan = _inputs()
    reg = MethodRegister()
    # NPP 2.0: hdbayes' pwe.npp is the survival default (grid_size belongs to the previous engine and has no default)
    assert reg.validate_params("NPP", {}, "survival") == {
        "a0_prior": {"dist": "beta", "a": 1, "b": 1}, "engine": "hdbayes", "adjust": True}
    assert reg.validate_params("NPP", {"engine": "quadrature"}, "survival")["engine"] == "quadrature"
    assert reg.get("NPP").version == "3.1"                   # 3.1: the engine follows the data (summaries -> quadrature)
    gate_plan(plan, ds, reg, dataset_dir=DATASETS)
    gate_plan(reg.pin_plan(_inputs(engine=None)[1], "survival", ds), ds, reg, dataset_dir=DATASETS)   # as drafted: engine recorded
    with pytest.raises(ExecutionRefused, match="approved without a recorded method version.*NPP 2.0 on survival"):
        gate_plan(_inputs(engine=None)[1], ds, reg, dataset_dir=DATASETS)                    # an older plan: approve it again
    for p in ({"engine": "NPP"}, {"engine": "BayesPPD"}, {"grid_size": 200},
              {"a0_prior": {"dist": "beta", "a": 0, "b": 1}}, {"a0_grid": [0, 2, 1]}, {"a0_grid": [0, 1]}):
        with pytest.raises(ParamError):
            reg.validate_params("NPP", p, "survival")
    for p, msg in (({"a0_grid": [0, 0.5, 0.3, 1]}, "a0_grid"), ({"engine": "hdbayes", "grid_size": 2001}, "grid_size applies only for engine quadrature"),
                   ({"engine": "quadrature", "a0_grid": [0, 0.5, 1]}, "a0_grid applies only for engine hdbayes")):
        bad = _inputs(engine=None)[1]; bad["configurations"][0]["params"] = p; bad = reg.pin_plan(bad, "survival", ds)
        with pytest.raises(ExecutionRefused, match=msg):
            gate_plan(bad, ds, reg, dataset_dir=DATASETS)
    from test_register_engine_parity import _engine_reads, _schema_params
    f = "35_engine_power_prior_survival.R"
    assert _engine_reads((f, "engine_power_prior_survival"), (f, "engine_npp_survival_hdbayes"), (f, "power_prior_surv_params"),
                         ("28_engine_npp_survival.R", "engine_npp_quadrature_survival")) == _schema_params("NPP", "survival")


@pytest.mark.parametrize("in_rule", [False, True])
def test_survival_npp_refuses_log_hr_before_execution(in_rule):
    """The calculation from the interval summaries (quadrature) has no log HR: refused whether the plan names it or the
    data choose it (external studies as interval summaries). On records (hdbayes) the log HR is given."""
    for engine in ("quadrature", None):
        ds, plan = _inputs(engine)
        if in_rule:
            plan["decision_rules"][0]["quantity"] = "log_hr"
        else:
            plan["estimand"]["quantities"].append("log_hr")
        if engine is None:
            plan = MethodRegister().pin_plan(plan, "survival", ds)   # as drafted: the engine the data choose recorded
            assert plan["configurations"][0]["params"]["engine"] == "quadrature"
        with pytest.raises(ExecutionRefused, match="engine quadrature .* does not give log_hr"):
            gate_plan(plan, ds, MethodRegister(), dataset_dir=DATASETS)
    rec, plan = _inputs(None, "synthetic_pskm_v1")                          # every study as records
    plan["estimand"]["quantities"].append("log_hr")
    plan = MethodRegister().pin_plan(plan, "survival", rec)
    assert plan["configurations"][0]["params"]["engine"] == "hdbayes"
    gate_plan(plan, rec, MethodRegister(), dataset_dir=DATASETS)
    # a sensitivity grid that switches it to the calculation from the summaries is refused as well
    plan["sensitivity"] = [{"base_config_id": "npp_survival", "param": "engine", "values": ["quadrature"]}]
    with pytest.raises(ExecutionRefused, match="does not give log_hr"):
        gate_plan(plan, rec, MethodRegister(), dataset_dir=DATASETS)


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
