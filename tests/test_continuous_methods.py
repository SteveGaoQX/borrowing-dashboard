"""Continuous endpoint, stage 3 (docs/design/CONTINUOUS_ENDPOINT.md): TEST_THEN_POOL, DISCOUNT_PRIOR, NPP and COMMENSURATE
through the register, the gates and the R engines on the RBesT Crohn example, against the anchors and the closed forms."""
import json
import math

import pytest

from dynborrow import EXAMPLES_DIR
from dynborrow.agent.explain import results_facts
from dynborrow.agent.tools import PlanningToolbox
from dynborrow.compare import comparison_summary
from dynborrow.engine.runner import run_plan
from dynborrow.plans import example_plan
from dynborrow.register import MethodRegister, ParamError
from dynborrow.schemas import schema_errors

DATASETS = EXAMPLES_DIR / "datasets"


def _crohn() -> dict:
    return json.loads((DATASETS / "rbest_crohn.json").read_text())


def _cfg(cid: str, method_id: str, params: dict) -> dict:
    return {"config_id": cid, "method_id": method_id, "role": "comparator", "params": params, "label": cid}


def _pooled_historical(ds: dict) -> tuple[float, float]:
    w = [h["n"] / h["sd"] ** 2 for h in ds["historical"]]
    return sum(wi * h["mean"] for wi, h in zip(w, ds["historical"])) / sum(w), sum(w)


def test_register_parameters_and_compatibility():
    reg = MethodRegister()
    assert reg.validate_params("TEST_THEN_POOL", {}, "continuous") == {"alpha_test": 0.05}
    assert reg.validate_params("TEST_THEN_POOL", {})["test"] == "chisq"                      # binary unchanged
    with pytest.raises(ParamError):
        reg.validate_params("TEST_THEN_POOL", {"test": "chisq"}, "continuous")               # the z-test is the only test
    dp = reg.validate_params("DISCOUNT_PRIOR", {}, "continuous")
    assert dp["engine"] == "analytic" and dp["discount_function"] == "weibull" and dp["p_hat_method"] == "exact"
    with pytest.raises(ParamError):
        reg.validate_params("DISCOUNT_PRIOR", {"engine": "bayesDP"}, "continuous")
    assert reg.validate_params("DISCOUNT_PRIOR", {"engine": "bayesDP"})["engine"] == "bayesDP"  # binary keeps its cross-check
    assert reg.validate_params("NPP", {}, "continuous") == {"a0_prior": {"dist": "beta", "a": 1, "b": 1}, "engine": "quadrature", "grid_size": 2001}
    for engine in ("BayesPPD", "NPP"):
        with pytest.raises(ParamError):
            reg.validate_params("NPP", {"engine": engine}, "continuous")
    assert reg.validate_params("COMMENSURATE", {}, "continuous") == {"tau_fixed": 0, "engine": "quadrature"}   # priors default in the engine (outcome units)
    assert reg.validate_params("COMMENSURATE", {})["engine"] == "rstan"                                       # binary unchanged
    for bad in ({"engine": "psborrow2"}, {"tau_prior": {"dist": "gamma", "shape": 1}}, {"baseline_prior": {"mean": 0}}):
        with pytest.raises(ParamError):
            reg.validate_params("COMMENSURATE", bad, "continuous")
    assert reg.get("COMMENSURATE").site_for("quadrature") == "local"   # the continuous default needs no Stan
    rows = {r["method_id"]: r for r in reg.compatibility(_crohn())}
    assert all(rows[m]["compatible"] for m in ("TEST_THEN_POOL", "DISCOUNT_PRIOR", "NPP", "COMMENSURATE"))
    assert "npp" in {c["config_id"] for c in example_plan(_crohn(), dataset_dir=DATASETS)["configurations"]}


def test_planning_tools_accept_the_methods_on_a_continuous_dataset():
    tb = PlanningToolbox(_crohn(), dataset_dir=DATASETS)
    cfgs = [{"config_id": "nb", "method_id": "NO_BORROW", "role": "anchor_no_borrowing"},
            {"config_id": "ttp", "method_id": "TEST_THEN_POOL", "role": "primary", "params": {"alpha_test": 0.1}},
            {"config_id": "dp", "method_id": "DISCOUNT_PRIOR", "role": "comparator", "params": {"discount_function": "identity"}}]
    check = tb.validate_plan({"request": {"text": "test-then-pool and discount prior", "received_at": "2026-10-27T00:00:00"}, "configurations": cfgs})
    assert check["ok"], check["problems"]
    cfgs[1]["params"] = {"alpha_test": 0.1, "test": "fisher"}
    check = tb.validate_plan({"request": {"text": "x", "received_at": "2026-10-27T00:00:00"}, "configurations": cfgs})
    assert not check["ok"] and any("test" in p for p in check["problems"])


def test_crohn_runs_end_to_end(tmp_path):
    ds = _crohn()
    plan = example_plan(ds, status="confirmed", dataset_dir=DATASETS, include_sensitivity=False)
    plan["configurations"] = [c for c in plan["configurations"] if c["method_id"] in ("NO_BORROW", "FULL_POOL", "PP_FIXED")] + [
        _cfg("ttp", "TEST_THEN_POOL", {"alpha_test": 0.05}), _cfg("ttp_always", "TEST_THEN_POOL", {"alpha_test": 0}),
        _cfg("ttp_never", "TEST_THEN_POOL", {"alpha_test": 1}), _cfg("dp", "DISCOUNT_PRIOR", {}),
        _cfg("dp_fix", "DISCOUNT_PRIOR", {"fix_alpha": True, "alpha_max": 0.5}), _cfg("npp", "NPP", {}),
        _cfg("com", "COMMENSURATE", {}), _cfg("com_pool", "COMMENSURATE", {"tau_fixed": 1e10})]
    rec = run_plan(plan, ds, MethodRegister(), out_root=tmp_path, dataset_dir=DATASETS)
    assert [r["status"] for r in rec.results] == ["ok"] * len(rec.results), [r.get("error") for r in rec.results]
    by = {r["config_id"]: r for r in rec.results}
    for r in rec.results:
        assert schema_errors(r, "result") == [], r["config_id"]
        assert set(r["estimates"]) == {"mean_control", "mean_treatment", "mean_difference"}
    # test-then-pool: frequentist, the anchors at alpha_test 0 / 1 (the anchors' vague prior N(0, (100 sd)^2) shrinks by < 1e-5)
    cc = ds["current"]["control"]; se_c = cc["sd"] / math.sqrt(cc["n"])
    m_h, prec_h = _pooled_historical(ds)
    z = (cc["mean"] - m_h) / math.sqrt(se_c ** 2 + 1 / prec_h)
    p = math.erfc(abs(z) / math.sqrt(2))
    ttp = by["ttp"]
    assert ttp["borrowing"]["conflict_diagnostics"]["p_value"] == pytest.approx(p, rel=1e-9)
    pooled = p > 0.05
    assert ttp["borrowing"]["weight"]["value"] == float(pooled)
    expect = (cc["mean"] / se_c ** 2 + m_h * prec_h) / (1 / se_c ** 2 + prec_h) if pooled else cc["mean"]
    assert ttp["estimates"]["mean_control"]["estimate"] == pytest.approx(expect, rel=1e-12)
    assert ttp["decision_probabilities"] == [] and ttp["frequentist_decisions"][0]["direction"] == "less"   # CDAI: lower is better
    assert ttp["estimates"]["mean_difference"]["interval"]["type"] == "wald_confidence"
    for cid, anchor in (("ttp_always", "full_pool"), ("ttp_never", "no_borrow")):
        got, ref = by[cid]["estimates"]["mean_control"], by[anchor]["estimates"]["mean_control"]
        assert got["estimate"] == pytest.approx(ref["mean"], rel=1e-5) and got["se"] == pytest.approx(ref["sd"], rel=1e-5)
        assert comparison_summary(by[cid])["borrowed_fraction"] == pytest.approx(by[cid]["borrowing"]["weight"]["value"], abs=1e-9)
    # discount prior: alpha in [0, 1]; fix_alpha 0.5 is the power prior a0 = 0.5 of the same plan
    dp = by["dp"]
    assert dp["borrowing"]["weight"]["definition"] == "discount_alpha" and 0 <= dp["borrowing"]["weight"]["value"] <= 1
    got, ref = by["dp_fix"]["estimates"]["mean_control"], by["pp_a0_0.5"]["estimates"]["mean_control"]
    assert got["mean"] == pytest.approx(ref["mean"], rel=1e-12) and got["sd"] == pytest.approx(ref["sd"], rel=1e-12)
    assert comparison_summary(by["dp_fix"])["borrowed_fraction"] == pytest.approx(0.5, abs=1e-6)
    assert comparison_summary(dp)["sigma_ref"] == pytest.approx(cc["sd"])
    # NPP: the plug-in effective prior at the posterior mean of a0 sits at that fraction of the full-pooling ESS
    npp = by["npp"]
    assert 0 < npp["borrowing"]["weight"]["value"] < 1 and npp["estimates"]["mean_control"]["basis"] == "quadrature"
    assert comparison_summary(npp)["borrowed_fraction"] == pytest.approx(npp["borrowing"]["weight"]["value"], abs=1e-6)
    # COMMENSURATE: the quadrature engine by default; tau fixed huge is full pooling
    com = by["com"]
    assert com["engine"]["name"] == "quadrature" and com["borrowing"]["weight"]["definition"] == "commensurate_tau_posterior_median"
    assert 0 <= comparison_summary(com)["borrowed_fraction"] <= 1 and comparison_summary(com)["sigma_ref"] == pytest.approx(cc["sd"])
    got, ref = by["com_pool"]["estimates"]["mean_control"], by["full_pool"]["estimates"]["mean_control"]
    assert got["mean"] == pytest.approx(ref["mean"], rel=1e-4) and got["sd"] == pytest.approx(ref["sd"], rel=1e-4)
    # the explanation facts read the frequentist and the Bayesian continuous results alike
    facts = {c["config_id"]: c for c in results_facts(plan, rec.results, ds)["configurations"]}
    assert facts["ttp"]["estimates"]["mean_control"]["interval_type"] == "wald_confidence"
    assert facts["ttp"]["frequentist_decisions"][0]["p_value"] is not None
