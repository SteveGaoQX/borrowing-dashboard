"""Continuous endpoint, stage 3 (docs/design/CONTINUOUS_ENDPOINT.md): TEST_THEN_POOL, DISCOUNT_PRIOR, NPP and COMMENSURATE
through the register, the gates and the R engines on the RBesT Crohn example, against the anchors and the closed forms."""
import json
import math
import os

import pytest

from dynborrow import EXAMPLES_DIR
from dynborrow.agent.explain import results_facts
from dynborrow.agent.tools import PlanningToolbox
from dynborrow.compare import comparison_summary
from dynborrow.engine.runner import run_plan
from dynborrow.plans import example_plan
from dynborrow.register import MethodRegister, ParamError
from dynborrow.schemas import schema_errors
from conftest import reference_power_prior_engines

DATASETS = EXAMPLES_DIR / "datasets"


def _crohn() -> dict:
    return json.loads((DATASETS / "rbest_crohn.json").read_text())


def _cfg(cid: str, method_id: str, params: dict) -> dict:
    # TEST_THEN_POOL 2.0's model changed whatever the values: an unversioned approval is refused (register default_changes)
    pin = {"method_version": MethodRegister().get(method_id).version} if method_id == "TEST_THEN_POOL" else {}
    return {"config_id": cid, "method_id": method_id, "role": "comparator", "params": params, "label": cid, **pin}


def _pooled_historical(ds: dict) -> tuple[float, float]:
    w = [h["n"] / h["sd"] ** 2 for h in ds["historical"]]
    return sum(wi * h["mean"] for wi, h in zip(w, ds["historical"])) / sum(w), sum(w)


def test_register_parameters_and_compatibility():
    reg = MethodRegister()
    assert reg.validate_params("TEST_THEN_POOL", {}, "continuous") == {"alpha_test": 0.05}
    assert reg.validate_params("TEST_THEN_POOL", {})["test"] == "fisher"                     # binary: Fisher exact (2.0)
    with pytest.raises(ParamError):
        reg.validate_params("TEST_THEN_POOL", {"test": "chisq"}, "continuous")               # the z-test is the only test
    dp = reg.validate_params("DISCOUNT_PRIOR", {}, "continuous")
    assert dp["engine"] == "analytic" and dp["discount_function"] == "weibull" and dp["p_hat_method"] == "exact"
    with pytest.raises(ParamError):
        reg.validate_params("DISCOUNT_PRIOR", {"engine": "bayesDP"}, "continuous")
    assert reg.validate_params("DISCOUNT_PRIOR", {"engine": "bayesDP"})["engine"] == "bayesDP"  # binary keeps its cross-check
    assert reg.validate_params("NPP", {}, "continuous") == {"a0_prior": {"dist": "beta", "a": 1, "b": 1}, "adjust": True, "engine": "hdbayes", "grid_size": 2001}   # NPP 2.0
    assert reg.validate_params("NPP", {}) == {"a0_prior": {"dist": "beta", "a": 1, "b": 1}, "engine": "hdbayes", "adjust": True}   # binary: NPP 3.0
    assert reg.validate_params("NPP", {"engine": "quadrature", "grid_size": 1001})["grid_size"] == 1001
    with pytest.raises(ParamError):
        reg.validate_params("NPP", {"a0_grid": [0, 1]})                                       # at least 3 values
    assert reg.validate_params("PP_FIXED", {"a0": 0.5}, "continuous")["engine"] == "hdbayes" and reg.validate_params("PP_FIXED", {"a0": 0.5}, "survival")["engine"] == "hdbayes"
    for engine in ("BayesPPD", "NPP"):
        with pytest.raises(ParamError):
            reg.validate_params("NPP", {"engine": engine}, "continuous")
    # COMMENSURATE 2.0: psborrow2 on both endpoints; the continuous priors default in the engine (outcome units)
    assert reg.validate_params("COMMENSURATE", {}, "continuous") == {"covariate_prior_scale": 100, "adjust": True, "engine": "psborrow2"}
    assert reg.validate_params("COMMENSURATE", {})["engine"] == "psborrow2"
    assert reg.validate_params("COMMENSURATE", {"engine": "quadrature"}, "continuous")["engine"] == "quadrature"
    for bad in ({"engine": "BayesPPD"}, {"tau_prior": {"dist": "gamma", "shape": 1}}, {"baseline_prior": {"mean": 0}},
                {"sd_prior": {"location": 1, "scale": 0}}):
        with pytest.raises(ParamError):
            reg.validate_params("COMMENSURATE", bad, "continuous")
    com = reg.get("COMMENSURATE")
    assert com.site_for("quadrature") == "local"                       # the quadrature reference needs no Stan
    assert com.site_for(None) == com.site_for("psborrow2")             # no engine named: the default, psborrow2 (CmdStan)
    rows = {r["method_id"]: r for r in reg.compatibility(_crohn())}
    assert all(rows[m]["compatible"] for m in ("TEST_THEN_POOL", "DISCOUNT_PRIOR", "NPP", "COMMENSURATE"))
    assert "npp" in {c["config_id"] for c in example_plan(_crohn(), dataset_dir=DATASETS)["configurations"]}


def test_planning_tools_accept_the_methods_on_a_continuous_dataset():
    tb = PlanningToolbox(_crohn(), dataset_dir=DATASETS)
    cfgs = [{"config_id": "nb", "method_id": "NO_BORROW", "role": "anchor_no_borrowing", "params": {"engine": "analytic"}},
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
        _cfg("com", "COMMENSURATE", {"engine": "quadrature"}), _cfg("com_pool", "COMMENSURATE", {"engine": "quadrature", "tau_fixed": 1e10})]
    reference_power_prior_engines(plan, always=True)   # the power priors' closed-form / quadrature references (checked below)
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
    # TEST_THEN_POOL 2.0 (Li, Liu & Snavely 2020 Section 2.1): the pooled control mean and variance by patients
    hs = ds["historical"]; n_all = cc["n"] + sum(h["n"] for h in hs)
    by_patients = (cc["n"] * cc["mean"] + sum(h["n"] * h["mean"] for h in hs)) / n_all
    se_patients = math.sqrt(cc["n"] * cc["sd"] ** 2 + sum(h["n"] * h["sd"] ** 2 for h in hs)) / n_all
    expect = by_patients if pooled else cc["mean"]
    assert ttp["estimates"]["mean_control"]["estimate"] == pytest.approx(expect, rel=1e-12)
    assert ttp["decision_probabilities"] == [] and ttp["frequentist_decisions"][0]["direction"] == "less"   # CDAI: lower is better
    assert ttp["estimates"]["mean_difference"]["interval"]["type"] == "wald_confidence"
    got, ref = by["ttp_never"]["estimates"]["mean_control"], by["no_borrow"]["estimates"]["mean_control"]
    assert got["estimate"] == pytest.approx(ref["mean"], rel=1e-5) and got["se"] == pytest.approx(ref["sd"], rel=1e-5)
    assert comparison_summary(by["ttp_never"])["borrowed_fraction"] == pytest.approx(0, abs=1e-9)
    got = by["ttp_always"]["estimates"]["mean_control"]      # by patients; FULL_POOL weights by precision (the same if the sds agree)
    assert got["estimate"] == pytest.approx(by_patients, rel=1e-12) and got["se"] == pytest.approx(se_patients, rel=1e-12)
    assert comparison_summary(by["ttp_always"])["borrowed_fraction"] > 0.5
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
    # COMMENSURATE, quadrature reference (the default engine, psborrow2, is the next test): tau fixed huge is full pooling;
    # no prior ESS, so no comparison block (COMMENSURATE 2.0)
    com = by["com"]
    assert com["engine"]["name"] == "quadrature" and com["borrowing"]["weight"]["definition"] == "commensurate_tau_posterior_median"
    assert "prior_ess" not in com["borrowing"] and comparison_summary(com)["borrowed_fraction"] is None
    got, ref = by["com_pool"]["estimates"]["mean_control"], by["full_pool"]["estimates"]["mean_control"]
    assert got["mean"] == pytest.approx(ref["mean"], rel=1e-4) and got["sd"] == pytest.approx(ref["sd"], rel=1e-4)
    # the explanation facts read the frequentist and the Bayesian continuous results alike
    facts = {c["config_id"]: c for c in results_facts(plan, rec.results, ds)["configurations"]}
    assert facts["ttp"]["estimates"]["mean_control"]["interval_type"] == "wald_confidence"
    assert facts["ttp"]["frequentist_decisions"][0]["p_value"] is not None



@pytest.mark.skipif(os.environ.get("DYNBORROW_LOCAL_STAN") != "1", reason="Stan compilation disabled")
def test_crohn_commensurate_default_engine_psborrow2(tmp_path):
    """COMMENSURATE 2.0's default engine, psborrow2 (CmdStan), through the plan, the runner and the R engines on the Crohn
    summary data: pseudo-patients with each arm's and each study's exact mean and sd, one outcome sd for all patients,
    estimated; a result that passes the schema."""
    ds = _crohn()
    plan = example_plan(ds, status="confirmed", dataset_dir=DATASETS, include_sensitivity=False)
    plan["configurations"] = [c for c in plan["configurations"] if c["method_id"] == "NO_BORROW"] + [_cfg("com", "COMMENSURATE", {})]
    rec = run_plan(plan, ds, MethodRegister(), out_root=tmp_path, dataset_dir=DATASETS)
    by = {r["config_id"]: r for r in rec.results}
    com = by["com"]
    if com["status"] != "ok" and any(s in (com.get("error") or "") for s in ("is not installed", "CmdStan was not found")):
        pytest.skip(f"psborrow2 or CmdStan missing on this machine: {com['error']}")
    assert [r["status"] for r in rec.results] == ["ok"] * len(rec.results), [r.get("error") for r in rec.results]
    for r in rec.results:
        assert schema_errors(r, "result") == [], r["config_id"]
    cd = com["borrowing"]["conflict_diagnostics"]
    assert com["engine"]["name"] == "psborrow2" and cd["patient_data"] == "summary" and cd["n_historical_studies"] == len(ds["historical"])
    assert "prior_ess" not in com["borrowing"] and comparison_summary(com)["borrowed_fraction"] is None
    # the outcome sd: the residual sd of all patients around the model's three means (current control, current treatment,
    # all external controls together), about 88 here, not the current control's own sd of 62
    groups, ext = [ds["current"]["control"], ds["current"]["treatment"]], ds["historical"]
    n_e = sum(h["n"] for h in ext)
    m_e = sum(h["n"] * h["mean"] for h in ext) / n_e
    ss = sum((g["n"] - 1) * g["sd"] ** 2 for g in groups + ext) + sum(h["n"] * (h["mean"] - m_e) ** 2 for h in ext)
    n = n_e + sum(g["n"] for g in groups)
    assert cd["outcome_sd_posterior_median"] == pytest.approx(math.sqrt(ss / (n - 3)), rel=0.03)
    # borrowing pulls the control mean from the current trial's -63.1 toward the external controls' -44.8, never past it
    mc = com["estimates"]["mean_control"]["mean"]
    assert ds["current"]["control"]["mean"] < mc < m_e


@pytest.mark.skipif(os.environ.get("DYNBORROW_LOCAL_STAN") != "1", reason="Stan compilation disabled")
def test_power_priors_default_engine_hdbayes_end_to_end(tmp_path):
    """PP_FIXED, NPP and NO_BORROW's default engine on a continuous endpoint, hdbayes (CmdStan), through the plan, the runner
    and the R engines: the participant-level example with its covariates and the Crohn summary data (pseudo-patients);
    results pass the schema, the covariates are fitted where the records have them, the prior ESS is the a0-weighted
    external n, and the comparison block has no ELIR ESS (the Studio shows a dash)."""
    from conftest import cmdstan_available
    if not cmdstan_available():
        pytest.skip("CmdStan missing on this machine")
    for name, covariates in (("synthetic_pscl_continuous_imbalanced_v1", True), ("rbest_crohn", False)):
        ds = json.loads((DATASETS / f"{name}.json").read_text())
        plan = example_plan(ds, status="confirmed", dataset_dir=DATASETS, include_sensitivity=False)
        plan["configurations"] = ([c for c in plan["configurations"] if c["method_id"] == "NO_BORROW"]
                                  + [_cfg("pp", "PP_FIXED", {"a0": [0.3] * len(ds["historical"])}), _cfg("npp", "NPP", {})])
        plan = MethodRegister().pin_plan(plan, "continuous", ds)          # as a drafted plan: engine and method version recorded
        rec = run_plan(plan, ds, MethodRegister(), out_root=tmp_path / name, dataset_dir=DATASETS)
        assert [r["status"] for r in rec.results] == ["ok"] * 3, [r.get("error") for r in rec.results]
        for r in rec.results:
            assert schema_errors(r, "result") == [], r["config_id"]
        for cid in ("pp", "npp"):
            r = next(x for x in rec.results if x["config_id"] == cid)
            cd = r["borrowing"]["conflict_diagnostics"]
            assert r["engine"]["name"] == "hdbayes" and bool(cd.get("covariates")) is covariates
            assert cd["patient_data"] == ("participant_level" if covariates else "summary")
            ess = r["borrowing"]["prior_ess"][0]
            assert ess["definition"] == "a0_weighted_external_n" and ess["value"] > 0
            assert comparison_summary(r)["borrowed_fraction"] is None
        pp = next(x for x in rec.results if x["config_id"] == "pp")
        assert pp["borrowing"]["prior_ess"][0]["value"] == pytest.approx(0.3 * cd["n_external_fitted"])
        # NO_BORROW 2.0: the same regression on the current trial only (glm.post), with the same covariates; no ESS block
        nb = next(x for x in rec.results if x["config_id"] == "no_borrow")
        nbd = nb["borrowing"]["conflict_diagnostics"]
        assert nb["engine"]["name"] == "hdbayes" and bool(nbd.get("covariates")) is covariates
        assert nb["borrowing"]["prior_ess"][0]["value"] == 0 and comparison_summary(nb)["borrowed_fraction"] is None
