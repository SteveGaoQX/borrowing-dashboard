"""PS commensurate prior (PS_COMMENSURATE): Studio's PS readers name the route and the SMD reference population, and the
compare-all rationale fits both routes."""
import json
import os

import pytest

from dynborrow.app import studio_support as S
from dynborrow.app.views import smd_fig
from dynborrow.register import MethodRegister
from dynborrow.screening import comparison_plan
from dynborrow import EXAMPLES_DIR


def _ps(route: str) -> dict:
    return {"route": route, "thresholds": {"abs_smd": 0.1, "trimmed_fraction": 0.2},
            "trimming": {"n_external": 300, "n_trimmed": 0, "n_retained": 50 if route == "matching" else 300},
            "smd": {"reference": "all current participants", "after_label": f"after PS {route}",
                    "rows": [{"covariate": "x2", "before": 0.4, "after_weighting": 0.16}]}}


def test_studio_wording_follows_the_route_and_the_reference_population():
    for route, word in (("weighting", "after weighting"), ("matching", "after matching")):
        res = {"status": "ok", "borrowing": {"ps_diagnostics": _ps(route)}, "warnings": []}
        assert any(word in c for c in S.cautions(res)), S.cautions(res)
        fig = smd_fig(_ps(route))
        assert fig.layout.xaxis.title.text.endswith("external vs all current participants")
        assert f"after PS {route}" in [t.name for t in fig.data]
    assert smd_fig({"smd": {"rows": [{"covariate": "x", "before": 0.2, "after_weighting": 0.05}]}}).layout.xaxis.title.text.endswith("current control")


def test_compare_all_rationale_fits_both_routes():
    ds = json.loads((EXAMPLES_DIR / "datasets" / "synthetic_pscl_imbalanced_v1.json").read_text())
    plan = comparison_plan(ds, MethodRegister(), EXAMPLES_DIR / "datasets", overrides={"PS_COMMENSURATE": {"route": "matching"}})
    c = next(c for c in plan["configurations"] if c["method_id"] == "PS_COMMENSURATE")
    assert c["params"]["route"] == "matching"
    assert "weighting by default, or matching" in c["rationale"] and "weights, register defaults" not in c["label"]


def test_survival_entry_defaults_and_checks():
    """Survival: the register takes the survival parameters (model, tau Gamma(0.01, 0.01) by default), the PSKM example is
    compatible, an external study with interval summaries only is not, and the gate names the piecewise exponential
    model's need for a cut point."""
    import copy
    import pytest
    from dynborrow.survival import survival_param_issues
    reg = MethodRegister()
    full = reg.validate_params("PS_COMMENSURATE", {}, "survival")
    assert full["model"] == "pem" and full["route"] == "weighting"
    assert full["tau_prior"] == {"dist": "gamma", "shape": 0.01, "rate": 0.01}
    assert "trt_prior" not in full
    with pytest.raises(Exception):
        reg.validate_params("PS_COMMENSURATE", {"model": "cox"}, "survival")
    with pytest.raises(Exception):
        reg.validate_params("PS_COMMENSURATE", {"tau_fixed": 1}, "survival")
    assert reg.validate_params("PS_COMMENSURATE", {}, "binary")["tau_prior"]["shape"] == 1   # binary unchanged
    ds = json.loads((EXAMPLES_DIR / "datasets" / "synthetic_pskm_v1.json").read_text())
    row = lambda d: next(r for r in reg.compatibility(d) if r["method_id"] == "PS_COMMENSURATE")
    assert row(ds)["compatible"]
    agg = copy.deepcopy(ds); agg["historical"][0].pop("format")
    assert any("participant-level records with covariates" in x for x in row(agg)["reasons"])
    one = copy.deepcopy(ds); one["endpoint"]["time_breaks"] = [0, 30]
    assert any("needs at least two intervals" in x for x in survival_param_issues("PS_COMMENSURATE", full, one, 2000))
    assert not survival_param_issues("PS_COMMENSURATE", {**full, "model": "exponential"}, one, 2000)
    assert not survival_param_issues("PS_COMMENSURATE", full, ds, 2000)


def test_survival_gate_refuses_pem_with_an_empty_last_interval():
    """psborrow2 drops a cut point at or beyond the longest follow-up, so pem with no follow-up in the last interval cannot
    run; exponential and Weibull can."""
    from dynborrow.survival import survival_param_issues
    reg = MethodRegister()
    full = reg.validate_params("PS_COMMENSURATE", {}, "survival")
    ds = json.loads((EXAMPLES_DIR / "datasets" / "synthetic_pskm_v1.json").read_text())
    empty = json.loads(json.dumps(ds))
    for arm in [empty["current"]["treatment"], empty["current"]["control"], *empty["historical"]]:
        if arm.get("interval_exposure"):
            arm["interval_exposure"][-1] = 0
    assert any("last interval" in m for m in survival_param_issues("PS_COMMENSURATE", full, empty, 2000))
    for model in ("exponential", "weibull_ph"):
        assert not survival_param_issues("PS_COMMENSURATE", {**full, "model": model}, empty, 2000)
    # a prior given without dist passes the register and is read as Gamma / normal by the engine
    reg.validate_params("PS_COMMENSURATE", {"tau_prior": {"shape": 1, "rate": 1}, "baseline_prior": {"mean": 0, "sd": 10}}, "survival")


@pytest.mark.skipif(os.environ.get("DYNBORROW_LOCAL_STAN") != "1", reason="Stan compilation disabled")
def test_survival_round_trip_every_model_passes_the_result_schema(tmp_path):
    """Python -> R -> result schema for each survival model (a field outside the schema would fail the result after
    sampling); the log-HR definition names the fitted model."""
    from dynborrow.engine.runner import run_plan
    from dynborrow.plans import example_plan
    from dynborrow.schemas import schema_errors
    DATASETS = EXAMPLES_DIR / "datasets"
    ds = json.loads((DATASETS / "synthetic_pskm_v1.json").read_text())
    plan = example_plan(ds, status="confirmed", dataset_dir=DATASETS)
    plan.pop("sensitivity", None)
    mc = {"chains": 2, "iter": 1500, "warmup": 500}
    plan["configurations"] = [{"config_id": f"pcs_{m}", "method_id": "PS_COMMENSURATE", "role": "primary",
                               "params": {"model": m, "mcmc": mc}, "label": f"PS commensurate {m}"}
                              for m in ("pem", "weibull_ph", "exponential")]
    plan["execution"]["n_draws"] = 2000
    rec = run_plan(plan, ds, MethodRegister(), out_root=tmp_path, dataset_dir=DATASETS)
    for result, model in zip(rec.results, ("pem", "weibull_ph", "exponential")):
        if "CmdStan was not found" in (result.get("error") or ""):
            pytest.skip(result["error"])
        assert result["status"] == "ok", result.get("error")
        assert schema_errors(result, "result") == []
        assert result["borrowing"]["conflict_diagnostics"]["model"] == model
        assert {"pem": "piecewise exponential", "weibull_ph": "Weibull", "exponential": "exponential model"}[model] in result["survival"]["log_hr"]["definition"]
