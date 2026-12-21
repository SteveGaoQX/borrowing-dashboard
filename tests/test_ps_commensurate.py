"""PS commensurate prior (PS_COMMENSURATE): Studio's PS readers name the route and the SMD reference population, and the
compare-all rationale fits both routes."""
import json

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
