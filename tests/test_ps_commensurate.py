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
