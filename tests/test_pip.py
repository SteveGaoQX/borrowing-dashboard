"""PIP (review row B12, engines/R/29_engine_pip.R) through the Python gates: schema-valid results on both endpoints, the
register defaults, the psi of codebase/methods/B12_pip/runs/1-2, and the weight definition."""
import copy
import json

import pytest

from dynborrow import EXAMPLES_DIR
from dynborrow.engine.runner import run_plan
from dynborrow.register import MethodRegister, ParamError
from dynborrow.schemas import validate


def _cfg(cid, params=None):
    return {"config_id": cid, "method_id": "PIP", "role": "comparator", "params": params or {}, "label": cid}


def test_register_entry_and_defaults():
    reg = MethodRegister()
    m = reg.get("PIP")
    assert m.status == "ready" and set(m.endpoints) == {"binary", "continuous"}
    assert reg.validate_params("PIP", {}) == {"alpha": 0.05, "psi_step": 0.02}
    assert reg.validate_params("PIP", {}, "continuous") == {"alpha": 0.05, "psi_step": 0.01}
    for bad in ({"alpha": 0}, {"alpha": 1}, {"psi_step": 0}, {"psi_step": 0.6}, {"delta": 0.1}):
        with pytest.raises(ParamError):
            reg.validate_params("PIP", bad)


def test_pip_binary_end_to_end(dataset, plan_factory, tmp_path):
    ds = copy.deepcopy(dataset)
    ds["historical"] = [{"study_id": "H1", "arm": "control", "n": 80, "x": 20}]
    ds["current"]["control"] = {"n": 30, "x": 24}
    plan = plan_factory(ds, [_cfg("pip"), _cfg("pip_lenient", {"alpha": 0.01})])
    rec = run_plan(plan, ds, MethodRegister(), out_root=tmp_path)
    by = {r["config_id"]: r for r in rec.results}
    for r in rec.results:
        assert r["status"] == "ok", r.get("error")
        validate(r, "result")
        assert r["borrowing"]["weight"]["definition"] == "pip_informative_weight"
        assert r["borrowing"]["comparison"]["prior_ess_elir"] > 0
    assert by["pip"]["borrowing"]["conflict_diagnostics"]["psi"] == pytest.approx(0.24)   # runs/2
    assert by["pip"]["borrowing"]["weight"]["value"] == pytest.approx(0.76)
    # a smaller alpha is a more lenient check: psi cannot be larger, so at least as much borrowing
    assert by["pip_lenient"]["borrowing"]["conflict_diagnostics"]["psi"] <= 0.24


def test_pip_continuous_end_to_end(plan_factory, tmp_path):
    ds = json.loads((EXAMPLES_DIR / "datasets" / "rbest_crohn.json").read_text())
    plan = plan_factory(ds, [_cfg("pip")])
    plan["estimand"] = {"quantities": ["mean_control", "mean_treatment", "mean_difference"],
                        "treatment_prior": {"dist": "normal", "mean": 0, "sd": 8800},
                        "control_vague_prior": {"dist": "normal", "mean": 0, "sd": 8800}}
    plan["decision_rules"] = [{"name": "active_better", "quantity": "mean_difference", "direction": "less", "threshold": 0, "probability": 0.975}]
    rec = run_plan(plan, ds, MethodRegister(), out_root=tmp_path)
    r = rec.results[0]
    assert r["status"] == "ok", r.get("error")
    validate(r, "result")
    d = r["borrowing"]["conflict_diagnostics"]
    assert 0 <= d["psi"] <= 1 and d["psi_step"] == 0.01 and d["p_value_at_psi"] >= 0.05
