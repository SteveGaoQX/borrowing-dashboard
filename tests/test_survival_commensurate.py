"""Pending A4 survival registration and Python-to-R integration."""
import json
import os

import pytest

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
    plan["configurations"] = [{"config_id": "a4_surv", "method_id": "COMMENSURATE_SURV", "role": "primary",
                               "params": {"mcmc": {"chains": 2, "iter": 1500, "warmup": 500}}, "label": "A4 survival"}]
    plan["execution"]["n_draws"] = 3000  # explicit MCMC retains 2000; provenance must report what was used
    return ds, plan


def test_register_preserves_existing_a4_and_gates_survival():
    ds, plan = _inputs()
    reg = MethodRegister()
    assert reg.get("COMMENSURATE").status == "ready"
    assert reg.get("COMMENSURATE").endpoints == ["binary", "continuous"]
    assert reg.get("COMMENSURATE_SURV").status == "validation_pending"
    with pytest.raises(ExecutionRefused, match="validation_pending"):
        gate_plan(plan, ds, reg, dataset_dir=DATASETS)
    assert any("development mode" in n for n in gate_plan(plan, ds, reg, allow_pending=True, dataset_dir=DATASETS))
    for params in ({"engine": "quadrature"}, {"tau_fixed": -1}, {"tau_prior": {"dist": "gamma", "shape": 0, "rate": 1}}):
        with pytest.raises(ParamError):
            reg.validate_params("COMMENSURATE_SURV", params, "survival")
    plan["configurations"][0]["params"] = {"mcmc": {"chains": 2, "iter": 500, "warmup": 400}}
    with pytest.raises(ExecutionRefused, match="1000 retained"):
        gate_plan(plan, ds, reg, allow_pending=True, dataset_dir=DATASETS)


@pytest.mark.skipif(os.environ.get("DYNBORROW_LOCAL_STAN") != "1", reason="Stan compilation disabled")
def test_survival_commensurate_round_trip(tmp_path):
    ds, plan = _inputs()
    rec = run_plan(plan, ds, MethodRegister(), out_root=tmp_path, dataset_dir=DATASETS, allow_pending=True)
    result = rec.results[0]
    assert result["status"] == "ok", result.get("error")
    assert schema_errors(result, "result") == []
    assert result["borrowing"]["weight"]["definition"] == "commensurate_tau_posterior_median"
    assert result["survival"]["log_hr"]["computed"]
    assert result["provenance"]["n_draws"] == result["survival"]["n_draws"] == 2000
    assert any("Gamma control and treatment priors are not used" in w for w in result["warnings"])
    assert 0 <= result["estimates"]["survival_control"]["mean"] <= 1
    assert 0 <= result["estimates"]["survival_treatment"]["mean"] <= 1
