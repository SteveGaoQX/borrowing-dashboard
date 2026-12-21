import pytest

from dynborrow.register import MethodRegister, ParamError, STATUSES
from dynborrow.schemas import SchemaError, check_dataset, check_plan


def test_example_dataset_valid(dataset):
    warnings = check_dataset(dataset)
    assert any("participant-level" in w for w in warnings)


def test_dataset_semantic_errors(dataset):
    bad = dict(dataset, current={"treatment": {"n": 10, "x": 11}, "control": {"n": 10, "x": 1}})
    with pytest.raises(SchemaError):
        check_dataset(bad)


def test_register_statuses_and_params():
    reg = MethodRegister()
    assert {m.status for m in reg.methods.values()} <= set(STATUSES)
    assert {m.method_id for m in reg.executable()} == {"NO_BORROW", "FULL_POOL", "PP_FIXED", "NPP", "RMAP", "SAM", "PSCL", "PS_SAM", "TEST_THEN_POOL", "COMMENSURATE", "DISCOUNT_PRIOR", "SURV_EXNEX", "PSKM", "SREC", "PS_PP", "PS_COMMENSURATE", "EB_RMAP", "ELASTIC_PRIOR", "COMMENSURATE_SURV"}
    assert reg.validate_params("PP_FIXED", {"a0": 0.5}) == {"a0": 0.5, "engine": "analytic"}
    with pytest.raises(ParamError):
        reg.validate_params("PP_FIXED", {"a0": 1.5})
    with pytest.raises(ParamError):
        reg.validate_params("SAM", {})  # delta required
    assert reg.validate_params("NPP", {})["a0_prior"] == {"dist": "beta", "a": 1, "b": 1}


def test_compatibility_explains_exclusions(dataset):
    reg = MethodRegister()
    rows = {r["method_id"]: r for r in reg.compatibility(dataset)}
    assert rows["PP_FIXED"]["compatible"]
    for m in ("PSCL", "PS_SAM"):
        assert not rows[m]["compatible"] and any("participant-level" in r for r in rows[m]["reasons"])
    no_hist = dict(dataset, historical=[])
    rows = {r["method_id"]: r for r in reg.compatibility(no_hist)}
    assert rows["NO_BORROW"]["compatible"] and not rows["FULL_POOL"]["compatible"]


def test_plan_schema(dataset, plan_factory):
    plan = plan_factory(dataset, [{"config_id": "a", "method_id": "PP_FIXED", "role": "primary", "params": {"a0": 0.5}, "label": "PP"}])
    check_plan(plan)
    dup = plan_factory(dataset, [{"config_id": "a", "method_id": "PP_FIXED", "role": "primary", "params": {"a0": 0.5}, "label": "PP"}] * 2)
    with pytest.raises(SchemaError):
        check_plan(dup)


def test_ps_commensurate_compatibility_needs_covariates_and_refuses_record_columns():
    import json
    from pathlib import Path
    reg = MethodRegister()
    ds = json.loads((Path(__file__).resolve().parents[1] / "examples" / "datasets" / "synthetic_pscl_imbalanced_v1.json").read_text())
    row = lambda d: next(r for r in reg.compatibility(d) if r["method_id"] == "PS_COMMENSURATE")
    assert row(ds)["compatible"]
    for covs, why in ((["x1", "outcome"], "record column"), ([], "at least one covariate")):
        bad = json.loads(json.dumps(ds)); bad["participant_level"]["columns"]["covariates"] = covs
        r = row(bad)
        assert not r["compatible"] and any(why in x for x in r["reasons"]), r


def test_ps_commensurate_priors_must_be_complete():
    reg = MethodRegister()
    with pytest.raises(ParamError):
        reg.validate_params("PS_COMMENSURATE", {"tau_prior": {"shape": 2}}, "binary")
    with pytest.raises(ParamError):
        reg.validate_params("PS_COMMENSURATE", {"trt_prior": {"sd": 5}}, "binary")
    reg.validate_params("PS_COMMENSURATE", {"tau_prior": {"dist": "gamma", "shape": 2, "rate": 1}, "route": "matching"}, "binary")
