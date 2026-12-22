"""COMMENSURATE_SURV (psborrow2 wrapper): registration, gate and Python-to-R integration."""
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
    assert reg.get("COMMENSURATE_SURV").status == "ready"
    gate_plan(plan, ds, reg, dataset_dir=DATASETS)
    entry = reg.get("COMMENSURATE_SURV")
    assert entry.version == "1.1" and [e["name"] for e in entry.engines] == ["psborrow2", "rstan"]
    defaults = reg.validate_params("COMMENSURATE_SURV", {}, "survival")
    assert defaults["tau_prior"] == {"dist": "gamma", "shape": 0.001, "rate": 0.001}
    assert defaults["baseline_prior"] == {"dist": "normal", "mean": 0, "sd": 10}
    for params in ({"engine": "quadrature"}, {"tau_fixed": 2}, {"tau_prior": {"dist": "gamma", "shape": 0, "rate": 1}},
                   {"mcmc": {"warmup": 0}}, {"mcmc": {"adapt_delta": 0.05}}):
        with pytest.raises(ParamError):
            reg.validate_params("COMMENSURATE_SURV", params, "survival")
    plan["configurations"][0]["params"] = {"mcmc": {"chains": 2, "iter": 500, "warmup": 400}}
    with pytest.raises(ExecutionRefused, match="1000 retained"):
        gate_plan(plan, ds, reg, allow_pending=True, dataset_dir=DATASETS)


def test_one_interval_and_an_empty_last_interval_are_refused_at_the_gate():
    from dynborrow.survival import survival_param_issues
    ds, _ = _inputs()
    one = json.loads(json.dumps(ds))
    one["endpoint"]["time_breaks"] = [0, 24]
    for arm in [one["current"]["treatment"], one["current"]["control"], *one["historical"]]:
        arm["interval_events"] = [sum(arm["interval_events"])]
        arm["interval_exposure"] = [sum(arm["interval_exposure"])]
    assert any("at least two intervals" in m for m in survival_param_issues("COMMENSURATE_SURV", {"engine": "psborrow2"}, one))
    empty = json.loads(json.dumps(ds))
    for arm in [empty["current"]["treatment"], empty["current"]["control"], *empty["historical"]]:
        arm["interval_events"][-1] = 0
        arm["interval_exposure"][-1] = 0
    assert any("last interval" in m for m in survival_param_issues("COMMENSURATE_SURV", {"engine": "psborrow2"}, empty))
    assert survival_param_issues("COMMENSURATE_SURV", {}, ds) == []
    # list_methods / compatibility do not advertise it for the same data
    comp = {r["method_id"]: r for r in MethodRegister().compatibility(one)}["COMMENSURATE_SURV"]
    assert not comp["compatible"] and any("needs >= 2 time intervals" in m for m in comp["reasons"])
    comp = {r["method_id"]: r for r in MethodRegister().compatibility(empty)}["COMMENSURATE_SURV"]
    assert not comp["compatible"] and any("last interval" in m for m in comp["reasons"])
    assert {r["method_id"]: r for r in MethodRegister().compatibility(ds)}["COMMENSURATE_SURV"]["compatible"]


def test_studio_describes_commensurate_surv():
    from dynborrow.app.studio_support import METHOD_INFO
    assert METHOD_INFO["COMMENSURATE_SURV"]["how"]
    assert "validation pending" not in MethodRegister().get("COMMENSURATE_SURV").raw["support_boundaries"]


@pytest.mark.skipif(os.environ.get("DYNBORROW_LOCAL_STAN") != "1", reason="Stan compilation disabled")
def test_survival_commensurate_round_trip(tmp_path):
    """A plan without an engine (as before pinning): the engine the data choose runs."""
    ds, plan = _inputs()
    rec = run_plan(plan, ds, MethodRegister(), out_root=tmp_path, dataset_dir=DATASETS, allow_pending=True)
    result = rec.results[0]
    if "CmdStan was not found" in (result.get("error") or ""):   # GitHub's CI has Stan through rstan but no CmdStan
        pytest.skip(result["error"])
    assert result["status"] == "ok", result.get("error")
    assert schema_errors(result, "result") == []
    assert result["borrowing"]["weight"]["definition"] == "commensurate_tau_posterior_median"
    assert result["survival"]["log_hr"]["computed"]
    assert result["engine"]["name"] == "rstan"                     # external studies as interval summaries
    assert result["calculation"] == {"route": "summary", "engine": "rstan", "endpoint": "survival",
                                     "records_not_used": "external studies H2, H3 have interval summaries only"}
    assert result["provenance"]["n_draws"] == result["survival"]["n_draws"] == 2000
    assert any("Gamma control and treatment priors are not used" in w for w in result["warnings"])
    assert 0 <= result["estimates"]["survival_control"]["mean"] <= 1
    assert 0 <= result["estimates"]["survival_treatment"]["mean"] <= 1


def test_a_malformed_exposure_array_is_an_incompatibility_not_an_exception():
    """compatibility() runs on uploads before the dataset check: an arm whose interval_exposure is short (or not numbers)
    makes COMMENSURATE_SURV incompatible with a reason, and the rest of the table still renders."""
    import json
    from dynborrow import EXAMPLES_DIR
    from dynborrow.register import MethodRegister
    from dynborrow.survival import commensurate_surv_data_issues
    ds = json.loads((EXAMPLES_DIR / "datasets" / "synthetic_survival_v1.json").read_text())
    assert commensurate_surv_data_issues(ds) == []
    for bad in (lambda e: e[:-1], lambda e: e[:-1] + ["x"], lambda e: "not a list"):
        d = json.loads(json.dumps(ds))
        d["current"]["treatment"]["interval_exposure"] = bad(d["current"]["treatment"]["interval_exposure"])
        assert any("does not have one number per interval" in m for m in commensurate_surv_data_issues(d))
        rows = {r["method_id"]: r for r in MethodRegister().compatibility(d)}
        assert not rows["COMMENSURATE_SURV"]["compatible"]
        assert any("one number per interval" in m for m in rows["COMMENSURATE_SURV"]["reasons"])
        assert "NO_BORROW" in rows
    # every entry is checked, not just the length and the last one; a summary the engine needs may not be missing
    def put(d, where, field, f):
        arm = d["historical"][0] if where == "hist" else d["current"][where]
        if f is None:
            arm.pop(field)
        else:
            arm[field] = f(arm[field])
    cases = [("treatment", "interval_exposure", lambda e: ["x"] + e[1:]),
             ("treatment", "interval_exposure", lambda e: e[:-1] + [None]),
             ("control", "interval_exposure", lambda e: [-1.0] + e[1:]),
             ("control", "interval_events", lambda e: [float("inf")] + e[1:]),
             ("hist", "interval_exposure", lambda e: [10 ** 400] + e[1:]),
             ("hist", "interval_events", lambda e: [True] + e[1:]),
             ("hist", "interval_events", None)]
    for where, field, f in cases:
        d = json.loads(json.dumps(ds))
        put(d, where, field, f)
        msg = commensurate_surv_data_issues(d)
        assert len(msg) == 1 and field in msg[0] and "does not have one number per interval" in msg[0], (where, field, msg)
        assert ("historical study" if where == "hist" else f"current {where} arm") in msg[0]
        assert not {r["method_id"]: r for r in MethodRegister().compatibility(d)}["COMMENSURATE_SURV"]["compatible"]
