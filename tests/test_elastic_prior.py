"""ELASTIC_PRIOR 1.1 (step elastic prior, Jiang, Nie & Yuan 2023) through the Python gates and the Studio helpers."""
import json
import math

import pytest

from dynborrow import EXAMPLES_DIR
from dynborrow.app import studio_support as S
from dynborrow.engine.runner import ExecutionRefused, run_plan
from dynborrow.register import MethodRegister, ParamError
from dynborrow.schemas import validate
from dynborrow.plans import example_plan
from dynborrow.screening import comparison_plan
from dynborrow.survival import survival_param_issues

DATASETS = EXAMPLES_DIR / "datasets"


def _one_study(ds: dict) -> dict:
    return dict(ds, dataset_id=ds["dataset_id"] + "_one_study", historical=ds["historical"][:1])


def _cfg(cid, params):
    return {"config_id": cid, "method_id": "ELASTIC_PRIOR", "role": "comparator", "params": params, "label": cid}


def test_register_and_compatibility(dataset):
    reg = MethodRegister()
    m = reg.get("ELASTIC_PRIOR")
    assert m.status == "ready" and m.version == "1.1" and m.endpoints == ["binary", "continuous", "survival"]
    with pytest.raises(ParamError):
        reg.validate_params("ELASTIC_PRIOR", {})
    for bad in (0, 1, 1.2):
        with pytest.raises(ParamError):
            reg.validate_params("ELASTIC_PRIOR", {"q0": bad})
    rows = {r["method_id"]: r for r in reg.compatibility(dataset)}
    assert not rows["ELASTIC_PRIOR"]["compatible"] and "exactly one historical study" in " ".join(rows["ELASTIC_PRIOR"]["reasons"])
    assert {r["method_id"]: r for r in reg.compatibility(_one_study(dataset))}["ELASTIC_PRIOR"]["compatible"]
    # survival: the one external study must be participant records (H1 is; H2 has interval summaries only)
    surv = json.loads((DATASETS / "synthetic_survival_v1.json").read_text())
    assert {r["method_id"]: r for r in reg.compatibility(_one_study(surv))}["ELASTIC_PRIOR"]["compatible"]
    summ = dict(surv, historical=surv["historical"][1:2])
    row = {r["method_id"]: r for r in reg.compatibility(summ)}["ELASTIC_PRIOR"]
    assert not row["compatible"] and "participant records" in " ".join(row["reasons"])
    assert "participant records" in survival_param_issues("ELASTIC_PRIOR", {"q0": 0.9}, summ)[0]
    assert survival_param_issues("ELASTIC_PRIOR", {"q0": 0.9}, _one_study(surv)) == []
    none = _one_study(surv); none["historical"] = [dict(none["historical"][0], interval_exposure=[0] * len(none["historical"][0]["interval_exposure"]))]
    assert "no follow-up" in survival_param_issues("ELASTIC_PRIOR", {"q0": 0.9}, none)[0]
    huge = _one_study(surv); huge["historical"] = [dict(huge["historical"][0], interval_exposure=[10 ** 400] + huge["historical"][0]["interval_exposure"][1:])]
    row = {r["method_id"]: r for r in reg.compatibility(huge)}["ELASTIC_PRIOR"]
    assert not row["compatible"] and "finite" in " ".join(row["reasons"])


def test_end_to_end_binary(dataset, plan_factory, tmp_path):
    ds = _one_study(dataset)
    reg = MethodRegister()
    plan = plan_factory(ds, [_cfg("el", {"q0": 0.91}), _cfg("el_hi", {"q0": 0.999})])
    rec = run_plan(plan, ds, reg, out_root=tmp_path)
    h = ds["historical"][0]; c = ds["current"]["control"]
    for r in rec.results:
        assert r["status"] == "ok", r.get("error")
        validate(r, "result")
        g = r["borrowing"]["weight"]["value"]
        assert g in (0, 1) and r["borrowing"]["weight"]["definition"] == "elastic_g"
        # posterior mean of the control rate: Beta(1 + g x_h + x_c, 1 + g (n_h - x_h) + n_c - x_c)
        a = 1 + g * h["x"] + c["x"]; b = 1 + g * (h["n"] - h["x"]) + c["n"] - c["x"]
        assert math.isclose(r["estimates"]["p_control"]["mean"], a / (a + b), rel_tol=1e-9)
        d = r["borrowing"]["conflict_diagnostics"]
        assert (d["statistic"] <= d["threshold"]) == (g == 1)


def test_execution_gate_refuses_other_than_one_study(dataset, plan_factory, tmp_path):
    """A confirmed plan submitted directly is refused before any run starts, as for continuous EB_PP."""
    reg = MethodRegister()
    assert len(dataset["historical"]) > 1
    for ds in (dataset, dict(dataset, dataset_id=dataset["dataset_id"] + "_none", historical=[])):
        plan = plan_factory(ds, [_cfg("el", {"q0": 0.91})])
        with pytest.raises(ExecutionRefused, match="ELASTIC_PRIOR requires exactly one historical study"):
            run_plan(plan, ds, reg, out_root=tmp_path)
    assert not any(tmp_path.iterdir())


def test_compare_all_and_studio_helpers(dataset):
    ds = _one_study(dataset)
    plan = comparison_plan(ds, dataset_dir=DATASETS)
    q = [x for x in plan["review_questions"] if x.startswith("ELASTIC_PRIOR is available but not included")]
    assert len(q) == 1 and "q0" in q[0] and "0.91" in q[0]
    assert "ELASTIC_PRIOR" not in {c["method_id"] for c in plan["configurations"]}
    assert "ELASTIC_PRIOR" in S.required_methods(ds, MethodRegister())
    assert S.field_label("ELASTIC_PRIOR", "q0", "binary").startswith("q0")
    assert "0.91" in S.value_hint("ELASTIC_PRIOR", "q0", ds)
    assert S.plan_guide("ELASTIC_PRIOR", ds)["set"] == "q0 to set"
    assert S.plan_guide("ELASTIC_PRIOR", ds, 0.9)["set"] == "q0 = 0.9"
    assert S.plan_guide("ELASTIC_PRIOR", ds, 0.5001)["set"] == "q0 = 0.5001"
    assert S.plan_guide("ELASTIC_PRIOR", ds, 0.98765)["set"] == "q0 = 0.98765"
    assert S.check_value("ELASTIC_PRIOR", "q0", 0.9, MethodRegister(), "binary") is None
    assert S.check_value("ELASTIC_PRIOR", "q0", 1.5, MethodRegister(), "binary")
    assert "All or nothing" in S.does_line("ELASTIC_PRIOR", ds)


def test_survival_schema_matches_engine_and_needs_q0():
    reg = MethodRegister()
    assert reg.validate_params("ELASTIC_PRIOR", {"q0": 0.995}, "survival") == {
        "q0": 0.995, "hazard_prior": {"dist": "gamma", "shape": 0.1, "rate": 0.1},
        "hr_prior": {"dist": "gamma", "shape": 0.01, "rate": 0.01}, "engine": "analytic"}
    for bad in ({}, {"q0": 1}, {"q0": 0.9, "hazard_prior": {"dist": "beta", "a": 1, "b": 1}}, {"q0": 0.9, "hr_prior": {"dist": "gamma", "shape": 0, "rate": 1}}):
        with pytest.raises(ParamError):
            reg.validate_params("ELASTIC_PRIOR", bad, "survival")
    from test_register_engine_parity import _engine_reads, _schema_params
    assert _engine_reads(("42_engine_elastic_survival.R", "engine_elastic_survival")) == _schema_params("ELASTIC_PRIOR", "survival") \
        == {"q0", "hazard_prior", "hr_prior", "engine"}


def test_survival_end_to_end_and_compare_all(tmp_path):
    ds = _one_study(json.loads((DATASETS / "synthetic_survival_v1.json").read_text()))
    plan = comparison_plan(ds, dataset_dir=DATASETS)
    q = [x for x in plan["review_questions"] if x.startswith("ELASTIC_PRIOR is available but not included")]
    assert len(q) == 1 and "log-rank" in q[0] and "0.995" in q[0]
    assert "ELASTIC_PRIOR" in S.required_methods(ds, MethodRegister())
    assert "0.995" in S.value_hint("ELASTIC_PRIOR", "q0", ds) and "log-rank" in S.does_line("ELASTIC_PRIOR", ds)
    plan = example_plan(ds, status="confirmed", dataset_dir=DATASETS)
    plan.pop("sensitivity", None)
    plan["configurations"] = [c for c in plan["configurations"] if c["method_id"] == "NO_BORROW"] + [
        {"config_id": "el", "method_id": "ELASTIC_PRIOR", "role": "primary", "params": {"q0": 0.995}, "label": "elastic"},
        {"config_id": "el_lo", "method_id": "ELASTIC_PRIOR", "role": "comparator", "params": {"q0": 0.5}, "label": "elastic low"}]
    rec = run_plan(plan, ds, MethodRegister(), out_root=tmp_path, dataset_dir=DATASETS)
    res = {r["config_id"]: r for r in rec.results}
    for cid in ("el", "el_lo"):
        r = res[cid]
        assert r["status"] == "ok", r.get("error")
        validate(r, "result")
        d = r["borrowing"]["conflict_diagnostics"]
        g = r["borrowing"]["weight"]["value"]
        assert g in (0, 1) and (d["statistic"] <= d["threshold"]) == (g == 1)
        assert "log_hr" in r["estimates"] and "rmst_difference" in r["estimates"]
        assert "own proportional-hazards model" in r["survival"]["log_hr"]["definition"]
    # its treatment curve is its own (PH model), one per configuration
    from dynborrow.app import views
    assert views.ph_treatment(res["el"]) and views.ph_treatment(res["el_lo"])
    # a lower q0 has a lower threshold for the same data
    assert res["el_lo"]["borrowing"]["conflict_diagnostics"]["threshold"] < res["el"]["borrowing"]["conflict_diagnostics"]["threshold"]
