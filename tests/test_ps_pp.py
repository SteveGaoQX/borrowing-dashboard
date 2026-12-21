"""PS power prior (PS_PP, psrwe_powerp with a fixed power per stratum): register, compare-all's prefilled A, and one run
through the R engine with the result schema and the Studio verdict. The engine's numbers are checked in
engines/tests/testthat/test-ps-pp.R (closed form, a direct psrwe call, A = 0); docs/design/PS_PP.md lists the decisions."""
import json

from dynborrow import EXAMPLES_DIR
from dynborrow.app import studio_support as S
from dynborrow.engine.runner import run_plan
from dynborrow.param_guide import parameter_guide
from dynborrow.plans import pscl_default_total_borrow
from dynborrow.provenance import dataset_hash
from dynborrow.register import MethodRegister
from dynborrow.screening import comparison_plan, comparison_table

DATASETS = EXAMPLES_DIR / "datasets"
REG = MethodRegister()


def _ds(name: str = "synthetic_pscl_imbalanced_v1") -> dict:
    return json.loads((DATASETS / f"{name}.json").read_text())


def _plan(ds: dict, params: dict) -> dict:
    return {
        "schema_version": "0.1", "plan_id": "test-ps-pp",
        "request": {"text": "PS power prior on the example", "received_at": "2026-12-20T00:00:00"},
        "dataset_ref": {"dataset_id": ds["dataset_id"], "data_hash": dataset_hash(ds, DATASETS)},
        "estimand": {"quantities": ["p_control", "p_treatment", "risk_difference"],
                     "treatment_prior": {"dist": "beta", "a": 1, "b": 1}, "control_vague_prior": {"dist": "beta", "a": 1, "b": 1},
                     "clinical_margin": None},
        "configurations": [
            {"config_id": "no_borrow", "method_id": "NO_BORROW", "role": "anchor_no_borrowing", "params": {"engine": "analytic"}, "label": "No borrowing"},
            {"config_id": "ps_pp", "method_id": "PS_PP", "role": "primary", "params": params, "label": "PS power prior"}],
        "decision_rules": [{"name": "superiority", "quantity": "risk_difference", "direction": "greater", "threshold": 0.0, "probability": 0.975}],
        "execution": {"seed": 20261220, "n_draws": 4000, "credible_level": 0.95},
        "status": "confirmed", "missing_specifications": [], "unsupported_requests": [],
        "agent": {"backend": "test", "model": "none", "prompt_version": "0"},
    }


def test_register_entry():
    m = REG.get("PS_PP")
    assert m.status == "ready" and m.endpoints == ["binary", "continuous"]
    assert REG.validate_params("PS_PP", {"total_borrow": 40}) == {"total_borrow": 40, "n_strata": 5}
    for name in ("synthetic_pscl_imbalanced_v1", "synthetic_pscl_continuous_imbalanced_v1"):
        row = next(r for r in REG.compatibility(_ds(name)) if r["method_id"] == "PS_PP")
        assert row["compatible"], row["reasons"]


def test_compare_all_prefills_A_with_the_PSCL_rule():
    ds = _ds(); a = pscl_default_total_borrow(ds)
    assert a == min(round(0.8 * ds["current"]["control"]["n"]), 300)
    plan = comparison_plan(ds, REG, DATASETS)
    c = next(c for c in plan["configurations"] if c["method_id"] == "PS_PP")
    assert c["params"]["total_borrow"] == a
    assert any(q.startswith(f"PS_PP: number of external patients' worth of information to borrow is set to {a}") for q in plan["review_questions"])
    plan = comparison_plan(ds, REG, DATASETS, overrides={"PS_PP": {"n_strata": 3}})       # A still the example: still asked
    assert any(q.startswith(f"PS_PP: number of external patients' worth of information to borrow is set to {a}") for q in plan["review_questions"])
    plan = comparison_plan(ds, REG, DATASETS, overrides={"PS_PP": {"total_borrow": 25}})
    assert next(c for c in plan["configurations"] if c["method_id"] == "PS_PP")["params"]["total_borrow"] == 25


def test_run_through_the_engine_and_the_studio_verdict(tmp_path):
    ds = _ds()
    rec = run_plan(_plan(ds, {"total_borrow": 40}), ds, REG, out_root=tmp_path, dataset_dir=DATASETS)
    r = next(x for x in rec.results if x["config_id"] == "ps_pp")
    assert r["status"] == "ok", r.get("error")
    assert r["estimates"]["risk_difference"]["basis"] == "mcmc"
    assert r["borrowing"]["conflict_diagnostics"]["max_rhat"] < 1.05 and len(r["borrowing"]["ps_diagnostics"]["strata"]) == 5
    p = r["decision_probabilities"][0]["posterior_probability"]
    assert 0 < p < 1
    plan = _plan(ds, {"total_borrow": 40})
    rows = comparison_table(rec.results, plan, ds, REG)
    v = next(v for v in S.verdicts(rows, rec.results, plan) if v["config_id"] == "ps_pp")
    assert v["kind"] == "probability" and v["value"] == p and v["meets"] == (p > 0.975)


def test_time_points_in_the_parameter_guide_are_shown_as_entered():
    from dynborrow.param_guide import time_point_text
    assert time_point_text(13.164399999) == "13.164399999" and time_point_text(12.0) == "12"
    pk = json.loads((DATASETS / "synthetic_pskm_v1.json").read_text())
    plan = {"configurations": [{"config_id": "pskm", "method_id": "PSKM", "params": {"tau": 13.164399999, "total_borrow": 64}}],
            "estimand": {"t_star": 13.164399999}}
    rows = parameter_guide(plan, pk, REG)[0]["rows"]
    assert next(r for r in rows if r["param"] == "tau")["value"] == "13.164399999"


def test_invalid_override_drops_only_that_method():
    ds = _ds()
    plan = comparison_plan(ds, REG, DATASETS, overrides={"PSCL": {"n_strata": 11}, "PS_PP": {"n_strata": 11}})
    ids = {c["method_id"] for c in plan["configurations"]}
    assert "PSCL" not in ids and "PS_PP" not in ids and "NO_BORROW" in ids
    for mid in ("PSCL", "PS_PP"):
        assert any(q.startswith(f"{mid} is available but not included:") and "n_strata" in q for q in plan["review_questions"])


def test_changed_A_label_names_the_analyst_value():
    ds = _ds()
    plan = comparison_plan(ds, REG, DATASETS, overrides={"PS_PP": {"total_borrow": 25}})
    c = next(c for c in plan["configurations"] if c["method_id"] == "PS_PP")
    assert "total_borrow = 25" in c["label"] and "80%" not in c.get("rationale", "")


def test_prefilled_values_passed_back_stay_examples():
    """Studio sends every prefilled field back as an override; an unchanged value keeps its example label and question."""
    from dynborrow.app import studio_support as S
    ds = _ds()
    base = comparison_plan(ds, REG, DATASETS)
    vals, _ = S.initial_values(base, ds)
    plan = comparison_plan(ds, REG, DATASETS, overrides={m: dict(v) for m, v in vals.items() if all(x is not None for x in v.values())})
    for mid in ("PS_PP", "PSCL", "PS_SAM"):
        c = next(c for c in plan["configurations"] if c["method_id"] == mid)
        assert "set by the analyst" not in c["label"] and "set by the analyst" not in c.get("rationale", ""), (mid, c["label"])
        assert any(q.startswith(f"{mid}: ") and "platform example value" in q for q in plan["review_questions"]), mid


def test_compatibility_refuses_outcome_as_covariate_and_too_few_externals():
    ds = _ds()
    bad = json.loads(json.dumps(ds)); bad["participant_level"]["columns"]["covariates"] = ["x1", "outcome"]
    row = next(r for r in REG.compatibility(bad) if r["method_id"] == "PS_PP")
    assert not row["compatible"] and any("record column" in x for x in row["reasons"])
    few = json.loads(json.dumps(ds)); few["historical"][0]["n"] = 8
    row = next(r for r in REG.compatibility(few) if r["method_id"] == "PS_PP")
    assert not row["compatible"] and any("at least 10 external controls" in x for x in row["reasons"])
