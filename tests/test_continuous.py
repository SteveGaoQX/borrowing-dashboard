"""Continuous endpoint, stage 1 (docs/design/CONTINUOUS_ENDPOINT.md): schemas, participant-level agreement, register
parameters and compatibility by endpoint, the gates, the agent's planning tools, and end-to-end runs (Python gates -> R
engines -> results) on the RBesT Crohn example and the synthetic participant-level example, checked against closed forms."""
import copy
import json
import math

import pandas as pd
import pytest

from dynborrow import EXAMPLES_DIR
from dynborrow.agent.explain import results_facts
from dynborrow.agent.tools import PlanningToolbox
from dynborrow.compare import anchor_positions, comparison_summary
from dynborrow.engine.runner import ExecutionRefused, run_plan
from dynborrow.plans import example_plan
from dynborrow.register import MethodRegister, ParamError
from dynborrow.schemas import check_dataset, check_plan, estimand_endpoint_issues, participant_level_issues, schema_errors
from conftest import reference_power_prior_engines

DATASETS = EXAMPLES_DIR / "datasets"
CONTINUOUS = ("rbest_crohn", "synthetic_pscl_continuous_imbalanced_v1")


def _load(name: str) -> dict:
    return json.loads((DATASETS / f"{name}.json").read_text())


def test_continuous_examples_validate():
    for name in CONTINUOUS:
        check_dataset(_load(name), DATASETS)
    crohn = _load("rbest_crohn")
    assert crohn["current"]["control"]["sd"] / math.sqrt(20) == pytest.approx(13.9, abs=1e-12)
    assert crohn["current"]["treatment"]["sd"] / math.sqrt(39) == pytest.approx(14.0, abs=1e-12)


def test_dataset_schema_keeps_the_endpoints_apart():
    crohn = _load("rbest_crohn")
    for edit in (lambda d: d["current"]["control"].update(sd=0), lambda d: d["historical"][0].update(n=1),
                 lambda d: d["current"].update(control={"n": 20, "x": 5}), lambda d: d["historical"][0].pop("mean")):
        bad = copy.deepcopy(crohn); edit(bad)
        assert schema_errors(bad, "dataset")
    binary = _load("synthetic_concordant_v1")
    binary["current"]["control"] = {"n": 30, "mean": 1.0, "sd": 1.0}
    assert schema_errors(binary, "dataset")


def test_participant_level_records_must_agree_with_continuous_aggregates(tmp_path):
    ds = _load("synthetic_pscl_continuous_imbalanced_v1")
    assert participant_level_issues(ds, DATASETS) == []
    df = pd.read_csv(DATASETS / ds["participant_level"]["path"])
    cc = (df.source == "current") & (df.arm == "control")
    shifted = df.copy(); shifted.loc[cc, "outcome"] += 0.5
    shifted.to_csv(tmp_path / ds["participant_level"]["path"], index=False)
    assert any("current control has n=50" in e for e in participant_level_issues(ds, tmp_path))
    missing = df.copy(); missing.loc[cc.idxmax(), "outcome"] = None
    missing.to_csv(tmp_path / ds["participant_level"]["path"], index=False)
    assert any("numeric with no missing values" in e for e in participant_level_issues(ds, tmp_path))
    two = copy.deepcopy(ds)
    two["participant_level"]["columns"].pop("study")
    two["historical"].append(dict(two["historical"][0], study_id="EXT2"))
    df.drop(columns="study").to_csv(tmp_path / ds["participant_level"]["path"], index=False)
    assert any("need a study column" in e for e in participant_level_issues(two, tmp_path))


def test_register_parameters_and_compatibility_by_endpoint():
    reg = MethodRegister()
    assert reg.validate_params("SAM", {"delta": 20}, "continuous") == {"delta": 20, "informative_prior": "pooled_normal"}
    with pytest.raises(ParamError):
        reg.validate_params("SAM", {"delta": 20})                       # binary: delta is a rate difference <= 1
    with pytest.raises(ParamError):
        reg.validate_params("SAM", {"delta": 20, "informative_prior": "pooled_beta"}, "continuous")
    with pytest.raises(ParamError):
        reg.validate_params("PP_FIXED", {"a0": 0.5, "engine": "BayesPPD"}, "continuous")
    assert reg.validate_params("EB_PP", {}, "continuous") == {"engine": "analytic", "initial_prior": "flat"}
    assert reg.validate_params("PSCL", {"total_borrow": 40}, "continuous")["n_strata"] == 5
    rows = {r["method_id"]: r for r in reg.compatibility(_load("rbest_crohn"))}
    assert all(rows[m]["compatible"] for m in ("NO_BORROW", "FULL_POOL", "PP_FIXED", "RMAP", "SAM", "TEST_THEN_POOL", "DISCOUNT_PRIOR", "NPP", "COMMENSURATE"))
    assert "endpoint 'continuous' not supported" not in rows["EB_PP"]["reasons"]
    assert "continuous EB_PP requires exactly one historical study" in rows["EB_PP"]["reasons"]
    assert not rows["PSCL"]["compatible"]
    assert {r["method_id"]: r for r in reg.compatibility(_load("synthetic_pscl_continuous_imbalanced_v1"))}["PSCL"]["compatible"]


def test_gates_refuse_a_binary_estimand_or_method_on_a_continuous_dataset(plan_factory, tmp_path):
    reg = MethodRegister()
    ds = _load("rbest_crohn")
    plan = plan_factory(ds, [{"config_id": "nb", "method_id": "NO_BORROW", "role": "anchor_no_borrowing", "params": {}, "label": "nb"}])
    assert estimand_endpoint_issues(plan, "continuous")
    with pytest.raises(ExecutionRefused, match="estimand does not match"):
        run_plan(plan, ds, reg, out_root=tmp_path)
    plan = example_plan(ds, status="confirmed", dataset_dir=DATASETS)
    assert estimand_endpoint_issues(plan, "continuous") == [] and estimand_endpoint_issues(plan, "binary")
    # EB_PP continuous supports exactly one history; the Crohn dataset has several.
    plan["configurations"].append({"config_id": "eb_pp", "method_id": "EB_PP", "role": "comparator", "params": {}, "label": "eb_pp"})
    with pytest.raises(ExecutionRefused, match="continuous EB_PP requires exactly one historical study"):
        run_plan(plan, ds, reg, out_root=tmp_path, allow_pending=True)


def test_planning_tools_describe_and_default_a_continuous_dataset():
    ds = _load("rbest_crohn")
    tb = PlanningToolbox(ds, dataset_dir=DATASETS)
    d = tb.describe_dataset()
    assert d["validation"]["ok"] and d["current"]["control"]["mean"] == -63.1
    w = [h["n"] / h["sd"] ** 2 for h in ds["historical"]]   # precision-weighted (all Crohn sds are 88, so n-weighting gives the same)
    assert d["historical_pooled"]["mean"] == pytest.approx(sum(wi * h["mean"] for wi, h in zip(w, ds["historical"])) / sum(w), abs=1e-4)
    cfgs = [{"config_id": "nb", "method_id": "NO_BORROW", "role": "anchor_no_borrowing"},
            {"config_id": "rmap", "method_id": "RMAP", "role": "primary", "params": {"robust_weight": 0.2, "robust_mean": -50}}]
    req = {"text": "rMAP on the Crohn data", "received_at": "2026-10-26T00:00:00"}
    check = tb.validate_plan({"request": req, "configurations": cfgs})
    assert not check["ok"] and any("beta_prior" in p for p in check["problems"])   # the centre has no default (RMAP 1.6)
    cfgs[1]["params"]["beta_prior"] = {"mean": "historical_mean"}
    check = tb.validate_plan({"request": req, "configurations": cfgs})
    assert check["ok"], check["problems"]
    est = check["normalised_plan"]["estimand"]
    assert est["quantities"] == ["mean_control", "mean_treatment", "mean_difference"] and est["control_vague_prior"]["dist"] == "normal"
    binary_est = {"quantities": ["p_control", "risk_difference"], "treatment_prior": {"dist": "beta", "a": 1, "b": 1},
                  "control_vague_prior": {"dist": "beta", "a": 1, "b": 1}}
    check = tb.validate_plan({"request": {"text": "x", "received_at": "2026-10-26T00:00:00"}, "estimand": binary_est, "configurations": cfgs})
    assert not check["ok"] and any("does not belong to a continuous endpoint" in p for p in check["problems"])


def _closed_form_control(ds: dict, a0: float, s0: float) -> tuple[float, float]:
    prec0 = 1 / s0 ** 2 + sum(a0 * h["n"] / h["sd"] ** 2 for h in ds["historical"])
    m0 = sum(a0 * h["n"] * h["mean"] / h["sd"] ** 2 for h in ds["historical"]) / prec0
    cc = ds["current"]["control"]
    prec1 = prec0 + cc["n"] / cc["sd"] ** 2
    return (m0 * prec0 + cc["mean"] * cc["n"] / cc["sd"] ** 2) / prec1, prec1 ** -0.5


def test_crohn_example_plan_runs_end_to_end(tmp_path):
    ds = _load("rbest_crohn")
    reg = MethodRegister()
    plan = reference_power_prior_engines(example_plan(ds, status="confirmed", dataset_dir=DATASETS), always=True)   # the closed forms below
    check_plan(plan)
    assert plan["estimand"]["clinical_margin"] == pytest.approx(0.5 * ds["current"]["control"]["sd"], rel=1e-3)
    assert plan["decision_rules"][0]["direction"] == "less"            # CDAI: lower is better
    rec = run_plan(plan, ds, reg, out_root=tmp_path, dataset_dir=DATASETS)
    assert [r["status"] for r in rec.results] == ["ok"] * len(rec.results), [r.get("error") for r in rec.results]
    for r in rec.results:
        assert schema_errors(r, "result") == []
        assert set(r["estimates"]) == {"mean_control", "mean_treatment", "mean_difference"}
        assert "mc_se_mean_difference" in r["provenance"] and "mc_se_mean_risk_difference" not in r["provenance"]
    by = {r["config_id"]: r for r in rec.results}
    s0 = plan["estimand"]["control_vague_prior"]["sd"]
    for cid, a0 in [("no_borrow", 0.0), ("full_pool", 1.0), ("pp_a0_0.5", 0.5), ("pp_a0_0.5__a0_0p25", 0.25)]:
        m, s = _closed_form_control(ds, a0, s0)
        got = by[cid]["estimates"]["mean_control"]
        assert got["mean"] == pytest.approx(m, abs=1e-9) and got["sd"] == pytest.approx(s, rel=1e-9)
    pos = {p["config_id"]: p for p in anchor_positions(rec.results)}
    assert pos["pp_a0_0.5"]["ess_position"] == pytest.approx(0.5, abs=1e-6)
    assert pos["full_pool"]["position_control_estimate"] == pytest.approx(1.0) and pos["pp_a0_0.5"]["position_p_control"] is None
    assert "rmap" not in by       # continuous robust MAP waits for the analyst's centre of its intercept prior (RMAP 1.6)
    for cid in ("sam",):
        assert 0 < pos[cid]["ess_position"] < 1
        assert comparison_summary(by[cid])["sigma_ref"] == pytest.approx(ds["current"]["control"]["sd"])
    facts = results_facts(plan, rec.results, ds)
    assert facts["dataset"]["endpoint"] == "continuous" and facts["dataset"]["current"]["control"]["mean"] == -63.1
    assert all(set(c["estimates"]) == {"mean_control", "mean_treatment", "mean_difference"} for c in facts["configurations"])


def test_participant_level_continuous_example_runs_end_to_end(tmp_path):
    ds = _load("synthetic_pscl_continuous_imbalanced_v1")
    plan = reference_power_prior_engines(example_plan(ds, status="confirmed", dataset_dir=DATASETS))   # no CmdStan: reference engines
    assert any(c["method_id"] == "PSCL" for c in plan["configurations"])
    rec = run_plan(plan, ds, MethodRegister(), out_root=tmp_path, dataset_dir=DATASETS)
    assert [r["status"] for r in rec.results] == ["ok"] * len(rec.results), [r.get("error") for r in rec.results]
    pscl = next(r for r in rec.results if r["method_id"] == "PSCL")
    assert schema_errors(pscl, "result") == []
    assert pscl["estimates"]["mean_control"]["interval"]["type"] == "wald_confidence"
    truth = ds["provenance"]["truth"]["mean_difference"]
    md = pscl["estimates"]["mean_difference"]
    assert md["interval"]["lower"] < truth < md["interval"]["upper"]


def test_explanation_facts_carry_the_intercept_prior_robust_map_used():
    # RMAP 1.6: with historical_mean the centre is patient-weighted; the dataset block's pooled mean is precision-weighted,
    # so the explanation agent needs the centre that was used as a fact of its own
    from dynborrow.agent.explain import quotables
    ds = json.loads(json.dumps(_load("rbest_crohn")))
    for h, sd in zip(ds["historical"], (60, 88, 120, 70, 90, 100)):
        h["sd"] = sd
    n = [h["n"] for h in ds["historical"]]; m = [h["mean"] for h in ds["historical"]]
    centre = sum(a * b for a, b in zip(n, m)) / sum(n)
    bp = {"mean": centre, "sd": 85.0, "mean_source": "historical_mean", "sd_source": "unit_information"}
    res = [{"config_id": "rmap", "method_id": "RMAP", "status": "ok", "estimates": {},
            "borrowing": {"weight": {"value": 0.8, "definition": "rmap_prespecified_informative_weight"},
                          "conflict_diagnostics": {"beta_prior": bp, "tau_prior": {"dist": "HalfNormal", "scale": 44}}}}]
    plan = {"configurations": [{"config_id": "rmap", "method_id": "RMAP", "role": "primary", "params": {"beta_prior": {"mean": "historical_mean"}}}]}
    facts = results_facts(plan, res, ds)
    cd = facts["configurations"][0]["borrowing"]["conflict_diagnostics"]
    assert cd["intercept_prior_mean"] == pytest.approx(centre) and cd["intercept_prior_sd"] == 85.0
    assert cd["intercept_prior_centre"] == "the patient-weighted mean of all historical patients"
    assert abs(facts["dataset"]["pooled_historical"]["mean"] - centre) > 0.05      # differs from the precision-weighted mean
    q = quotables(facts)["configurations/rmap/borrowing/conflict_diagnostics/intercept_prior_mean"]
    assert q.value == pytest.approx(centre, abs=1e-3) and q.kind.startswith(("fix", "outcome"))
    # a narrow prior far from zero keeps the digits its sd needs
    narrow = dict(res[0], borrowing={"conflict_diagnostics": {"beta_prior": dict(bp, mean=1000.45, sd=0.02)}})
    qn = quotables(results_facts(plan, [narrow], ds))["configurations/rmap/borrowing/conflict_diagnostics/intercept_prior_mean"]
    assert "1000.45" in qn.text
    tiny = dict(res[0], borrowing={"conflict_diagnostics": {"beta_prior": dict(bp, mean=12.34564, sd=0.00001)}})
    ft = results_facts(plan, [tiny], ds)
    assert ft["configurations"][0]["borrowing"]["conflict_diagnostics"]["intercept_prior_mean"] == pytest.approx(12.34564, abs=1e-6)
    assert "12.34564" in quotables(ft)["configurations/rmap/borrowing/conflict_diagnostics/intercept_prior_mean"].text
    # binary results and results without the record are unchanged
    assert "intercept_prior_mean" not in results_facts(plan, [dict(res[0], borrowing={"conflict_diagnostics": {}})], ds)["configurations"][0]["borrowing"]["conflict_diagnostics"]
