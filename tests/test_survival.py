"""Survival endpoint, first batch (docs/design/SURVIVAL_ENDPOINT.md): the dataset schema and the check of the per-interval
summaries against the participant-level records, register compatibility and parameters, the gates (t*, gamma priors,
survival quantities), the agent's planning tools and facts, the dashboard views, and the example plan end to end (Python
gates -> R engines -> results) with closed-form checks. SURV_EXNEX runs only where JAGS is (DYNBORROW_LOCAL_JAGS=1, Rockfish)."""
import copy
import json
import math
import os
import re
import subprocess

import pandas as pd
import pytest

from dynborrow import ENGINES_DIR, EXAMPLES_DIR
from dynborrow.agent.explain import results_facts
from dynborrow.agent.tools import PlanningToolbox
from dynborrow.app import views
from dynborrow.compare import anchor_positions, comparison_summary
from dynborrow.engine.runner import RSCRIPT, ExecutionRefused, gate_plan, run_plan
from dynborrow.plans import example_plan
from dynborrow.register import MethodRegister, ParamError
from dynborrow.schemas import check_dataset, check_plan, estimand_endpoint_issues, participant_level_issues, schema_errors
from dynborrow.survival import (arm_summary, default_t_star, interval_summary, kaplan_meier, pwe_rmst, pwe_survival,
                                read_records, records_issues, survival_param_issues)

DATASETS = EXAMPLES_DIR / "datasets"
NAME = "synthetic_survival_v1"
HAS_JAGS = os.environ.get("DYNBORROW_LOCAL_JAGS") == "1"


def _has_hdbayes() -> bool:
    """Whether the default survival engine of PP_FIXED and NPP (hdbayes + cmdstanr + CmdStan, Stan compiled locally) can
    run here; CI's R library has no hdbayes."""
    if os.environ.get("DYNBORROW_LOCAL_STAN") != "1":
        return False
    probe = ("ok <- requireNamespace('hdbayes', quietly = TRUE) && requireNamespace('cmdstanr', quietly = TRUE) && "
             "!is.null(tryCatch(cmdstanr::cmdstan_version(error_on_NA = FALSE), error = function(e) NULL)); cat(if (isTRUE(ok)) 'yes' else 'no')")
    try:
        out = subprocess.run([RSCRIPT, "-e", probe], cwd=str(ENGINES_DIR), capture_output=True, text=True, timeout=120, check=False)
    except (OSError, subprocess.TimeoutExpired):
        return False
    return out.stdout.strip().endswith("yes")


def _reference_engines(plan: dict) -> dict:
    """PP_FIXED, NPP and the anchors on their reference engines (analytic, quadrature: closed form / quadrature in R, no hdbayes or
    CmdStan), for the tests that check the rest of the pipeline; the default engine has its own test below."""
    for c in plan["configurations"]:
        if c["method_id"] in ("PP_FIXED", "NPP", "NO_BORROW", "FULL_POOL"):
            c["params"] = {**c.get("params", {}), "engine": "quadrature" if c["method_id"] == "NPP" else "analytic"}
    return plan


def _load(name: str = NAME) -> dict:
    return json.loads((DATASETS / f"{name}.json").read_text())


def _records(ds: dict) -> pd.DataFrame:
    return read_records(DATASETS / ds["participant_level"]["path"], ds)


def test_interval_summary_and_km_by_hand():
    b = [0, 2, 5]
    t = [1.0, 2.0, 2.5, 4.0, 6.0, 0.5]; e = [1, 0, 1, 1, 1, 0]
    r, E = interval_summary(t, e, b)
    assert r == [1, 2]                       # the event at 6.0 is beyond the last break: censored there
    assert E == pytest.approx([1 + 2 + 2 + 2 + 2 + 0.5, 0 + 0 + 0.5 + 2 + 3 + 0])
    assert arm_summary(t, e, b) == {"n": 6, "events": 3, "max_followup": 6.0, "interval_events": [1, 2], "interval_exposure": [9.5, 5.5]}
    x, y = kaplan_meier(t, e)
    # the censoring at 0.5 leaves 5 at risk at t = 1, the one at 2 leaves 3 at risk at t = 2.5
    assert x[:3] == [0.0, 1.0, 2.5] and y[1] == pytest.approx(4 / 5) and y[2] == pytest.approx(4 / 5 * 2 / 3)
    lam = [0.1, 0.3]
    assert pwe_survival(4, lam, b) == pytest.approx(math.exp(-(0.2 + 0.6)))
    assert pwe_rmst(4, lam, b) == pytest.approx((1 - math.exp(-0.2)) / 0.1 + math.exp(-0.2) * (1 - math.exp(-0.6)) / 0.3)


def test_survival_example_validates_and_its_summaries_come_from_the_records():
    ds = _load()
    assert check_dataset(ds, DATASETS) == []
    assert {h["format"] for h in ds["historical"]} == {"participant_level", "interval_summary"}
    df = _records(ds)
    cc = df[(df.source == "current") & (df.arm == "control")]
    assert arm_summary(cc.time, cc.event, ds["endpoint"]["time_breaks"]) == ds["current"]["control"]
    ts, rule = default_t_star(ds)
    assert ts == pytest.approx(min(ds["current"]["treatment"]["max_followup"], ds["current"]["control"]["max_followup"]))
    assert ts < ds["endpoint"]["time_breaks"][-1] and "maximum follow-up" in rule
    tr = ds["provenance"]["truth"]
    assert tr["t_star"] == ts
    assert tr["rmst_difference"] == pytest.approx(tr["rmst_treatment"] - tr["rmst_control"])
    assert tr["rmst_control"] == pytest.approx(pwe_rmst(ts, tr["hazard_control"], ds["endpoint"]["time_breaks"]))


def test_records_must_agree_with_the_survival_summaries(tmp_path):
    ds = _load(); df = _records(ds)
    path = tmp_path / ds["participant_level"]["path"]
    cc = (df.source == "current") & (df.arm == "control")
    moved = df.copy(); moved.loc[cc.idxmax(), "time"] += 1.0
    moved.to_csv(path, index=False)
    assert any("current control disagrees" in e for e in participant_level_issues(ds, tmp_path))
    h1 = df.copy(); h1 = h1.drop(index=h1.index[(h1.study == "H1")][0])
    h1.to_csv(path, index=False)
    assert any("historical study H1 disagrees" in e for e in participant_level_issues(ds, tmp_path))
    bad = df.copy(); bad.loc[0, "event"] = 2
    bad.to_csv(path, index=False)
    assert any("event must be 0" in e for e in participant_level_issues(ds, tmp_path))
    nocol = df.drop(columns=["time"]); nocol.to_csv(path, index=False)
    assert any("missing column(s): time" in e for e in participant_level_issues(ds, tmp_path))
    # an interval-summary study must not have records; records of a study id the summaries do not list are refused
    ds2 = copy.deepcopy(ds); ds2["historical"][0]["format"] = "interval_summary"
    df.to_csv(path, index=False)
    assert any("without format participant_level" in e for e in records_issues(ds2, df))


def test_survival_schema_rules():
    ds = _load()
    for edit in (lambda d: d.pop("participant_level"), lambda d: d["endpoint"].pop("time_breaks"), lambda d: d["endpoint"].pop("time_unit"),
                 lambda d: d["current"]["control"].pop("max_followup"), lambda d: d["historical"][1].pop("format"),
                 lambda d: d["current"].update(control={"n": 60, "x": 20}), lambda d: d["participant_level"]["columns"].pop("event")):
        bad = copy.deepcopy(ds); edit(bad)
        assert schema_errors(bad, "dataset"), edit
    # binary and continuous datasets still need outcome and covariates in their records
    pscl = _load("synthetic_pscl_imbalanced_v1"); pscl["participant_level"]["columns"].pop("outcome")
    assert schema_errors(pscl, "dataset")
    for edit, msg in ((lambda d: d["endpoint"].update(time_breaks=[0, 6, 3]), "time_breaks"),
                      (lambda d: d["current"]["control"].update(events=1), "events must equal"),
                      (lambda d: d["historical"][1].update(interval_events=[1, 2]), "one value per interval")):
        bad = copy.deepcopy(ds); edit(bad)
        with pytest.raises(Exception, match=msg):
            check_dataset(bad, DATASETS)


def test_register_on_a_survival_dataset():
    reg = MethodRegister(); ds = _load()
    comp = {r["method_id"]: r for r in reg.compatibility(ds)}
    assert {m for m, r in comp.items() if r["compatible"]} == {"NO_BORROW", "FULL_POOL", "PP_FIXED", "SURV_EXNEX", "NPP", "SAM", "DISCOUNT_PRIOR", "COMMENSURATE_SURV"}
    assert "endpoint 'survival' not supported" in comp["RMAP"]["reasons"]
    assert "endpoint 'binary' not supported" in {r["method_id"]: r for r in reg.compatibility(_load("synthetic_concordant_v1"))}["SURV_EXNEX"]["reasons"]
    one = copy.deepcopy(ds); one["endpoint"]["time_breaks"] = [0, 24]
    assert any("needs >= 2 time intervals" in x for x in {r["method_id"]: r for r in reg.compatibility(one)}["SURV_EXNEX"]["reasons"])
    # PP_FIXED 2.0: hdbayes' proportional-hazards pwe.pp is the survival default; the previous engine stays as analytic
    assert reg.validate_params("PP_FIXED", {"a0": 0.3}, "survival") == {"a0": 0.3, "engine": "hdbayes", "adjust": True}
    assert reg.validate_params("PP_FIXED", {"a0": 0.3, "engine": "analytic"}, "survival")["engine"] == "analytic"
    assert reg.validate_params("PP_FIXED", {"a0": 0.3}, "binary") == {"a0": 0.3, "adjust": True, "engine": "hdbayes"}
    assert reg.get("PP_FIXED").version == "3.1"
    for bad in ({"engine": "BayesPPD"}, {"baseline_prior": {"dist": "gamma", "sd": 1}}, {"baseline_prior": {"dist": "half_normal", "sd": 0}},
                {"mcmc": {"chains": 1}}, {"adjust": "yes"}):
        with pytest.raises(ParamError):
            reg.validate_params("PP_FIXED", {"a0": 0.3, **bad}, "survival")
    # what the schema cannot say: one a0 for the stacked studies, settings of the other engine, enough draws
    issues = lambda p: survival_param_issues("PP_FIXED", reg.validate_params("PP_FIXED", p, "survival"), ds, 20000)
    assert issues({"a0": [0.5, 0.5, 0.5]}) == []
    assert any("one a0 for all historical studies" in x for x in issues({"a0": [0.2, 0.5, 0.9]}))
    assert issues({"a0": [0.2, 0.5, 0.9], "engine": "analytic"}) == []
    assert any("apply only for engine hdbayes" in x for x in issues({"a0": 0.5, "engine": "analytic", "mcmc": {"chains": 4}, "baseline_prior": {"dist": "half_normal", "sd": 5}}))
    assert any("1000 retained draws" in x for x in issues({"a0": 0.5, "mcmc": {"chains": 2, "warmup": 100, "iter": 300}}))
    # the anchors (NO_BORROW / FULL_POOL 2.0) run PP_FIXED's engines: the same checks
    for mid in ("NO_BORROW", "FULL_POOL"):
        anchor = lambda p: survival_param_issues(mid, reg.validate_params(mid, p, "survival"), ds, 20000)
        assert anchor({}) == [] and anchor({"engine": "analytic"}) == []
        assert any("apply only for engine hdbayes" in x for x in anchor({"engine": "analytic", "mcmc": {"chains": 4}, "baseline_prior": {"dist": "half_normal", "sd": 5}}))
        assert any("1000 retained draws" in x for x in anchor({"mcmc": {"chains": 2, "warmup": 100, "iter": 300}}))
    p = reg.validate_params("SURV_EXNEX", {}, "survival")
    assert p["ex_probability"] == 0.5 and p["nex_sd"] == 1 and "nex_mean" not in p
    for bad in ({"ex_probability": 1.5}, {"nex_sd": 0}, {"hyperpriors": {"heterogeneity_sd": -1}}, {"mcmc": {"chains": 0}}, {"robust_weight": 0.2}):
        with pytest.raises(ParamError):
            reg.validate_params("SURV_EXNEX", bad, "survival")
    with pytest.raises(ParamError):
        reg.validate_params("SURV_EXNEX", {}, "binary")
    assert reg.get("SURV_EXNEX").site_for(None) in ("local", "rockfish")


def test_register_survival_engine_reads_equal_the_schema():
    from test_register_engine_parity import _engine_reads, _schema_params
    # PP_FIXED 2.0: the hdbayes engine and the previous one (engine analytic) together read exactly the schema's parameters
    f = "35_engine_power_prior_survival.R"
    assert _engine_reads((f, "engine_power_prior_survival"), (f, "engine_pp_fixed_survival_hdbayes"), (f, "power_prior_surv_params"),
                         ("25_survival.R", "engine_pp_fixed_survival")) == _schema_params("PP_FIXED", "survival")
    assert _engine_reads(("27_engine_surv_exnex.R", "engine_surv_exnex")) == _schema_params("SURV_EXNEX", "survival")


def test_gates_on_a_survival_dataset(plan_factory):
    ds = _load(); reg = MethodRegister()
    plan = example_plan(ds, status="confirmed", dataset_dir=DATASETS)
    check_plan(plan)
    assert gate_plan(plan, ds, reg, dataset_dir=DATASETS) == []
    assert estimand_endpoint_issues(plan, "survival", ds) == []
    bad = copy.deepcopy(plan); bad["estimand"]["t_star"] = 30
    assert any("must lie in (0, 24]" in e for e in estimand_endpoint_issues(bad, "survival", ds))
    with pytest.raises(ExecutionRefused, match="t_star"):
        gate_plan(bad, ds, reg, dataset_dir=DATASETS)
    bad = copy.deepcopy(plan); bad["estimand"]["control_vague_prior"] = {"dist": "beta", "a": 1, "b": 1}
    assert any("needs a gamma prior" in e for e in estimand_endpoint_issues(bad, "survival", ds))
    bad = copy.deepcopy(plan); bad["estimand"]["quantities"] = ["mean_difference"]
    assert estimand_endpoint_issues(bad, "survival", ds)
    bad = copy.deepcopy(plan); bad["configurations"].append({"config_id": "rmap", "method_id": "RMAP", "role": "comparator", "params": {}, "label": "rmap"})
    with pytest.raises(ExecutionRefused, match="no survival engine"):
        gate_plan(bad, ds, reg, dataset_dir=DATASETS)
    # survival settings in a binary plan are refused
    b = _load("synthetic_concordant_v1")
    bp = plan_factory(b, [{"config_id": "nb", "method_id": "NO_BORROW", "role": "anchor_no_borrowing", "params": {"engine": "analytic"}, "label": "nb"}])
    bp["estimand"]["t_star"] = 12
    assert any("survival setting" in e for e in estimand_endpoint_issues(bp, "binary", b))


def test_planning_tools_describe_and_default_a_survival_dataset():
    ds = _load()
    tb = PlanningToolbox(ds, dataset_dir=DATASETS)
    d = tb.describe_dataset()
    assert d["validation"]["ok"] and d["endpoint"]["type"] == "survival"
    assert d["default_t_star"]["value"] == pytest.approx(default_t_star(ds)[0])
    assert d["historical_pooled"]["events"] == sum(sum(h["interval_events"]) for h in ds["historical"])
    lm = tb.list_methods()
    assert {m["method_id"] for m in lm["executable_and_compatible"]} == {"NO_BORROW", "FULL_POOL", "PP_FIXED", "SURV_EXNEX", "NPP", "SAM", "DISCOUNT_PRIOR", "COMMENSURATE_SURV"}
    plan = {"request": {"text": "x"}, "configurations": [{"config_id": "nb", "method_id": "NO_BORROW", "role": "anchor_no_borrowing", "params": {"engine": "analytic"}},
                                                         {"config_id": "ex", "method_id": "SURV_EXNEX", "role": "primary"}]}
    v = tb.validate_plan(plan)
    assert v["ok"], v["problems"]
    est = v["normalised_plan"]["estimand"]
    assert est["control_vague_prior"] == {"dist": "gamma", "shape": 0.001, "rate": 0.001}
    assert "rmst_difference" in est["quantities"] and "log_hr" not in est["quantities"]
    plan["estimand"] = dict(est, t_star=99)
    assert any("t_star" in p for p in tb.validate_plan(plan)["problems"])


@pytest.fixture(scope="module")
def survival_run(tmp_path_factory):
    ds = _load()
    plan = _reference_engines(example_plan(ds, status="confirmed", dataset_dir=DATASETS))
    if not HAS_JAGS:
        plan["configurations"] = [c for c in plan["configurations"] if c["method_id"] != "SURV_EXNEX"]
    return ds, plan, run_plan(plan, ds, MethodRegister(), out_root=tmp_path_factory.mktemp("runs"), dataset_dir=DATASETS)


def test_survival_example_plan_runs_end_to_end(survival_run):
    ds, plan, rec = survival_run
    assert [r["status"] for r in rec.results] == ["ok"] * len(rec.results), [r.get("error") for r in rec.results]
    b = ds["endpoint"]["time_breaks"]; ts = default_t_star(ds)[0]
    for r in rec.results:
        assert schema_errors(r, "result") == []
        assert set(r["estimates"]) == {"rmst_control", "rmst_treatment", "rmst_difference", "survival_control", "survival_treatment", "log_hr"}
        assert r["survival"]["t_star"] == pytest.approx(ts) and r["survival"]["log_hr"]["label"] == "marginal"
        assert "mc_se_mean_rmst_difference" in r["provenance"]
    by = {r["config_id"]: r for r in rec.results}
    # NO_BORROW: exact posterior mean of S(t*) with Gamma posteriors, within Monte Carlo error
    cc = ds["current"]["control"]
    d = [max(0.0, min(ts, b[k + 1]) - b[k]) for k in range(len(b) - 1)]
    es = math.prod(((0.001 + E) / (0.001 + E + dk)) ** (0.001 + r) for r, E, dk in zip(cc["interval_events"], cc["interval_exposure"], d))
    sc = by["no_borrow"]["estimates"]["survival_control"]
    assert abs(sc["mean"] - es) < 4 * sc["sd"] / math.sqrt(plan["execution"]["n_draws"])
    # comparison block: a common a0 is the borrowed fraction; borrowed events = a0 x historical events
    hist_events = sum(sum(h["interval_events"]) for h in ds["historical"])
    for cid, a0 in (("full_pool", 1.0), ("pp_a0_0.5", 0.5), ("pp_a0_0.5__a0_0p25", 0.25)):
        c = comparison_summary(by[cid])
        assert by[cid]["borrowing"]["comparison"]["borrowed_fraction"] == pytest.approx(a0, abs=1e-9)
        assert c["borrowed_events"] == pytest.approx(a0 * hist_events, abs=1e-9)
    pos = {p["config_id"]: p for p in anchor_positions(rec.results)}
    assert pos["pp_a0_0.5"]["ess_position"] == pytest.approx(0.5, abs=1e-6)
    assert pos["full_pool"]["position_control_estimate"] == pytest.approx(1.0)
    # with borrowing the control RMST interval narrows; the synthetic truth is inside the anchors' intervals
    w = lambda cid: (lambda s: s["interval"]["upper"] - s["interval"]["lower"])(by[cid]["estimates"]["rmst_control"])
    assert w("full_pool") < w("pp_a0_0.5") < w("no_borrow")
    tr = ds["provenance"]["truth"]
    for cid in ("no_borrow", "full_pool"):
        iv = by[cid]["estimates"]["rmst_difference"]["interval"]
        assert iv["lower"] < tr["rmst_difference"] < iv["upper"]
    if HAS_JAGS:
        ex = by["surv_exnex"]
        assert ex["engine"]["name"] == "survborrowpaper" and ex["estimates"]["log_hr"]["basis"] == "mcmc"
        assert len(ex["borrowing"]["conflict_diagnostics"]["posterior_ex_probability"]) == len(b) - 1
        assert 0 < ex["borrowing"]["comparison"]["borrowed_fraction"] < 1
        assert pos["surv_exnex"]["ess_position"] is not None
    facts = results_facts(plan, rec.results, ds)
    assert facts["dataset"]["endpoint"] == "survival" and facts["dataset"]["current"]["control"]["events"] == cc["events"]
    assert all(c["survival"]["t_star"] == pytest.approx(ts) for c in facts["configurations"])
    assert all(set(c["estimates"]) == set(plan["estimand"]["quantities"]) for c in facts["configurations"])
    if HAS_JAGS:   # SURV_EXNEX's per-interval exchangeability probabilities reach the explanation facts
        ex = next(c for c in facts["configurations"] if c["method_id"] == "SURV_EXNEX")
        assert len(ex["borrowing"]["conflict_diagnostics"]["posterior_ex_probability"]) == len(b) - 1


def test_survival_views(survival_run):
    ds, plan, rec = survival_run
    assert views.quantity_keys(rec.results) == ("rmst_control", "rmst_difference")
    assert views.quantity_keys([], "survival") == ("rmst_control", "rmst_difference")
    disp = views.results_display(rec.results, "survival")
    assert {"control RMST", "RMST difference", "prior ENE (borrowed)", "borrowed events"} <= set(disp.columns)
    tbl = views.results_table(rec.results, "survival")
    assert "rmst_control point" in tbl.columns and "RMST diff point" in tbl.columns
    cur, hist = views.dataset_tables(ds)
    assert list(cur.columns) == ["arm", "n", "events", "exposure", "max follow-up"] and len(hist) == 3
    assert views.km_fig(ds, _records(ds)).data and len(views.km_fig(ds, _records(ds)).data) == 3   # two current arms + H1
    if HAS_JAGS:   # SURV_EXNEX's prior exchangeability probability is a [0, 1] weight
        assert "surv_exnex" in views.weights_fig(rec.results).data[0].x
    fig = views.survival_curves_fig(rec.results)
    assert len(fig.data) >= len(rec.results) + 1
    names = [d.name for d in fig.data]
    if HAS_JAGS:   # SURV_EXNEX's treatment arm is its own PH curve, not the shared one
        assert "treatment · surv_exnex (proportional hazards)" in names and "treatment (shared)" in names
    else:
        assert "treatment (all methods)" in names
    views.forest_fig(rec.results, "rmst_difference", ds["provenance"]["truth"]["rmst_difference"])
    views.forest_fig(rec.results, "log_hr", ds["provenance"]["truth"]["log_hr"])
    assert "rmst_difference" in views.reproduce_r_script("runs/x", ["no_borrow"])


def test_survival_curves_keep_a_saved_exnex_1_result_on_the_shared_treatment_arm():
    curves = {"time": [0.0, 1.0], "control": {"median": [1.0, 0.8], "lower": [1.0, 0.7], "upper": [1.0, 0.9]},
              "treatment": {"median": [1.0, 0.85], "lower": [1.0, 0.8], "upper": [1.0, 0.9]}}
    base = {"status": "ok", "survival": {"curves": curves, "t_star": 1.0, "time_unit": "years"}}
    old = dict(base, config_id="surv_exnex", method_id="SURV_EXNEX", method_version="1.0", borrowing={"conflict_diagnostics": {}})
    new = dict(base, config_id="surv_exnex2", method_id="SURV_EXNEX", method_version="2.0",
               borrowing={"conflict_diagnostics": {"model": "proportional hazards (RN2020 eq. (12)): ..."}})
    assert not views.ph_treatment(old) and views.ph_treatment(new)
    names = [d.name for d in views.survival_curves_fig([old]).data]
    assert "treatment (all methods)" in names and not any("proportional hazards" in n for n in names)
    names = [d.name for d in views.survival_curves_fig([old, new]).data]
    assert "treatment (shared)" in names and "treatment · surv_exnex2 (proportional hazards)" in names


def test_dashboard_offers_the_survival_example():
    from dynborrow.app import app
    assert NAME in app.DATASETS and "survival" in app.DEFAULT_REQUESTS


def test_gate_refuses_survival_settings_that_the_engine_would_reject():
    """Codex review 2026-10-27: the register's JSON Schema cannot see the dataset, so vector lengths, the discount order,
    thinning and the number of intervals are checked against it before anything runs (survival_param_issues)."""
    ds = _load(); reg = MethodRegister()
    base = example_plan(ds, status="confirmed", dataset_dir=DATASETS)
    for params, msg in (({"ex_probability": [0.5, 0.5]}, "one per time interval (6)"), ({"nex_sd": [1, 1, 1]}, "nex_sd has 3 values"),
                        ({"hyperpriors": {"discount": [1, 0]}}, "lower < upper"), ({"mcmc": {"iter": 10, "thin": 20}}, "exceeds the draws kept")):
        plan = copy.deepcopy(base)
        next(c for c in plan["configurations"] if c["method_id"] == "SURV_EXNEX")["params"] = params
        with pytest.raises(ExecutionRefused, match=re.escape(msg)):
            gate_plan(plan, ds, reg, dataset_dir=DATASETS)
        assert any(msg in p for p in PlanningToolbox(ds, dataset_dir=DATASETS).validate_plan(plan)["problems"])
    plan = copy.deepcopy(base)
    next(c for c in plan["configurations"] if c["method_id"] == "PP_FIXED")["params"] = {"a0": [0.5, 0.5]}
    plan["sensitivity"] = []
    with pytest.raises(ExecutionRefused, match="one per historical study"):
        gate_plan(plan, ds, reg, dataset_dir=DATASETS)
    assert survival_param_issues("SURV_EXNEX", {}, dict(ds, endpoint=dict(ds["endpoint"], time_breaks=[0, 24]))) == \
        ["SURV_EXNEX needs at least 2 time intervals; the dataset has 1"]
    # Codex round 2: a singleton a0 is broadcast by the engine; too few MCMC draws; sensitivity grids are checked too
    assert survival_param_issues("PP_FIXED", {"a0": [0.5]}, ds) == []
    assert any("at least 1000" in x for x in survival_param_issues("SURV_EXNEX", {"mcmc": {"chains": 1, "iter": 1, "thin": 1}}, ds))
    plan = copy.deepcopy(base)
    plan["sensitivity"] = [{"base_config_id": "surv_exnex", "param": "ex_probability", "values": [[0.5, 0.5]]}]
    v = PlanningToolbox(ds, dataset_dir=DATASETS).validate_plan(plan)
    assert not v["ok"] and any("sensitivity on surv_exnex" in p and "ex_probability has 2 values" in p for p in v["problems"])
    with pytest.raises(ExecutionRefused, match="ex_probability has 2 values"):
        gate_plan(plan, ds, reg, dataset_dir=DATASETS)


def _one_interval(tmp_path):
    """The example collapsed to one interval (0, 24]: summaries recomputed from the records, the interval-summary studies summed."""
    ds = _load(); df = _records(ds); b = [0, 24]
    ds["endpoint"]["time_breaks"] = b
    for arm in ("treatment", "control"):
        m = (df.source == "current") & (df.arm == arm)
        ds["current"][arm] = arm_summary(df.time[m], df.event[m], b)
    for h in ds["historical"]:
        if h["format"] == "participant_level":
            m = (df.source == "historical") & (df.study == h["study_id"])
            r, E = interval_summary(df.time[m], df.event[m], b)
            h.update(interval_events=r, interval_exposure=E)
        else:
            h.update(interval_events=[sum(h["interval_events"])], interval_exposure=[sum(h["interval_exposure"])])
    df.to_csv(tmp_path / ds["participant_level"]["path"], index=False)
    return ds


def test_one_interval_dataset_runs_end_to_end(tmp_path):
    ds = _one_interval(tmp_path)
    assert check_dataset(ds, tmp_path) == []
    plan = _reference_engines(example_plan(ds, status="confirmed", dataset_dir=tmp_path))
    assert "SURV_EXNEX" not in {c["method_id"] for c in plan["configurations"]}   # needs >= 2 intervals
    rec = run_plan(plan, ds, MethodRegister(), out_root=tmp_path / "runs", dataset_dir=tmp_path)
    assert [r["status"] for r in rec.results] == ["ok"] * len(rec.results), [r.get("error") for r in rec.results]
    assert all(len(r["borrowing"]["comparison"]["prior_ene_by_interval"]) == 1 for r in rec.results)


def test_records_checks_keep_study_ids_as_text_and_compare_exposure_relatively(tmp_path):
    ds = _load(); df = _records(ds)
    # a historical study called "01"
    ds01 = copy.deepcopy(ds); ds01["historical"][0]["study_id"] = "01"
    df01 = df.copy(); df01.loc[df01.study == "H1", "study"] = "01"
    df01.to_csv(tmp_path / ds["participant_level"]["path"], index=False)
    assert participant_level_issues(ds01, tmp_path) == []
    # ... and one called "NA" (pandas would read it as missing)
    dsna = copy.deepcopy(ds); dsna["historical"][0]["study_id"] = "NA"
    dfna = df.copy(); dfna.loc[dfna.study == "H1", "study"] = "NA"
    dfna.to_csv(tmp_path / ds["participant_level"]["path"], index=False)
    assert participant_level_issues(dsna, tmp_path) == []
    # a time that is not a number is refused, not a crash
    dfbad = df.copy(); dfbad["time"] = dfbad["time"].astype(str); dfbad.loc[0, "time"] = "bad"
    dfbad.to_csv(tmp_path / ds["participant_level"]["path"], index=False)
    assert any("time must be numeric" in e for e in participant_level_issues(ds, tmp_path))
    # historical n must match the records when it is given
    bad = copy.deepcopy(ds); bad["historical"][0]["n"] = 1
    assert any("historical study H1 disagrees" in e for e in records_issues(bad, df))
    # exposure compared relatively at any scale: times in units where the exposure is ~1e-6
    tiny = {"endpoint": {"type": "survival", "time_breaks": [0, 1e-7, 2e-7]}, "historical": [],
            "participant_level": {"columns": {"id": "id", "source": "source", "arm": "arm", "time": "time", "event": "event"}},
            "current": {}}
    rec = pd.DataFrame({"id": list("abcd"), "source": ["current"] * 4, "arm": ["treatment", "treatment", "control", "control"],
                        "time": [1e-7, 2e-7, 1.5e-7, 0.5e-7], "event": [1, 0, 1, 0]})
    for arm in ("treatment", "control"):
        m = rec.arm == arm
        tiny["current"][arm] = arm_summary(rec.time[m], rec.event[m], tiny["endpoint"]["time_breaks"])
    assert records_issues(tiny, rec) == []
    tiny["current"]["control"]["interval_exposure"] = [x * 100 for x in tiny["current"]["control"]["interval_exposure"]]
    assert any("current control disagrees" in e for e in records_issues(tiny, rec))


def test_the_exchangeability_probability_has_a_slider():
    """Steve 2026-11-10: the Results page varies SURV_EXNEX's ex_probability like the other sliders, although each value
    is a JAGS fit of about a minute. The slider moves one number shared by every interval."""
    from dynborrow.app import app
    from dynborrow.engine.runner import expand_configurations
    ds = _load(); K = len(ds["endpoint"]["time_breaks"]) - 1
    assert app.sens_params("SURV_EXNEX", ds)["ex_probability"][:3] == (0.0, 1.0, 0.05)
    base = {"config_id": "surv_exnex", "method_id": "SURV_EXNEX", "label": "Survival EXNEX", "params": {"ex_probability": 0.5}}
    assert app.effective_param(base, "ex_probability", [], "survival") == 0.5
    assert app.effective_param({**base, "params": {}}, "ex_probability", [], "survival") == 0.5          # register default
    assert app.effective_param({**base, "params": {"ex_probability": [0.3] * K}}, "ex_probability", [], "survival") == 0.3
    vec = {**base, "params": {"ex_probability": [0.2] + [0.6] * (K - 1)}}
    assert app.effective_param(vec, "ex_probability", [], "survival") == [0.2] + [0.6] * (K - 1)
    assert app.effective_param({"config_id": "s", "method_id": "SAM", "params": {"delta": 0.1}}, "delta", [], "binary") == 0.1
    # the grid's rows sit at their own values; a base run with unequal per-interval values has no place on the axis
    values = [0.0, 0.25, 1.0]
    for b, expect in ((base, [0.0, 0.25, 0.5, 1.0]), (vec, [0.0, 0.25, 1.0])):
        cfgs = expand_configurations({"configurations": [b], "sensitivity": [{"base_config_id": "surv_exnex", "param": "ex_probability", "values": values}]})
        fake = [{"config_id": c["config_id"], "status": "ok"} for c in cfgs]
        assert sorted(v for v, _ in app.sens_rows(b, "ex_probability", values, fake, "survival")) == expect


def test_vector_sensitivity_values_get_safe_configuration_ids():
    """Codex review round 3: a per-interval vector in a sensitivity grid must not put brackets and commas into the
    configuration id (it names files and travels through Slurm's comma-separated --export)."""
    from dynborrow.engine.runner import expand_configurations
    ds = _load()
    plan = example_plan(ds, status="confirmed", dataset_dir=DATASETS)
    plan["sensitivity"] = [{"base_config_id": "surv_exnex", "param": "ex_probability", "values": [[0.1, 0.2, 0.3, 0.4, 0.5, 0.6], 0.7]}]
    cfgs = {c["config_id"]: c for c in expand_configurations(plan)}
    vec = [c for cid, c in cfgs.items() if cid.startswith("surv_exnex__ex_probability_v1_")]
    assert len(vec) == 1 and re.fullmatch(r"[A-Za-z0-9_.-]+", vec[0]["config_id"])
    assert vec[0]["params"]["ex_probability"] == [0.1, 0.2, 0.3, 0.4, 0.5, 0.6] and "[0.1, 0.2" in vec[0]["label"]
    assert "surv_exnex__ex_probability_0p7" in cfgs   # scalar values keep their readable ids
    assert [c["config_id"] for c in expand_configurations(plan)] == list(cfgs)   # deterministic


@pytest.mark.parametrize("local_stan", ["1", None])
def test_hdbayes_engine_site_follows_local_stan(monkeypatch, local_stan):
    """The hdbayes engines run here where Stan programs are compiled locally (DYNBORROW_LOCAL_STAN=1), else on the cluster;
    the reference engines always run here."""
    monkeypatch.delenv("DYNBORROW_DEFAULT_SITE", raising=False)
    if local_stan is None:
        monkeypatch.delenv("DYNBORROW_LOCAL_STAN", raising=False)
    else:
        monkeypatch.setenv("DYNBORROW_LOCAL_STAN", local_stan)
    reg = MethodRegister()
    for mid, ref in (("PP_FIXED", "analytic"), ("NPP", "quadrature")):
        assert reg.get(mid).site_for("hdbayes") == ("local" if local_stan == "1" else "rockfish")
        assert reg.get(mid).site_for(ref) == "local"


@pytest.mark.skipif(not _has_hdbayes(), reason="hdbayes, cmdstanr or CmdStan not available (or DYNBORROW_LOCAL_STAN != 1)")
def test_default_power_prior_engines_run_end_to_end(tmp_path):
    """PP_FIXED, NPP and NO_BORROW on records (every study participant-level): hdbayes, the plan as drafted, no engine given."""
    ds = json.loads((DATASETS / "synthetic_pskm_v1.json").read_text())
    plan = example_plan(ds, status="confirmed", dataset_dir=DATASETS, include_sensitivity=False)
    plan["configurations"] = [c for c in plan["configurations"] if c["method_id"] in ("NO_BORROW", "PP_FIXED")]
    plan["configurations"].append({"config_id": "npp", "method_id": "NPP", "role": "comparator", "params": {}, "label": "NPP", "rationale": "default engine"})
    plan = MethodRegister().pin_plan(plan, "survival", ds)        # as drafted: the default engine and the method version recorded
    rec = run_plan(plan, ds, MethodRegister(), out_root=tmp_path / "runs", dataset_dir=DATASETS)
    assert [r["status"] for r in rec.results] == ["ok"] * len(rec.results), [r.get("error") for r in rec.results]
    by = {r["method_id"]: r for r in rec.results}
    for mid in ("PP_FIXED", "NPP", "NO_BORROW"):
        r = by[mid]
        assert r["engine"]["name"] == "hdbayes" and schema_errors(r, "result") == []
        assert views.ph_treatment(r)                           # its own PH treatment curve, also for the anchor
        covs = r["borrowing"]["conflict_diagnostics"]["covariates"]
        assert r["survival"]["log_hr"]["label"] == ("conditional" if covs else "marginal")


def test_views_read_the_model_and_the_log_hr_label_of_each_result():
    """The treatment curve of PP_FIXED / NPP is their own only with the hdbayes engine; the log HR is labelled per result,
    and a run with marginal and conditional log HRs says they differ."""
    def res(cid, mid, engine, label):
        return {"config_id": cid, "method_id": mid, "status": "ok", "engine": {"name": engine},
                "survival": {"log_hr": {"computed": True, "label": label, "definition": f"{label} log HR"}}}
    pp_h, pp_a = res("pp", "PP_FIXED", "hdbayes", "conditional"), res("pp_ref", "PP_FIXED", "analytic", "marginal")
    npp_h, npp_q = res("npp", "NPP", "hdbayes", "marginal"), res("npp_ref", "NPP", "quadrature", "marginal")
    nb = res("nb", "NO_BORROW", "analytic", "marginal")
    assert views.ph_treatment(pp_h) and views.ph_treatment(npp_h) and views.ph_treatment(res("nb_h", "NO_BORROW", "hdbayes", "marginal"))
    assert not any(views.ph_treatment(r) for r in (pp_a, npp_q, nb))
    assert views.log_hr_note([nb, npp_h]) == "log HR: marginal — marginal log HR"
    mixed = views.log_hr_note([nb, pp_h])
    assert "not directly comparable" in mixed and "conditional: pp" in mixed and "marginal: nb" in mixed
    assert "marginal" not in views.QUANTITY_LABELS["log_hr"].split("(")[0]


def test_surv_exnex_pooled_eta_centre_needs_historical_events():
    """SURV_EXNEX 2.1+: the default centre of eta is log(historical events / exposure), which does not exist when two or
    more historical studies have no events; the gate says so (omitted or explicit historical_pooled), a number passes,
    one historical study does not use eta, and neither plan proposes the configuration."""
    from dynborrow.screening import comparison_plan
    ds = _load(); z = copy.deepcopy(ds)
    for h in z["historical"]:
        h["interval_events"] = [0] * len(h["interval_events"])
    msg = "the historical studies have no events"
    assert len(z["historical"]) >= 2
    assert any(msg in x for x in survival_param_issues("SURV_EXNEX", {}, z))
    assert any(msg in x for x in survival_param_issues("SURV_EXNEX", {"hyperpriors": {"initial_mean": "historical_pooled"}}, z))
    assert not any(msg in x for x in survival_param_issues("SURV_EXNEX", {"hyperpriors": {"initial_mean": -3}}, z))
    assert not any(msg in x for x in survival_param_issues("SURV_EXNEX", {}, ds))
    assert not any(msg in x for x in survival_param_issues("SURV_EXNEX", {}, dict(z, historical=z["historical"][:1])))
    assert "SURV_EXNEX" not in {c["method_id"] for c in example_plan(z, dataset_dir=DATASETS)["configurations"]}
    p = comparison_plan(z, MethodRegister(), DATASETS)
    assert "SURV_EXNEX" not in {c["method_id"] for c in p["configurations"]}
    assert any(q.startswith("SURV_EXNEX is available but not included") and msg in q for q in p["review_questions"])
    assert "SURV_EXNEX" in {c["method_id"] for c in example_plan(ds, dataset_dir=DATASETS)["configurations"]}


def test_surv_exnex_one_study_without_exposure_in_an_interval_needs_nex_mean():
    """One historical study is also the default NEX centre (27_engine_surv_exnex.R): an interval it never reached has
    none, so the default configuration is refused before running and neither plan proposes it; nex_mean passes."""
    from dynborrow.screening import comparison_plan
    ds = _load(); one = copy.deepcopy(ds); one["historical"] = one["historical"][:1]
    h = one["historical"][0]
    h["interval_exposure"][-1] = 0; h["interval_events"][-1] = 0
    K = len(h["interval_exposure"])
    msg = f"the historical study has no exposure in interval {K}, so there is no default NEX centre there; give nex_mean"
    assert any(msg in x for x in survival_param_issues("SURV_EXNEX", {}, one))
    assert not any("NEX centre" in x for x in survival_param_issues("SURV_EXNEX", {"nex_mean": -3}, one))
    assert not any("NEX centre" in x for x in survival_param_issues("SURV_EXNEX", {}, dict(one, historical=ds["historical"][:1])))
    assert "SURV_EXNEX" not in [c["method_id"] for c in example_plan(one, dataset_dir=DATASETS)["configurations"]]
    assert "SURV_EXNEX" not in [c["method_id"] for c in comparison_plan(one, MethodRegister(), DATASETS)["configurations"]]


def test_explanation_facts_keep_a_partly_reported_ex_probability_vector():
    """SURV_EXNEX with one historical study reports no posterior exchangeability probability where the study has no
    exposure (R writes the NA as "NA"); the facts keep the other intervals' probabilities at their positions."""
    from dynborrow.agent.explain import quotables
    ds = _load()
    plan = example_plan(ds, status="confirmed", dataset_dir=DATASETS, include_sensitivity=False)
    cfg = dict(next(c for c in plan["configurations"] if c["method_id"] == "NO_BORROW"), config_id="exnex", method_id="SURV_EXNEX")
    plan["configurations"] = [cfg]
    res = {"config_id": "exnex", "method_id": "SURV_EXNEX", "status": "ok", "estimates": {}, "decision_probabilities": [],
           "borrowing": {"weight": {"value": 0.333, "definition": "exnex_prior_ex_probability"},
                         "conflict_diagnostics": {"posterior_ex_probability": [0.81234, "NA", 0.4], "ex_not_eligible_intervals": [2]}}}
    cd = results_facts(plan, [res], ds)["configurations"][0]["borrowing"]["conflict_diagnostics"]
    assert cd["posterior_ex_probability"] == [0.8123, None, 0.4]
    q = quotables(results_facts(plan, [res], ds))
    keys = [k for k in q if k.endswith("posterior_ex_probability/1") or k.endswith("posterior_ex_probability/3")]
    assert len(keys) == 2 and not any(k.endswith("posterior_ex_probability/2") for k in q)
    res["borrowing"]["conflict_diagnostics"]["posterior_ex_probability"] = ["NA", "NA"]   # nothing reported: left out
    assert "posterior_ex_probability" not in results_facts(plan, [res], ds)["configurations"][0]["borrowing"]["conflict_diagnostics"]
