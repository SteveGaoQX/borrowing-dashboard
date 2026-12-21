"""SAM 1.4 on a survival endpoint (engines/R/39_engine_sam_survival.R): register, gates, compare-all, Studio helpers and
the Python-to-R round trip against the exponential model's closed form."""
import json
import math

import pytest

from dynborrow import EXAMPLES_DIR
from dynborrow.engine.runner import gate_plan, run_plan
from dynborrow.plans import example_plan
from dynborrow.register import MethodRegister, ParamError
from dynborrow.screening import comparison_plan
from dynborrow.survival import survival_param_issues

DATASETS = EXAMPLES_DIR / "datasets"


def _ds():
    return json.loads((DATASETS / "synthetic_survival_v1.json").read_text())


def _plan(ds, params):
    plan = example_plan(ds, status="confirmed", dataset_dir=DATASETS)
    plan.pop("sensitivity", None)
    plan["configurations"] = [c for c in plan["configurations"] if c["method_id"] == "NO_BORROW"] + [
        {"config_id": "sam", "method_id": "SAM", "role": "primary", "params": params, "label": "SAM survival"}]
    return plan


def _totals(arm):
    return sum(arm["interval_events"]), sum(arm["interval_exposure"])


def test_register_survival_schema_matches_engine_and_needs_delta():
    reg = MethodRegister()
    sam = reg.get("SAM")
    assert sam.status == "ready" and "survival" in sam.raw["endpoints"]
    assert reg.validate_params("SAM", {"delta": 0.01}, "survival") == {"delta": 0.01, "nf_prior": {"dist": "gamma", "shape": 0.1, "rate": 0.1}}
    for bad in ({}, {"delta": 0}, {"delta": 0.01, "informative_prior": "map"}, {"delta": 0.01, "nf_prior": {"dist": "beta", "a": 1, "b": 1}}):
        with pytest.raises(ParamError):
            reg.validate_params("SAM", bad, "survival")
    from test_register_engine_parity import _engine_reads, _schema_params
    assert _engine_reads(("39_engine_sam_survival.R", "engine_sam_survival")) == _schema_params("SAM", "survival") == {"delta", "nf_prior", "prior_odds"}
    assert "historical" in survival_param_issues("SAM", {"delta": 0.01}, dict(_ds(), historical=[]))[0]
    # an interval-summary history with no follow-up is refused before anything runs, as the engine would
    ds = _ds()
    empty = [dict(h, interval_events=[0] * len(h["interval_events"]), interval_exposure=[0] * len(h["interval_exposure"]))
             for h in ds["historical"]]
    assert survival_param_issues("SAM", {"delta": 0.01}, dict(ds, historical=empty)) == \
        ["SAM needs historical follow-up: the historical studies' total exposure is 0"]
    assert survival_param_issues("SAM", {"delta": 0.01}, ds) == []


def test_compare_all_asks_for_delta_on_survival_and_runs_with_it():
    ds = _ds()
    plan = comparison_plan(ds, dataset_dir=DATASETS)
    assert "SAM" not in {c["method_id"] for c in plan["configurations"]}
    q = next(q for q in plan["review_questions"] if q.startswith("SAM is available but not included"))
    assert "hazard" in q and "no default" in q
    plan = comparison_plan(ds, dataset_dir=DATASETS, overrides={"SAM": {"delta": 0.02}})
    assert next(c for c in plan["configurations"] if c["method_id"] == "SAM")["params"] == {"delta": 0.02}


def test_round_trip_weight_and_control_hazard_match_the_closed_form():
    ds = _ds()
    plan = _plan(ds, {"delta": 0.02})
    gate_plan(plan, ds, MethodRegister(), dataset_dir=DATASETS)   # ready on survival: no development mode needed
    rec = run_plan(plan, ds, dataset_dir=DATASETS)
    res = next(r for r in rec.results if r["config_id"] == "sam")
    assert res["status"] == "ok", res.get("error")
    rh = sum(sum(h["interval_events"]) for h in ds["historical"]); eh = sum(sum(h["interval_exposure"]) for h in ds["historical"])
    rc, ec = _totals(ds["current"]["control"])
    a, b = 0.1 + rh, 0.1 + eh
    lh, delta = a / b, 0.02

    def ll(x):
        return rc * math.log(x) - x * ec if x > 0 else -math.inf
    R = math.exp(max(ll(lh - delta), ll(lh + delta)) - ll(lh))
    w = 1 / (1 + R)
    assert res["borrowing"]["weight"]["value"] == pytest.approx(w, rel=1e-10)
    # posterior mean of the control hazard: the mixture update with the components' marginal likelihoods
    lm = [math.log(w) + a * math.log(b) - math.lgamma(a) + math.lgamma(a + rc) - (a + rc) * math.log(b + ec),
          math.log(1 - w) + 0.1 * math.log(0.1) - math.lgamma(0.1) + math.lgamma(0.1 + rc) - (0.1 + rc) * math.log(0.1 + ec)]
    m = max(lm); pw = [math.exp(x - m) for x in lm]; pw = [x / sum(pw) for x in pw]
    assert res["borrowing"]["conflict_diagnostics"]["posterior_informative_weight"] == pytest.approx(pw[0], rel=1e-9)
    # survival at t* of the constant hazard: E[exp(-lambda t)] = sum_j pw_j (b_j / (b_j + t))^a_j
    t = res["survival"]["t_star"]
    s_exact = pw[0] * ((b + ec) / (b + ec + t)) ** (a + rc) + pw[1] * ((0.1 + ec) / (0.1 + ec + t)) ** (0.1 + rc)
    est = res["estimates"]["survival_control"]
    assert abs(est["mean"] - s_exact) < 5 * est["sd"] / math.sqrt(plan["execution"]["n_draws"])
    cmp = res["borrowing"]["comparison"]
    assert cmp["vague_prior_ess_elir"] == pytest.approx(0.1) and cmp["full_pooling_ess_elir"] == pytest.approx(0.1 + rh)
    assert 0.1 < cmp["prior_ess_elir"] < 0.1 + rh


def test_studio_helpers_for_survival_delta():
    from dynborrow.app import app, studio_support as S
    ds = _ds()
    assert ("SAM", "survival") in S.REQUIRED_VALUES and S.REQUIRED_VALUES[("SAM", "survival")][0] == "delta"
    lam = S.historical_hazard(ds)
    rh = sum(sum(h["interval_events"]) for h in ds["historical"]); eh = sum(sum(h["interval_exposure"]) for h in ds["historical"])
    assert lam == pytest.approx((0.1 + rh) / (0.1 + eh))
    hint = S.value_hint("SAM", "delta", ds)
    assert "No default" in hint and "per month" in hint
    lo, hi, step, _ = app.sens_params("SAM", ds)["delta"]
    assert lo == step and hi == pytest.approx(30 * step) and step == pytest.approx(lam / 20, rel=0.06)
    assert "SAM" in S.starting_set(MethodRegister().ids(), ds, None)
    assert "SAM" not in S.starting_set(MethodRegister().ids(), ds, "adjust")
    # the survival delta hint does not displace the MAP-centre hint of RMAP and EB-rMAP on a continuous endpoint
    cont = {"endpoint": {"type": "continuous", "name": "score"}, "historical": [], "current": {}}
    for m in ("RMAP", "EB_RMAP"):
        assert S.value_hint(m, "beta_prior", cont).startswith("No default: choose the centre")


def test_survival_curves_draw_sam_treatment_arm_separately():
    """SAM's treatment arm is its own constant hazard, not the shared piecewise arm: the figure draws it on its own."""
    from dynborrow.app import views
    sam = {"method_id": "SAM", "config_id": "sam", "status": "ok",
           "survival": {"t_star": 1, "time_unit": "months", "curves": {"time": [0, 1], "control": {"median": [1, .9], "lower": [1, .8], "upper": [1, .95]},
                                   "treatment": {"median": [1, .95]}}}}
    nb = {**sam, "method_id": "NO_BORROW", "config_id": "no_borrow",
          "survival": {"curves": {**sam["survival"]["curves"], "treatment": {"median": [1, .93]}}}}
    assert views.own_treatment(sam) == "exponential" and views.own_treatment(nb) is None
    names = {t.name: list(t.y) for t in views.survival_curves_fig([sam, nb]).data}
    assert names["treatment (shared)"] == [1, .93] and names["treatment · sam (exponential)"] == [1, .95]
