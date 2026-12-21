"""DISCOUNT_PRIOR 1.2 on a survival endpoint (engines/R/40_engine_discount_survival.R, bayesDP 1.3.9 bdpsurvival
method = 'fixed'): register, gate, compare-all and the Python-to-R round trip against the closed-form Gamma posterior."""
import json
import math

from dynborrow import EXAMPLES_DIR
from dynborrow.engine.runner import gate_plan, run_plan
from dynborrow.plans import example_plan
from dynborrow.register import MethodRegister
from dynborrow.screening import comparison_plan
from dynborrow.survival import survival_param_issues

DATASETS = EXAMPLES_DIR / "datasets"


def _ds():
    return json.loads((DATASETS / "synthetic_survival_v1.json").read_text())


def test_register_survival_schema_matches_engine():
    from test_register_engine_parity import _engine_reads, _schema_params
    reg = MethodRegister()
    m = reg.get("DISCOUNT_PRIOR")
    assert m.status == "ready" and m.version == "1.2" and "survival" in m.raw["endpoints"]
    reads = _engine_reads(("40_engine_discount_survival.R", "engine_discount_prior_survival"),
                          ("40_engine_discount_survival.R", "discount_surv_params"), ("20_engine_discount_prior.R", "discount_params"))
    assert reads == _schema_params("DISCOUNT_PRIOR", "survival")
    v = reg.validate_params("DISCOUNT_PRIOR", {}, "survival")
    assert v["p_hat_method"] == "monte_carlo" and v["number_mcmc"] == 100000 and v["discount_function"] == "weibull"
    assert survival_param_issues("DISCOUNT_PRIOR", {}, dict(_ds(), historical=[])) == ["DISCOUNT_PRIOR needs at least one historical study"]


def test_compare_all_includes_it_and_round_trip_matches_the_closed_form():
    ds = _ds()
    plan = comparison_plan(ds, dataset_dir=DATASETS)
    assert "DISCOUNT_PRIOR" in {c["method_id"] for c in plan["configurations"]}
    plan = example_plan(ds, status="confirmed", dataset_dir=DATASETS)
    plan.pop("sensitivity", None)
    plan["configurations"] = [c for c in plan["configurations"] if c["method_id"] == "NO_BORROW"] + [
        {"config_id": "dp", "method_id": "DISCOUNT_PRIOR", "role": "primary", "params": {"discount_function": "identity"}, "label": "discount"}]
    gate_plan(plan, ds, MethodRegister(), dataset_dir=DATASETS)
    rec = run_plan(plan, ds, dataset_dir=DATASETS)
    res = next(r for r in rec.results if r["config_id"] == "dp")
    assert res["status"] == "ok", res.get("error")
    alpha = res["borrowing"]["weight"]["value"]
    assert alpha == res["borrowing"]["conflict_diagnostics"]["p_hat_two_sided"]      # identity, alpha_max 1
    # survival at t* in closed form: product over intervals of (rate / (rate + overlap))^shape
    vague = plan["estimand"]["control_vague_prior"]
    b = ds["endpoint"]["time_breaks"]; t = res["survival"]["t_star"]
    r0 = [sum(h["interval_events"][k] for h in ds["historical"]) for k in range(len(b) - 1)]
    E0 = [sum(h["interval_exposure"][k] for h in ds["historical"]) for k in range(len(b) - 1)]
    rc, Ec = ds["current"]["control"]["interval_events"], ds["current"]["control"]["interval_exposure"]
    s = 1.0
    for k in range(len(b) - 1):
        ov = max(0.0, min(t, b[k + 1]) - b[k])
        sh = vague["shape"] + alpha * r0[k] + rc[k]; rt = vague["rate"] + alpha * E0[k] + Ec[k]
        s *= (rt / (rt + ov)) ** sh
    est = res["estimates"]["survival_control"]
    assert abs(est["mean"] - s) < 5 * est["sd"] / math.sqrt(plan["execution"]["n_draws"])
    cmp = res["borrowing"]["comparison"]
    assert abs(cmp["borrowed_fraction"] - alpha) < 1e-9
    assert any("pooled" in w for w in res.get("warnings", []))
