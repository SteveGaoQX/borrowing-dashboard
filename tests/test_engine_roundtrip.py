"""End-to-end: Python gates -> R engines -> results, cross-checked against the Python analytic oracle."""
import math

import pytest

from dynborrow.engine.runner import ExecutionRefused, run_plan
from dynborrow.register import MethodRegister
from dynborrow.validation.analytic import beta_summary, npp_quadrature, pp_fixed_posterior


def _cfg(cid, method, params, role="comparator", label=None):
    return {"config_id": cid, "method_id": method, "role": role, "params": params, "label": label or cid}


def test_gates_refuse_unconfirmed_and_stale_plans(dataset, plan_factory, tmp_path):
    reg = MethodRegister()
    plan = plan_factory(dataset, [_cfg("nb", "NO_BORROW", {"engine": "analytic"}, "anchor_no_borrowing")], status="draft")
    with pytest.raises(ExecutionRefused, match="status"):
        run_plan(plan, dataset, reg, out_root=tmp_path)
    plan = plan_factory(dataset, [_cfg("nb", "NO_BORROW", {"engine": "analytic"}, "anchor_no_borrowing")])
    plan["dataset_ref"]["data_hash"] = "sha256:" + "0" * 64
    with pytest.raises(ExecutionRefused, match="hash"):
        run_plan(plan, dataset, reg, out_root=tmp_path)
    plan = plan_factory(dataset, [_cfg("cpp", "CALIBRATED_PP", {})])
    with pytest.raises(ExecutionRefused, match="status implementation_needed; not executable"):
        run_plan(plan, dataset, reg, out_root=tmp_path)
    plan = plan_factory(dataset, [_cfg("nb", "NO_BORROW", {"engine": "analytic"}, "anchor_no_borrowing")],
                        missing_specifications=[{"field": "estimand.clinical_margin", "question": "what margin?", "blocking": True}])
    with pytest.raises(ExecutionRefused, match="missing"):
        run_plan(plan, dataset, reg, out_root=tmp_path)


def test_analytic_engines_match_python_oracle(dataset, plan_factory, tmp_path):
    reg = MethodRegister()
    plan = plan_factory(dataset, [
        _cfg("nb", "NO_BORROW", {"engine": "analytic"}, "anchor_no_borrowing"),
        _cfg("pool", "FULL_POOL", {"engine": "analytic"}, "anchor_full_pooling"),
        _cfg("pp50", "PP_FIXED", {"a0": 0.5, "engine": "analytic"}, "primary"),   # the closed form (PP_FIXED 2.0 default: hdbayes)
    ], sensitivity=[{"base_config_id": "pp50", "param": "a0", "values": [0.25, 0.75]}])
    rec = run_plan(plan, dataset, reg, out_root=tmp_path)
    assert [r["status"] for r in rec.results] == ["ok"] * 5
    by_id = {r["config_id"]: r for r in rec.results}
    for cid, a0 in [("nb", 0.0), ("pool", 1.0), ("pp50", 0.5), ("pp50__a0_0p25", 0.25), ("pp50__a0_0p75", 0.75)]:
        a, b = pp_fixed_posterior(dataset, a0)
        ref = beta_summary(a, b)
        got = by_id[cid]["estimates"]["p_control"]
        assert math.isclose(got["mean"], ref["mean"], abs_tol=1e-10)
        assert math.isclose(got["interval"]["lower"], ref["lower"], abs_tol=1e-9)
        assert math.isclose(got["interval"]["upper"], ref["upper"], abs_tol=1e-9)
        assert got["interval"]["type"] == "equal_tailed_credible"
    assert by_id["nb"]["borrowing"]["weight"]["definition"] == "none"
    assert by_id["pool"]["borrowing"]["prior_ess"][0]["value"] == pytest.approx(2 + sum(h["n"] for h in dataset["historical"]))
    assert by_id["pp50"]["provenance"]["data_hash"] == plan["dataset_ref"]["data_hash"]
    assert by_id["pp50"]["decision_probabilities"][0]["name"] == "superiority"


def test_npp_quadrature_matches_python_oracle(dataset, plan_factory, tmp_path):
    reg = MethodRegister()
    plan = plan_factory(dataset, [_cfg("npp", "NPP", {"engine": "quadrature"})])   # the quadrature reference (NPP 3.0 default: hdbayes)
    rec = run_plan(plan, dataset, reg, out_root=tmp_path)
    r = rec.results[0]
    assert r["status"] == "ok", r.get("error")
    ref = npp_quadrature(dataset)
    # the oracle integrates adaptively (scipy quad), the engine on its two-pass grid
    assert math.isclose(r["estimates"]["p_control"]["mean"], ref["pc_mean"], abs_tol=1e-7)
    assert math.isclose(r["estimates"]["p_control"]["sd"], ref["pc_sd"], abs_tol=1e-7)
    assert math.isclose(r["borrowing"]["weight"]["value"], ref["a0_mean"], abs_tol=1e-7)


def test_site_check_refuses_unreachable_cluster_before_running(dataset, plan_factory, tmp_path, monkeypatch):
    from dynborrow.engine import runner as R

    def unreachable(self):
        raise RuntimeError("ssh: Could not resolve hostname rockfish")

    monkeypatch.setenv("DYNBORROW_FORCE_SITE", "rockfish")
    monkeypatch.delenv("DYNBORROW_SKIP_SITE_CHECK", raising=False)
    monkeypatch.setattr(R.RockfishRunner, "check", unreachable)
    plan = plan_factory(dataset, [_cfg("nb", "NO_BORROW", {"engine": "analytic"}, "anchor_no_borrowing")])
    with pytest.raises(ExecutionRefused, match="Rockfish.*not reachable"):
        run_plan(plan, dataset, MethodRegister(), out_root=tmp_path)
    assert not any(tmp_path.iterdir())  # the refused run leaves no run directory behind
    monkeypatch.setattr(R.RockfishRunner, "check", lambda self: {"host": "login03", "project_ok": True, "library_ok": False, "queued_jobs": 0})
    with pytest.raises(ExecutionRefused, match="no R library"):
        run_plan(plan, dataset, MethodRegister(), out_root=tmp_path)
