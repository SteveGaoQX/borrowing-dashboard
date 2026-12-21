"""Cross-method comparison: anchor positions at run level and the per-configuration block from the engines."""
from dynborrow.agent.explain import results_facts
from dynborrow.compare import anchor_positions, comparison_summary
from dynborrow.engine.runner import run_plan
from dynborrow.register import MethodRegister


def _cfg(cid, method, params, role="comparator"):
    return {"config_id": cid, "method_id": method, "role": role, "params": params, "label": cid}


def test_anchor_positions_and_engine_comparison_block(dataset, plan_factory, tmp_path):
    plan = plan_factory(dataset, [_cfg("nb", "NO_BORROW", {"engine": "analytic"}, "anchor_no_borrowing"), _cfg("fp", "FULL_POOL", {"engine": "analytic"}, "anchor_full_pooling"),
                                  _cfg("pp", "PP_FIXED", {"a0": 0.5, "engine": "analytic"}), _cfg("ttp", "TEST_THEN_POOL", {})])   # closed-form ESS below
    rec = run_plan(plan, dataset, MethodRegister(), out_root=tmp_path)
    assert all(r["status"] == "ok" for r in rec.results), [r.get("error") for r in rec.results]
    pos = {p["config_id"]: p for p in rec.comparison}
    assert pos["nb"]["position_p_control"] == 0 and pos["fp"]["position_p_control"] == 1
    assert 0 < pos["pp"]["position_p_control"] < 1
    n_hist = sum(h["n"] for h in dataset["historical"])
    # ELIR ESS of the flat prior is 0, of Beta(1 + a0 Sx, 1 + a0 Sf) it is 2 + a0 N_h: positions 0, (2 + N_h/2)/(2 + N_h), 1
    assert abs(pos["pp"]["ess_position"] - (2 + 0.5 * n_hist) / (2 + n_hist)) < 1e-3
    assert pos["nb"]["ess_position"] == 0 and pos["fp"]["ess_position"] == 1
    assert pos["ttp"]["position_decision_probability"] is None and "frequentist" in pos["ttp"]["note"]
    # pooled or not: the MLE sits next to one anchor's posterior mean (not on it: the anchors carry the Beta(1, 1) prior)
    assert abs(pos["ttp"]["position_p_control"]) < 0.1 or abs(pos["ttp"]["position_p_control"] - 1) < 0.1
    by_id = {r["config_id"]: r for r in rec.results}
    c_fp, c_nb, c_pp = comparison_summary(by_id["fp"]), comparison_summary(by_id["nb"]), comparison_summary(by_id["pp"])
    assert abs(c_fp["borrowed_ess"] - (n_hist + 2)) < 1e-2 and abs(c_nb["borrowed_ess"]) < 1e-3
    assert abs(c_fp["borrowed_fraction"] - 1) < 1e-3 and abs(c_nb["borrowed_fraction"]) < 1e-3 and 0.4 < c_pp["borrowed_fraction"] < 0.6
    assert 0 <= c_fp["prior_predictive_two_sided"] <= 1
    # the explanation facts carry the comparison numbers, so the agent may quote them
    facts = results_facts(plan, rec.results, dataset)
    fp_facts = next(c for c in facts["configurations"] if c["config_id"] == "fp")
    assert fp_facts["borrowing"]["anchor_position"]["position_p_control"] == 1
    assert fp_facts["borrowing"]["comparison"]["prior_ess_elir"] is not None


def test_positions_without_anchors_are_none():
    r = {"config_id": "x", "method_id": "PP_FIXED", "status": "ok", "estimates": {"p_control": {"mean": 0.3, "sd": 0.05}}}
    out = anchor_positions([r])
    assert out[0]["position_p_control"] is None and "anchors" in out[0]["note"]
    assert anchor_positions([dict(r, status="failed")])[0]["note"] == "configuration failed"
