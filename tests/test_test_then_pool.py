"""TEST_THEN_POOL through the Python gates: schema-valid frequentist result, pooled/unpooled arithmetic."""
import math

from dynborrow.engine.runner import run_plan
from dynborrow.register import MethodRegister
from dynborrow.schemas import validate


def _cfg(cid, params):
    return {"config_id": cid, "method_id": "TEST_THEN_POOL", "role": "comparator", "params": params, "label": cid}


def test_test_then_pool_end_to_end(dataset, plan_factory, tmp_path):
    reg = MethodRegister()
    assert reg.get("TEST_THEN_POOL").status == "ready"
    plan = plan_factory(dataset, [_cfg("ttp", {"alpha_test": 0.05}), _cfg("ttp_never", {"alpha_test": 1.0}), _cfg("ttp_fisher", {"test": "fisher"})])
    rec = run_plan(plan, dataset, reg, out_root=tmp_path)
    by = {r["config_id"]: r for r in rec.results}
    for r in rec.results:
        assert r["status"] == "ok", r.get("error")
        validate(r, "result")
        assert r["decision_probabilities"] == [] and r["frequentist_decisions"][0]["name"] == "superiority"
        assert r["estimates"]["risk_difference"]["interval"]["type"] == "newcombe_hybrid_score_confidence"
    xc, nc = dataset["current"]["control"]["x"], dataset["current"]["control"]["n"]
    xh = sum(h["x"] for h in dataset["historical"]); nh = sum(h["n"] for h in dataset["historical"])
    never = by["ttp_never"]
    assert never["borrowing"]["weight"]["value"] == 0 and math.isclose(never["estimates"]["p_control"]["estimate"], xc / nc)
    pooled = by["ttp"]
    expected = (xc + xh) / (nc + nh) if pooled["borrowing"]["weight"]["value"] == 1 else xc / nc
    assert math.isclose(pooled["estimates"]["p_control"]["estimate"], expected)
    assert pooled["borrowing"]["weight"]["definition"] == "pooling_indicator"
    assert pooled["borrowing"]["prior_ess"][0]["definition"] == "historical_n_pooled"
