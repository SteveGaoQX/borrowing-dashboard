"""A binary outcome where fewer events are better (death, adverse events) tests the other side of the risk difference.

The binary example plan, and so the comparison plan the dashboards start from, used to ask for risk_difference > 0
whatever the dataset's direction; continuous and survival plans already followed it."""
import copy
import json

import pytest
from scipy import integrate, stats

from dynborrow import EXAMPLES_DIR
from dynborrow.engine.runner import run_plan
from dynborrow.plans import example_plan
from dynborrow.register import MethodRegister
from dynborrow.schemas import check_plan
from dynborrow.screening import comparison_plan

DATASETS = EXAMPLES_DIR / "datasets"


def _load(name: str) -> dict:
    return json.loads((DATASETS / f"{name}.json").read_text())


@pytest.mark.parametrize("direction, expected", [("higher_is_better", "greater"), ("lower_is_better", "less")])
def test_binary_rule_follows_the_outcome_direction(direction, expected):
    ds = _load("synthetic_concordant_v1")
    ds["endpoint"]["direction"] = direction
    for plan in (example_plan(ds, dataset_dir=DATASETS), comparison_plan(ds, MethodRegister(), DATASETS)):
        assert [r["direction"] for r in plan["decision_rules"]] == [expected]


def test_binary_rule_without_a_direction_is_higher_is_better():
    ds = _load("synthetic_concordant_v1")
    ds["endpoint"].pop("direction", None)
    assert example_plan(ds, dataset_dir=DATASETS)["decision_rules"][0]["direction"] == "greater"


def test_lower_is_better_binary_reports_the_probability_of_fewer_events(tmp_path):
    """No borrowing, Beta(1, 1) priors: the engine's P(risk difference < 0) is P(p_t < p_c) computed exactly (no draws),
    and it is 1 - P(risk difference > 0)."""
    reg = MethodRegister()
    probs = {}
    for direction in ("higher_is_better", "lower_is_better"):
        ds = _load("synthetic_concordant_v1")
        ds["endpoint"]["direction"] = direction
        plan = example_plan(ds, status="confirmed", include_sensitivity=False, dataset_dir=DATASETS)
        plan["configurations"] = [c for c in plan["configurations"] if c["method_id"] == "NO_BORROW"]
        for c in plan["configurations"]:
            c["params"] = {**c.get("params", {}), "engine": "analytic"}   # the closed form (default hdbayes: MCMC)
        check_plan(plan)
        rec = run_plan(plan, ds, reg, out_root=tmp_path / direction, dataset_dir=DATASETS)
        (res,) = rec.results
        assert res["status"] == "ok", res.get("error")
        (dec,) = res["decision_probabilities"]
        assert dec["direction"] == ("greater" if direction == "higher_is_better" else "less")
        assert dec["basis"] == "exact" and "mc_se" not in dec
        probs[direction] = dec["posterior_probability"]
    assert probs["higher_is_better"] + probs["lower_is_better"] == pytest.approx(1.0, abs=1e-12)
    ds = _load("synthetic_concordant_v1")
    cur = ds["current"]
    t = stats.beta(1 + cur["treatment"]["x"], 1 + cur["treatment"]["n"] - cur["treatment"]["x"])
    c = stats.beta(1 + cur["control"]["x"], 1 + cur["control"]["n"] - cur["control"]["x"])
    exact = integrate.quad(lambda x: c.pdf(x) * t.cdf(x), 0, 1, epsabs=1e-13, epsrel=1e-12)[0]          # P(p_t < p_c)
    assert probs["lower_is_better"] == pytest.approx(exact, abs=1e-10)
