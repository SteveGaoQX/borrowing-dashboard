"""Independent Gaussian quadrature for the one-interval fixed-precision PH model.

Integrates the three independent prior variables directly, not Stan or its
posterior parameterization. Writes no files; pass an order on the command line.
"""
import json
import sys
from pathlib import Path

import numpy as np
from scipy.special import roots_hermitenorm

CASES = [
    {"name": "agreement", "dh": 10, "eh": 100, "dc": 5, "ec": 50, "dt": 3, "et": 50, "tau": 2},
    {"name": "conflict", "dh": 22, "eh": 100, "dc": 3, "ec": 50, "dt": 3, "et": 50, "tau": 2},
    {"name": "zero_current_events", "dh": 10, "eh": 100, "dc": 0, "ec": 50, "dt": 2, "et": 50, "tau": 2},
    {"name": "near_pooling", "dh": 10, "eh": 100, "dc": 5, "ec": 50, "dt": 3, "et": 50, "tau": 10000},
]


def reference(case, order):
    nodes, weights = roots_hermitenorm(order)
    weights /= np.sqrt(2 * np.pi)
    h = np.log(.1) + .7 * nodes[:, None, None]
    c = h + nodes[None, :, None] / np.sqrt(case["tau"])
    beta = .5 * nodes[None, None, :]
    log_likelihood = (case["dh"] * h - case["eh"] * np.exp(h)
                      + case["dc"] * c - case["ec"] * np.exp(c)
                      + case["dt"] * (c + beta) - case["et"] * np.exp(c + beta))
    weight = (weights[:, None, None] * weights[None, :, None] * weights[None, None, :]
              * np.exp(log_likelihood - np.max(log_likelihood)))
    weight /= weight.sum()
    lc = np.exp(c)
    lt = np.exp(c + beta)
    rmst_c = -np.expm1(-5 * lc) / lc
    rmst_t = -np.expm1(-5 * lt) / lt
    mean = lambda x: float(np.sum(weight * x))  # noqa: E731
    return {"log_hazard": mean(c), "log_hr": mean(beta), "survival_control": mean(np.exp(-5 * lc)),
            "survival_treatment": mean(np.exp(-5 * lt)), "rmst_difference": mean(rmst_t - rmst_c)}


def pooled_reference(case, order):
    """Exact pooling model: one shared log hazard with the same baseline prior."""
    nodes, weights = roots_hermitenorm(order)
    weights /= np.sqrt(2 * np.pi)
    h = np.log(.1) + .7 * nodes[:, None]
    beta = .5 * nodes[None, :]
    lp = ((case["dh"] + case["dc"]) * h - (case["eh"] + case["ec"]) * np.exp(h)
          + case["dt"] * (h + beta) - case["et"] * np.exp(h + beta))
    weight = weights[:, None] * weights[None, :] * np.exp(lp - np.max(lp))
    weight /= weight.sum()
    lc, lt = np.exp(h), np.exp(h + beta)
    mean = lambda x: float(np.sum(weight * x))  # noqa: E731
    return {"log_hazard": mean(h), "log_hr": mean(beta), "survival_control": mean(np.exp(-5 * lc)),
            "survival_treatment": mean(np.exp(-5 * lt)),
            "rmst_difference": mean(-np.expm1(-5 * lt) / lt + np.expm1(-5 * lc) / lc)}


if __name__ == "__main__":
    n = int(sys.argv[1]) if len(sys.argv) > 1 else 100
    values = {c["name"]: reference(c, n) for c in CASES}
    if n == 160:
        root = Path(__file__).resolve().parents[2] / "runs"
        for number, case in zip((6, 7, 8, 10), CASES):
            saved_input = json.loads((root / str(number) / "input.json").read_text())
            expected = json.loads((root / str(number) / "expected.json").read_text())["values"]
            if saved_input != case or any(abs(values[case["name"]][k] - expected[k]) > 1e-10 for k in expected):
                raise SystemExit(f"run {number}: input or numerical reference mismatch")
            if number == 10:
                saved = json.loads((root / str(number) / "expected.json").read_text())["pooled_values"]
                pooled = pooled_reference(case, n)
                if any(abs(pooled[k] - saved[k]) > 1e-10 for k in pooled):
                    raise SystemExit("run 10: pooled reference mismatch")
    print(json.dumps(values, indent=2))
