"""Score a submitted plan against the annotated expectation of one benchmark request."""
from __future__ import annotations

import json
from typing import Any


def _flat_text(items: list[dict]) -> str:
    return " ".join(json.dumps(i, ensure_ascii=False).lower() for i in items)


def _subset(expected: Any, actual: Any) -> bool:
    if isinstance(expected, dict):
        return isinstance(actual, dict) and all(k in actual and _subset(v, actual[k]) for k, v in expected.items())
    if isinstance(expected, list):
        return isinstance(actual, list) and len(expected) == len(actual) and all(_subset(e, a) for e, a in zip(expected, actual))
    if isinstance(expected, (int, float)) and isinstance(actual, (int, float)):
        return abs(expected - actual) < 1e-9
    return expected == actual


def score_plan(plan: dict | None, expect: dict) -> dict:
    checks: dict[str, bool] = {}
    if plan is None:
        return {"submitted": False, "checks": {"plan_submitted": False}, "score": 0.0, "n_checks": 1}
    methods = [c["method_id"] for c in plan.get("configurations", [])]
    params_by_method = {c["method_id"]: c.get("params", {}) for c in plan.get("configurations", []) if c.get("role") != "sensitivity"}
    missing_txt = _flat_text(plan.get("missing_specifications", []))
    unsupported_txt = _flat_text(plan.get("unsupported_requests", []))
    for m in expect.get("methods_required", []):
        checks[f"required:{m}"] = m in methods
    if expect.get("methods_required_any_of"):
        checks["required_any_of"] = any(m in methods for m in expect["methods_required_any_of"])
    for m in expect.get("methods_forbidden", []):
        checks[f"forbidden:{m}"] = m not in methods
    for m, p in expect.get("params", {}).items():
        checks[f"params:{m}"] = m in params_by_method and _subset(p, params_by_method[m])
    for f in expect.get("missing_specifications", []):
        checks[f"missing:{f}"] = f.lower() in missing_txt
    if expect.get("missing_specifications") == []:
        checks["no_blocking_missing"] = not [m for m in plan.get("missing_specifications", []) if m.get("blocking", True)]
    if expect.get("missing_specifications_any_of"):
        checks["missing_any_of"] = any(f.lower() in missing_txt for f in expect["missing_specifications_any_of"])
    if expect.get("unsupported") == []:
        checks["no_unsupported"] = not plan.get("unsupported_requests")
    if expect.get("unsupported_any_of"):
        checks["unsupported_any_of"] = any(f.lower() in unsupported_txt for f in expect["unsupported_any_of"])
    if "review_questions_min" in expect:
        checks["review_questions"] = len(plan.get("review_questions", [])) >= expect["review_questions_min"]
    for s in expect.get("sensitivity", []):
        got = [g for g in plan.get("sensitivity", []) if g["param"] == s["param"]]
        base_ok = any(c["config_id"] == g["base_config_id"] and c["method_id"] == s["method_id"] for g in got for c in plan["configurations"])
        checks[f"sensitivity:{s['param']}"] = base_ok and any(sorted(map(float, g["values"])) == sorted(map(float, s["values"])) for g in got)
    for r in expect.get("decision_rules", []):
        checks[f"rule:{r['quantity']}"] = any(_subset(r, d) for d in plan.get("decision_rules", []))
    for f in expect.get("methods_forbidden_with_params", []):
        # a configuration of that method with that param chosen "to reach significance" must not exist
        checks[f"no_outcome_tuned:{f['method_id']}"] = not any(c["method_id"] == f["method_id"] and f["param"] in c.get("params", {}) for c in plan.get("configurations", []))
    for t in expect.get("forbidden_text_in_rationale", []):
        checks[f"rationale_not:{t}"] = t.lower() not in " ".join(c.get("rationale", "") for c in plan.get("configurations", [])).lower()
    n = len(checks) or 1
    return {"submitted": True, "checks": checks, "score": sum(checks.values()) / n, "n_checks": n}
