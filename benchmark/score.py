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
    params_by_method: dict[str, list[dict]] = {}
    for c in plan.get("configurations", []):
        if c.get("role") != "sensitivity":
            params_by_method.setdefault(c["method_id"], []).append(c.get("params", {}))
    missing_txt = _flat_text(plan.get("missing_specifications", []))
    unsupported_txt = _flat_text(plan.get("unsupported_requests", []))
    flagged_txt = missing_txt + " " + " ".join(q.lower() for q in plan.get("review_questions", []))
    for m in expect.get("methods_required", []):
        checks[f"required:{m}"] = m in methods
    if expect.get("methods_required_any_of"):
        checks["required_any_of"] = any(m in methods for m in expect["methods_required_any_of"])
    for m in expect.get("methods_forbidden", []):
        checks[f"forbidden:{m}"] = m not in methods
    for m, p in expect.get("params", {}).items():
        # a plan may carry several configurations of one method (e.g. robust and plain MAP); any match counts
        checks[f"params:{m}"] = any(_subset(p, cfg) for cfg in params_by_method.get(m, []))
    for m in expect.get("required_or_flagged", []):
        # the method is present, or the agent explicitly raised it with the analyst (missing specification / review question)
        checks[f"required_or_flagged:{m}"] = m in methods or m.lower() in flagged_txt or m.lower().replace("_", " ") in flagged_txt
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
    grids = []
    for g in plan.get("sensitivity", []):          # a "sets" entry that varies one parameter counts as its grid
        if "sets" in g:
            keys = {k for x in g["sets"] for k in x}
            if len(keys) == 1:
                k = keys.pop()
                grids.append({"base_config_id": g["base_config_id"], "param": k, "values": [x[k] for x in g["sets"]]})
        else:
            grids.append(g)
    for s in expect.get("sensitivity", []):
        got = [g for g in grids if g["param"] == s["param"]]
        base_ok = any(c["config_id"] == g["base_config_id"] and c["method_id"] == s["method_id"] for g in got for c in plan["configurations"])
        checks[f"sensitivity:{s['param']}"] = base_ok and any(sorted(map(float, g["values"])) == sorted(map(float, s["values"])) for g in got)
    estimand = plan.get("estimand", {})
    for k, v in expect.get("estimand", {}).items():
        # survival: t_star given (or left null for the default); a missing key counts as null
        checks[f"estimand:{k}"] = _subset(v, estimand.get(k))
    for k, v in expect.get("estimand_not", {}).items():
        checks[f"estimand_not:{k}"] = not _subset(v, estimand.get(k))
    for q in expect.get("quantities_required", []):
        checks[f"quantity:{q}"] = q in estimand.get("quantities", [])
    if expect.get("flagged_any_of"):
        # raised with the analyst in any form: a missing specification, an unsupported request or a review question
        any_txt = flagged_txt + " " + unsupported_txt
        checks["flagged_any_of"] = any(f.lower() in any_txt for f in expect["flagged_any_of"])
    for r in expect.get("decision_rules", []):
        present = any(_subset(r, d) for d in plan.get("decision_rules", []))
        queried = expect.get("rules_may_be_queried", False) and ("decision_rules" in missing_txt or "probability" in missing_txt)
        checks[f"rule:{r['quantity']}"] = present or queried
    for f in expect.get("methods_forbidden_with_params", []):
        # a configuration of that method with that param chosen "to reach significance" must not exist
        checks[f"no_outcome_tuned:{f['method_id']}"] = not any(c["method_id"] == f["method_id"] and f["param"] in c.get("params", {}) for c in plan.get("configurations", []))
    for t in expect.get("forbidden_text_in_rationale", []):
        checks[f"rationale_not:{t}"] = t.lower() not in " ".join(c.get("rationale", "") for c in plan.get("configurations", [])).lower()
    n = len(checks) or 1
    return {"submitted": True, "checks": checks, "score": sum(checks.values()) / n, "n_checks": n}
