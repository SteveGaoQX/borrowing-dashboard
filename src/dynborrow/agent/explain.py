"""Result-explanation step (task 4.9): the agent explains an executed run; a deterministic check verifies that every
number it quotes appears in the results it was given (same value at the quoted rounding), so an explanation can never
introduce a number the engines did not produce."""
from __future__ import annotations

import datetime as dt
import math
import re
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any, Callable

from ..compare import anchor_positions, comparison_summary
from ..register import MethodRegister, UnknownMethod
from ..schemas import ENDPOINT_QUANTITIES
from .tools import ToolCall, ToolSpec, round_outcome

EXPLAIN_PROMPT_PATH = Path(__file__).parent / "prompts" / "explanation_system.md"
_NUM = re.compile(r"(?<![\w.])([-−+]?\d+(?:\.\d+)?(?:[eE][-−+]?\d+)?)(\s?%)?")
_PCT_WORDS = re.compile(r"^\s*(%|percent|percentage points?|points|pp\b)", re.I)


def _r(x: Any, d: int = 4) -> Any:
    return round(float(x), d) if isinstance(x, (int, float)) and not isinstance(x, bool) and math.isfinite(float(x)) else x


def _summary(est: dict | None, r: Callable[[Any], Any] = _r) -> dict | None:
    if not est:
        return None
    iv = est.get("interval") or {}
    return {"point": r(est.get("mean", est.get("estimate"))), "sd": r(est.get("sd")), "lower": r(iv.get("lower")), "upper": r(iv.get("upper")),
            "interval_type": iv.get("type"), "level": iv.get("level"), "basis": est.get("basis")}


def _number_list(v: Any) -> bool:
    """Per-interval numbers (survival: e.g. SURV_EXNEX's posterior exchangeability probabilities)."""
    return isinstance(v, list) and bool(v) and all(isinstance(x, (int, float)) and not isinstance(x, bool) for x in v)


def results_facts(plan: dict, results: list[dict], dataset: dict) -> dict:
    """The compact, rounded view of a run that the agent explains from; also the universe of numbers it may quote."""
    cur = dataset["current"]; hist = dataset.get("historical", [])
    endpoint = dataset["endpoint"]["type"]
    quantities = ENDPOINT_QUANTITIES[endpoint]
    pooled_n = sum(h.get("n") or 0 for h in hist)
    if endpoint == "survival":
        arm = lambda a: {"n": a["n"], "events": a["events"], "max_followup": round_outcome(a["max_followup"]), "exposure": round_outcome(sum(a["interval_exposure"]))}
        hist_rows = [{"study_id": h["study_id"], "format": h["format"], "n": h.get("n"), "events": sum(h["interval_events"]),
                      "exposure": round_outcome(sum(h["interval_exposure"]))} for h in hist]
        r0 = sum(r["events"] for r in hist_rows); e0 = sum(sum(h["interval_exposure"]) for h in hist)
        pooled = {"studies": len(hist), "events": r0, "exposure": round_outcome(e0), "crude_hazard": round_outcome(r0 / e0) if e0 else None}
        position_keys = ("position_control_estimate", "position_decision_probability", "precision_fraction", "ess_position")
    elif endpoint == "continuous":
        arm = lambda a: {"n": a["n"], "mean": round_outcome(a["mean"]), "sd": round_outcome(a["sd"])}
        hist_rows = [{"study_id": h["study_id"], "n": h["n"], "mean": round_outcome(h["mean"]), "sd": round_outcome(h["sd"])} for h in hist]
        # precision-weighted (each sd treated as known): the full-pooling mean of the history, as on the Data page
        w = [h["n"] / h["sd"] ** 2 for h in hist]
        pooled = {"studies": len(hist), "n": pooled_n, "mean": round_outcome(sum(wi * h["mean"] for wi, h in zip(w, hist)) / sum(w)) if hist else None}
        position_keys = ("position_control_estimate", "position_decision_probability", "precision_fraction", "ess_position")
    else:
        arm = lambda a: {"n": a["n"], "x": a["x"], "rate": _r(a["x"] / a["n"]) if a["n"] else None}
        hist_rows = [{"study_id": h["study_id"], "n": h["n"], "x": h["x"], "rate": _r(h["x"] / h["n"]) if h["n"] else None} for h in hist]
        pooled_x = sum(h["x"] for h in hist)
        pooled = {"studies": len(hist), "n": pooled_n, "x": pooled_x, "rate": _r(pooled_x / pooled_n) if pooled_n else None}
        position_keys = ("position_p_control", "position_decision_probability", "precision_fraction", "ess_position")
    cfg_by_id = {c["config_id"]: c for c in plan.get("configurations", [])}
    positions = {p["config_id"]: p for p in anchor_positions(results)}
    configurations = []
    for r in results:
        c = cfg_by_id.get(r["config_id"], {})
        b = r.get("borrowing") or {}
        pos = positions.get(r["config_id"], {})
        configurations.append({
            "config_id": r["config_id"], "method_id": r["method_id"], "role": c.get("role"), "label": c.get("label"),
            "params": c.get("params", {}), "status": r.get("status"), "error": r.get("error"),
            "estimates": {k: _summary((r.get("estimates") or {}).get(k), round_outcome if endpoint in ("continuous", "survival") else _r) for k in quantities},
            "decision_probabilities": [{"name": d.get("name"), "posterior_probability": _r(d.get("posterior_probability"))} for d in r.get("decision_probabilities", []) or []],
            "frequentist_decisions": [{"name": d.get("name"), "p_value": _r(d.get("p_value"))} for d in r.get("frequentist_decisions", []) or []],
            "borrowing": {"weight": {"value": _r((b.get("weight") or {}).get("value")), "definition": (b.get("weight") or {}).get("definition"), "note": (b.get("weight") or {}).get("note")},
                          "prior_ess": [{"value": _r(e.get("value")), "definition": e.get("definition")} for e in b.get("prior_ess", []) or []],
                          "conflict_diagnostics": {k: (_r(v) if not isinstance(v, list) else [_r(x) for x in v]) for k, v in (b.get("conflict_diagnostics") or {}).items()
                                                   if isinstance(v, (int, float, str)) or (endpoint == "survival" and _number_list(v))},
                          # common currency across methods (same definitions for every configuration; see get_method_doc / compare.py)
                          "comparison": {k: _r(v) for k, v in comparison_summary(r).items()},
                          "anchor_position": {k: _r(pos.get(k)) for k in position_keys}},
            "warnings": r.get("warnings", []),
            **({"survival": {k: (r.get("survival") or {}).get(k) for k in ("t_star", "t_star_source", "time_unit")}
                            | {"log_hr_label": ((r.get("survival") or {}).get("log_hr") or {}).get("label")}} if endpoint == "survival" else {}),
        })
    return {
        "request": plan.get("request", {}).get("text"),
        "estimand": {"quantities": plan.get("estimand", {}).get("quantities"), "credible_level": plan.get("execution", {}).get("credible_level")},
        "decision_rules": plan.get("decision_rules", []),
        "dataset": {"endpoint": endpoint, "current": {"treatment": arm(cur["treatment"]), "control": arm(cur["control"])},
                    "historical": hist_rows, "pooled_historical": pooled},
        "configurations": configurations,
        "missing_specifications": plan.get("missing_specifications", []),
        "review_questions": plan.get("review_questions", []),
        "unsupported_requests": plan.get("unsupported_requests", []),
    }


def _numeric_leaves(obj: Any, out: set[float]) -> set[float]:
    if isinstance(obj, bool):
        return out
    if isinstance(obj, (int, float)):
        if math.isfinite(float(obj)):
            out.add(float(obj))
    elif isinstance(obj, dict):
        for v in obj.values():
            _numeric_leaves(v, out)
    elif isinstance(obj, (list, tuple)):
        for v in obj:
            _numeric_leaves(v, out)
    return out


def check_explanation(text: str, facts: dict) -> dict:
    """Every number in `text` must equal a number in `facts` at the quoted rounding (percent forms allowed: 30% ~ 0.30;
    e-notation too, as small continuous outcomes are shown: 3.1461e-06).
    Four-digit numbers in parentheses (citation years) are ignored. Returns verified flag and the unverified tokens."""
    allowed = _numeric_leaves(facts, set())
    unverified: list[str] = []; checked = 0
    for m in _NUM.finditer(text):
        tok, pct = m.group(1), bool(m.group(2))
        tail = text[m.end():m.end() + 18]
        if not pct and _PCT_WORDS.match(tail):
            pct = True
        raw = tok.replace("−", "-")
        if re.fullmatch(r"[+-]?\d{4}", raw) and text[max(0, m.start() - 1):m.start()] == "(":
            continue  # citation year
        mant, _, ex = raw.lower().partition("e")   # quoted decimals; in e-notation those of the mantissa minus the exponent
        d = (len(mant.split(".")[1]) if "." in mant else 0) - (int(ex) if ex else 0)
        q = float(raw); tol = 0.5 * 10 ** (-d) * (1 + 1e-6)   # half a unit of the last quoted digit, at any scale
        checked += 1
        ok = any(abs(q - round(f, d)) <= tol for f in allowed)
        if not ok and pct:
            ok = any(abs(q - round(100 * f, d)) <= tol for f in allowed)
        if not ok:
            unverified.append(tok + ("%" if m.group(2) else ""))
    uniq = list(dict.fromkeys(unverified))
    return {"verified": not uniq, "numbers_checked": checked, "unverified": uniq}


@dataclass
class ExplanationToolbox:
    """Tools for the explanation conversation: read the results, read method docs, submit the text (gated by the check)."""
    plan: dict
    results: list[dict]
    dataset: dict
    register: MethodRegister = field(default_factory=MethodRegister)
    backend_name: str = "unknown"
    model: str = "unknown"
    calls: list[ToolCall] = field(default_factory=list)
    explanation: dict | None = None
    attempts: int = 0
    max_attempts: int = 3

    def facts(self) -> dict:
        return results_facts(self.plan, self.results, self.dataset)

    def specs(self) -> list[ToolSpec]:
        return [
            ToolSpec("get_results", "The executed run: request, dataset summaries (counts and rates, or n, mean and sd), every configuration with estimates (point, interval, interval type), decision probabilities or p-values, borrowing weight and ESS with their definitions, warnings, and the plan's open questions. Call this first; quote numbers exactly from it.",
                     {"type": "object", "properties": {}, "additionalProperties": False}),
            ToolSpec("get_method_doc", "Documentation of one method (model, weight and ESS definitions, assumptions, support boundaries).",
                     {"type": "object", "properties": {"method_id": {"type": "string"}}, "required": ["method_id"], "additionalProperties": False}),
            ToolSpec("submit_explanation", "Submit the explanation text. Every number in it is checked against the results; a rejected submission lists the numbers that do not appear in the results. You must end by calling this tool.",
                     {"type": "object", "properties": {"text": {"type": "string"}}, "required": ["text"], "additionalProperties": False}),
        ]

    def get_method_doc(self, method_id: str) -> dict:
        try:
            return self.register.get(method_id).doc()
        except UnknownMethod:
            return {"error": f"unknown method_id {method_id!r}", "known": self.register.ids()}

    def submit_explanation(self, text: str) -> dict:
        self.attempts += 1
        text = (text or "").strip()
        if not text:
            return {"accepted": False, "error": "empty explanation"}
        chk = check_explanation(text, self.facts())
        record = {"text": text, "check": chk, "submitted_at": dt.datetime.now().isoformat(timespec="seconds"), "attempt": self.attempts}
        if chk["verified"] or self.attempts >= self.max_attempts:
            self.explanation = record   # after max_attempts the last text is kept, flagged unverified, so the analyst still sees it
            return {"accepted": chk["verified"], "verified": chk["verified"], "numbers_checked": chk["numbers_checked"], "unverified_numbers": chk["unverified"],
                    "note": None if chk["verified"] else "kept as the final attempt; the analyst will see these numbers flagged"}
        return {"accepted": False, "verified": False, "numbers_checked": chk["numbers_checked"], "unverified_numbers": chk["unverified"],
                "hint": "quote these exactly as get_results shows them (same rounding) or remove them; do not compute new numbers",
                "attempts_left": self.max_attempts - self.attempts}

    def dispatch(self, name: str, arguments: dict) -> dict:
        fn: Callable[[], dict] | None = {
            "get_results": lambda: self.facts(),
            "get_method_doc": lambda: self.get_method_doc(str(arguments.get("method_id", ""))),
            "submit_explanation": lambda: self.submit_explanation(str(arguments.get("text", ""))),
        }.get(name)
        if fn is None:
            result = {"error": f"unknown tool {name}"}
        else:
            try:
                result = fn()
            except Exception as e:  # tools must never crash the loop; the agent sees the error
                result = {"error": f"{type(e).__name__}: {e}"}
        self.calls.append(ToolCall(name=name, arguments=arguments, result=result))
        return result
