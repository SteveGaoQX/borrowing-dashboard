"""Result-explanation step (task 4.9): the agent explains an executed run and never types a number. It writes a
reference `{{path}}` to a number of the results and the program fills in the value, at a fixed rounding, together with
the definition of a weight or an ESS and the type of an interval. A number that is not in the results (a difference, a
ratio, a percent change) comes from the `calculate` tool: the program computes it and prints it with its formula. A
submission is rejected when it contains a typed number, an unknown reference, or a number of one configuration in a
sentence that names only another configuration."""
from __future__ import annotations

import datetime as dt
import difflib
import math
import re
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any, Callable

from ..compare import anchor_positions, comparison_summary
from ..engine.runner import expand_configurations
from ..register import MethodRegister, UnknownMethod
from ..schemas import ENDPOINT_QUANTITIES
from .tools import ToolCall, ToolSpec, round_outcome

EXPLAIN_PROMPT_PATH = Path(__file__).parent / "prompts" / "explanation_system.md"
EXPLAIN_PROMPT_VERSION = "explanation-v0.4"  # 0.4: each configuration's own log HR label (marginal / conditional), mixed runs said to differ
_NUM = re.compile(r"(?<![\w.])([-−+]?\d+(?:\.\d+)?(?:[eE][-−+]?\d+)?)(\s?%)?")
_REF = re.compile(r"\{\{\s*([^{}]+?)\s*\}\}")
_SENTENCE_END = re.compile(r"(?<=[.!?。！？])\s+|\n+")
DERIVED_NOTE = "derived from engine results"


def _r(x: Any, d: int = 4) -> Any:
    return round(float(x), d) if isinstance(x, (int, float)) and not isinstance(x, bool) and math.isfinite(float(x)) else x


def _summary(est: dict | None, r: Callable[[Any], Any] = _r) -> dict | None:
    if not est:
        return None
    iv = est.get("interval") or {}
    return {"point": r(est.get("mean", est.get("estimate"))), "sd": r(est.get("sd")), "lower": r(iv.get("lower")), "upper": r(iv.get("upper")),
            "interval_type": iv.get("type"), "level": iv.get("level"), "basis": est.get("basis")}


def _is_num(x: Any) -> bool:
    return isinstance(x, (int, float)) and not isinstance(x, bool)


def _number_list(v: Any) -> bool:
    """Per-interval numbers (survival: e.g. SURV_EXNEX's posterior exchangeability probabilities). An entry may be missing
    (None, or "NA" as R writes it: an interval where the quantity is not reported) as long as one is a number."""
    return isinstance(v, list) and any(_is_num(x) for x in v) and all(_is_num(x) or x is None or x == "NA" for x in v)


def _intercept_prior(cd: dict, endpoint: str) -> dict:
    """The normal prior on the MAP intercept that a continuous RMAP fit used (RMAP 1.6), lifted out of its nested
    record: its centre can be the patient-weighted mean of all historical patients, which differs from the
    precision-weighted pooled mean of the dataset block when the historical sds differ."""
    bp = cd.get("beta_prior")
    if endpoint != "continuous" or not isinstance(bp, dict):
        return {}
    num = lambda x: isinstance(x, (int, float)) and not isinstance(x, bool) and math.isfinite(float(x))
    out = {}
    if num(bp.get("sd")):
        out["intercept_prior_sd"] = round_outcome(bp["sd"])
    if num(bp.get("mean")):
        # rounded like the other outcome facts, but never coarser than the prior's own sd needs (_outcome_decimals)
        m, d = float(bp["mean"]), _outcome_decimals(abs(float(bp["mean"])), bp.get("sd") if num(bp.get("sd")) and bp["sd"] > 0 else None)
        r = round_outcome(m)
        out["intercept_prior_mean"] = round(m, d + 1) if d is not None and abs(r - m) > 10 ** -(d + 1) else r
    centre = {"historical_mean": "the patient-weighted mean of all historical patients", "number": "set by the analyst"}.get(bp.get("mean_source"))
    if centre:
        out["intercept_prior_centre"] = centre
    return out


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
    # the plan's configurations with its sensitivity grids materialised, so a grid value's result is described with the
    # role, label and parameters it ran with (before 2026-11-18 a grid result had none of them)
    try:
        described = expand_configurations(plan) if plan.get("configurations") else []
    except (KeyError, TypeError):          # a grid whose base is missing: describe what the plan lists
        described = plan.get("configurations", [])
    cfg_by_id = {c["config_id"]: c for c in described}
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
                          "conflict_diagnostics": {k: (_r(v) if not isinstance(v, list) else [None if x == "NA" else _r(x) for x in v]) for k, v in (b.get("conflict_diagnostics") or {}).items()
                                                   if isinstance(v, (int, float, str)) or (endpoint == "survival" and _number_list(v))}
                                                  | _intercept_prior(b.get("conflict_diagnostics") or {}, endpoint),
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


# ---------------------------------------------------------------------------------------------------------------------
# Quotable numbers: every number of the facts has a reference (its path in the facts), a fixed format and, for a weight
# or an ESS, the definition that is printed with it.

WEIGHT_LABELS = {
    "eb_marginal_mle_delta": "empirical-Bayes fitted historical likelihood exponent",
    "a0_fixed": "fixed power-prior weight a0",
    "a0_posterior_mean": "posterior mean of the power-prior weight a0",
    "eb_marginal_mle_exposure_fraction": "exposure-weighted mean of the empirical-Bayes fitted historical discounts",
    "commensurate_tau_posterior_median": "posterior median of the commensurability precision tau, not a weight between zero and one",
    "discount_alpha": "discount-function weight alpha",
    "elastic_g": "elastic step weight g (1 = the whole external posterior used as the control prior, 0 = not used)",
    "exnex_prior_ex_probability": "prior exchangeability probability, mean over the intervals",
    "external_weight_fixed": "fixed weight of each external control in the outcome model",
    "pooling_indicator": "pooling indicator, one when the history was pooled",
    "ps_borrow_total": "realised total borrowing in external controls' worth of information, not a power-prior a0",
    "eb_rmap_informative_weight": "weight of the MAP component after the vague weight was chosen from the current control data",
    "leap_exchangeability_posterior_mean": "posterior mean probability that a historical patient is exchangeable with the current trial",
    "rmap_posterior_informative_weight": "posterior weight of the informative MAP component",
    "rmap_prespecified_informative_weight": "prespecified weight of the informative MAP component",
    "sam_data_dependent_weight": "SAM data-dependent weight",
    "selected_external_count": "number of external controls srEC kept, not a weight between zero and one",
    "tan_two_step_weight": "Tan two-step weight of every external control in the Cox fit, exp(-c |log HR of external vs trial controls|)",
    "cwpp_mean_case_weight": "mean case weight of the external controls in the CWPP fit (survival: one row per patient and interval)",
}
ESS_LABELS = {   # the whole wording printed in brackets after the number
    "a0_weighted_external_n": "external controls counted at their study's a0",
    "beta_a_plus_b": "Beta a + b definition",
    "elir": "ELIR definition",
    "elir_events": "ELIR definition, in events",
    "gamma_shape_events": "sum of the Gamma shapes, in events",
    "historical_n_pooled": "pooled historical sample size",
    "moment": "moment-based definition",
    "morita": "Morita definition",
    "normal_precision_sigma_ref": "prior precision in units of sigma_ref",
}
INTERVAL_LABELS = {
    "equal_tailed_credible": "equal-tailed credible interval",
    "wald_confidence": "Wald confidence interval",
    "wilson_score": "Wilson score confidence interval",
    "newcombe_hybrid_score": "Newcombe hybrid score confidence interval",
}
# the common-currency block (compare.py): the same definition for every configuration, so comparable across methods
_COMPARISON_TAGS = {
    "prior_ess_elir": ("ELIR definition, effective control prior", "ess:common"),
    "borrowed_ess": ("ELIR definition", "ess:common"),
    "borrowed_fraction": ("on the ELIR ESS scale", "fraction:common"),
    "posterior_ene": ("effective number of events", "ene:common"),
    "reference_posterior_ene": ("effective number of events", "ene:common"),
    "borrowed_events": ("effective number of events", "ene:common"),
}
_COUNT_KEYS = {"n", "x", "events", "studies", "n_mixture_components_map"}
_ESS_KEYS = {"prior_ess_elir", "borrowed_ess", "posterior_ene", "reference_posterior_ene", "borrowed_events"}
_P_KEYS = {"rate", "posterior_probability", "p_value", "prior_predictive_two_sided", "prior_predictive_lower", "prior_predictive_upper",
           "posterior_ex_probability"}
_FIX3_KEYS = {"borrowed_fraction", "precision_fraction", "ess_position", "position_p_control", "position_control_estimate",
              "position_decision_probability"}
_LIST_KEYS = ("config_id", "study_id", "definition", "name", "field")
CALC_OPS = {"difference": "a − b", "ratio": "a / b", "percent_change": "100 × (a − b) / b"}


@dataclass
class Quotable:
    """One thing the agent may reference: a number of the facts, a whole interval, or a number the program derived."""
    ref: str
    text: str                         # what the reference turns into
    value: float | None = None        # None for a whole interval
    kind: str = "plain"
    family: str | None = None         # a weight or an ESS: its definition; numbers of two families are not comparable
    configs: frozenset = frozenset()  # the configuration(s) the number belongs to
    formula: str | None = None        # a derived number: how it was computed


def _unsigned_zero(s: str) -> str:
    return s[1:] if s.startswith("-") and not any(ch in "123456789" for ch in s.split("e")[0]) else s


def _sig(x: float, sig: int = 4) -> str:
    """`sig` significant digits; whole numbers above that size keep all their digits; e-notation below 1e-4."""
    if x == 0:
        return "0"
    a = abs(x)
    if a < 1e-4:
        return f"{x:.{sig - 1}e}"
    return _unsigned_zero(f"{x:.{max(sig - 1 - math.floor(math.log10(a)), 0)}f}")


def _plain(x: float) -> str:
    s = _sig(x)
    return s.rstrip("0").rstrip(".") if "." in s and "e" not in s else s


def _raw(x: float) -> str:
    """An operand of a formula, exactly as it was used; a negative one in brackets."""
    s = f"{x:.10g}"
    return f"({s})" if x < 0 else s


def format_number(x: float, kind: str) -> str:
    """The fixed rounding of each kind of number; the agent cannot change it."""
    x = float(x)
    if kind == "count":
        return str(int(x)) if x.is_integer() else _plain(x)
    if kind == "ess":   # whole patients or events; one decimal below ten; a vague prior's 0.0001 is not printed as zero
        if 0 < x < 0.05:
            return "<0.1"
        return "0" if x == 0 else (f"{x:.0f}" if abs(x) >= 9.95 else _unsigned_zero(f"{x:.1f}"))
    if kind == "p":     # a probability or a rate between zero and one
        return "<0.001" if 0 < x < 0.0005 else (">0.999" if 0.9995 <= x < 1 else f"{x:.3f}")
    if kind.startswith("fix"):   # a fixed number of decimals: fix3 for a binary endpoint, per quantity on an outcome scale
        return _unsigned_zero(f"{x:.{int(kind[3:])}f}")
    if kind == "weight":
        return _unsigned_zero(f"{x:.3f}") if abs(x) <= 1 else _plain(x)
    if kind == "level":
        return f"{100 * x:g}%"
    if kind == "outcome":
        return _sig(x)
    return _plain(x)


def _outcome_decimals(top: float, spread: float | None) -> int | None:
    """Decimals for a quantity on an outcome scale: four significant digits of its largest value, and at least two
    significant digits of its smallest sd or interval width, so that a large mean with a narrow interval is not printed
    as "1000 to 1000". None below 1e-4, where e-notation is used."""
    if not top or top < 1e-4:
        return None
    d = max(3 - math.floor(math.log10(top)), 0)
    if spread and spread > 0 and math.isfinite(spread):
        d = max(d, 1 - math.floor(math.log10(spread)))
    return min(d, 12)


def _kind(path: tuple, endpoint: str) -> str:
    key = path[-1]; near = set(path[-2:])
    if "params" in path or path[0] in ("decision_rules", "missing_specifications", "review_questions", "unsupported_requests"):
        return "plain"
    if key in ("level", "credible_level"):
        return "level"
    if "estimates" in path and key in ("point", "sd", "lower", "upper"):
        return "fix3" if endpoint == "binary" else "outcome"
    if key in ("intercept_prior_mean", "intercept_prior_sd"):     # outcome units (continuous RMAP)
        return "outcome"
    if key in _COUNT_KEYS:
        return "count"
    if key in _ESS_KEYS or (len(path) > 3 and path[3] == "prior_ess"):
        return "ess"
    if near & _P_KEYS:
        return "p"
    if key in _FIX3_KEYS:
        return "fix3"
    if "weight" in key or (len(path) > 1 and path[-2] == "weight" and key == "value"):
        return "weight"
    if path[0] == "dataset" and endpoint != "binary":
        return "outcome"
    return "plain"


def _leaves(obj: Any, path: list, out: list) -> None:
    """Every finite number of `obj` with its path; a list item is addressed by its id, definition or name, else by position."""
    if isinstance(obj, bool) or obj is None:
        return
    if isinstance(obj, (int, float)):
        if math.isfinite(float(obj)):
            out.append((tuple(path), obj))
    elif isinstance(obj, dict):
        for k, v in obj.items():
            _leaves(v, path + [str(k)], out)
    elif isinstance(obj, (list, tuple)):
        seen: dict[str, int] = {}
        for i, v in enumerate(obj, 1):
            key = next((str(v[k]) for k in _LIST_KEYS if isinstance(v, dict) and v.get(k) not in (None, "")), str(i))
            seen[key] = seen.get(key, 0) + 1
            _leaves(v, path + [key if seen[key] == 1 else f"{key}#{seen[key]}"], out)


def _tag(path: tuple, cfg: dict, endpoint: str) -> tuple[str | None, str | None]:
    """The definition printed with a weight or an ESS, and its family."""
    if len(path) < 4 or path[2] != "borrowing":
        return None, None
    b = cfg.get("borrowing") or {}; block, key = path[3], path[-1]
    if block == "weight" and key == "value":
        d = (b.get("weight") or {}).get("definition")
        return (None, None) if d in (None, "", "none") else (WEIGHT_LABELS.get(d, str(d).replace("_", " ")), f"weight:{d}")
    if block == "prior_ess" and key == "value":
        d = path[4].split("#")[0]
        return ESS_LABELS.get(d, d.replace("_", " ") + " definition"), f"ess:{d}"
    if block == "comparison" and key in _COMPARISON_TAGS:
        label, family = _COMPARISON_TAGS[key]
        if endpoint == "survival" and key in ("prior_ess_elir", "borrowed_ess"):
            label = label.replace("ELIR definition", "ELIR definition, in events")
        return label, family
    if block == "conflict_diagnostics" and "weight" in key:
        d = (b.get("conflict_diagnostics") or {}).get(f"{key}_definition")
        return WEIGHT_LABELS.get(d, key.replace("_", " ")), f"weight:{d or key}"
    return None, None


def quotables(facts: dict) -> dict[str, Quotable]:
    """Every reference the agent may write for this run, with the text it turns into."""
    endpoint = facts["dataset"]["endpoint"]
    cfgs = {c["config_id"]: c for c in facts.get("configurations", [])}
    leaves: list = []
    _leaves({k: v for k, v in facts.items() if k != "how_to_quote"}, [], leaves)
    # an outcome scale: one number of decimals per quantity, so that a point estimate, its sd and the two ends of its
    # interval, in every configuration, are printed alike (see _outcome_decimals)
    decimals: dict[str, int] = {}
    if endpoint != "binary":
        tops: dict[str, float] = {}; spreads: dict[str, float] = {}
        for c in cfgs.values():
            for name, est in (c.get("estimates") or {}).items():
                num = {k: float(est[k]) for k in ("point", "sd", "lower", "upper") if isinstance((est or {}).get(k), (int, float)) and not isinstance(est[k], bool)}
                tops[name] = max([tops.get(name, 0.0)] + [abs(num[k]) for k in ("point", "lower", "upper") if k in num])
                widths = [x for x in (num.get("sd"), num["upper"] - num["lower"] if "upper" in num and "lower" in num else None) if x and x > 0]
                if widths:
                    spreads[name] = min(widths + ([spreads[name]] if name in spreads else []))
        decimals = {name: d for name in tops if (d := _outcome_decimals(tops[name], spreads.get(name))) is not None}
    means = facts["dataset"] if endpoint == "continuous" else {}
    arm_sds = [a["sd"] for a in list((means.get("current") or {}).values()) + list(means.get("historical") or [])
               if isinstance(a, dict) and isinstance(a.get("sd"), (int, float)) and a["sd"] > 0]
    out: dict[str, Quotable] = {}
    for path, v in leaves:
        cfg = cfgs.get(path[1]) if path[0] == "configurations" and len(path) > 1 else None
        kind = _kind(path, endpoint)
        if kind == "outcome" and cfg and len(path) > 4 and path[2] == "estimates" and path[3] in decimals:
            kind = f"fix{decimals[path[3]]}"
        elif kind == "outcome" and path[0] == "dataset" and path[-1] == "mean":   # an arm's mean keeps the digits its sd needs
            arm = means
            for key in path[1:-1]:
                arm = next((h for h in arm if str(h.get("study_id")) == key), {}) if isinstance(arm, list) else (arm or {}).get(key, {})
            sd = arm.get("sd") if isinstance(arm, dict) else None   # the pooled mean has no sd of its own: the smallest arm sd
            d = _outcome_decimals(abs(float(v)), sd if isinstance(sd, (int, float)) and sd > 0 else min(arm_sds, default=None))
            kind = f"fix{d}" if d is not None else kind
        elif kind == "outcome" and cfg and path[-1] == "intercept_prior_mean":   # the digits its own sd needs
            sd = ((cfg.get("borrowing") or {}).get("conflict_diagnostics") or {}).get("intercept_prior_sd")
            d = _outcome_decimals(abs(float(v)), sd if isinstance(sd, (int, float)) and sd > 0 else None)
            kind = f"fix{d}" if d is not None else kind
        tag, family = _tag(path, cfg, endpoint) if cfg else (None, None)
        text = format_number(v, kind) + (f" ({tag})" if tag else "")
        ref = "/".join(path)
        out[ref] = Quotable(ref, text, float(v), kind, family, frozenset([path[1]]) if cfg else frozenset())
    for cid, c in cfgs.items():   # whole intervals and their widths
        for q, est in (c.get("estimates") or {}).items():
            lo, hi = (est or {}).get("lower"), (est or {}).get("upper")
            if lo is None or hi is None:
                continue
            base = f"configurations/{cid}/estimates/{q}"; kind = out[f"{base}/lower"].kind; who = frozenset([cid])
            itype = est.get("interval_type") or "interval"
            label = INTERVAL_LABELS.get(itype, itype.replace("_", " ") + ("" if "interval" in itype else " interval"))
            level = f"{format_number(est['level'], 'level')} " if est.get("level") is not None else ""
            out[f"{base}/interval"] = Quotable(f"{base}/interval", f"{level}{label} {format_number(lo, kind)} to {format_number(hi, kind)}",
                                               None, "interval", None, who)
            formula = f"{_raw(hi)} − {_raw(lo)}"
            out[f"{base}/interval_width"] = Quotable(f"{base}/interval_width", f"{format_number(hi - lo, kind)} ({DERIVED_NOTE}: {formula})",
                                                     float(hi - lo), kind, None, who, formula)
    return out


def _names(token: str, prose: str) -> bool:
    return bool(re.search(r"(?<![\w.-])" + re.escape(token) + r"(?![\w-])(?!\.\w)", prose))


def _named_configs(prose: str, configs: list[tuple[str, str]]) -> set[str]:
    """The configurations a piece of prose names: by method_id, or by a config_id that cannot be an ordinary word."""
    out = set()
    for cid, mid in configs:
        if (mid and _names(mid, prose)) or (re.search(r"[\d_.-]", cid) and _names(cid, prose)):
            out.add(cid)
    return out


def render_explanation(template: str, quotable: dict[str, Quotable], configs: list[tuple[str, str]], identifiers: tuple = ()) -> dict:
    """Fill the references of `template`. Problems: a typed number, an unknown or malformed reference, a number of one
    configuration in a sentence that names only other configurations. Not numbers: four-digit numbers in parentheses
    (citation years), and the digits inside a configuration id or one of `identifiers` (study ids) written out in full."""
    problems: list[dict] = []; used: list[str] = []
    method_of = dict(configs)

    def fill(m: re.Match) -> str:
        ref = m.group(1); q = quotable.get(ref)
        if q is None:
            close = difflib.get_close_matches(ref, list(quotable), n=3, cutoff=0.6)
            problems.append({"kind": "unknown_reference", "token": "{{" + ref + "}}",
                             "detail": f"no such reference {ref!r}" + (f"; closest: {', '.join(close)}" if close else "")})
            return m.group(0)
        used.append(ref)
        return q.text

    text = _REF.sub(fill, template)
    bare = _REF.sub(" § ", template)
    for name in sorted({str(i) for i in [c for c, _ in configs] + list(identifiers) if re.search(r"[^\d\s.,+-]", str(i))}, key=len, reverse=True):
        bare = re.sub(r"(?<![\w.-])" + re.escape(name) + r"(?![\w-])(?!\.\w)", " § ", bare)   # an id such as pp-0.5 is a name
    for m in _NUM.finditer(bare):
        raw = m.group(1).replace("−", "-")
        if re.fullmatch(r"[+-]?\d{4}", raw) and bare[max(0, m.start() - 1):m.start()] == "(":
            continue  # citation year
        problems.append({"kind": "typed_number", "token": m.group(1) + ("%" if m.group(2) else ""),
                         "detail": f"the number {m.group(1)} was typed; write its reference, or get it from calculate"})
    for m in re.finditer(r"\{[^{}]*\}|[{}]", bare):   # a reference written with single braces, or a brace left open
        problems.append({"kind": "malformed_reference", "token": m.group(0)[:60],
                         "detail": "a reference is written with two braces on each side: {{path}}"})
    for sentence in _SENTENCE_END.split(template):
        named = _named_configs(_REF.sub(" § ", sentence), configs)
        if not named:
            continue
        for ref in _REF.findall(sentence):
            q = quotable.get(ref)
            if q is None or not q.configs:
                continue
            own = sorted(q.configs)
            wrong = not (q.configs & named) if q.formula and len(q.configs) > 1 else not (q.configs <= named)
            if wrong:
                said = ", ".join(sorted({method_of.get(c, c) for c in named}))
                problems.append({"kind": "other_configuration", "token": f"{{{{{ref}}}}} next to {said}",
                                 "detail": f"{ref} is a number of {', '.join(f'{c} ({method_of.get(c)})' for c in own)}, but its sentence names only {said}; "
                                           "name its own method_id in that sentence, or move the number"})
    derived = [{"ref": r, "text": quotable[r].text, "formula": quotable[r].formula} for r in dict.fromkeys(used) if quotable[r].formula]
    return {"verified": not problems, "numbers_checked": len(used), "unverified": list(dict.fromkeys(p["token"] for p in problems)),
            "problems": problems, "derived": derived, "text": text}


@dataclass
class ExplanationToolbox:
    """Tools for the explanation conversation: read the results, read method docs, derive a number, submit the text."""
    plan: dict
    results: list[dict]
    dataset: dict
    register: MethodRegister = field(default_factory=MethodRegister)
    backend_name: str = "unknown"
    model: str = "unknown"
    calls: list[ToolCall] = field(default_factory=list)
    explanation: dict | None = None
    attempts: int = 0
    max_attempts: int = 4
    max_calculations: int = 40
    _facts: dict | None = field(default=None, repr=False)
    _base: dict | None = field(default=None, repr=False)
    _calcs: dict = field(default_factory=dict, repr=False)

    def facts(self) -> dict:
        if self._facts is None:
            self._facts = results_facts(self.plan, self.results, self.dataset)
        return self._facts

    def quotable(self) -> dict[str, Quotable]:
        if self._base is None:
            self._base = quotables(self.facts())
        return {**self._base, **self._calcs}

    def _configs(self) -> list[tuple[str, str]]:
        return [(c["config_id"], c.get("method_id")) for c in self.facts().get("configurations", [])]

    def specs(self) -> list[ToolSpec]:
        ref = {"type": "string", "description": "a reference: the path of a number in get_results, or calc/<n> from an earlier calculate"}
        return [
            ToolSpec("get_results", "The executed run: request, dataset summaries (counts and rates, or n, mean and sd), every configuration with estimates (point, interval, interval type), decision probabilities or p-values, borrowing weight and ESS with their definitions, warnings, and the plan's open questions. `how_to_quote` shows how to reference a number. Call this first.",
                     {"type": "object", "properties": {}, "additionalProperties": False}),
            ToolSpec("get_method_doc", "Documentation of one method (model, weight and ESS definitions, assumptions, support boundaries).",
                     {"type": "object", "properties": {"method_id": {"type": "string"}}, "required": ["method_id"], "additionalProperties": False}),
            ToolSpec("calculate", "Derive a number that is not in the results from two numbers that are: difference (a − b), ratio (a / b) or percent_change (100 × (a − b) / b). The program computes it and returns a reference calc/<n>; in the text it is printed with its formula. Refused for two weights or two ESS values with different definitions.",
                     {"type": "object", "properties": {"op": {"type": "string", "enum": list(CALC_OPS)}, "a": ref, "b": ref},
                      "required": ["op", "a", "b"], "additionalProperties": False}),
            ToolSpec("submit_explanation", "Submit the explanation text, with {{reference}} wherever a number belongs. The program fills in every number; a submission with a typed number, an unknown reference, or a number in a sentence about another configuration is rejected with the list of problems. You must end by calling this tool.",
                     {"type": "object", "properties": {"text": {"type": "string"}}, "required": ["text"], "additionalProperties": False}),
        ]

    def get_results(self) -> dict:
        q = self.quotable()
        ok = [c for c in self.facts().get("configurations", []) if c.get("status") == "ok"]
        cfg = next((c for c in ok if ((c.get("borrowing") or {}).get("weight") or {}).get("definition") not in (None, "", "none")), ok[0] if ok else None)
        examples: dict[str, str] = {}
        if cfg:
            base = f"configurations/{cfg['config_id']}"
            quantity = next((k for k, e in (cfg.get("estimates") or {}).items() if e and e.get("point") is not None), None)
            wanted = [f"{base}/estimates/{quantity}/point", f"{base}/estimates/{quantity}/interval", f"{base}/estimates/{quantity}/interval_width",
                      f"{base}/borrowing/weight/value"]
            wanted += [r for r in q if r.startswith(f"{base}/borrowing/prior_ess/")][:1] + [f"{base}/borrowing/comparison/prior_ess_elir"]
            wanted += [r for r in q if r.startswith(f"{base}/borrowing/anchor_position/")][:1]
            wanted += [r for r in q if r.startswith(f"{base}/decision_probabilities/") or r.startswith(f"{base}/frequentist_decisions/")][:1]
            wanted += [r for r in q if r.startswith(f"{base}/params/")][:1]
            examples.update({r: q[r].text for r in wanted if r in q})
        examples.update({r: q[r].text for r in [next((r for r in q if r.startswith("dataset/current/")), ""), "estimand/credible_level"] if r in q})
        how = {"write": "{{path}} wherever a number belongs; never type a digit yourself",
               "path": "the keys from the top of this object down to the number, joined by '/'. A list item is addressed by its config_id, "
                       "study_id, definition or name; an item without one by its position (1, 2, ...)",
               "also": "<...>/estimates/<quantity>/interval prints the whole interval with its level and type; <...>/interval_width prints its width. "
                       "weight, prior_ess, comparison, anchor_position and conflict_diagnostics are inside a configuration's borrowing block",
               "examples": examples,
               "not_in_the_results": "a difference, a ratio or a percent change: call calculate and write the reference it returns"}
        return {**self.facts(), "how_to_quote": how}

    def get_method_doc(self, method_id: str) -> dict:
        try:
            return self.register.get(method_id).doc()
        except UnknownMethod:
            return {"error": f"unknown method_id {method_id!r}", "known": self.register.ids()}

    def calculate(self, op: str, a: str, b: str) -> dict:
        q = self.quotable()
        if op not in CALC_OPS:
            return {"error": f"unknown op {op!r}", "known": CALC_OPS}
        if len(self._calcs) >= self.max_calculations:
            return {"error": f"at most {self.max_calculations} derived numbers per explanation"}
        for name, ref in (("a", a), ("b", b)):
            if ref not in q:
                close = difflib.get_close_matches(ref, list(q), n=3, cutoff=0.6)
                return {"error": f"{name}: no such reference {ref!r}", "closest": close}
            if q[ref].value is None:
                return {"error": f"{name}: {ref} is a whole interval, not one number; use its lower, upper or interval_width"}
        qa, qb = q[a], q[b]
        if qa.family and qb.family and qa.family != qb.family:
            return {"error": "not comparable: the two numbers have different definitions", "a": qa.text, "b": qb.text,
                    "hint": "compare methods on the comparison block (same definition for every configuration), or describe the two numbers separately"}
        if op != "difference" and qb.value == 0:
            return {"error": f"b is zero, so {op} is undefined"}
        if op == "difference":
            value = qa.value - qb.value; formula = f"{_raw(qa.value)} − {_raw(qb.value)}"
            kind = qa.kind if qa.kind == qb.kind else ("fix3" if {qa.kind, qb.kind} <= {"p", "fix3", "weight"} else "plain")
            kind = "fix3" if kind in ("p", "weight") else kind
            shown = format_number(value, kind)
        elif op == "ratio":
            value = qa.value / qb.value; formula = f"{_raw(qa.value)} / {_raw(qb.value)}"; shown = _plain(value); kind = "plain"
        else:
            value = 100 * (qa.value - qb.value) / qb.value; formula = f"100 × ({_raw(qa.value)} − {_raw(qb.value)}) / {_raw(qb.value)}"
            shown = _unsigned_zero(f"{value:.1f}") + "%"; kind = "plain"
        ref = f"calc/{len(self._calcs) + 1}"
        family = qa.family if op == "difference" and qa.family == qb.family else None
        self._calcs[ref] = Quotable(ref, f"{shown} ({DERIVED_NOTE}: {formula})", float(value), kind, family, qa.configs | qb.configs, formula)
        return {"ref": ref, "write": "{{" + ref + "}}", "prints_as": self._calcs[ref].text, "op": CALC_OPS[op], "a": a, "b": b}

    def submit_explanation(self, text: str) -> dict:
        self.attempts += 1
        template = (text or "").strip()
        if not template:
            return {"accepted": False, "error": "empty explanation"}
        studies = tuple(h.get("study_id") for h in self.facts()["dataset"].get("historical", []) if h.get("study_id"))
        chk = render_explanation(template, self.quotable(), self._configs(), studies)
        rendered = chk.pop("text")
        record = {"text": rendered, "template": template, "check": chk, "submitted_at": dt.datetime.now().isoformat(timespec="seconds"), "attempt": self.attempts}
        if chk["verified"] or self.attempts >= self.max_attempts:
            self.explanation = record   # after max_attempts the last text is kept, flagged unverified, so the analyst still sees it
            return {"accepted": chk["verified"], "verified": chk["verified"], "numbers_filled_in": chk["numbers_checked"], "problems": chk["problems"],
                    "printed_text": rendered if chk["verified"] else None,
                    "note": None if chk["verified"] else "kept as the final attempt; the analyst will see it flagged as unverified"}
        return {"accepted": False, "verified": False, "problems": chk["problems"],
                "hint": "write {{path}} for every number (paths as in get_results, see how_to_quote); get a number that is not in the results from calculate; "
                        "keep each number in a sentence that names its own method_id",
                "attempts_left": self.max_attempts - self.attempts}

    def dispatch(self, name: str, arguments: dict) -> dict:
        fn: Callable[[], dict] | None = {
            "get_results": lambda: self.get_results(),
            "get_method_doc": lambda: self.get_method_doc(str(arguments.get("method_id", ""))),
            "calculate": lambda: self.calculate(str(arguments.get("op", "")), str(arguments.get("a", "")), str(arguments.get("b", ""))),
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
