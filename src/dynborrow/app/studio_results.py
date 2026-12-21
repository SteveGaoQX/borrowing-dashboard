"""Results by the plan's own rule (Studio, Steve 2026-11-29: "强制选主分析，规则表就这样"). Plain Python, tested directly.

- the primary analysis, chosen among the selected borrowing methods before the run, and the rule table that turns its
  verdict and its checks into the conclusion (holds / discuss / does not hold / no conclusion);
- six named checks above the results (covariates and the control outcome from the data check; balance after adjustment,
  overlap and sampling convergence from the engine results; type I error not run yet), with the rows they concern;
- one scorecard row per analysis (primary, sensitivity analyses in plan order, benchmarks), and what its expansion shows
  (method and version, engine, prior, weight, settings, the R call cut from the run's own script);
- the method list's status and the review table's validation per endpoint (codebase/CHECKLIST.csv, copied from main);
- the append-only decision record of the run (decision_log.json in the run folder).
Numbers are copied from the engine results, the comparison rows and the data check; nothing is recomputed here.
"""
from __future__ import annotations

import csv
import datetime as dt
import hashlib
import json
import math
import re
import threading
from collections import defaultdict
from functools import lru_cache
from pathlib import Path

from ..provenance import plan_hash
from ..screening import ANCHORS
from . import studio_support as S

# ---------------------------------------------------------------------------------------------- primary analysis, rules
# key, when it applies, what follows. Written into the run's rule file at approval; the results headline is the sentence
# of the row that applies. Only the primary analysis's own method checks (balance, convergence) can turn "holds"
# into "discuss"; the data checks and the type I error never change the conclusion.
RULE_TABLE = (
    ("holds", "The primary analysis meets the decision rule and none of its checks failed.", "The conclusion holds."),
    ("discuss", "The primary analysis meets the decision rule, but one of its checks failed.",
     "Discuss before reporting; the failed check is named."),
    ("not_met", "The primary analysis does not meet the decision rule.",
     "The conclusion does not hold; the sensitivity analyses are for discussion only."),
    ("no_result", "The primary analysis has no result (it failed or could not be judged).", "No conclusion can be drawn."),
)
CONCLUSIONS = {"holds": "Conclusion holds", "discuss": "Discuss before reporting", "not_met": "Conclusion does not hold",
               "no_result": "No conclusion"}
# method-level checks; only a Fail on the primary's row counts. Overlap informs only (Steve 2026-11-30, option A):
# trimming and low-overlap strata reduce how much is borrowed by design; what is borrowed is judged by the balance check.
RULE_CHECKS = ("balance", "convergence")
PARAM_SHORT = {"delta": "δ", "a0": "a0", "robust_weight": "robust weight", "alpha_test": "test at"}


def primary_label(method_id: str, params: dict | None, register=None) -> str:
    """'SAM (δ 0.15)', 'PSCL (up to 40 patients)', 'NPP': the short name and the one value the analyst set."""
    name = S.short_name(method_id, register)
    p = params or {}
    if method_id in ("PSCL", "PS_PP") and isinstance(p.get("total_borrow"), (int, float)):
        return f"{name} (up to {p['total_borrow']:g} patients)"
    if method_id == "PSKM" and isinstance(p.get("tau"), (int, float)):
        return f"{name} (τ {S.time_text(p['tau'])}" + (f", up to {p['total_borrow']:g} patients)" if isinstance(p.get("total_borrow"), (int, float)) else ")")
    if method_id == "TEST_THEN_POOL" and isinstance(p.get("alpha_test"), (int, float)):
        return f"{name} (test at {p['alpha_test']:g})"
    for k in ("delta", "a0", "robust_weight"):
        if isinstance(p.get(k), (int, float)) and not isinstance(p.get(k), bool):
            return f"{name} ({PARAM_SHORT[k]} {p[k]:g})"
    return name


def rule_record(primary_config: dict, plan: dict, alpha: float | None, analyst: str, register=None) -> dict:
    """What the analyst approves together with the plan: the primary analysis and the rule table, with the decision rule
    they refer to. Written as studio_rule.json into the run folder once the run has one; never changed afterwards."""
    rule = next((r for r in plan.get("decision_rules", []) if r.get("probability") is not None), None)
    cut = rule.get("probability") if rule else None
    return {
        "primary": {"config_id": primary_config["config_id"], "method_id": primary_config["method_id"],
                    "label": primary_label(primary_config["method_id"], primary_config.get("params"), register),
                    "params": primary_config.get("params") or {}},
        "rule_table": [{"key": k, "when": w, "conclusion": c} for k, w, c in RULE_TABLE],
        "rule_checks": list(RULE_CHECKS),
        "decision_rule": {"bayesian_probability_above": cut,
                          "frequentist_one_sided_p_below": S.frequentist_level(alpha, cut)},
        "approved_by": analyst, "approved_at": dt.datetime.now().astimezone().isoformat(timespec="seconds"),
        "plan_hash": plan_hash(plan),
    }


def save_approval(runs_root: Path, rule: dict) -> Path:
    """Keep the approved primary analysis and rules at approval time, before the engines start (a run that fails never
    gets a run folder of its own): runs/studio/approvals/<time>_<plan hash>.json. The run folder gets its own copy,
    studio_rule.json, when the run finishes."""
    d = Path(runs_root) / "approvals"
    d.mkdir(parents=True, exist_ok=True)
    stamp = dt.datetime.now().strftime("%Y%m%dT%H%M%S%f")
    p = d / f"{stamp}_{str(rule.get('plan_hash') or '')[7:19] or 'plan'}.json"
    p.write_text(json.dumps(rule, indent=2, ensure_ascii=False), encoding="utf-8")
    return p


def rule_outcome(primary_config_id: str | None, verdict_rows: list[dict], failed: dict[str, list[str]]) -> dict:
    """The row of the rule table that applies: from the primary's verdict and its own failed method checks."""
    v = next((x for x in verdict_rows if x["config_id"] == primary_config_id), None) if primary_config_id else None
    own = [c for c in (failed or {}).get(primary_config_id, []) if c in RULE_CHECKS] if primary_config_id else []
    if not v or v.get("status") != "ok" or v.get("meets") is None:
        key = "no_result"
    elif v["meets"]:
        key = "discuss" if own else "holds"
    else:
        key = "not_met"
    return {"key": key, "verdict": v, "failed_checks": own, "conclusion": {k: c for k, _, c in RULE_TABLE}[key],
            "no_primary": not primary_config_id}


def _verdict_words(v: dict | None, cut: float | None, level: float | None) -> str | None:
    if not v or v.get("value") is None:
        return None
    if v["kind"] == "probability":
        return f"P(benefit) {v['value']:.3f}" + (f"; the rule needs above {cut:g}" if cut is not None else "")
    lv = v.get("level", level)
    return S.p_words(v) + (f"; the rule needs below {lv:.3g}" if lv is not None else "")


def headline(outcome: dict, label: str, failed_names: list[str] | None = None) -> str:
    """The rule table's sentence for this run, with the primary analysis named."""
    k = outcome["key"]
    if outcome.get("no_primary"):
        return "No primary analysis was chosen: no conclusion can be drawn."
    if k == "holds":
        return f"Primary analysis {label} meets the decision rule: the conclusion holds."
    if k == "discuss":
        what = " and ".join(failed_names or outcome["failed_checks"]) or "a"
        return f"Primary analysis {label} meets the decision rule, but its {what} check failed: discuss before reporting."
    if k == "not_met":
        return f"Primary analysis {label} does not meet the decision rule: no claim of benefit."
    v = outcome.get("verdict") or {}
    st = v.get("status")
    why = "did not run" if st == "not run" else "failed" if st not in (None, "ok") else "could not be judged"
    return f"Primary analysis {label} {why}: no conclusion can be drawn."


def sensitivity_line(primary_config_id: str, rows: list[dict], verdict_rows: list[dict], failed: dict[str, list[str]],
                     register=None) -> str:
    """One sentence on the sensitivity analyses (every other borrowing method) and one on no borrowing."""
    by = {v["config_id"]: v for v in verdict_rows}
    sens = [r for r in rows if not r.get("base_config_id") and r["method_id"] not in ANCHORS and r["config_id"] != primary_config_id]
    judged = [r for r in sens if (by.get(r["config_id"]) or {}).get("meets") is not None]
    meeting = [r for r in judged if by[r["config_id"]]["meets"]]
    failed_runs = [r for r in sens if r.get("status") not in ("ok", "not run")]
    not_run = [r for r in sens if r.get("status") == "not run"]
    unjudged = [r for r in sens if r.get("status") == "ok" and r not in judged]
    parts = []
    if sens:
        names = ", ".join(S.short_name(r["method_id"], register) for r in meeting)
        flagged = [r for r in meeting if failed.get(r["config_id"])]
        tail = ""
        if meeting and flagged:
            tail = (", each with a failed check" if len(flagged) == len(meeting) and len(meeting) > 1 else
                    ", with a failed check" if len(flagged) == len(meeting) else
                    f"; {', '.join(S.short_name(r['method_id'], register) for r in flagged)} with a failed check")
        text = f"Sensitivity analyses: {len(meeting)} of {len(sens)} meet the rule" + (f" ({names}{tail})" if meeting else "")
        for group, words in ((failed_runs, "failed"), (not_run, "did not run"), (unjudged, "could not be judged")):
            if group:
                text += f"; {', '.join(S.short_name(r['method_id'], register) for r in group)} {words}"
        parts.append(text + ".")
    nb = next((r for r in rows if r["method_id"] == "NO_BORROW" and not r.get("base_config_id")), None)
    nv = by.get(nb["config_id"]) if nb else None
    if nv and nv.get("meets") is not None:
        parts.append(f"No borrowing {'meets it too' if nv['meets'] else 'does not meet it'} ({nv['value']:.3f}).")
    return " ".join(parts)


# ---------------------------------------------------------------------------------------------- the six checks
CHECK_NAMES = {"covariates": "Covariates", "control_outcome": "Control outcome", "balance": "Balance after adjustment",
               "overlap": "Overlap", "convergence": "Sampling convergence", "type1": "Type I error"}
CHECK_ORDER = tuple(CHECK_NAMES)
STATUS_RANK = {"Fail": 0, "Attention": 1, "Info": 2, "Not run": 3, "Not applicable": 4, "Pass": 5}
# R-hat: the engine's own flag decides. Every engine that records R-hat flags a fit above 1.05 itself (RMAP, commensurate,
# EXNEX, the continuous engines, SAM 2.0's MAP fit), except SAM 1.x's MAP fit, which recorded it without a flag: for that one the page uses 1.01
# (Vehtari et al. 2021; implementation_checklist.md: "引擎只给数没给标记时，Rhat > 1.01 … 算 Fail").
RHAT_ENGINE_LIMIT = 1.05
RHAT_UNFLAGGED_LIMIT = 1.01
RHAT_UNFLAGGED = frozenset({"SAM"})
# an engine warning about convergence (both rstan spellings of the ESS warning) fails the check; tree depth is efficiency only
CONVERGENCE_RE = re.compile(r"r-?hat|divergen|effective samples? size|not (?:have )?converge|not mixed", re.IGNORECASE)
EFFICIENCY_RE = re.compile(r"tree ?depth", re.IGNORECASE)
TYPE1_LINE = "A posterior cut-off is not a type I error rate; it needs simulations for this design."


def _walk_numbers(obj, key: str) -> list[float]:
    """Every number stored under `key` anywhere in a nested result (max_rhat, divergent_transitions ...)."""
    out: list[float] = []
    if isinstance(obj, dict):
        for k, v in obj.items():
            if k == key and isinstance(v, (int, float)) and not isinstance(v, bool) and math.isfinite(v):
                out.append(float(v))
            else:
                out += _walk_numbers(v, key)
    elif isinstance(obj, list):
        for v in obj:
            out += _walk_numbers(v, key)
    return out


def _has_key(obj, key: str) -> bool:
    """Whether `key` appears anywhere in a nested result, whatever its value (an engine may report NA)."""
    if isinstance(obj, dict):
        return key in obj or any(_has_key(v, key) for v in obj.values())
    if isinstance(obj, list):
        return any(_has_key(v, key) for v in obj)
    return False


MCMC_PACKAGES = {"rstan", "cmdstanr", "rjags", "psborrow2"}      # engines that sample by MCMC chains
MCMC_FUNCTIONS = ("gMAP", "MCMC", "random.a0")                    # RBesT's MAP fit, NPP's BerNPP_MCMC, BayesPPD's random a0


def _uses_mcmc(result: dict) -> bool:
    """Sampled by MCMC chains, judged from what actually ran: an MCMC estimate, an R-hat field (even an empty one), or an
    engine that samples (the same method can run by quadrature: continuous commensurate)."""
    est = result.get("estimates") or {}
    eng = result.get("engine") or {}
    return (any(isinstance(v, dict) and v.get("basis") == "mcmc" for v in est.values()) or _has_key(result, "max_rhat")
            or eng.get("package") in MCMC_PACKAGES or any(f in str(eng.get("function") or "") for f in MCMC_FUNCTIONS))


def run_checks(cov: dict | None, outcome: dict | None, rows: list[dict], results: list[dict], register=None) -> dict:
    """The six checks of a finished run, problems first. `failed` maps a configuration to the method checks that failed
    on it (shown as ⚠ on its row; on the primary's row they turn "holds" into "discuss"); `attention` likewise for checks
    that only ask for a look. Thresholds are the engines' and the data check's own."""
    res = {r["config_id"]: r for r in results}
    base = [r for r in rows if not r.get("base_config_id")]
    failed: dict[str, list[str]] = defaultdict(list)
    attention: dict[str, list[str]] = defaultdict(list)
    row_notes: dict[str, list[str]] = defaultdict(list)      # a row's own problems, for its expansion
    checks = []

    def add(key, status, line, items=None, link=None):
        checks.append({"key": key, "name": CHECK_NAMES[key], "status": status, "line": line, "items": items or [], "link": link})

    # 1. covariates (data check)
    if not cov:
        add("covariates", "Not applicable", "No patient-level covariates in these data.", link="data")
    else:
        rows_cov = [r for r in cov["rows"] if not math.isnan(r["smd"])]
        undefined = len(cov["rows"]) - len(rows_cov)
        worst = max(rows_cov, key=lambda r: abs(r["smd"]), default=None)
        n_flag = len(cov["flagged"])
        if worst is None:
            add("covariates", "Attention", "The differences could not be worked out: too few patients in a group.", link="data")
        elif n_flag:
            w = abs(worst["smd"])
            add("covariates", "Attention", f"{worst['covariate']} differs most (|SMD| {'∞' if math.isinf(w) else f'{w:.2f}'}); "
                f"{n_flag} of {len(cov['rows'])} covariates at {S.SMD_FLAG:g} or more.", link="data")
        elif undefined:
            add("covariates", "Attention", f"Every computable |SMD| below {S.SMD_FLAG:g}, but {undefined} of {len(cov['rows'])} "
                "could not be worked out (too few patients in a group).", link="data")
        else:
            add("covariates", "Pass", f"Every |SMD| below {S.SMD_FLAG:g}.", link="data")
    # 2. control outcome (data check): always information, never a verdict on likeness
    if not outcome:
        add("control_outcome", "Not applicable", "No external controls with outcomes to compare.", link="data")
    else:
        t = outcome["tiles"][2]
        items = []
        for r in base:
            p = r.get("prior_predictive_p")
            if r["method_id"] not in ANCHORS and isinstance(p, (int, float)) and p < 0.05:
                items.append(f"{S.short_name(r['method_id'], register)}: the concurrent controls conflict with its prior "
                             f"(prior-predictive p {p:.3f}).")
        add("control_outcome", "Info", f"{outcome['headline']} {t['label']}: {t['value']}, {t['sub']}.", items, link="data")
    # 3. balance after adjustment and 4. overlap (the PS methods' own diagnostics and limits)
    bal_items, bal_fail, bal_attn, ov_items, ov_attn, adj = [], False, False, [], False, 0
    for r in base:
        result = res.get(r["config_id"]) or {}
        ps = (result.get("borrowing") or {}).get("ps_diagnostics")
        if result.get("status") != "ok" or not ps:
            continue
        adj += 1
        name = S.short_name(r["method_id"], register)
        thr = ps.get("thresholds") or {}
        limit = thr.get("abs_smd", 0.1)
        smd_rows = (ps.get("smd") or {}).get("rows", [])
        key = next((k for k in ("after_weighting", "within_strata") if any(k in x for x in smd_rows)), None)

        def finite(v):
            return isinstance(v, (int, float)) and not isinstance(v, bool) and not math.isnan(v)
        after = [(abs(x[key]), x.get("covariate"), key) for x in smd_rows if key and finite(x.get(key))]
        missing = [x.get("covariate") for x in smd_rows if not key or not finite(x.get(key))]
        worst = max(after, default=None)
        if worst is not None and worst[0] <= limit and missing:      # some covariates without a number: not a pass
            bal_items.append(f"{name}: no balance after the adjustment for {', '.join(map(str, missing))}.")
            row_notes[r["config_id"]].append(f"Balance after adjustment: no number for {', '.join(map(str, missing))}.")
            attention[r["config_id"]].append("balance")
            bal_attn = True
        elif worst is None:          # no balance after the adjustment reported: not a pass
            bal_items.append(f"{name}: the engine reported no balance after the adjustment.")
            row_notes[r["config_id"]].append("Balance after adjustment: the engine reported no numbers.")
            attention[r["config_id"]].append("balance")
            bal_attn = True
        elif worst[0] > limit:
            where = S.after_text(ps) if worst[2] == "after_weighting" else "within the strata"
            bal_items.append(f"{name}: {worst[1]} still differs {where} (|SMD| {worst[0]:.2f}; limit {limit:g}).")
            row_notes[r["config_id"]].append(f"Balance after adjustment failed: {worst[1]} still differs {where} "
                                             f"(|SMD| {worst[0]:.2f}; limit {limit:g}).")
            failed[r["config_id"]].append("balance")
            bal_fail = True
        elif worst:
            bal_items.append(f"{name}: every |SMD| at most {limit:g} after the adjustment.")
        trim = ps.get("trimming") or {}
        n_ext, n_trim = trim.get("n_external"), trim.get("n_trimmed") or 0
        frac_limit = thr.get("trimmed_fraction", 0.2)
        problems = []
        if n_ext and n_trim / n_ext > frac_limit:
            problems.append(f"dropped {n_trim} of {n_ext} external controls ({n_trim / n_ext:.0%}; flagged above {frac_limit:.0%})")
        strata = ps.get("strata") or []
        alloc = ps.get("allocation") or {}
        asked, got = alloc.get("total_borrow_requested"), alloc.get("total_borrow_realised")
        if isinstance(asked, (int, float)) and isinstance(got, (int, float)) and got < asked - max(0.5, 0.005 * asked):
            problems.append(f"borrowed {got:.1f} of the requested {asked:g} patients' worth of information")
        if strata:
            ov_limit, min_ext = thr.get("stratum_overlap", 0.5), thr.get("min_external_per_stratum", 10)
            low = [s["stratum"] for s in strata if (s.get("n_external") or 0) >= min_ext
                   and isinstance(s.get("overlap"), (int, float)) and s["overlap"] < ov_limit]
            few = [s["stratum"] for s in strata if (s.get("n_external") or 0) < min_ext]
            if low:
                problems.append(f"low overlap in stratum {', '.join(map(str, low))} (below {ov_limit:g})")
            if few:
                problems.append(f"fewer than {min_ext} external controls in stratum {', '.join(map(str, few))}, which borrows nothing")
        if ps.get("overlap_measured") is False:
            problems.insert(0, "no overlap could be measured (too few external controls left after trimming); nothing borrowed")
        if problems:
            ov_items.append(f"{name}: " + "; ".join(problems) + ".")
            row_notes[r["config_id"]].append("Overlap: " + "; ".join(problems) + ".")
            attention[r["config_id"]].append("overlap")
            ov_attn = True
        else:
            ov_items.append(f"{name}: overlap within the engine's limits.")
    # these two checks read propensity-score diagnostics only. Methods are sorted by their adjustment label, not by
    # whether diagnostics came back: the PS family ("PS-..." labels) is checked (a PS result without diagnostics is not
    # a pass, as above); a regression-adjusted method (ADJ_REG, SREC, COMMENSURATE that fitted covariates) is named as not
    # covered, unless its result does carry PS diagnostics (ADJ_REG with PS weighting), which the checks above read.
    label = lambda r: S.adjustment_label(r["method_id"], r.get("uses_covariates"))
    no_result = [r for r in base if r.get("uses_covariates") and label(r).startswith("PS-")
                 and (res.get(r["config_id"]) or {}).get("status") != "ok"]
    gone = ", ".join(S.short_name(r["method_id"], register) for r in no_result)
    # startswith: SREC's label is "regression-adjusted (AIPW)"
    regression = [r for r in base if label(r).startswith("regression-adjusted") and (res.get(r["config_id"]) or {}).get("status") == "ok"
                  and not ((res.get(r["config_id"]) or {}).get("borrowing") or {}).get("ps_diagnostics")]
    reg_note = (f" Regression adjustment ({', '.join(S.short_name(r['method_id'], register) for r in regression)}) is not "
                "covered by the balance and overlap checks.") if regression else ""
    if not adj and no_result:
        for key in ("balance", "overlap"):
            add(key, "Not run", f"The propensity-score method{'s' if len(no_result) > 1 else ''} gave no result ({gone}).{reg_note}")
    elif not adj:
        add("balance", "Not applicable", f"No propensity-score method in this run.{reg_note}")
        add("overlap", "Not applicable", f"No propensity-score method in this run.{reg_note}")
    else:
        if no_result:
            bal_items.append(f"{gone}: no result.")
            ov_items.append(f"{gone}: no result.")
        add("balance", "Fail" if bal_fail else ("Attention" if bal_attn else "Pass"),
            (" ".join(i for i in bal_items if "still differs" in i or "reported no" in i or "no balance" in i) if (bal_fail or bal_attn)
             else "Every propensity-score method that ran within the limit." if no_result else "Every propensity-score method within the limit.") + reg_note,
            bal_items)
        add("overlap", "Attention" if ov_attn else "Pass",
            (" ".join(i for i in ov_items if "within the engine" not in i and not i.endswith("no result.")) if ov_attn
             else "Every propensity-score method that ran within the limits." if no_result else "Every propensity-score method within the limits.") + reg_note,
            ov_items)
    # 5. sampling convergence (MCMC methods only)
    cv_items, cv_problems, cv_fail, cv_attn, mcmc = [], [], False, False, 0
    for r in base:
        result = res.get(r["config_id"]) or {}
        if result.get("status") != "ok" or not _uses_mcmc(result):
            continue
        mcmc += 1
        name = S.short_name(r["method_id"], register)
        rhat = max(_walk_numbers(result, "max_rhat"), default=None)
        div = sum(_walk_numbers(result, "divergent_transitions"))
        div_reported = _has_key(result, "divergent_transitions")
        warns = [" ".join(str(w).split()).rstrip(". ") for w in result.get("warnings") or []]
        flags = [w for w in warns if CONVERGENCE_RE.search(w)]
        grid = S.unresolved_a0_grid(result)            # NPP hdbayes: log C(a0) too coarse where a0 sits (warned, not refused)
        if grid:
            grid = grid.rstrip(". ")
            flags = [grid, *[w for w in flags if w != grid]]
        slow = [w for w in warns if EFFICIENCY_RE.search(w) and w not in flags]
        major = str(result.get("method_version") or "").split(".")[0]
        own_flag = r["method_id"] not in RHAT_UNFLAGGED or (major.isdigit() and int(major) >= 2)   # SAM 2.0 flags R-hat itself
        limit = RHAT_ENGINE_LIMIT if own_flag else RHAT_UNFLAGGED_LIMIT
        limit_words = f"the engine flags above {limit:g}" if own_flag else f"limit {limit:g}; the engine sets none"
        if flags or (rhat is not None and rhat > limit) or div > 0:
            what = flags[0] if flags else (f"max R-hat {rhat:.3f} ({limit_words})" if rhat is not None and rhat > limit
                                           else f"{div:.0f} divergent transitions")
            cv_items.append(f"{name}: {what}.")
            cv_problems.append(cv_items[-1])
            row_notes[r["config_id"]].append(f"Sampling convergence failed: {what}.")
            failed[r["config_id"]].append("convergence")
            cv_fail = True
        elif slow:
            cv_items.append(f"{name}: {slow[0]} (sampling efficiency, not convergence).")
            cv_problems.append(cv_items[-1])
            row_notes[r["config_id"]].append(f"Sampling: {slow[0]} (efficiency, not convergence).")
            attention[r["config_id"]].append("convergence")
            cv_attn = True
        elif rhat is None:
            cv_items.append(f"{name}: samples by MCMC but reported no R-hat.")
            cv_problems.append(cv_items[-1])
            row_notes[r["config_id"]].append("Sampling convergence: the engine reported no R-hat.")
            attention[r["config_id"]].append("convergence")
            cv_attn = True
        else:
            cv_items.append(f"{name}: max R-hat {rhat:.3f} ({limit_words})"
                            + (", no divergent transitions." if div_reported else "; divergent transitions not reported."))
    gave_none = [r for r in base if (res.get(r["config_id"]) or {}).get("status") != "ok"]
    if not mcmc:
        add("convergence", "Not applicable", "No method in this run samples by MCMC." if not gave_none else
            f"No method that gave a result samples by MCMC; {len(gave_none)} configuration{'s' if len(gave_none) > 1 else ''} "
            "gave no result.")
    else:
        add("convergence", "Fail" if cv_fail else ("Attention" if cv_attn else "Pass"),
            " ".join(cv_problems) if (cv_fail or cv_attn) else
            f"{mcmc} MCMC method{'s' if mcmc != 1 else ''} within the R-hat limit.", cv_items)
    # 6. type I error: not run before the comparison page exists
    add("type1", "Not run", TYPE1_LINE)
    checks.sort(key=lambda c: (STATUS_RANK[c["status"]], CHECK_ORDER.index(c["key"])))
    return {"checks": checks, "failed": dict(failed), "attention": dict(attention), "row_notes": dict(row_notes)}


# ---------------------------------------------------------------------------------------------- scorecard rows
def scorecard(rows: list[dict], verdict_rows: list[dict], primary_config_id: str | None, failed: dict[str, list[str]],
              plan: dict | None = None, register=None) -> list[dict]:
    """One row per analysis: the primary, the sensitivity analyses in plan order, the benchmarks. Each row carries its role,
    name, ⚠ (failed checks), interval, the evidence (P(benefit) or one-sided p), the verdict tag and the prior ESS (none for
    the frequentist methods)."""
    by = {v["config_id"]: v for v in verdict_rows}
    params = {c["config_id"]: c.get("params") or {} for c in (plan or {}).get("configurations", [])}
    base = [r for r in rows if not r.get("base_config_id")]
    prim = [r for r in base if r["config_id"] == primary_config_id]
    sens = [r for r in base if r["config_id"] != primary_config_id and r["method_id"] not in ANCHORS]
    bench = [r for r in base if r["method_id"] in ANCHORS]
    out = []
    for role, group in (("Primary", prim), ("Sensitivity", sens), ("Benchmark", bench)):
        for r in group:
            v = by.get(r["config_id"]) or {}
            e = r.get("effect") or {}
            ok = r["status"] == "ok" and e.get("point") is not None
            meets, fails = v.get("meets"), list(failed.get(r["config_id"], []))
            if r["status"] == "not run":
                tag, tone = "did not run", "bad"
            elif r["status"] != "ok":
                tag, tone = "failed", "bad"
            elif meets is None:
                tag, tone = "not judged", "plain"
            elif meets:
                tag, tone = ("met · check failed", "warn") if fails else ("met", "ok")
            else:
                tag, tone = "not met", "plain"
            freq = S.inference_word(r["method_id"]) == "Frequentist"
            ess, full = r.get("prior_ess_elir"), r.get("prior_ess_full_pooling")
            out.append({
                "config_id": r["config_id"], "method_id": r["method_id"], "role": role,
                "name": primary_label(r["method_id"], params.get(r["config_id"]), register) if r["method_id"] not in ANCHORS
                else S.short_name(r["method_id"], register),
                "full_name": S.method_name(r["method_id"], register), "warn": fails,
                "point": e.get("point") if ok else None, "lower": e.get("lower") if ok else None, "upper": e.get("upper") if ok else None,
                "interval_kind": S.interval_kind(e) if ok else None,
                "evidence_kind": v.get("kind"), "evidence": v.get("value"), "meets": meets, "tag": tag, "tone": tone,
                "ess": None if freq or not isinstance(ess, (int, float)) else float(ess),
                "ess_full": float(full) if isinstance(full, (int, float)) and full > 0 else None,
                "error": (r.get("error") or "")[:200] if r["status"] != "ok" else None})
    return out


def axis_range(cards: list[dict]) -> tuple[float, float]:
    """A shared axis for the interval bars: every interval and 0, with a margin."""
    xs = [x for c in cards for x in (c["lower"], c["upper"], c["point"]) if isinstance(x, (int, float)) and math.isfinite(x)]
    lo, hi = min(xs + [0.0]), max(xs + [0.0])
    pad = 0.06 * (hi - lo) or 0.1
    return lo - pad, hi + pad


# ---------------------------------------------------------------------------------------------- the R call of one analysis
def r_script(run_dir: str, config_ids: list[str]) -> tuple[str, dict[str, str]]:
    """The run's R script, one block per analysis, and the blocks themselves: a row's expansion shows its block cut from
    this very text (the same function makes the downloaded reproduce.R)."""
    pre = "\n".join([
        "# Re-run the executed analyses with the pinned R engines (renv) from the saved envelopes.",
        "# Usage: Rscript reproduce.R   (set BORROWENGINES_ROOT to the engines/ directory of the repository)",
        'root <- Sys.getenv("BORROWENGINES_ROOT", unset = getwd())',
        'Sys.setenv(RENV_PATHS_LIBRARY = file.path(root, "renv", "library")); source(file.path(root, "renv", "activate.R"))',
        'for (f in sort(list.files(file.path(root, "R"), pattern = "\\\\.R$", full.names = TRUE))) source(f)',
        f"run_dir <- {json.dumps(run_dir)}",
        'dataset <- read_json_file(file.path(run_dir, "dataset.json")); attr(dataset, "base_dir") <- normalizePath(run_dir)',
        "show <- function(cid, res) {",
        "  d <- res$estimates$risk_difference %||% res$estimates$mean_difference %||% res$estimates$rmst_difference",
        '  cat(sprintf("%s: %s  effect %.4f\\n", cid, res$status, if (is.null(d)) NA_real_ else if (is.null(d$mean)) d$estimate else d$mean))',
        "}"])
    blocks = {}
    for cid in config_ids:
        blocks[cid] = "\n".join([
            f"# {cid}",
            f"env <- read_json_file(file.path(run_dir, {json.dumps(cid + '.envelope.json')}))   # the analysis as approved: method, settings, seed",
            "res <- run_configuration(env, dataset)",
            f"show({json.dumps(cid)}, res)"])
    return pre + "\n\n" + "\n\n".join(blocks[c] for c in config_ids) + "\n", blocks


# ---------------------------------------------------------------------------------------------- method list: status, validation
CHECKLIST_PATH = Path(__file__).resolve().parents[3] / "codebase" / "CHECKLIST.csv"
CHECKLIST_SOURCE = "review table from main 29a21cf (2026-11-30)"     # where codebase/CHECKLIST.csv was copied from
_VALIDATION_RE = re.compile(r"^(validated \(([^)]*)\)|partially validated|used, unchecked|used, flagged|defect found|not run|no code)"
                            r"(.*)$", re.IGNORECASE)
_PAREN_WORDS = {"check": "Checked", "check + package": "Checked + authors' package", "package": "Authors' package"}
_PHRASE_WORDS = {"partially validated": "Partly checked", "used, unchecked": "Used, not checked", "used, flagged": "Used, flagged",
                 "defect found": "Defect found", "not run": None, "no code": None}


def validation_words(line: str) -> tuple[str | None, str | None]:
    """('Checked', 'MAP part only') from 'validated (check), MAP part only': the leading status phrase of a review-table
    line becomes the label (None for 'not run' / 'no code', shown as a dash) and the rest a note."""
    m = _VALIDATION_RE.match(line.strip())
    if not m:
        return line.strip(), None
    lead, inner, rest = m.group(1), m.group(2), (m.group(3) or "").strip().lstrip(",").strip()
    if inner is not None:
        label = _PAREN_WORDS.get(inner.strip().lower())
        if label is None:          # e.g. 'check + WOW use': a check with something more, said in the note
            label = "Checked" if "check" in inner.lower() else inner.strip()
            rest = (f"({inner.strip()})" + (f" {rest}" if rest else "")).strip()
    else:
        label = _PHRASE_WORDS[lead.lower()]
    return label, rest or None


@lru_cache(maxsize=4)
def _checklist(path: str) -> dict[str, dict[str, str]]:
    """Review-table rows by row id (A1, B4 ...); the register's review_row points a method to its row."""
    out: dict[str, dict[str, str]] = {}
    try:
        with open(path, newline="", encoding="utf-8") as f:
            for row in csv.DictReader(f):
                rid = (row.get("row_id") or "").strip()
                if rid:
                    out[rid] = row
    except OSError:
        return {}
    return out


def _endpoint_line(cell: str | None, endpoint: str) -> str | None:
    """'binary: ...\ncontinuous: ...' -> the text after 'endpoint:' (only the first colon separates)."""
    return next((ln.split(":", 1)[1].strip() for ln in (cell or "").splitlines()
                 if ":" in ln and ln.split(":", 1)[0].strip().lower() == endpoint), None)


def validation(method_id: str, endpoint: str, register=None, path: Path | None = None) -> dict | None:
    """The review table's validation of one method for one endpoint: {"label", "phrase", "note", "summary"}, or None when
    the table has no line for it. `label` is None for 'not run' / 'no code' (shown as a dash); `summary` is the review
    table's one English sentence for the endpoint (validation_summary_en), None when it has none yet. The row is the one
    the register names (review_row); the benchmarks have none of their own."""
    if method_id in ANCHORS:
        return None
    rid = None
    if register is not None:
        try:
            rid = register.get(method_id).raw.get("review_row")
        except (KeyError, AttributeError):
            rid = None
    table = _checklist(str(path or CHECKLIST_PATH))
    row = table.get(rid) if rid else next((r for r in table.values() if (r.get("method_id") or "").strip() == method_id), None)
    if not row:
        return None
    line = _endpoint_line(row.get("validation_by_endpoint"), endpoint)
    if line is None:
        return None
    label, note = validation_words(line)
    return {"label": label, "phrase": line, "note": note, "summary": _endpoint_line(row.get("validation_summary_en"), endpoint) or None}


def method_status(compat_row: dict, endpoint: str | None, register=None) -> str:
    """'Runs in ≈2 s', 'Runs in ≈1.5 min (MCMC)', 'Validation pending', 'Not implemented', 'Not for these data'."""
    st = compat_row.get("status")
    if st == "validation_pending":
        return "Validation pending"
    if st in ("implementation_needed", "deferred", "research_extension"):
        return "Not implemented"
    if not compat_row.get("compatible"):
        return "Not for these data"
    rt = S.typical_runtime(compat_row["method_id"], register, endpoint) if register is not None else {"label": ""}
    return f"Runs in {rt['label']}"


# ---------------------------------------------------------------------------------------------- decision record
DECISION_FILE = "decision_log.json"
_DECISION_LOCK = threading.Lock()


def results_digest(results: list[dict]) -> str:
    """sha256 over the run's results as the page shows them (local or cluster), in plan order: the snapshot a decision
    refers to."""
    return "sha256:" + hashlib.sha256(json.dumps(results, sort_keys=True, default=str).encode()).hexdigest()


def decision_entry(*, rule_key: str, adopted_key: str, recorder: str, reason: str = "", sensitivity_note: str = "",
                   snapshot: str | None = None, rule_file_sha256: str | None = None, now: str | None = None) -> dict:
    """One entry of the decision record. The adopted conclusion defaults to the rule table's; any other is a deviation from
    the plan and needs a reason. Raises ValueError for a missing recorder or a deviation without a reason."""
    if rule_key not in CONCLUSIONS or adopted_key not in CONCLUSIONS:
        raise ValueError("unknown conclusion")
    if not (recorder or "").strip():
        raise ValueError("Enter your name: every decision records who made it.")
    deviation = adopted_key != rule_key
    if deviation and not (reason or "").strip():
        raise ValueError("A conclusion other than the rule's is a deviation from the plan: give the reason.")
    return {"time": now or dt.datetime.now().astimezone().isoformat(timespec="seconds"), "recorder": recorder.strip(),
            "rule_conclusion": {"key": rule_key, "words": CONCLUSIONS[rule_key]},
            "adopted_conclusion": {"key": adopted_key, "words": CONCLUSIONS[adopted_key]},
            "deviation_from_plan": deviation, "reason": (reason or "").strip(), "sensitivity_note": (sensitivity_note or "").strip(),
            "results_snapshot": snapshot, "rule_file_sha256": rule_file_sha256}


def load_decisions(run_dir: Path) -> list[dict]:
    p = Path(run_dir) / DECISION_FILE
    if not p.exists():
        return []
    try:
        return list(json.loads(p.read_text(encoding="utf-8")).get("entries") or [])
    except (OSError, ValueError):
        return []


def append_decision(run_dir: Path, entry: dict) -> list[dict]:
    """Add one entry to the run's decision record; entries already there are never changed (append-only). The file is
    rewritten whole through a temporary file, and the old entries are checked to be unchanged before it replaces it. A
    record that exists but cannot be read is never overwritten: the save stops with an error."""
    p = Path(run_dir) / DECISION_FILE
    with _DECISION_LOCK:
        if p.exists():
            try:
                old = list(json.loads(p.read_text(encoding="utf-8"))["entries"])
            except (OSError, ValueError, KeyError, TypeError) as e:
                raise RuntimeError(f"the decision record {p.name} cannot be read ({type(e).__name__}); nothing was written") from e
        else:
            old = []
        new = old + [entry]
        tmp = p.with_suffix(".json.tmp")
        tmp.write_text(json.dumps({"entries": new, "note": "append-only: a later entry never changes an earlier one"},
                                  indent=2, ensure_ascii=False), encoding="utf-8")
        if json.loads(tmp.read_text(encoding="utf-8"))["entries"][:len(old)] != old:
            tmp.unlink(missing_ok=True)
            raise RuntimeError("the decision record changed while saving; nothing was written")
        tmp.replace(p)
    return new


def file_sha256(path: Path) -> str | None:
    p = Path(path)
    return "sha256:" + hashlib.sha256(p.read_bytes()).hexdigest() if p.exists() else None

