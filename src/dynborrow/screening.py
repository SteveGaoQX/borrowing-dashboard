"""Deterministic method screening for one dataset: does it call for covariate adjustment, which methods can run, and what
did each of them give.

Four steps, none of which involves an LLM:

1. assess_covariates: compares the external controls with the current trial on every recorded covariate
   (standardized mean differences, a propensity-score model of trial membership, its overlap) and states whether the
   comparison of external and current controls needs covariate adjustment.
2. method_overview: every method in the register, whether it can run on this dataset (register.compatibility, the same
   gate as the planning agent's list_methods), whether it uses covariates, and what the covariate verdict means for it.
3. comparison_plan: one plan with every compatible ready method, the anchors first. Parameters an analyst must choose
   (a fixed discount, a clinical margin, a borrowing amount) take the platform's documented example values
   (dynborrow.plans.example_plan) and are listed as review questions, so the analyst sees them before confirming.
   On request (`grids`) each method's main borrowing parameter is also run at two more values (DEFAULT_GRIDS), as
   sensitivity grids of the same plan.
4. comparison_table: one row per configuration from the engine results (estimates, intervals, decision probability,
   borrowing, position between the anchors), a method's grid values next to its base configuration. Every number comes
   from an engine result.

Thresholds of the covariate verdict: an absolute standardized mean difference below 0.1 is the usual mark of a
negligible imbalance (Austin 2009, Stat Med 28:3083; Stuart 2010, Stat Sci 25:1), above 0.25 the mark of an imbalance
that regression or matching cannot be trusted to remove on its own (Rubin 2001, Health Serv Outcomes Res Methodol
2:169). The overlap flags use the propensity-score model's c-statistic and the share of external controls outside the
current trial's propensity range. Balance on recorded covariates says nothing about an outcome drift they do not
explain: that is what the conflict diagnostics of the engine results are for.
"""
from __future__ import annotations

import json
import math
import re
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd

from .compare import anchor_positions
from .engine.runner import expand_configurations, sensitivity_changes, sensitivity_name
from .plans import example_plan
from .survival import align_pskm_t_star
from .register import MethodRegister
from .schemas import participant_level_path, read_participant_level

SMD_NEGLIGIBLE = 0.1
SMD_SUBSTANTIAL = 0.25
AUC_POOR_OVERLAP = 0.8
OUTSIDE_SUPPORT_POOR = 0.1      # share of external controls outside the current trial's PS range
PS_TRIM = (0.1, 0.9)            # the PS_SAM default trim, reported for orientation

ANCHORS = ("NO_BORROW", "FULL_POOL")
# methods the example plan does not include; added with their register defaults when compatible
EXTRA_METHODS = {
    "DISCOUNT_PRIOR": {"label": "Bayesian discount prior (Weibull discount function, register defaults)",
                       "rationale": "Discount set by the agreement between the historical and current controls."},
    "TEST_THEN_POOL": {"label": "Test-then-pool (alpha = 0.05)",
                       "rationale": "Pools the historical controls only if a test does not reject their equality with the current controls."},
    "PS_PP": {"label": "PS-integrated power prior",
              "rationale": "Propensity-score strata as PSCL, with a fixed power prior on each stratum's external controls."},
    "COMMENSURATE": {"label": "Commensurate prior (register defaults)",
                     "rationale": "Hierarchical shrinkage of the current towards the historical control parameter; the commensurability is learned."},
    "TAN_TWO_STEP": {"label": "Tan two-step (c = 8.25, the paper's)",
                     "rationale": "One weight for all external controls from their Cox hazard ratio against the current controls, then a weighted Cox comparison of treatment with control; reports the log hazard ratio."},
    "CWPP": {"label": "Case-weighted power prior (register defaults; survival: cut at the median external censoring time)",
             "rationale": "Each external control weighted by a Box p-value against the trial's predictive distribution. Survival: shrunk and discounted overall, covariate-adjusted log hazard ratio from the weighted piecewise-exponential model. Continuous (RWD_lang code): weights as they are, covariate-adjusted mean difference from a Bayesian weighted linear model."},
    "PS_COMMENSURATE": {"label": "PS commensurate prior (register defaults)",
                        "rationale": "External controls brought in by the propensity score (weighting by default, or matching), then a commensurate prior that borrows less when the control outcomes disagree."},
}
# parameters for which the example plan chooses a value that the analyst should confirm
ANALYST_CHOICES = {
    "PP_FIXED": ("a0", "fixed discount of the historical data"),
    "SAM": ("delta", "clinical margin of the SAM likelihood-ratio test"),
    "PSCL": ("total_borrow", "number of external patients' worth of information to borrow"),
    "PS_PP": ("total_borrow", "number of external patients' worth of information to borrow"),
    "PS_SAM": ("delta", "clinical margin of the PS-SAM likelihood-ratio test"),
    "TAN_TWO_STEP": ("c", "decay constant c of the Tan weight exp(-c |log HR of external vs trial controls|)"),
}

# Compare-all's optional parameter grids: each method's main borrowing parameter, and the values that are run in addition
# to the plan's own value (the base configuration). "values" are absolute; "factors" multiply the base value, for a
# parameter on the outcome scale (a clinical margin) or counted in patients (PSCL's borrowing amount). The methods whose
# amount of borrowing is learned from the data (NPP, DISCOUNT_PRIOR, COMMENSURATE) have no grid. These are starting
# values (2026-11-18), not recommendations: an analyst changes them per run with the `grids` option.
DEFAULT_GRIDS = {
    "PP_FIXED": {"param": "a0", "values": [0.25, 0.75]},
    "RMAP": {"param": "robust_weight", "values": [0.1, 0.5]},
    "SAM": {"param": "delta", "factors": [0.5, 1.5]},
    "TEST_THEN_POOL": {"param": "alpha_test", "values": [0.01, 0.1]},
    "PSCL": {"param": "total_borrow", "factors": [0.5, 1.5]},
    "PSKM": {"param": "total_borrow", "factors": [0.5, 1.5]},
    "PS_PP": {"param": "total_borrow", "factors": [0.5, 1.5]},
    "PS_SAM": {"param": "delta", "factors": [0.5, 1.5]},
    "SURV_EXNEX": {"param": "ex_probability", "values": [0.2, 0.8]},
}
# An analyst's choice that neither the plan nor the register sets runs at a default the engine derives; the review question
# names it instead of printing "None" (found 2026-11-18 on continuous PS-SAM).
UNSET_DEFAULTS: dict[tuple[str, str], str] = {   # PS_SAM 1.2: continuous delta is required, no derived default left
    ("TAN_TWO_STEP", "survival"): "c = 8.25, the paper's design value"}
# a gridded configuration's label carries no parameter value: the value is in its parameters and in the table's own column
# Methods added by compare-all with a platform example value for a parameter that has no register default (the analyst
# can change it); PSKM's and the PS power prior's A follow PSCL's rule (Steve, 2026-12-19 and 2026-12-20).
def example_values(method_id: str, dataset: dict) -> dict:
    if method_id in ("PSKM", "PS_PP") and dataset.get("historical"):
        from .plans import pscl_default_total_borrow
        return {"total_borrow": pscl_default_total_borrow(dataset)}
    return {}


# Parameters without a default, in words the analyst can act on (shown when compare-all leaves the method out)
REQUIRED_CHOICES = {
    ("RMAP", "continuous"): ("needs an analyst choice: the centre of the prior on the MAP intercept (beta_prior.mean) has no default. "
                             "Choose historical_mean (the pooled mean of all historical patients), a number in outcome units, "
                             "or tell the agent how you want it chosen"),
    ("SAM", "survival"): ("needs an analyst choice: delta, the smallest difference of the control hazard (events per unit of "
                          "time) that you would call clinically important, has no default. Set it from the protocol"),
    ("PSKM", "survival"): ("needs an analyst choice: the time point tau of the comparison (survival at tau, RMST up to tau) "
                           "has no default. Set it from the estimand, within the current trial's follow-up"),
    ("ELASTIC_PRIOR", "binary"): "needs an analyst choice: q0 (the quantile of the agreement statistic T, when the two sets of controls agree, that sets the borrowing threshold) has no default. The paper chooses it at the design stage; its examples use 0.91 (binary) and 0.987 (continuous)",
    ("ELASTIC_PRIOR", "continuous"): "needs an analyst choice: q0 (the quantile of the agreement statistic T, when the two sets of controls agree, that sets the borrowing threshold) has no default. The paper chooses it at the design stage; its examples use 0.91 (binary) and 0.987 (continuous)",
    ("ELASTIC_PRIOR", "survival"): "needs an analyst choice: q0 (the quantile of the log-rank agreement statistic T, when the two sets of controls agree, that sets the borrowing threshold) has no default. The paper chooses it at the design stage; the code that reproduces its survival example uses 0.995",
}
GRID_LABELS = {"ELASTIC_PRIOR": "Elastic prior", "PP_FIXED": "Fixed power prior", "RMAP": "Robust MAP prior", "SAM": "SAM prior", "TEST_THEN_POOL": "Test-then-pool",
               "PSCL": "PS-integrated composite likelihood", "PS_SAM": "PS-SAM prior", "SURV_EXNEX": "Survival EXNEX",
               "PSKM": "PS-stratified Kaplan-Meier", "PS_PP": "PS-integrated power prior"}


# ------------------------------------------------------------------------------------------------ 1. covariates
def _participants(dataset: dict, dataset_dir: Path | None) -> tuple[pd.DataFrame, dict] | None:
    pl = dataset.get("participant_level")
    if not pl:
        return None
    path = participant_level_path(dataset, dataset_dir)
    if path is None or not Path(path).exists():
        return None
    return read_participant_level(path, dataset), pl["columns"]     # ids and study labels as text, as in the dataset check


def _smd(a: np.ndarray, b: np.ndarray) -> float:
    """(mean_b - mean_a) / sqrt((var_a + var_b) / 2); 0 when both groups are constant and equal."""
    va, vb = np.var(a, ddof=1), np.var(b, ddof=1)
    diff = float(np.mean(b) - np.mean(a))
    pooled = math.sqrt((va + vb) / 2)
    if pooled == 0:
        return 0.0 if diff == 0 else math.copysign(math.inf, diff)
    return diff / pooled


def _logistic(X: np.ndarray, y: np.ndarray, ridge: float = 1e-6, iters: int = 100) -> np.ndarray:
    """Main-effects logistic regression by Newton-Raphson (a tiny ridge keeps separated data finite)."""
    Xd = np.column_stack([np.ones(len(X)), X])
    beta = np.zeros(Xd.shape[1])
    for _ in range(iters):
        p = 1 / (1 + np.exp(-np.clip(Xd @ beta, -30, 30)))
        W = p * (1 - p)
        H = Xd.T @ (Xd * W[:, None]) + ridge * np.eye(Xd.shape[1])
        step = np.linalg.solve(H, Xd.T @ (y - p) - ridge * beta)
        beta += step
        if np.max(np.abs(step)) < 1e-10:
            break
    return 1 / (1 + np.exp(-np.clip(Xd @ beta, -30, 30)))


def _auc(score_pos: np.ndarray, score_neg: np.ndarray) -> float:
    """c-statistic: P(score of a current patient > score of an external control), ties counted half."""
    ranks = pd.Series(np.concatenate([score_pos, score_neg])).rank().to_numpy()
    n1, n0 = len(score_pos), len(score_neg)
    return float((ranks[:n1].sum() - n1 * (n1 + 1) / 2) / (n1 * n0))


def assess_covariates(dataset: dict, dataset_dir: Path | None = None) -> dict[str, Any]:
    """Covariate balance between the current trial and the external controls, and the verdict on covariate adjustment."""
    loaded = _participants(dataset, dataset_dir)
    if loaded is None:
        return {
            "participant_level_available": False, "covariates": [], "verdict": "no_covariates",
            "needs_covariate_adjustment": None,
            "summary": ("No participant-level records: covariate balance cannot be checked, and the covariate-aware methods "
                        "(PSCL, PS_SAM) cannot run. The aggregate-data methods assume that the external controls are "
                        "comparable to the current ones; their conflict diagnostics are the only check of that."),
            "flags": [], "thresholds": _thresholds(),
        }
    df, cols = loaded
    covs = list(cols.get("covariates") or [])
    src = df[cols["source"]].astype(str)
    cur = df[src == "current"]
    ext = df[(src == "historical") & (df[cols["arm"]].astype(str) == "control")]
    if not covs or cur.empty or ext.empty:
        return {"participant_level_available": True, "covariates": covs, "verdict": "not_assessable",
                "needs_covariate_adjustment": None, "flags": [], "thresholds": _thresholds(),
                "summary": "Participant-level records are present but there are no covariates or no external controls to compare."}
    rows = []
    for c in covs:
        a, b = cur[c].to_numpy(float), ext[c].to_numpy(float)
        binary = set(np.unique(np.concatenate([a, b]))) <= {0.0, 1.0}
        smd = _smd(a, b)
        rows.append({"covariate": c, "type": "binary" if binary else "continuous",
                     "mean_current": round(float(a.mean()), 4), "mean_external": round(float(b.mean()), 4),
                     "smd": round(smd, 4),
                     "variance_ratio": None if binary or a.var(ddof=1) == 0 else round(float(b.var(ddof=1) / a.var(ddof=1)), 4),
                     "imbalance": _grade(abs(smd))})
    X = np.column_stack([df.loc[cur.index.union(ext.index), c].to_numpy(float) for c in covs])
    sub = df.loc[cur.index.union(ext.index)]
    y = (sub[cols["source"]].astype(str) == "current").to_numpy(float)
    ps = _logistic((X - X.mean(0)) / np.where(X.std(0) > 0, X.std(0), 1), y)
    ps_cur, ps_ext = ps[y == 1], ps[y == 0]
    auc = _auc(ps_cur, ps_ext)
    lo, hi = float(ps_cur.min()), float(ps_cur.max())
    outside = float(np.mean((ps_ext < lo) | (ps_ext > hi)))
    trimmed = float(np.mean((ps_ext < PS_TRIM[0]) | (ps_ext > PS_TRIM[1])))
    max_smd = max(abs(r["smd"]) for r in rows)
    verdict = _grade(max_smd)
    flags = []
    if auc >= AUC_POOR_OVERLAP:
        flags.append(f"poor overlap: the propensity model separates current and external patients well (c-statistic {auc:.2f} >= {AUC_POOR_OVERLAP})")
    if outside > OUTSIDE_SUPPORT_POOR:
        flags.append(f"{outside:.0%} of the external controls lie outside the current trial's propensity range")
    needs = verdict != "negligible"
    worst = max(rows, key=lambda r: abs(r["smd"]))
    if verdict == "negligible":
        summary = (f"Recorded covariates are balanced (largest |SMD| {max_smd:.2f} < {SMD_NEGLIGIBLE}, {worst['covariate']}). Covariate "
                   "adjustment is not needed to make the external controls comparable; the covariate-aware methods should agree "
                   "with the aggregate-data ones up to their larger variance.")
    elif verdict == "moderate":
        summary = (f"Moderate imbalance (largest |SMD| {max_smd:.2f}, {worst['covariate']}). Include the covariate-aware methods "
                   "(PSCL, PS_SAM) and compare them with the aggregate-data methods: a difference between the two groups is the "
                   "part of the borrowing that the covariates explain.")
    else:
        summary = (f"Substantial imbalance (largest |SMD| {max_smd:.2f} >= {SMD_SUBSTANTIAL}, {worst['covariate']}). The aggregate-data "
                   "methods treat the external controls as comparable and may be biased; give the covariate-aware methods (PSCL, "
                   "PS_SAM) priority and read the aggregate-data results as sensitivity analyses.")
    if flags:
        summary += " Overlap is limited, so the propensity-score methods will rely on part of the external controls only."
    return {
        "participant_level_available": True, "covariates": covs, "n_current": int(len(cur)), "n_external": int(len(ext)),
        "balance": rows, "max_abs_smd": round(max_smd, 4), "verdict": verdict, "needs_covariate_adjustment": needs,
        "propensity": {"model": "logistic regression of current-trial membership on every covariate (main effects)",
                       "c_statistic": round(auc, 4), "external_outside_current_range": round(outside, 4),
                       "external_outside_trim": round(trimmed, 4), "trim": list(PS_TRIM)},
        "flags": flags, "summary": summary, "thresholds": _thresholds(),
        "caveat": "Balance on recorded covariates cannot reveal an outcome drift they do not explain; see the conflict diagnostics in the results.",
    }


def _grade(abs_smd: float) -> str:
    return "negligible" if abs_smd < SMD_NEGLIGIBLE else ("moderate" if abs_smd < SMD_SUBSTANTIAL else "substantial")


def _thresholds() -> dict:
    return {"smd_negligible": SMD_NEGLIGIBLE, "smd_substantial": SMD_SUBSTANTIAL, "c_statistic_poor_overlap": AUC_POOR_OVERLAP,
            "share_outside_range_poor": OUTSIDE_SUPPORT_POOR}


# ------------------------------------------------------------------------------------------------ 2. methods
# PP_FIXED, NPP and the anchors NO_BORROW and FULL_POOL (PP_FIXED's engine at a0 = 0 / 1) fit covariates only with their
# hdbayes engine and only from participant-level records the engine can use (covariates_possible); their reference
# engines fit the summary data without covariates.
POWER_PRIOR_METHODS = ("PP_FIXED", "NPP", "NO_BORROW", "FULL_POOL")
POWER_PRIOR_COVARIATE_ENGINE = "hdbayes"


def covariates_possible(method_id: str, dataset: dict | None, params: dict | None = None) -> bool:
    """Whether a method whose covariates are optional can fit them on this dataset with these params: the dataset has
    covariate columns, and for PP_FIXED, NPP, NO_BORROW and FULL_POOL also engine hdbayes (the default; the reference engines use no
    covariates) and records the engine can use (patient_frame in engines/R/05_wrapper_helpers.R): on survival every
    external study as participant-level records; on binary and continuous (one record file for all groups) a study
    column when there are several historical studies whose discounts can differ (NPP, or PP_FIXED with different a0
    values; otherwise the engine falls back to the summary data); NO_BORROW also with no historical study (binary,
    continuous). The screening, the Studio and the planning tools use this one rule."""
    cols = ((dataset or {}).get("participant_level") or {}).get("columns") or {}
    if not cols.get("covariates"):
        return False
    if method_id not in POWER_PRIOR_METHODS:
        return True
    endpoint = ((dataset or {}).get("endpoint") or {}).get("type")
    p = params or {}
    if p.get("engine", POWER_PRIOR_COVARIATE_ENGINE) != POWER_PRIOR_COVARIATE_ENGINE:
        return False
    hist = (dataset or {}).get("historical") or []
    if endpoint == "survival":
        return bool(hist) and all(h.get("format") == "participant_level" for h in hist)
    a0 = p.get("a0")
    differ = method_id == "NPP" or (isinstance(a0, list) and len(set(a0)) > 1)
    # NO_BORROW (glm.post) fits the current trial's records also when there is no historical study
    return (bool(hist) or method_id == "NO_BORROW") and (len(hist) <= 1 or not differ or bool(cols.get("study")))


def uses_covariates(register: MethodRegister, method_id: str, params: dict | None = None, dataset: dict | None = None) -> bool:
    """Whether the method fits participant-level covariates: always for participant_level: true; for
    participant_level: optional on the dataset's endpoint (COMMENSURATE; PP_FIXED; NPP on continuous and survival)
    only when the dataset is given, the method can fit them there (covariates_possible) and the configuration's
    `adjust` is not false (the engine's rule); without a dataset, False."""
    endpoint = ((dataset or {}).get("endpoint") or {}).get("type")
    req = register.get(method_id).participant_level(endpoint)
    if req == "optional":
        return covariates_possible(method_id, dataset, params) and (params or {}).get("adjust", True) is not False
    return req is True


def fitted_covariates(result: dict | None) -> bool | None:
    """What a successful result says it fitted: True when the engine fitted covariates (borrowing.conflict_diagnostics
    lists them), False when its diagnostics list none (the summary-only reference engines, or psborrow2 falling back to
    the summary data); None when the result has no conflict diagnostics."""
    cd = ((result or {}).get("borrowing") or {}).get("conflict_diagnostics")
    return bool(cd.get("covariates")) if isinstance(cd, dict) else None


def _row_uses_covariates(register: MethodRegister, config: dict, result: dict | None, dataset: dict) -> bool:
    """A result row's covariate flag: for a method whose covariates are optional, what the successful fit actually did
    (fitted_covariates; for PP_FIXED / NPP on every endpoint, only a result of the hdbayes engine); otherwise, and before a result exists, what the configuration asks for (uses_covariates)."""
    asked = uses_covariates(register, config["method_id"], config.get("params"), dataset)
    endpoint = ((dataset or {}).get("endpoint") or {}).get("type")
    if result is None or register.get(config["method_id"]).participant_level(endpoint) != "optional":
        return asked
    # PP_FIXED / NPP: only a result of their hdbayes engine can have fitted covariates, whatever the configuration asked
    # (the references PP_FIXED analytic / BayesPPD and NPP quadrature / BayesPPD / NPP never do)
    if config["method_id"] in POWER_PRIOR_METHODS and \
            ((result.get("engine") or {}).get("name")) != POWER_PRIOR_COVARIATE_ENGINE:
        return False
    fitted = fitted_covariates(result)
    return asked if fitted is None else fitted


def method_overview(dataset: dict, register: MethodRegister | None = None, dataset_dir: Path | None = None,
                    covariates: dict | None = None) -> list[dict]:
    """Every register method: available on this dataset or not (with reasons), whether it uses covariates, and the
    covariate verdict's consequence for it."""
    register = register or MethodRegister()
    covariates = covariates or assess_covariates(dataset, dataset_dir)
    verdict = covariates["verdict"]
    rows = []
    for r in register.compatibility(dataset, dataset_dir=dataset_dir):
        cov = uses_covariates(register, r["method_id"], None, dataset)
        if r["method_id"] in ANCHORS:
            note = "anchor: every comparison is read against it"
        elif cov and r["compatible"]:
            note = {"negligible": "optional: covariates are balanced", "moderate": "recommended: moderate covariate imbalance",
                    "substantial": "priority: substantial covariate imbalance"}.get(verdict, "")
        elif cov:
            note = "needs participant-level covariates"
        elif verdict == "substantial" and r["compatible"]:
            note = "treats external controls as comparable: may be biased under the covariate imbalance"
        else:
            note = ""
        rows.append({"method_id": r["method_id"], "name": r["name"], "family": r["family"], "status": r["status"],
                     "endpoints": register.get(r["method_id"]).endpoints, "uses_covariates": cov,
                     "available": r["compatible"], "reasons": r["reasons"], "covariate_note": note})
    return rows


# ------------------------------------------------------------------------------------------------ 3. plan
def comparison_plan(dataset: dict, register: MethodRegister | None = None, dataset_dir: Path | None = None,
                    clinical_margin: float | None = None, overrides: dict[str, dict] | None = None,
                    exclude: tuple[str, ...] | list[str] = (), request_text: str | None = None,
                    seed: int = 20261020, n_draws: int = 20000, grids: bool | dict | None = None,
                    decision_probability: float | None = None) -> dict:
    """A draft plan with every compatible ready method (anchors first), each with register defaults or the platform's
    example values; `overrides` maps method_id -> params that replace them, `exclude` drops methods (e.g. slow MCMC
    engines for a quick look). The analyst-dependent choices are listed in review_questions.

    `grids`: None or False = one configuration per method. True = DEFAULT_GRIDS: each listed method's main parameter is
    also run at two more values, as a sensitivity grid on its base configuration. A dict changes that per method:
    {"PP_FIXED": {"param": "a0", "values": [0.1, 0.9]}} replaces a grid, {"RMAP": None} removes one.

    `decision_probability`: the analyst's probability cut-off for every decision rule that has one (the example plan's
    0.975 otherwise); a cut-off set this way is not asked about again in review_questions."""
    if decision_probability is not None and not (isinstance(decision_probability, (int, float))
                                                 and not isinstance(decision_probability, bool) and 0.5 <= decision_probability < 1):
        raise ValueError(f"decision_probability must be a number in [0.5, 1), not {decision_probability!r}")
    register = register or MethodRegister()
    overrides = overrides or {}
    available = {r["method_id"] for r in register.compatibility(dataset, dataset_dir=dataset_dir) if r["compatible"]}
    plan = example_plan(dataset, clinical_margin=clinical_margin, include_sensitivity=False, dataset_dir=dataset_dir,
                        seed=seed, n_draws=n_draws, plan_id=f"compare-all-{dataset['dataset_id']}",
                        request_text=request_text or "Compare every available borrowing method on this dataset against the anchors.")
    if decision_probability is not None:
        for rule in plan.get("decision_rules", []):
            if rule.get("probability") is not None:
                rule["probability"] = float(decision_probability)
    present = {c["method_id"] for c in plan["configurations"]}
    example_params = {c["method_id"]: dict(c["params"]) for c in plan["configurations"]}   # before any override
    endpoint = dataset["endpoint"]["type"]
    skipped = []
    prefill_questions: list[str] = []
    for mid in [m for m in register.ids() if m in available and m not in present and m not in exclude]:   # excluded: no questions
        meta = EXTRA_METHODS.get(mid, {"label": f"{register.get(mid).name} (register defaults)",
                                       "rationale": "Available on this dataset; run with the register's default parameters."})
        params = {**example_values(mid, dataset), **overrides.get(mid, {})}
        try:
            register.validate_params(mid, params, endpoint)
        except Exception as e:   # a parameter without a default: the analyst has to choose it
            bp = params.get("beta_prior") if isinstance(params, dict) else "malformed"
            needs_centre = mid == "RMAP" and endpoint == "continuous" and (bp is None or (isinstance(bp, dict) and bp.get("mean") is None))
            needs_tau = mid == "PSKM" and params.get("tau") is None
            needs_delta = mid == "SAM" and endpoint == "survival" and params.get("delta") is None
            needs_q0 = mid == "ELASTIC_PRIOR" and params.get("q0") is None
            reason = REQUIRED_CHOICES[(mid, endpoint)] if (needs_centre or needs_tau or needs_delta or needs_q0) else f"needs an analyst choice: {e}"
            # the platform's example values the analyst has not replaced, so that whoever adds the method uses them
            ex = {k: v for k, v in example_values(mid, dataset).items() if k not in overrides.get(mid, {})}
            if ex:
                reason += "; when it is added, use " + ", ".join(f"{k} = {v}" for k, v in ex.items()) + " (the platform's example for these data)"
            skipped.append({"method_id": mid, "reason": reason})
            continue
        plan["configurations"].append({"config_id": mid.lower(), "method_id": mid, "role": "comparator", "params": dict(params),
                                       "label": meta["label"], "rationale": meta["rationale"]})
        # the platform's example values, kept apart from the overrides: a prefilled value passed back unchanged (Studio
        # sends every field) is still the example, not the analyst's
        example_params[mid] = {**example_params.get(mid, {}), **example_values(mid, dataset)}
        if mid == "PSKM" and params.get("total_borrow") == example_params[mid].get("total_borrow"):   # PS_PP: ANALYST_CHOICES
            prefill_questions.append(f"PSKM: number of external patients' worth of information to borrow is set to "
                                     f"{params['total_borrow']} (platform example: 80% of the current control arm, at most "
                                     f"the number of external controls); change it if the protocol says otherwise.")
    plan["configurations"] = [c for c in plan["configurations"]
                              if c["method_id"] in available and (c["method_id"] in ANCHORS or c["method_id"] not in exclude)]
    for c in plan["configurations"]:          # comparing all methods side by side: none of them is the primary analysis
        if c.get("role") == "primary":
            c["role"] = "comparator"
    questions = []
    for c in plan["configurations"]:
        changed: dict = {}
        if c["method_id"] in overrides:
            c["params"] = {**c["params"], **overrides[c["method_id"]]}
            # The example plan's label and configuration id name its own values ("Power prior a0 = 0.5", pp_a0_0.5), and an
            # added method's label says "register defaults". Once the analyst changes a parameter, both are rewritten from
            # the parameters that will run, so the table never attributes a result to values that were not executed. A
            # value equal to the platform's example (Studio passes its prefilled fields back) stays labelled as the example.
            changed = {k: v for k, v in overrides[c["method_id"]].items()
                       if k not in example_params.get(c["method_id"], {}) or example_params[c["method_id"]][k] != v}
            if changed:
                c["rationale"] = c.get("rationale", "") + " Parameters " + ", ".join(sorted(changed)) + " set by the analyst."
                c["config_id"] = c["method_id"].lower()
                c["label"] = (f"{register.get(c['method_id']).name} ("
                              + ", ".join(f"{k} = {_show(v)}" for k, v in sorted(changed.items())) + "; set by the analyst)")
        if c["method_id"] in ANALYST_CHOICES and ANALYST_CHOICES[c["method_id"]][0] not in changed:
            key, what = ANALYST_CHOICES[c["method_id"]]
            if key in c["params"]:
                value = c["params"][key]
            else:   # invalid parameters elsewhere in the configuration: the method is dropped below with the reason
                try:
                    value = register.validate_params(c["method_id"], c["params"], endpoint).get(key)
                except Exception:
                    continue
            if value is None:
                detail = UNSET_DEFAULTS.get((c["method_id"], endpoint))
                questions.append(f"{c['method_id']}: {what} is not set, so the method's documented default for this endpoint applies"
                                 + (f" ({detail})" if detail else "") + "; set it if the protocol says otherwise.")
            else:
                questions.append(f"{c['method_id']}: {what} is set to {value} (platform example value); change it if the protocol says otherwise.")
    questions += prefill_questions
    if plan["estimand"].get("clinical_margin") is not None and clinical_margin is None:
        questions.append(f"Clinical margin set to {plan['estimand']['clinical_margin']} (platform example value).")
    if decision_probability is None:
        questions += decision_rule_questions(plan)
    # a configuration the plan's gates refuse (e.g. survival NPP with engine quadrature while the estimand includes
    # log_hr) is left out with the gates' reason instead of blocking the whole comparison; anchors are never dropped
    from .agent.tools import PlanningToolbox   # local import: agent.tools imports this module
    box = PlanningToolbox(dataset, register, dataset_dir=dataset_dir)
    # srEC is checked last (below): its time grid depends on t*, which becomes PSKM's tau when PSKM stays in the plan
    for c in list(plan["configurations"]):
        if c["method_id"] in ANCHORS or c["method_id"] == "SREC":
            continue
        own = re.compile(rf"(?<![A-Za-z0-9_])({re.escape(c['method_id'])}|{re.escape(c['config_id'])})(?![A-Za-z0-9_])")
        problems = [p for p in box.validate_plan(plan)["problems"] if own.search(p)]
        if problems:
            plan["configurations"].remove(c)
            skipped.append({"method_id": c["method_id"], "reason": "; ".join(problems)})
            questions = [q for q in questions if not q.startswith(c["method_id"] + ":")]
    # PSKM's tau is the time point of the estimand: the other survival methods report RMST and survival at the same t*
    # (after the gates' check, so a tau they refuse never becomes the plan's t*)
    if endpoint == "survival":
        last = float(dataset["endpoint"]["time_breaks"][-1])
        for c in [c for c in plan["configurations"] if c["method_id"] == "PSKM" and (c["params"].get("tau") or 0) > last]:
            plan["configurations"].remove(c)
            skipped.append({"method_id": "PSKM", "reason": f"tau = {c['params']['tau']:g} is beyond the last time break "
                            f"({last:g}), the furthest time point the other survival methods estimate; set tau at most {last:g} "
                            f"to compare them at the same time point"})
            questions = [q for q in questions if not q.startswith("PSKM:")]
    if endpoint == "survival" and plan["estimand"].get("t_star") is None and align_pskm_t_star(plan)["estimand"].get("t_star") is not None:
        questions.append(f"t* = {plan['estimand']['t_star']:g}: the time point you set for PSKM (tau), used for every method's "
                         f"RMST and survival so that the rows compare the same quantity.")
    # srEC with the final t* (PSKM's tau if PSKM stayed in the plan, else the plan's or the default t*)
    for c in [c for c in plan["configurations"] if c["method_id"] == "SREC"]:
        own = re.compile(rf"(?<![A-Za-z0-9_])({re.escape(c['method_id'])}|{re.escape(c['config_id'])})(?![A-Za-z0-9_])")
        problems = [p for p in box.validate_plan(plan)["problems"] if own.search(p)]
        if problems:
            plan["configurations"].remove(c)
            skipped.append({"method_id": "SREC", "reason": "; ".join(problems)})
            questions = [q for q in questions if not q.startswith("SREC:")]
    if grids:
        specs = {**DEFAULT_GRIDS, **(grids if isinstance(grids, dict) else {})}
        if isinstance(specs.get("PSKM"), dict) and specs["PSKM"].get("param") == "tau":   # one comparison, one time point
            specs.pop("PSKM")
            questions.append("PSKM: no grid on tau: one comparison has one time point t* for every method; run another "
                             "comparison for another tau.")
        pskm = specs.get("PSKM")
        if isinstance(pskm, dict) and isinstance(pskm.get("sets"), list) and any(isinstance(x, dict) and "tau" in x for x in pskm["sets"]):
            kept = [x for x in pskm["sets"] if not (isinstance(x, dict) and "tau" in x)]
            specs["PSKM"] = {"sets": kept} if kept else None
            questions.append("PSKM: other values of tau left out: one comparison has one time point t* for every method; run "
                             "another comparison for another tau.")
        questions += _add_grids(plan, box, register, endpoint, specs)
        in_plan = {c["method_id"] for c in plan["configurations"]} - set(ANCHORS)
        questions += [f"{mid}: the grid given for it is not used, because the method is not in this plan."
                      for mid in (grids if isinstance(grids, dict) else {}) if grids[mid] and mid not in in_plan]
    plan["review_questions"] = questions + [f"{s['method_id']} is available but not included: {s['reason']}" for s in skipped]
    excluded = [m for m in exclude if m in available and m not in ANCHORS]
    if excluded:
        plan["review_questions"].append("Left out on request: " + ", ".join(excluded) + ".")
    plan["agent"] = {"backend": "none", "model": "deterministic screening (dynborrow.screening)", "prompt_version": "n/a"}
    return register.pin_plan(plan, endpoint)   # the engine and method version each configuration will run


def decision_rule_questions(plan: dict) -> list[str]:
    """One review question per decision rule that carries a probability cut-off: the plan takes the platform's example
    rule, and whether to decide and at which cut-off is the analyst's. A report-only rule (no cut-off) asks nothing."""
    return [f"Decision rule {r['name']}: {r['quantity']} {'>' if r.get('direction') == 'greater' else '<'} {r['threshold']:g} at the "
            f"probability cut-off {r['probability']:g} (platform example value); change it if the protocol says otherwise."
            for r in plan.get("decision_rules", []) if r.get("probability") is not None]


def _is_number(value: Any) -> bool:
    return isinstance(value, (int, float)) and not isinstance(value, bool)


def _grid_values(spec: dict, base: Any) -> list | None:
    """The values a grid adds to the base value: absolute ("values") or multiples of the base ("factors"). The base value
    and repeats are left out. None when the grid scales a base value that is not a number at planning time."""
    if "factors" in spec:
        if not _is_number(base):
            return None
        values = [float(f"{f * base:.6g}") for f in spec["factors"]]
        if isinstance(base, int):          # a count (PSCL's patients) stays a count where the multiple is whole
            values = [int(v) if float(v).is_integer() else v for v in values]
    else:
        values = list(spec.get("values", []))
    out = []
    for v in values:
        if v != base and v not in out:
            out.append(v)
    return out


def _add_grids(plan: dict, box, register: MethodRegister, endpoint: str, specs: dict) -> list[str]:
    """Attach a sensitivity grid to every configuration whose method has a grid specification; returns the review
    questions that tell the analyst which values were added. A value the plan's gates refuse is left out and named."""
    notes = []
    for c in plan["configurations"]:
        spec = specs.get(c["method_id"])
        if not spec or c["method_id"] in ANCHORS:
            continue
        if isinstance(spec, dict) and "sets" in spec:
            notes += _add_sets(plan, box, register, endpoint, c, spec["sets"])
            continue
        if not isinstance(spec, dict) or not isinstance(spec.get("param"), str):
            raise ValueError(f"grid for {c['method_id']} must be {{'param': name, 'values': [...]}}, {{'param': name, 'factors': [...]}}"
                             " or {'sets': [{name: value, ...}, ...]}")
        param = spec["param"]
        base = c["params"].get(param, register.validate_params(c["method_id"], c["params"], endpoint).get(param))
        values = _grid_values(spec, base)
        if values is None:
            notes.append(f"{c['method_id']}: no parameter grid, because its {param} is not set in the plan (the engine derives "
                         "it from the data); set it to get a grid.")
            continue
        # the grid values belong to the method, not to one of them: the configuration is named after the method and its
        # label carries no value (expand_configurations appends each value to the label)
        named = (c["config_id"], c.get("label"))
        c["config_id"] = c["method_id"].lower()
        c["label"] = GRID_LABELS.get(c["method_id"], register.get(c["method_id"]).name)
        kept, refused = [], []
        for v in values:
            trial = dict(plan, sensitivity=plan.get("sensitivity", []) + [{"base_config_id": c["config_id"], "param": param, "values": [v]}])
            problems = [p for p in box.validate_plan(trial)["problems"] if p.startswith((f"sensitivity on {c['config_id']}:", f"sensitivity on {c['config_id']} ("))]
            (refused if problems else kept).append(v)
        if not kept:                       # no grid after all: the configuration keeps its own name
            c["config_id"], c["label"] = named
        if kept:
            plan.setdefault("sensitivity", []).append({"base_config_id": c["config_id"], "param": param, "values": kept})
            notes.append(f"{c['method_id']}: also run at {param} = {', '.join(_show(v) for v in kept)} (parameter grid around the "
                         f"base value {_show(base)}); change the grid or switch it off before confirming if these are not the values of interest.")
        if refused:
            notes.append(f"{c['method_id']}: grid value{'s' if len(refused) > 1 else ''} {param} = {', '.join(_show(v) for v in refused)} "
                         "left out: outside the range the method accepts.")
    return notes


def _add_sets(plan: dict, box, register: MethodRegister, endpoint: str, c: dict, sets: Any) -> list[str]:
    """Several settings changed together, run next to a configuration (the Studio's "try several settings"): each set
    maps parameter names to the values that replace the configuration's. A set that changes nothing or repeats another is
    dropped; a set the plan's gates refuse is left out and named."""
    if not isinstance(sets, list) or not all(isinstance(x, dict) and x and all(isinstance(k, str) for k in x) for x in sets):
        raise ValueError(f"sets for {c['method_id']} must be a list of {{name: value}} dicts, each changing at least one setting")
    try:
        full = register.validate_params(c["method_id"], c["params"], endpoint)
    except Exception:
        full = dict(c["params"])
    kept, refused, seen = [], [], set()
    for x in sets:
        key = json.dumps(x, sort_keys=True, default=str)
        if key in seen or all(c["params"].get(k, full.get(k)) == v for k, v in x.items()):
            continue
        seen.add(key)
        trial = dict(plan, sensitivity=plan.get("sensitivity", []) + [{"base_config_id": c["config_id"], "sets": [x]}])
        problems = [p for p in box.validate_plan(trial)["problems"] if p.startswith((f"sensitivity on {c['config_id']}:", f"sensitivity on {c['config_id']} ("))]
        (refused if problems else kept).append((x, problems))
    notes = []
    if kept:
        # as for a one-parameter grid: the configuration is named after the method and its label carries no value (the
        # example plan's "Power prior a0 = 0.5" would contradict a set with a0 = 0.25); each row's values are in its settings
        c["config_id"] = c["method_id"].lower()
        c["label"] = GRID_LABELS.get(c["method_id"], register.get(c["method_id"]).name)
        plan.setdefault("sensitivity", []).append({"base_config_id": c["config_id"], "sets": [x for x, _ in kept]})
        notes.append(f"{c['method_id']}: also run with {len(kept)} other set{'s' if len(kept) > 1 else ''} of settings: "
                     + "; ".join(", ".join(f"{k} = {_show(v)}" for k, v in x.items()) for x, _ in kept) + ".")
    for x, problems in refused:
        notes.append(f"{c['method_id']}: settings " + ", ".join(f"{k} = {_show(v)}" for k, v in x.items())
                     + " left out: " + problems[0].split(": ", 1)[-1])
    return notes


def _show(value: Any) -> str:
    """A parameter value in a label: numbers compactly, anything structured as JSON."""
    if isinstance(value, bool) or not isinstance(value, (int, float)):
        return value if isinstance(value, str) else json.dumps(value, separators=(",", ":"))
    return f"{value:g}"


# ------------------------------------------------------------------------------------------------ 4. results
def _summary(est: dict | None) -> dict | None:
    if not est:
        return None
    point = est.get("mean", est.get("estimate"))
    iv = est.get("interval") or {}
    return {"point": point, "lower": iv.get("lower"), "upper": iv.get("upper"), "interval_type": iv.get("type"),
            "sd": est.get("sd", est.get("se"))}


EFFECT = {"binary": ("p_control", "risk_difference"), "continuous": ("mean_control", "mean_difference"),
          "survival": ("rmst_control", "rmst_difference")}


def _table_order(plan: dict, register: MethodRegister, endpoint: str) -> list[tuple[dict, dict]]:
    """(configuration, grid) in table order: the plan's order, each base configuration together with its grid values,
    sorted by the value where every value is a number. grid = {"base_config_id", "param", "value", "settings"} or {}:
    param names the varied parameter(s), settings maps each of them to this configuration's value."""
    by_id = {c["config_id"]: c for c in plan["configurations"]}
    members: dict[str, list[tuple[dict, dict]]] = {}
    for s in plan.get("sensitivity", []):
        base = by_id[s["base_config_id"]]
        name = sensitivity_name(s)
        keys = list(dict.fromkeys(k for change in sensitivity_changes(s) for k in change))
        if s["base_config_id"] not in members:
            try:
                full = register.validate_params(base["method_id"], base.get("params"), endpoint)
            except Exception:
                full = {}
            own = {k: (base.get("params") or {}).get(k, full.get(k)) for k in keys}
            members[s["base_config_id"]] = [(base, {"base_config_id": None, "param": name,
                                                    "value": own if "sets" in s else own[s["param"]], "settings": own})]
        # this grid's configurations exactly as the runner names them: expand the base with this one grid. A plan may
        # split one parameter's grid over several entries; each configuration is listed once.
        listed = {c["config_id"] for c, _ in members[s["base_config_id"]]}
        for c, change in zip(expand_configurations({"configurations": [base], "sensitivity": [s]})[1:], sensitivity_changes(s)):
            if c["config_id"] not in listed:
                listed.add(c["config_id"])
                members[s["base_config_id"]].append((c, {"base_config_id": s["base_config_id"], "param": name,
                                                         "value": change if "sets" in s else change[s["param"]],
                                                         "settings": {k: c["params"].get(k) for k in keys}}))
    out = []
    for c in plan["configurations"]:
        family = members.get(c["config_id"], [(c, {})])
        if len({g.get("param") for _, g in family}) == 1 and all(_is_number(g.get("value")) for _, g in family):
            family = sorted(family, key=lambda cg: cg[1]["value"])
        out += family
    return out


def comparison_table(results: list[dict], plan: dict, dataset: dict, register: MethodRegister | None = None) -> list[dict]:
    """One row per executed configuration: the plan's order, a method's grid values next to its base configuration
    (role, base_config_id, grid_param, grid_value say which is which). Numbers are copied from the engine results."""
    register = register or MethodRegister()
    control_q, effect_q = EFFECT[dataset["endpoint"]["type"]]
    order = _table_order(plan, register, dataset["endpoint"]["type"])
    labels = {c["config_id"]: c.get("label", c["config_id"]) for c, _ in order}
    positions = {p["config_id"]: p for p in anchor_positions(results)}
    by_id = {r["config_id"]: r for r in results}
    rows = []
    for c, grid in order:
        r = by_id.get(c["config_id"], {"config_id": c["config_id"], "method_id": c["method_id"], "status": "not run"})
        # The runner marks a result that fails schema validation as failed but leaves its fields in place: numbers are
        # copied from results with status ok only (the explanation step applies the same rule).
        ok = r.get("status") == "ok"
        est = (r.get("estimates") or {}) if ok else {}
        b = (r.get("borrowing") or {}) if ok else {}
        comp = b.get("comparison") or {}
        dec = (r.get("decision_probabilities") or [None])[0] if ok else None
        pos = positions.get(c["config_id"], {}) if ok else {}
        rows.append({
            "config_id": c["config_id"], "method_id": c["method_id"], "label": labels[c["config_id"]],
            "role": c.get("role"), "base_config_id": grid.get("base_config_id"),
            "grid_param": grid.get("param"), "grid_value": grid.get("value"), "grid_settings": grid.get("settings"),
            "uses_covariates": _row_uses_covariates(register, c, r if ok else None, dataset), "status": r.get("status"),
            "error": r.get("error"),
            "control": _summary(est.get(control_q)), "effect": _summary(est.get(effect_q)),
            "control_quantity": control_q, "effect_quantity": effect_q,
            "decision_probability": dec.get("posterior_probability") if dec else None,
            "decision_rule": dec.get("name") if dec else None,
            "decision_quantity": dec.get("quantity") if dec else None,
            "decision_direction": dec.get("direction") if dec else None,
            "decision_threshold": dec.get("threshold") if dec else None,
            "weight": (b.get("weight") or {}).get("value"), "weight_definition": (b.get("weight") or {}).get("definition"),
            "borrowed_fraction": comp.get("borrowed_fraction"), "prior_ess_elir": comp.get("prior_ess_elir"),
            "prior_ess_vague": comp.get("vague_prior_ess_elir"), "prior_ess_full_pooling": comp.get("full_pooling_ess_elir"),
            "historical_total": comp.get("historical_events_total") if comp.get("ene_unit") == "events" else comp.get("historical_n_total"),
            "prior_predictive_p": (comp.get("prior_predictive") or {}).get("p_two_sided"),
            "position_between_anchors": pos.get("position_control_estimate"),
            "warnings": len(r.get("warnings") or []),
        })
    return rows


def prior_ess_unit(rows: list[dict]) -> str:
    """What the prior ESS of the table counts: events for the survival endpoint, patients otherwise."""
    return "events" if rows and rows[0].get("control_quantity") == "rmst_control" else "patients"


def prior_ess_note(rows: list[dict]) -> str:
    """The sentences under the compare-all table: what the prior ESS column counts and its two ends on this dataset."""
    unit = prior_ess_unit(rows)
    kind = "effective number of events (ENE)" if unit == "events" else "effective sample size (ELIR)"
    text = f"Prior ESS is the {kind} of the whole control prior a method ends up using, the vague prior included, in {unit}"
    r = next((r for r in rows if r.get("prior_ess_vague") is not None and r.get("prior_ess_full_pooling") is not None), None)
    if r is not None:
        n = r.get("historical_total")
        history = (f"all {n:g} historical control {unit}" if isinstance(n, (int, float)) and not isinstance(n, bool) and n > 0
                   else "all historical controls")
        text += f": {r['prior_ess_vague']:.1f} with no borrowing, {r['prior_ess_full_pooling']:.1f} with {history} at full weight"
    return (text + ". A dash means no ESS on this scale for that row. A method's own weight is defined differently from "
            "method to method, so weights are not set side by side here.")
