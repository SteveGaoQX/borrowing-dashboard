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
4. comparison_table: one row per configuration from the engine results (estimates, intervals, decision probability,
   borrowing, position between the anchors). Every number comes from an engine result.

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
from .plans import example_plan
from .register import MethodRegister
from .schemas import participant_level_path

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
    "COMMENSURATE": {"label": "Commensurate prior (register defaults)",
                     "rationale": "Hierarchical shrinkage of the current towards the historical control parameter; the commensurability is learned."},
}
# parameters for which the example plan chooses a value that the analyst should confirm
ANALYST_CHOICES = {
    "PP_FIXED": ("a0", "fixed discount of the historical data"),
    "SAM": ("delta", "clinical margin of the SAM likelihood-ratio test"),
    "PSCL": ("total_borrow", "number of external patients' worth of information to borrow"),
    "PS_SAM": ("delta", "clinical margin of the PS-SAM likelihood-ratio test"),
}


# ------------------------------------------------------------------------------------------------ 1. covariates
def _participants(dataset: dict, dataset_dir: Path | None) -> tuple[pd.DataFrame, dict] | None:
    pl = dataset.get("participant_level")
    if not pl:
        return None
    path = participant_level_path(dataset, dataset_dir)
    if path is None or not Path(path).exists():
        return None
    return pd.read_csv(path), pl["columns"]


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
def uses_covariates(register: MethodRegister, method_id: str) -> bool:
    return register.get(method_id).data_requirements.get("participant_level") is True


def method_overview(dataset: dict, register: MethodRegister | None = None, dataset_dir: Path | None = None,
                    covariates: dict | None = None) -> list[dict]:
    """Every register method: available on this dataset or not (with reasons), whether it uses covariates, and the
    covariate verdict's consequence for it."""
    register = register or MethodRegister()
    covariates = covariates or assess_covariates(dataset, dataset_dir)
    verdict = covariates["verdict"]
    rows = []
    for r in register.compatibility(dataset):
        cov = uses_covariates(register, r["method_id"])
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
                    seed: int = 20261020, n_draws: int = 20000) -> dict:
    """A draft plan with every compatible ready method (anchors first), each with register defaults or the platform's
    example values; `overrides` maps method_id -> params that replace them, `exclude` drops methods (e.g. slow MCMC
    engines for a quick look). The analyst-dependent choices are listed in review_questions."""
    register = register or MethodRegister()
    overrides = overrides or {}
    available = {r["method_id"] for r in register.compatibility(dataset) if r["compatible"]}
    plan = example_plan(dataset, clinical_margin=clinical_margin, include_sensitivity=False, dataset_dir=dataset_dir,
                        seed=seed, n_draws=n_draws, plan_id=f"compare-all-{dataset['dataset_id']}",
                        request_text=request_text or "Compare every available borrowing method on this dataset against the anchors.")
    present = {c["method_id"] for c in plan["configurations"]}
    example_params = {c["method_id"]: dict(c["params"]) for c in plan["configurations"]}   # before any override
    endpoint = dataset["endpoint"]["type"]
    skipped = []
    for mid in [m for m in register.ids() if m in available and m not in present]:
        meta = EXTRA_METHODS.get(mid, {"label": f"{register.get(mid).name} (register defaults)",
                                       "rationale": "Available on this dataset; run with the register's default parameters."})
        params = overrides.get(mid, {})
        try:
            register.validate_params(mid, params, endpoint)
        except Exception as e:   # a parameter without a default: the analyst has to choose it
            skipped.append({"method_id": mid, "reason": f"needs an analyst choice: {e}"})
            continue
        plan["configurations"].append({"config_id": mid.lower(), "method_id": mid, "role": "comparator", "params": dict(params),
                                       "label": meta["label"], "rationale": meta["rationale"]})
    plan["configurations"] = [c for c in plan["configurations"]
                              if c["method_id"] in available and (c["method_id"] in ANCHORS or c["method_id"] not in exclude)]
    questions = []
    for c in plan["configurations"]:
        if c["method_id"] in overrides:
            c["params"] = {**c["params"], **overrides[c["method_id"]]}
            c["rationale"] = c.get("rationale", "") + " Parameters " + ", ".join(sorted(overrides[c["method_id"]])) + " set by the analyst."
            # The example plan's label and configuration id name its own values ("Power prior a0 = 0.5", pp_a0_0.5), and an
            # added method's label says "register defaults". Once the analyst changes a parameter, both are rewritten from
            # the parameters that will run, so the table never attributes a result to values that were not executed.
            changed = {k: v for k, v in overrides[c["method_id"]].items()
                       if k not in example_params.get(c["method_id"], {}) or example_params[c["method_id"]][k] != v}
            if changed:
                c["config_id"] = c["method_id"].lower()
                c["label"] = (f"{register.get(c['method_id']).name} ("
                              + ", ".join(f"{k} = {_show(v)}" for k, v in sorted(changed.items())) + "; set by the analyst)")
        if c["method_id"] in ANALYST_CHOICES and c["method_id"] not in overrides:
            key, what = ANALYST_CHOICES[c["method_id"]]
            value = c["params"].get(key, register.validate_params(c["method_id"], c["params"], endpoint).get(key))
            questions.append(f"{c['method_id']}: {what} is set to {value} (platform example value); change it if the protocol says otherwise.")
    if plan["estimand"].get("clinical_margin") is not None and clinical_margin is None:
        questions.append(f"Clinical margin set to {plan['estimand']['clinical_margin']} (platform example value).")
    # a configuration the plan's gates refuse (e.g. survival NPP while the estimand includes log_hr) is left out with the
    # gates' reason instead of blocking the whole comparison; anchors are never dropped
    from .agent.tools import PlanningToolbox   # local import: agent.tools imports this module
    box = PlanningToolbox(dataset, register, dataset_dir=dataset_dir)
    for c in list(plan["configurations"]):
        if c["method_id"] in ANCHORS:
            continue
        own = re.compile(rf"(?<![A-Za-z0-9_])({re.escape(c['method_id'])}|{re.escape(c['config_id'])})(?![A-Za-z0-9_])")
        problems = [p for p in box.validate_plan(plan)["problems"] if own.search(p)]
        if problems:
            plan["configurations"].remove(c)
            skipped.append({"method_id": c["method_id"], "reason": "; ".join(problems)})
            questions = [q for q in questions if not q.startswith(c["method_id"] + ":")]
    plan["review_questions"] = questions + [f"{s['method_id']} is available but not included: {s['reason']}" for s in skipped]
    excluded = [m for m in exclude if m in available and m not in ANCHORS]
    if excluded:
        plan["review_questions"].append("Left out on request: " + ", ".join(excluded) + ".")
    plan["agent"] = {"backend": "none", "model": "deterministic screening (dynborrow.screening)", "prompt_version": "n/a"}
    return plan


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


def comparison_table(results: list[dict], plan: dict, dataset: dict, register: MethodRegister | None = None) -> list[dict]:
    """One row per configuration, in plan order. Numbers are copied from the engine results."""
    register = register or MethodRegister()
    control_q, effect_q = EFFECT[dataset["endpoint"]["type"]]
    labels = {c["config_id"]: c.get("label", c["config_id"]) for c in plan["configurations"]}
    positions = {p["config_id"]: p for p in anchor_positions(results)}
    by_id = {r["config_id"]: r for r in results}
    rows = []
    for c in plan["configurations"]:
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
            "uses_covariates": uses_covariates(register, c["method_id"]), "status": r.get("status"),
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
            "prior_predictive_p": (comp.get("prior_predictive") or {}).get("p_two_sided"),
            "position_between_anchors": pos.get("position_control_estimate"),
            "warnings": len(r.get("warnings") or []),
        })
    return rows
