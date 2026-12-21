"""Deterministic plan builders (no agent). Used by the demo script, the dashboard fallback and the tests."""
from __future__ import annotations

import datetime as dt
from pathlib import Path

from .provenance import dataset_hash
from .register import srec_data_issues


def pscl_default_total_borrow(dataset: dict) -> int:
    """PSCL's and PSKM's starting A: 80% of the current control arm, at most the number of external controls
    (Steve, 2026-12-19)."""
    n_ext = sum(int(h.get("n") or 0) for h in dataset.get("historical") or [])
    return min(int(round(0.8 * dataset["current"]["control"]["n"])), n_ext)


def example_plan(dataset: dict, clinical_margin: float | None = None, a0: float = 0.5, robust_weight: float = 0.2,
                 seed: int = 20261020, n_draws: int = 20000, plan_id: str | None = None, request_text: str | None = None,
                 include_sensitivity: bool = True, status: str = "draft", dataset_dir: Path | None = None) -> dict:
    """Anchors + fixed PP + NPP + rMAP + SAM on the same estimand, with a superiority rule and an a0 sensitivity grid; with
    participant-level records also PSCL and PS-SAM (codebase/methods/B4_ps_sam/HYPERPARAMS.md), and srEC on a continuous
    or survival endpoint (codebase/methods/B10_srec/HYPERPARAMS.md).

    Binary: rates and the risk difference with Beta(1, 1) priors; clinical_margin defaults to 0.15. Continuous
    (docs/design/CONTINUOUS_ENDPOINT.md): means and the mean difference with flat normal priors N(0, (100 sigma_ref)^2),
    sigma_ref = current-control sd; clinical_margin defaults to half of sigma_ref, also the SAM and PS-SAM delta.
    Survival (docs/design/SURVIVAL_ENDPOINT.md): anchors, the fixed power prior and SURV_EXNEX on the
    RMST at the default t*, Gamma(0.001, 0.001) hazard priors, the marginal log HR as a secondary quantity."""
    from .register import MethodRegister
    pin = lambda plan: MethodRegister().pin_plan(plan, dataset["endpoint"]["type"])   # the engine and method version it runs
    if dataset["endpoint"]["type"] == "survival":
        return pin(_example_plan_survival(dataset, a0, seed, n_draws, plan_id, request_text, include_sensitivity, status, dataset_dir))
    if dataset["endpoint"]["type"] == "continuous":
        return pin(_example_plan_continuous(dataset, clinical_margin, a0, robust_weight, seed, n_draws, plan_id, request_text,
                                            include_sensitivity, status, dataset_dir))
    clinical_margin = 0.15 if clinical_margin is None else clinical_margin
    has_hist = bool(dataset.get("historical"))
    cfgs = [{"config_id": "no_borrow", "method_id": "NO_BORROW", "role": "anchor_no_borrowing", "params": {}, "label": "No borrowing",
             "rationale": "Current control data only; reference for every borrowing result."}]
    if has_hist:
        cfgs += [
            {"config_id": "full_pool", "method_id": "FULL_POOL", "role": "anchor_full_pooling", "params": {}, "label": "Full pooling",
             "rationale": "Historical controls treated as exchangeable with the current controls (a0 = 1)."},
            {"config_id": f"pp_a0_{a0}", "method_id": "PP_FIXED", "role": "primary", "params": {"a0": a0}, "label": f"Power prior a0 = {a0}",
             "rationale": "Fixed discount chosen before seeing the current data."},
            {"config_id": "npp", "method_id": "NPP", "role": "comparator", "params": {"a0_prior": {"dist": "beta", "a": 1, "b": 1}}, "label": "Normalized power prior",
             "rationale": "Random discount, uniform prior on a0; adapts to prior-data conflict."},
            {"config_id": "rmap", "method_id": "RMAP", "role": "comparator", "params": {"tau_prior": {"dist": "HalfNormal", "scale": 1}, "robust_weight": robust_weight},
             "label": f"Robust MAP (w_robust = {robust_weight})", "rationale": "Meta-analytic-predictive prior with a prespecified vague component."},
            {"config_id": "sam", "method_id": "SAM", "role": "comparator", "params": {"delta": clinical_margin, "informative_prior": "pooled_beta"},
             "label": f"SAM prior (delta = {clinical_margin})", "rationale": "Data-dependent mixture weight from a likelihood-ratio test at the clinical margin."},
        ]
    if has_hist and dataset.get("participant_level"):
        a_total = pscl_default_total_borrow(dataset)
        cfgs.append({"config_id": f"pscl_a{a_total}", "method_id": "PSCL", "role": "comparator", "params": {"total_borrow": a_total},
                     "label": f"PS-integrated composite likelihood (A = {a_total})",
                     "rationale": "Propensity-score stratified borrowing of a prespecified number of external patients' worth of information (80% of the current control arm, at most the number of external controls)."})
        cfgs.append({"config_id": "ps_sam", "method_id": "PS_SAM", "role": "comparator", "params": {"delta": clinical_margin},
                     "label": f"PS-SAM prior (delta = {clinical_margin})",
                     "rationale": "Propensity-score-weighted external controls (trim [0.1, 0.9], scaled to their Kish effective sample size) as the informative part of a SAM prior; data-dependent weight from a likelihood-ratio test at the clinical margin."})
    plan = {
        "schema_version": "0.1", "plan_id": plan_id or f"example-{dataset['dataset_id']}",
        "request": {"text": request_text or "Example plan: compare the executable borrowing methods against the anchors on the same estimand.",
                    "received_at": dt.datetime.now().isoformat(timespec="seconds")},
        "dataset_ref": {"dataset_id": dataset["dataset_id"], "data_hash": dataset_hash(dataset, dataset_dir)},
        "estimand": {"quantities": ["p_control", "p_treatment", "risk_difference"], "treatment_prior": {"dist": "beta", "a": 1, "b": 1},
                     "control_vague_prior": {"dist": "beta", "a": 1, "b": 1}, "clinical_margin": clinical_margin},
        "configurations": cfgs,
        "decision_rules": [{"name": "superiority", "quantity": "risk_difference",
                            # an outcome where fewer events are better (death, adverse events) tests the other side
                            "direction": "greater" if dataset["endpoint"].get("direction", "higher_is_better") == "higher_is_better" else "less",
                            "threshold": 0.0, "probability": 0.975}],
        "sensitivity": ([{"base_config_id": f"pp_a0_{a0}", "param": "a0", "values": [0.25, 0.75]}] if (has_hist and include_sensitivity) else []),
        "execution": {"seed": seed, "n_draws": n_draws, "credible_level": 0.95},
        "status": status, "missing_specifications": [], "unsupported_requests": [], "review_questions": [],
        "agent": {"backend": "none", "model": "deterministic example", "prompt_version": "n/a"},
    }
    return pin(plan)


def _example_plan_continuous(dataset: dict, clinical_margin: float | None, a0: float, robust_weight: float, seed: int, n_draws: int,
                             plan_id: str | None, request_text: str | None, include_sensitivity: bool, status: str,
                             dataset_dir: Path | None) -> dict:
    sigma_ref = float(dataset["current"]["control"]["sd"])
    margin = float(f"{0.5 * sigma_ref:.4g}") if clinical_margin is None else clinical_margin
    flat = {"dist": "normal", "mean": 0, "sd": float(f"{100 * sigma_ref:.6g}")}
    has_hist = bool(dataset.get("historical"))
    higher = dataset["endpoint"].get("direction", "higher_is_better") == "higher_is_better"
    cfgs = [{"config_id": "no_borrow", "method_id": "NO_BORROW", "role": "anchor_no_borrowing", "params": {}, "label": "No borrowing",
             "rationale": "Current control data only; reference for every borrowing result."}]
    if has_hist:
        cfgs += [
            {"config_id": "full_pool", "method_id": "FULL_POOL", "role": "anchor_full_pooling", "params": {}, "label": "Full pooling",
             "rationale": "Historical controls treated as exchangeable with the current controls (a0 = 1)."},
            {"config_id": f"pp_a0_{a0}", "method_id": "PP_FIXED", "role": "primary", "params": {"a0": a0}, "label": f"Power prior a0 = {a0}",
             "rationale": "Fixed discount chosen before seeing the current data."},
            {"config_id": "npp", "method_id": "NPP", "role": "comparator", "params": {"a0_prior": {"dist": "beta", "a": 1, "b": 1}}, "label": "Normalized power prior",
             "rationale": "Random discount, uniform prior on a0; adapts to prior-data conflict."},
            # no robust MAP here: on a continuous endpoint the centre of its intercept prior has no default and the
            # analyst chooses it (RMAP 1.6), so the example cannot run it without choosing for them
            {"config_id": "sam", "method_id": "SAM", "role": "comparator", "params": {"delta": margin, "informative_prior": "pooled_normal"},
             "label": f"SAM prior (delta = {margin:g})", "rationale": "Data-dependent mixture weight from a likelihood-ratio test at the clinical margin."},
        ]
    if has_hist and dataset.get("participant_level"):
        a_total = pscl_default_total_borrow(dataset)
        cfgs.append({"config_id": f"pscl_a{a_total}", "method_id": "PSCL", "role": "comparator", "params": {"total_borrow": a_total},
                     "label": f"PS-integrated composite likelihood (A = {a_total})",
                     "rationale": "Propensity-score stratified borrowing of a prespecified number of external patients' worth of information (80% of the current control arm, at most the number of external controls)."})
        cfgs.append({"config_id": "ps_sam", "method_id": "PS_SAM", "role": "comparator", "params": {"delta": margin},
                     "label": f"PS-SAM prior (delta = {margin:g})",
                     "rationale": "Propensity-score-weighted external controls (trim [0.1, 0.9], scaled to their Kish effective sample size) as the informative part of a SAM prior; data-dependent weight from a likelihood-ratio test at the clinical margin."})
        if not srec_data_issues(dataset):
            cfgs.append(_srec_config())
    return {
        "schema_version": "0.1", "plan_id": plan_id or f"example-{dataset['dataset_id']}",
        "request": {"text": request_text or "Example plan: compare the executable borrowing methods against the anchors on the same estimand.",
                    "received_at": dt.datetime.now().isoformat(timespec="seconds")},
        "dataset_ref": {"dataset_id": dataset["dataset_id"], "data_hash": dataset_hash(dataset, dataset_dir)},
        "estimand": {"quantities": ["mean_control", "mean_treatment", "mean_difference"], "treatment_prior": dict(flat),
                     "control_vague_prior": dict(flat), "clinical_margin": margin},
        "configurations": cfgs,
        "decision_rules": [{"name": "superiority", "quantity": "mean_difference", "direction": "greater" if higher else "less",
                            "threshold": 0.0, "probability": 0.975}],
        "sensitivity": ([{"base_config_id": f"pp_a0_{a0}", "param": "a0", "values": [0.25, 0.75]}] if (has_hist and include_sensitivity) else []),
        "execution": {"seed": seed, "n_draws": n_draws, "credible_level": 0.95},
        "status": status, "missing_specifications": [], "unsupported_requests": [], "review_questions": [],
        "agent": {"backend": "none", "model": "deterministic example", "prompt_version": "n/a"},
    }



def _srec_config() -> dict:
    """srEC (review row B10) with the register defaults: Eq. (4) SE on a continuous endpoint, a 50-resample bootstrap on a
    survival endpoint (codebase/methods/B10_srec/HYPERPARAMS.md)."""
    return {"config_id": "srec", "method_id": "SREC", "role": "comparator", "params": {}, "label": "srEC selective borrowing",
            "rationale": "Trial-only doubly robust estimate augmented with the external controls whose estimated bias is zero (adaptive lasso on per-patient bias terms); falls back to the trial-only estimate when none is kept."}


# vague Gamma prior of every interval hazard (shape 0.001: worth 0.001 events per interval; rate in exposure units)
SURVIVAL_VAGUE_PRIOR = {"dist": "gamma", "shape": 0.001, "rate": 0.001}


def _example_plan_survival(dataset: dict, a0: float, seed: int, n_draws: int, plan_id: str | None, request_text: str | None,
                           include_sensitivity: bool, status: str, dataset_dir: Path | None) -> dict:
    has_hist = bool(dataset.get("historical"))
    cfgs = [{"config_id": "no_borrow", "method_id": "NO_BORROW", "role": "anchor_no_borrowing", "params": {}, "label": "No borrowing",
             "rationale": "Current trial only (proportional hazards, the power prior's model at a0 = 0); reference for every borrowing result."}]
    if has_hist:
        cfgs += [
            {"config_id": "full_pool", "method_id": "FULL_POOL", "role": "anchor_full_pooling", "params": {}, "label": "Full pooling",
             "rationale": "Historical controls treated as exchangeable with the current controls in every interval (a0 = 1)."},
            {"config_id": f"pp_a0_{a0}", "method_id": "PP_FIXED", "role": "primary", "params": {"a0": a0}, "label": f"Power prior a0 = {a0}",
             "rationale": "Fixed discount of the historical interval likelihoods, chosen before seeing the current data."},
        ]
        from .survival import survival_param_issues
        if len(dataset["endpoint"]["time_breaks"]) >= 3 and not survival_param_issues("SURV_EXNEX", {"ex_probability": 0.5}, dataset, n_draws):
            cfgs.append({"config_id": "surv_exnex", "method_id": "SURV_EXNEX", "role": "comparator", "params": {"ex_probability": 0.5},
                         "label": "Survival EXNEX (ex_probability = 0.5)",
                         "rationale": ("Interval-specific exchangeability with the single historical study (RN2020's EXNEX, the EX part being "
                                       "that study's own estimate per interval): borrowing stops in the intervals where the current control "
                                       "conflicts; NEX centre = the study's estimate, NEX sd 1."
                                       if len(dataset.get("historical", [])) == 1 else
                                       "Interval-specific exchangeability (RN2020): borrowing stops in the intervals where the current control "
                                       "conflicts; documented defaults (NEX centre = MAP prior mean, NEX sd 1, RN2020 hyperpriors).")})
        if dataset.get("participant_level") and not srec_data_issues(dataset):
            cfgs.append(_srec_config())
    higher = dataset["endpoint"].get("direction", "higher_is_better") == "higher_is_better"
    return {
        "schema_version": "0.1", "plan_id": plan_id or f"example-{dataset['dataset_id']}",
        "request": {"text": request_text or "Example plan: compare the executable borrowing methods against the anchors on the RMST difference at the default t*.",
                    "received_at": dt.datetime.now().isoformat(timespec="seconds")},
        "dataset_ref": {"dataset_id": dataset["dataset_id"], "data_hash": dataset_hash(dataset, dataset_dir)},
        "estimand": {"quantities": ["rmst_control", "rmst_treatment", "rmst_difference", "survival_control", "survival_treatment", "log_hr"],
                     "treatment_prior": dict(SURVIVAL_VAGUE_PRIOR), "control_vague_prior": dict(SURVIVAL_VAGUE_PRIOR), "clinical_margin": None,
                     "t_star": None, "log_hr_prior": {"dist": "normal", "mean": 0, "sd": 10}},
        "configurations": cfgs,
        "decision_rules": [{"name": "rmst_superiority", "quantity": "rmst_difference", "direction": "greater" if higher else "less", "threshold": 0.0, "probability": 0.975},
                           {"name": "hazard_reduction", "quantity": "log_hr", "direction": "less" if higher else "greater", "threshold": 0.0}],
        "sensitivity": ([{"base_config_id": f"pp_a0_{a0}", "param": "a0", "values": [0.25, 0.75]}] if (has_hist and include_sensitivity) else []),
        "execution": {"seed": seed, "n_draws": n_draws, "credible_level": 0.95},
        "status": status, "missing_specifications": [], "unsupported_requests": [], "review_questions": [],
        "agent": {"backend": "none", "model": "deterministic example", "prompt_version": "n/a"},
    }
