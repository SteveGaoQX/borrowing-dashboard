"""Deterministic plan builders (no agent). Used by the demo script, the dashboard fallback and the tests."""
from __future__ import annotations

import datetime as dt
from pathlib import Path

from .provenance import dataset_hash


def example_plan(dataset: dict, clinical_margin: float = 0.15, a0: float = 0.5, robust_weight: float = 0.2,
                 seed: int = 20261020, n_draws: int = 20000, plan_id: str | None = None, request_text: str | None = None,
                 include_sensitivity: bool = True, status: str = "draft", dataset_dir: Path | None = None) -> dict:
    """Anchors + fixed PP + NPP + rMAP + SAM on the same estimand, with a superiority rule and an a0 sensitivity grid."""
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
            {"config_id": "rmap", "method_id": "RMAP", "role": "comparator", "params": {"tau_prior": {"dist": "HalfNormal", "scale": 0.5}, "robust_weight": robust_weight},
             "label": f"Robust MAP (w_robust = {robust_weight})", "rationale": "Meta-analytic-predictive prior with a prespecified vague component."},
            {"config_id": "sam", "method_id": "SAM", "role": "comparator", "params": {"delta": clinical_margin, "informative_prior": "pooled_beta"},
             "label": f"SAM prior (delta = {clinical_margin})", "rationale": "Data-dependent mixture weight from a likelihood-ratio test at the clinical margin."},
        ]
    if has_hist and dataset.get("participant_level"):
        a_total = max(10, int(round(0.8 * dataset["current"]["control"]["n"])))
        cfgs.append({"config_id": f"pscl_a{a_total}", "method_id": "PSCL", "role": "comparator", "params": {"total_borrow": a_total},
                     "label": f"PS-integrated composite likelihood (A = {a_total})",
                     "rationale": "Propensity-score stratified borrowing of a prespecified number of external patients' worth of information (80% of the current control arm)."})
    plan = {
        "schema_version": "0.1", "plan_id": plan_id or f"example-{dataset['dataset_id']}",
        "request": {"text": request_text or "Example plan: compare the executable borrowing methods against the anchors on the same estimand.",
                    "received_at": dt.datetime.now().isoformat(timespec="seconds")},
        "dataset_ref": {"dataset_id": dataset["dataset_id"], "data_hash": dataset_hash(dataset, dataset_dir)},
        "estimand": {"quantities": ["p_control", "p_treatment", "risk_difference"], "treatment_prior": {"dist": "beta", "a": 1, "b": 1},
                     "control_vague_prior": {"dist": "beta", "a": 1, "b": 1}, "clinical_margin": clinical_margin},
        "configurations": cfgs,
        "decision_rules": [{"name": "superiority", "quantity": "risk_difference", "direction": "greater", "threshold": 0.0, "probability": 0.975}],
        "sensitivity": ([{"base_config_id": f"pp_a0_{a0}", "param": "a0", "values": [0.25, 0.75]}] if (has_hist and include_sensitivity) else []),
        "execution": {"seed": seed, "n_draws": n_draws, "credible_level": 0.95},
        "status": status, "missing_specifications": [], "unsupported_requests": [], "review_questions": [],
        "agent": {"backend": "none", "model": "deterministic example", "prompt_version": "n/a"},
    }
    return plan
