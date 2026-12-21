"""Cross-method comparison at run level: where each configuration sits between the two anchors of the same run.

Borrowing has no gold standard, so the platform reports every method against the same two reference points that every
run contains: NO_BORROW (current data only) and FULL_POOL (historical controls added with weight 1). For each
configuration we report, as a fraction of the no-borrowing -> full-pooling distance,
  position_control_estimate     of the control point estimate (rate for binary, mean for continuous, RMST at t* for survival; for binary
                                results position_p_control repeats it under its original name),
  position_decision_probability of the first decision rule's posterior probability (Bayesian methods only),
  precision_fraction            of the control posterior variance reduction (Bayesian methods only),
  ess_position                  of the ELIR prior ESS (engines that report borrowing.comparison.prior_ess_elir).
0 = behaves like no borrowing, 1 = like full pooling; outside [0, 1] = beyond the anchors (possible for data-dependent
methods that shrink the other way, or by Monte Carlo error). None = not computable for that configuration.
Per-configuration metrics (ELIR ESS, borrowed ESS, prior-predictive tail) come from the R engines
(engines/R/21_comparison_metrics.R) and live in each result's borrowing.comparison.
"""
from __future__ import annotations

import math
from typing import Any

ANCHOR_NO_BORROW = "NO_BORROW"
ANCHOR_FULL_POOL = "FULL_POOL"


def _point(summary: dict | None) -> float | None:
    if not summary:
        return None
    v = summary.get("mean", summary.get("estimate"))
    return float(v) if isinstance(v, (int, float)) and math.isfinite(float(v)) else None


def _sd(summary: dict | None) -> float | None:
    if not summary:
        return None
    v = summary.get("sd", summary.get("se"))
    return float(v) if isinstance(v, (int, float)) and math.isfinite(float(v)) else None


def _first_prob(r: dict) -> float | None:
    d = r.get("decision_probabilities") or []
    return float(d[0]["posterior_probability"]) if d else None


def _ess(r: dict) -> float | None:
    c = (r.get("borrowing") or {}).get("comparison") or {}
    v = c.get("prior_ess_elir")
    return float(v) if isinstance(v, (int, float)) else None


MIN_ANCHOR_GAP = {"p_control": 1e-3, "prob": 1e-3, "var": 1e-12, "ess": 1e-6}


def _frac(x: float | None, x0: float | None, x1: float | None, min_gap: float = 1e-12) -> float | None:
    """(x - x0) / (x1 - x0); None when an input is missing or the anchors are closer than min_gap (the position is then
    ill-conditioned: on data where the history and the current controls agree, the two anchors nearly coincide)."""
    if x is None or x0 is None or x1 is None or abs(x1 - x0) < min_gap:
        return None
    return (x - x0) / (x1 - x0)


def find_anchors(results: list[dict]) -> tuple[dict | None, dict | None]:
    ok = [r for r in results if r.get("status") == "ok"]
    nb = next((r for r in ok if r.get("method_id") == ANCHOR_NO_BORROW), None)
    fp = next((r for r in ok if r.get("method_id") == ANCHOR_FULL_POOL), None)
    return nb, fp


def anchor_positions(results: list[dict]) -> list[dict[str, Any]]:
    """One entry per configuration (failed ones included with None values and the error)."""
    nb, fp = find_anchors(results)
    anchors = {"no_borrow": nb["config_id"] if nb else None, "full_pool": fp["config_id"] if fp else None}
    out: list[dict[str, Any]] = []
    for r in results:
        row: dict[str, Any] = {"config_id": r["config_id"], "method_id": r.get("method_id"), "anchors": anchors,
                               "position_p_control": None, "position_control_estimate": None, "position_decision_probability": None,
                               "precision_fraction": None, "ess_position": None}
        if r.get("status") != "ok":
            row["note"] = "configuration failed"
            out.append(row)
            continue
        if not (nb and fp):
            row["note"] = "both anchors (NO_BORROW, FULL_POOL) must be in the run and succeed"
            out.append(row)
            continue
        e, e0, e1 = (x.get("estimates") or {} for x in (r, nb, fp))
        ctrl = next((k for k in ("p_control", "mean_control", "rmst_control") if k in e0), "p_control")   # binary rate, continuous mean, survival RMST
        pc, pc0, pc1 = (x.get(ctrl) for x in (e, e0, e1))
        # the estimate position needs the anchors to differ by more than a quarter of the no-borrowing posterior SD;
        # closer than that, Monte Carlo and prior-shape effects dominate the ratio
        gap_pc = max(MIN_ANCHOR_GAP["p_control"] if ctrl == "p_control" else 1e-12, 0.25 * (_sd(pc0) or 0.0))
        pos = _frac(_point(pc), _point(pc0), _point(pc1), gap_pc)
        row["position_control_estimate"] = pos
        row["position_p_control"] = pos if ctrl == "p_control" else None
        row["position_decision_probability"] = _frac(_first_prob(r), _first_prob(nb), _first_prob(fp), MIN_ANCHOR_GAP["prob"])
        sd, sd0, sd1 = _sd(pc), _sd(pc0), _sd(pc1)
        if None not in (sd, sd0, sd1) and "mean" in (pc or {}):
            row["precision_fraction"] = _frac(sd ** 2, sd0 ** 2, sd1 ** 2, MIN_ANCHOR_GAP["var"])
        row["ess_position"] = _frac(_ess(r), _ess(nb), _ess(fp), MIN_ANCHOR_GAP["ess"])
        notes = []
        p0, p1 = _point(pc0), _point(pc1)
        if p0 is not None and p1 is not None and abs(p1 - p0) < gap_pc:
            notes.append("anchors' control estimates coincide (history agrees with the current controls): estimate position undefined"
                         + ("; read the ESS position instead" if row["ess_position"] is not None else ""))
        if _ess(r) is None:
            notes.append("no ELIR ESS for this engine (no Beta- or normal-mixture effective prior)")
        elif _ess(nb) is None or _ess(fp) is None:   # NO_BORROW / FULL_POOL 2.0 on hdbayes report no ELIR ESS
            notes.append("the anchors report no ELIR ESS (engine hdbayes): ESS position undefined")
        if pc is None and r.get("decision_probabilities"):   # Bayesian without a control estimate (CWPP continuous)
            notes.append("no control-arm estimate: estimate and precision positions not defined")
        elif "mean" not in (pc or {}):
            notes.append("frequentist estimate: decision-probability and precision positions not defined")
        if notes:
            row["note"] = "; ".join(notes)
        out.append(row)
    return out


def comparison_summary(r: dict) -> dict[str, Any]:
    """The per-configuration block from the engine, flattened for tables and for the explanation facts."""
    c = (r.get("borrowing") or {}).get("comparison") or {}
    pp = c.get("prior_predictive") or {}
    out = {"prior_ess_elir": c.get("prior_ess_elir"), "borrowed_ess": c.get("borrowed_ess"), "borrowed_fraction": c.get("borrowed_fraction"),
           "prior_predictive_two_sided": pp.get("p_two_sided"), "prior_predictive_lower": pp.get("p_lower"), "prior_predictive_upper": pp.get("p_upper"),
           "prior_predictive_expected_x": pp.get("expected_x"), "prior_predictive_expected_mean": pp.get("expected_mean"),
           "sigma_ref": c.get("sigma_ref")}
    if c.get("ene_unit") == "events":   # survival: the ESS is the ENE; posterior ENE and the events borrowed against the no-borrowing reference
        out.update({"posterior_ene": c.get("posterior_ene"), "reference_posterior_ene": c.get("reference_posterior_ene"),
                    "borrowed_events": c.get("borrowed_events"), "prior_predictive_expected_events": pp.get("expected_events")})
    return out
