"""Plain-Python side of the Studio dashboard (app/studio.py): no Shiny here, so every rule is tested directly.

- the method catalogue in plain words (standard names, one sentence on how each method borrows);
- typical run times, so the page can say how long a method takes before it is run;
- the covariate question asked up front, and which methods each answer keeps;
- a suggested starting set of methods, from the design of the data only (endpoint, number of external studies,
  covariates), never from its outcomes;
- the values an analyst must choose (a fixed discount, a clinically significant difference, a borrowing amount), with
  what they mean;
- the plan options a selection maps to (screening.comparison_plan: exclude, overrides, decision cut-off);
- the read-out of a comparison: which methods meet the decision rule, every number copied from the engine results;
- the assistant: its instructions, the context it reads, the actions it may propose, and the check of its reply
  (numbers about results must be references the program fills in, as in the explanation step).
"""
from __future__ import annotations

import functools
import json
import math
import re
from typing import Any

from ..register import MethodRegister
from ..survival import pskm_tau_limit
from ..screening import (
    ANALYST_CHOICES,
    ANCHORS,
    AUC_POOR_OVERLAP,
    DEFAULT_GRIDS,
    OUTSIDE_SUPPORT_POOR,
    POWER_PRIOR_METHODS,
    SMD_NEGLIGIBLE,
    SMD_SUBSTANTIAL,
    UNSET_DEFAULTS,
    covariates_possible,
)

# ---------------------------------------------------------------------------------------------- method catalogue
# Standard names (as the literature calls the methods) and one sentence on how each one borrows.
METHOD_INFO: dict[str, dict[str, str]] = {
    "NO_BORROW": {"name": "No borrowing", "short": "No borrowing",
        "how": "Uses only the current trial's controls. Every other method is read against it."},
    "FULL_POOL": {"name": "Full pooling", "short": "Full pooling",
        "how": "Counts every external control as if it were in the current trial: the opposite end from no "
               "borrowing."},
    "PP_FIXED": {"name": "Power prior (fixed a0)", "short": "Fixed power prior",
        "how": "Discounts the external data by a fixed factor a0 that you choose. It does not react when the "
               "external and current controls disagree."},
    "NPP": {"name": "Normalized power prior", "short": "NPP",
        "how": "Puts a prior on the discount factor a0 and lets the data update it: a0 falls when the external and "
               "current controls conflict, but even when they agree it does not reach full borrowing."},
    "RMAP": {"name": "Robust MAP prior", "short": "Robust MAP",
        "how": "A meta-analysis of the external studies predicts the current control (the "
               "meta-analytic-predictive, MAP, prior), mixed with a vague component; when the current controls "
               "disagree with the prediction, the data shift weight towards the vague component. A robust weight of "
               "0 gives the plain MAP prior, which approximately equals fitting a hierarchical model to all control "
               "arms (exactly so for the exact MAP prior; Schmidli et al. 2014). With one external study there is no "
               "meta-analysis: the study itself is the informative part. With participant-level covariates the same "
               "is done on regressions (hdbayes), and with one study the slopes then always come from that study."},
    "EB_RMAP": {"name": "Empirical Bayes robust MAP prior (EB-rMAP)", "short": "EB-rMAP",
        "how": "The robust MAP prior, but the weight of the vague component is not fixed in advance: it is the "
               "smallest weight that makes the current controls compatible enough with the prior (prior predictive "
               "p-value at least γ). Current controls close to the prediction keep all of the MAP prior; the further "
               "away they are, the more weight goes to the vague component. Bayesian."},
    "LEAP": {"name": "Latent exchangeability prior (LEAP)", "short": "LEAP",
        "how": "Decides patient by patient: each external patient either resembles the current trial's patients "
               "(same regression on the covariates) or belongs to a separate group with its own regression. The "
               "share that resembles them is learned from the data, capped so that the external patients cannot "
               "outweigh the current trial. Needs patient records with covariates. Bayesian."},
    "SAM": {"name": "Self-adapting mixture (SAM) prior", "short": "SAM",
        "how": "Mixes the external information with a vague prior. The weight is a smooth function of a likelihood "
               "ratio on the current controls: 'same as the external estimate' against 'off by the clinically "
               "significant difference δ'. Nothing is accepted or rejected."},
    "COMMENSURATE": {"name": "Commensurate prior", "short": "Commensurate",
        "how": "Pulls the current control towards the external one; how strongly is learned from how close the two "
               "are."},
    "DISCOUNT_PRIOR": {"name": "Bayesian discount prior", "short": "Bayesian discount prior",
        "how": "Compares the current and external controls with a two-sided posterior tail probability (it behaves "
               "like a p-value: near 1 when they look alike, but not the probability that they agree) and turns it "
               "into the power-prior weight through a discount function (Weibull by default)."},
    "EB_PP": {"name": "Empirical Bayes power prior", "short": "EB power prior",
        "how": "A power prior whose discount is set from the data: the value that makes the current control mean most "
               "likely (empirical Bayes). Full borrowing when the current and external means are within their combined "
               "standard error of each other, less the further apart they are. Several external studies are combined "
               "into one with one common discount. Continuous outcomes only. Bayesian."},
    "ELASTIC_PRIOR": {"name": "Elastic prior (step)", "short": "Elastic prior",
        "how": "Measures how far the current controls are from the external ones (a chi-square, t or log-rank statistic scaled "
               "by sample size) and uses the external posterior as the control prior when that is below a threshold, "
               "the vague prior when above. The threshold is the q0 quantile of the statistic for agreeing controls."},
    "TEST_THEN_POOL": {"name": "Test-then-pool", "short": "Test-then-pool",
        "how": "Tests whether the two sets of controls differ: pools them when the test does not reject (which does "
               "not show that they agree), otherwise uses the current trial only. Frequentist."},
    "PSCL": {"name": "Propensity score-integrated composite likelihood (PSCL)", "short": "PSCL",
        "how": "Groups patients into propensity-score strata and borrows up to a number of external patients' worth "
               "of information that you set, allocated by how well the populations overlap and capped in each "
               "stratum. The amount does not react to a difference in outcomes. Frequentist."},
    "PSKM": {"name": "Propensity score-stratified Kaplan-Meier (PSKM)", "short": "PSKM",
        "how": "Groups patients into propensity-score strata and adds up to a number of external patients' worth of "
               "controls that you set to each stratum's control Kaplan-Meier curve, allocated by how well the "
               "populations overlap. Compares survival and RMST at a time point you set, with a stratified log-rank "
               "test. The amount does not react to a difference in outcomes. Frequentist."},
    "PS_PP": {"name": "Propensity score-integrated power prior", "short": "PS power prior",
        "how": "Groups patients into propensity-score strata and borrows up to a number of external patients' worth "
               "of information that you set, as PSCL does, through a power prior on each stratum's external controls "
               "(the power fixed by that amount). The amount does not react to a difference in outcomes. Bayesian."},
    "PS_SAM": {"name": "PS-SAM prior", "short": "PS-SAM",
        "how": "The SAM prior built from external controls re-weighted by propensity score to resemble the current "
               "controls."},
    "ADJ_REG": {"name": "Covariate-adjusted regression", "short": "Adjusted regression",
        "how": "Regression on the covariates with the external controls included, averaged over the current trial's "
               "patients. A frequentist benchmark."},
    "SREC": {"name": "Selective borrowing of external controls (srEC)", "short": "srEC",
        "how": "Drops the external controls whose estimated bias is not zero, then combines the rest with the trial by a "
               "doubly robust estimator."},
    "TAN_TWO_STEP": {"name": "Tan two-step hybrid control arm", "short": "Tan two-step",
        "how": "Compares the external controls with the current controls in a Cox model, turns their hazard ratio into one "
               "weight for every external control (1 when they agree, smaller the more they differ; c sets how fast), "
               "then compares treatment with the weighted controls in a second Cox model. Frequentist."},
    "CWPP": {"name": "Case-weighted power prior", "short": "Case-weighted PP",
        "how": "Gives every external control its own weight: how typical its outcome is under the current trial's model, "
               "given its covariates. Survival: a weight in each time interval, all weights shrink when the external "
               "controls look atypical overall, a covariate-adjusted hazard ratio, frequentist fit. Continuous (the RWD_lang "
               "code): the weights are used as they are, in a Bayesian weighted linear model."},
    "SURV_EXNEX": {"name": "Robust MAP prior for survival (EXNEX per interval)", "short": "EXNEX (survival)",
        "how": "A MAP prior for the control hazard in each time interval. In each interval the current control is "
               "exchangeable with the external data with a preset probability that the data update; otherwise it gets a "
               "weak prior of its own (by default centred on the external estimate)."},
    # not runnable in the Studio yet: only their names show, under 'Not listed here'
    "PS_COMMENSURATE": {"name": "Propensity score commensurate prior", "short": "PS commensurate",
        "how": "Brings in the external controls by propensity-score weights (default) or by matching them to the "
               "current patients, then borrows them through a commensurate prior, which borrows less when the "
               "control outcomes disagree. Bayesian."},
    "COMMENSURATE_SURV": {"name": "Commensurate prior (piecewise-exponential survival)", "short": "Commensurate (survival)",
        "how": "Splits follow-up into intervals with a constant hazard in each. The current control's log hazards are "
               "centred on the external controls', with one commensurability parameter learned from the data: the "
               "more the two disagree, the less is borrowed. The treatment effect is a hazard ratio (proportional "
               "hazards). Bayesian."},
    "BHM_EXNEX": {"name": "EXNEX prior (external studies may also be non-exchangeable)", "short": "EXNEX",
        "how": ""},
    "MEM": {"name": "Multisource exchangeability model (MEM)", "short": "MEM",
        "how": ""},
}

FREQUENTIST = {"TEST_THEN_POOL", "PSCL", "ADJ_REG", "PSKM", "SREC", "TAN_TWO_STEP", "CWPP"}


def method_name(method_id: str, register: MethodRegister | None = None) -> str:
    if method_id in METHOD_INFO:
        return METHOD_INFO[method_id]["name"]
    try:
        return (register or MethodRegister()).get(method_id).name
    except Exception:
        return method_id


def method_how(method_id: str) -> str:
    return METHOD_INFO.get(method_id, {}).get("how", "")


# ---------------------------------------------------------------------------------------------- run times
# Typical wall-clock time of one fit, measured on this MacBook on 2026-11-23 (runs/compare_all/*/record.json,
# provenance.runtime_s): the analytic and quadrature engines take about 2 seconds each (four run side by side), RMAP and
# the propensity-score methods about 3; SURV_EXNEX (JAGS) on Rockfish in about a minute and a half. Rockfish times exclude
# any wait in the cluster's queue. COMMENSURATE (psborrow2, CmdStan), measured on the Mac mini on 2026-12-18 with the
# compiled program cached: about 15 s binary (covariates, pseudo-patient rows) and 7 s continuous; the first fit of a
# model compiles it, about 3 s more (COMMENSURATE_FIRST_COMPILE).
TYPICAL_SECONDS = {"RMAP": 3, "EB_RMAP": 8, "LEAP": 40, "PSCL": 3, "PS_PP": 10, "PS_SAM": 3, "ADJ_REG": 3, "PSKM": 3, "COMMENSURATE": 15, "PS_COMMENSURATE": 10, "SURV_EXNEX": 90, "COMMENSURATE_SURV": 10}
COMMENSURATE_SECONDS = {"binary": 15, "continuous": 7}
# SREC on the Mac mini, 2026-12-20, 300 trial + 300 external patients, one core: continuous 0.3 s per fit (Eq. (4) SE: one
# fit; the bootstrap option: n_boot + 1 fits); survival 11.7 s per srEC_Surv fit at n_grid 10, and the default runs
# n_boot + 1 = 51 fits, about 10 minutes (Skipjack's cores are slower: 29 s per fit there).
SREC_SECONDS = {"continuous": 2, "survival": 600}
# CWPP continuous on the Mac mini, 2026-12-21, synthetic_pscl_continuous_imbalanced_v1 (150 trial + 300 external): the
# Gibbs draws and Box p-values about 3 s, Stan about 2 s with the program compiled (the first fit compiles it, about 10 s)
CWPP_CONTINUOUS_SECONDS = 6
# PP_FIXED / NPP on survival (hdbayes, CmdStan), Mac mini 2026-12-20, synthetic_survival_v1, 20,000 draws: PP_FIXED about
# 6 s; NPP about 30 s the first time for an external data set (log C(a0) on 19 a0 values), about 5 s after that.
POWER_PRIOR_SURVIVAL_SECONDS = {"PP_FIXED": 6, "NPP": 30}
# NPP on binary (hdbayes glm.npp), Mac mini 2026-12-21, 20,000 draws: the first fit on an external data set computes
# log C(a0) per study (two studies about 40 s, three about 50 s, eight about 275 s), later fits reuse it (about 2 s).
POWER_PRIOR_BINARY_SECONDS = {"NPP": 40}
COMMENSURATE_FIRST_COMPILE = 3
# The calculation from the summaries (data_route.py: a dataset without usable participant-level records), Mac mini
# 2026-12-21, rbest_as_placebo and rbest_crohn, 8,000 draws: analytic and quadrature about 1.3 s; COMMENSURATE binary
# rstan (our Stan program on the counts, compiled program cached) about 2 s, continuous quadrature about 1 s;
# COMMENSURATE_SURV rstan on synthetic_survival_v1 about 2 s.
SUMMARY_SECONDS = {"COMMENSURATE": 3, "COMMENSURATE_SURV": 3}


def _default_engine(method_id: str, register: MethodRegister, endpoint: str | None) -> str | None:
    """The engine a method runs with by default on this endpoint: the default of `engine` in the register's parameter
    schema for that endpoint (PP_FIXED and NPP: hdbayes on every endpoint). Read from the schema,
    not by validating empty parameters, which fails for a method with a required parameter (PP_FIXED's a0)."""
    try:
        schema = register.get(method_id).params_schema_for(endpoint) or {}
    except Exception:
        return None
    return ((schema.get("properties") or {}).get("engine") or {}).get("default")


def typical_runtime(method_id: str, register: MethodRegister, endpoint: str | None = None,
                    dataset: dict | None = None) -> dict[str, Any]:
    """{'seconds', 'label', 'remote'}: how long one fit usually takes and whether it runs on the cluster (COMMENSURATE:
    with its compiled program cached; the label adds the first compile). With the dataset, a method whose engine
    follows the data (data_route.py) is timed with the engine the plan would pin."""
    engine = _default_engine(method_id, register, endpoint)
    summary = False
    if dataset is not None:
        from ..data_route import RECORDS_ENGINE, routed_engine
        routed = routed_engine(method_id, dataset, {})
        if routed:
            engine, summary = routed, routed != RECORDS_ENGINE[method_id]
    try:
        site = register.get(method_id).site_for(engine)
    except Exception:
        site = "local"
    seconds = TYPICAL_SECONDS.get(method_id, 2)
    if summary:
        seconds = SUMMARY_SECONDS.get(method_id, 2)
        label = f"≈{seconds} s"
        if method_id in ("COMMENSURATE", "COMMENSURATE_SURV") and engine == "rstan":
            label += f" (+{COMMENSURATE_FIRST_COMPILE} s first run)"
        remote = site == "rockfish"
        if remote:
            label += " · cluster"
        return {"seconds": seconds, "label": label, "remote": remote}
    if method_id == "COMMENSURATE":
        seconds = COMMENSURATE_SECONDS.get(endpoint or "binary", TYPICAL_SECONDS["COMMENSURATE"])
    if method_id == "SREC":
        seconds = SREC_SECONDS.get(endpoint or "continuous", 2)
    if method_id == "CWPP" and endpoint == "continuous":
        seconds = CWPP_CONTINUOUS_SECONDS
    if endpoint == "survival" and engine == "hdbayes":
        seconds = POWER_PRIOR_SURVIVAL_SECONDS.get(method_id, seconds)
    if endpoint in (None, "binary") and engine == "hdbayes":
        seconds = POWER_PRIOR_BINARY_SECONDS.get(method_id, seconds)
    remote = site == "rockfish"
    if seconds < 60:
        label = f"≈{seconds} s"
    else:
        label = f"≈{seconds / 60:.1f} min".replace(".0 min", " min")
    if method_id == "COMMENSURATE":
        label += f" (+{COMMENSURATE_FIRST_COMPILE} s first run)"
    if remote:
        label += " · cluster"
    return {"seconds": seconds, "label": label, "remote": remote}


def calculation_words(result: dict | None) -> str | None:
    """The results page's one sentence on what a routed method was fitted to (result.calculation, data_route.py): the
    participant-level records, or the summaries and what that calculation does differently; plus why records in the
    dataset were not used. None for other methods and for results from before the calculation was recorded."""
    calc = (result or {}).get("calculation")
    if not isinstance(calc, dict) or calc.get("route") not in ("records", "summary"):
        return None
    from ..data_route import calculation_text
    endpoint = (result or {}).get("endpoint") or calc.get("endpoint")
    text = calculation_text(calc["route"], result.get("method_id"), endpoint, calc.get("engine"))
    if calc.get("records_not_used"):
        text += f" The participant-level records were not used: {calc['records_not_used']}."
    return text


def batch_seconds(method_ids: list[str], register: MethodRegister, workers: int = 4, endpoint: str | None = None,
                  dataset: dict | None = None) -> int:
    """Rough time of one run of these methods (local fits in parallel batches, cluster fits in parallel with them)."""
    rts = [typical_runtime(m, register, endpoint, dataset) for m in method_ids]
    local = [r["seconds"] for r in rts if not r["remote"]]
    remote = [r["seconds"] for r in rts if r["remote"]]
    t_local = sum(sorted(local, reverse=True)[i] for i in range(0, len(local), max(workers, 1))) if local else 0
    return int(max(t_local, max(remote) if remote else 0))


# ---------------------------------------------------------------------------------------------- covariates
COVARIATE_MODES = {"adjust": "Covariate-adjusted", "ignore": "Outcome-based", "both": "Both"}  # Steve 2026-11-30
# How a method uses the covariates; every other method compares the external controls as they are.
ADJUSTMENT = {"LEAP": "regression-adjusted", "PSCL": "PS-stratified", "PSKM": "PS-stratified", "PS_SAM": "PS-weighted", "ADJ_REG": "regression-adjusted", "PS_PP": "PS-stratified",
              "SREC": "regression-adjusted (AIPW)", "PS_COMMENSURATE": "PS-weighted or matched", "CWPP": "regression-adjusted (PH model)"}


# methods whose covariates can be optional: adjusted only in a result that fitted them, and before a run only on an
# endpoint where the register's participant_level is 'optional' (Method.participant_level: COMMENSURATE, RMAP,
# PP_FIXED, NPP and the anchors NO_BORROW and FULL_POOL on every endpoint)
ADJUSTMENT_OPTIONAL = {"COMMENSURATE": "regression-adjusted", "RMAP": "regression-adjusted", "PP_FIXED": "regression-adjusted", "NPP": "regression-adjusted",
                       "NO_BORROW": "regression-adjusted", "FULL_POOL": "regression-adjusted"}


@functools.lru_cache(maxsize=None)
def _optional_on(method_id: str, endpoint: str | None) -> bool:
    """participant_level is 'optional' for this method on this endpoint (a per-endpoint entry needs the endpoint)."""
    try:
        return MethodRegister().get(method_id).participant_level(endpoint) == "optional"
    except Exception:
        return False


def _endpoint(dataset: dict | None) -> str | None:
    return ((dataset or {}).get("endpoint") or {}).get("type")


def optional_adjusted(method_id: str, uses_covariates: bool | None = None, mode: str | None = None,
                      dataset: dict | None = None) -> bool:
    """Whether a method whose covariates are optional is adjusted: after a run, as the result row says
    (`uses_covariates`, screening.comparison_table); before, as the analyst's covariate answer says (run_options
    passes adjust = mode != 'ignore', so 'adjust' and 'both' fit covariates) where its covariates are optional: PP_FIXED
    and NPP only where the register's participant_level for the endpoint is 'optional' and they can fit them on the
    dataset (screening.covariates_possible; without the dataset, not adjusted)."""
    if method_id not in ADJUSTMENT_OPTIONAL:
        return False
    if uses_covariates is not None:
        return bool(uses_covariates)
    if method_id in POWER_PRIOR_METHODS and not (_optional_on(method_id, _endpoint(dataset)) and covariates_possible(method_id, dataset)):
        return False
    return mode in ("adjust", "both")


def adjustment_label(method_id: str, uses_covariates: bool | None = None, mode: str | None = None,
                     dataset: dict | None = None) -> str:
    """How a method treats covariates. For a method whose covariates are optional, pass the result row's
    `uses_covariates` after a run, or the analyst's covariate answer `mode` (and the dataset) before one."""
    if optional_adjusted(method_id, uses_covariates, mode, dataset):
        return ADJUSTMENT_OPTIONAL[method_id]
    if method_id == "CWPP" and _endpoint(dataset) == "continuous":
        return "regression-adjusted (linear model)"
    return ADJUSTMENT.get(method_id, "unadjusted")


def covariate_question(cov: dict | None) -> dict | None:
    """The covariate question asked before any method is chosen, or None when the data have no patient-level covariates.
    Default answer: compare both when the external controls differ from the current trial on a covariate, otherwise
    don't adjust."""
    if not cov or not cov.get("participant_level_available") or not cov.get("covariates"):
        return None
    verdict = cov.get("verdict")
    worst = max(cov.get("balance") or [], key=lambda b: abs(b.get("smd") or 0), default=None)
    if worst and verdict in ("moderate", "substantial"):
        why = (f"The external controls differ from the current trial on {worst['covariate']} "
               f"(standardized difference {abs(worst['smd']):.2f}; {verdict} imbalance).")
    elif verdict == "negligible":
        why = "The external controls and the current trial look alike on every recorded covariate."
    else:
        why = cov.get("summary") or ""
    short = (f"{worst['covariate']} differs most (SMD {abs(worst['smd']):.2f})" if worst and verdict in ("moderate", "substantial")
             else "the two groups look alike on the covariates" if verdict == "negligible" else None)
    return {"covariates": list(cov["covariates"]), "verdict": verdict, "why": why, "short": short,
            "default": "both" if verdict in ("moderate", "substantial") else "ignore", "choices": COVARIATE_MODES}


def uses_covariates(register: MethodRegister, method_id: str, dataset: dict | None = None) -> bool:
    """Whether the method needs participant-level covariates (participant_level: true) on the dataset's endpoint. A
    method with participant_level: optional (COMMENSURATE; PP_FIXED; NPP on continuous and survival) fits them or not as its
    `adjust` parameter says: see covariates_optional."""
    return register.get(method_id).participant_level(_endpoint(dataset)) is True


def covariates_optional(register: MethodRegister, method_id: str, dataset: dict | None = None) -> bool:
    """participant_level: optional on the dataset's endpoint; PP_FIXED and NPP also need records their hdbayes engine can
    use (screening.covariates_possible), otherwise they are unadjusted only."""
    if register.get(method_id).participant_level(_endpoint(dataset)) != "optional":
        return False
    return method_id not in POWER_PRIOR_METHODS or covariates_possible(method_id, dataset)


def keep_for_mode(method_id: str, mode: str | None, register: MethodRegister, dataset: dict | None = None) -> bool:
    """Whether a method belongs to the list under the analyst's covariate answer (anchors always do; a method whose
    covariates are optional on this dataset belongs to both lists and runs adjusted or not as the answer says, see
    run_options)."""
    if method_id in ANCHORS or mode in (None, "both") or covariates_optional(register, method_id, dataset):
        return True
    cov = uses_covariates(register, method_id, dataset)
    return cov if mode == "adjust" else not cov


# ---------------------------------------------------------------------------------------------- starting set
def starting_set(available: list[str], dataset: dict, mode: str | None) -> dict[str, str]:
    """Suggested methods (method_id -> why), from the design of the data only: endpoint, number of external studies
    and the covariate answer. The anchors are always run and are not listed here."""
    endpoint = dataset["endpoint"]["type"]
    n_hist = len(dataset.get("historical") or [])
    out: dict[str, str] = {}

    def add(mid: str, why: str):
        if mid in available:
            out[mid] = why

    if endpoint == "survival":
        add("SURV_EXNEX", does_line("SURV_EXNEX", dataset))
        if mode != "adjust":
            add("SAM", does_line("SAM", dataset))
        if mode in ("adjust", "both"):
            add("PSKM", does_line("PSKM", dataset))
        return out
    if mode in ("adjust", "both"):
        add("PS_SAM", does_line("PS_SAM", dataset))
        add("PSCL", does_line("PSCL", dataset))
        add("PS_PP", does_line("PS_PP", dataset))
    if mode != "adjust":
        add("SAM", does_line("SAM", dataset))
        add("NPP", does_line("NPP", dataset))
        if n_hist >= 2:
            add("RMAP", does_line("RMAP", dataset))
        else:
            add("TEST_THEN_POOL", does_line("TEST_THEN_POOL", dataset))
    return out


def caution(method_id: str, dataset: dict) -> str | None:
    """A one-line caution shown under a method in the list, when the data make it a weaker choice."""
    n_hist = len(dataset.get("historical") or [])
    if method_id == "RMAP" and n_hist == 1:
        return "One external study: used directly as the informative part, not a meta-analysis."
    if method_id == "PP_FIXED":
        return "Borrows the same amount whatever the data show."
    if method_id == "FULL_POOL":
        return "Ignores any difference between the two sets of controls."
    return None


# ---------------------------------------------------------------------------------------------- the plan in plain words
# The plan card is written for a trial statistician who has not used borrowing methods: for each method what it does to
# the control arm, the one value to pre-specify, and the behaviour most likely to surprise. Where a closed form exists the
# behaviour is worked out from the design of the dataset (arm sizes and the historical controls), never from a run's
# results: test-then-pool's pooling range, the normalized power prior's discount when the two control rates match, and
# the SAM weight's range for a given delta.
_VAGUE = (1.0, 1.0)     # the plans' control vague prior for a binary endpoint, Beta(1, 1) (plans.py)


def inference_word(method_id: str, endpoint: str | None = None) -> str | None:
    """'Bayesian' or 'Frequentist' for a borrowing method (None for the two benchmarks). CWPP is frequentist on survival
    and Bayesian on a continuous endpoint (its two codes differ)."""
    if method_id in ANCHORS:
        return None
    if method_id == "CWPP" and endpoint == "continuous":
        return "Bayesian"
    return "Frequentist" if method_id in FREQUENTIST else "Bayesian"


def covariate_chip(method_id: str, mode: str | None = None, dataset: dict | None = None) -> str | None:
    """'adjusts for covariates' for a covariate-adjusted method; one whose covariates are optional (on this dataset) is
    adjusted under the analyst's answer `mode` 'adjust' or 'both'."""
    return "adjusts for covariates" if method_id in ADJUSTMENT or optional_adjusted(method_id, None, mode, dataset) else None


def benchmark_lines(dataset: dict) -> list[tuple[str, str]]:
    hs = dataset.get("historical") or []
    known = bool(hs) and all(h.get("n") for h in hs)       # interval summaries of a survival study may have no count
    whom = f"all {sum(h['n'] for h in hs)} external controls" if known else "all the external data"
    return [("NO_BORROW", "the concurrent controls only."),
            ("FULL_POOL", f"{whom}, as if randomized in the current trial.")]


def _quantity(endpoint: str, plural: bool = False) -> str:
    if plural:
        return {"binary": "control rates", "continuous": "control means"}.get(endpoint, "control hazards")
    return {"binary": "control rate", "continuous": "control mean"}.get(endpoint, "control hazards")


def _arm(dataset: dict) -> dict:
    return (dataset.get("current") or {}).get("control") or {}


def _hist_binary(dataset: dict) -> tuple[list[float], list[float]]:
    hs = dataset.get("historical") or []
    return [float(h.get("x") or 0) for h in hs], [float(h.get("n") or 0) for h in hs]


def _hist_normal(dataset: dict) -> tuple[float, float] | None:
    """Precision-weighted pooled external mean and its standard error (arm sds treated as known, as the engines do)."""
    # weights 1 / se^2 from 1 / se = sqrt(n) / sd: squaring a huge sd itself would overflow
    rows = [(h["mean"], (math.sqrt(h["n"]) / h["sd"]) ** 2) for h in dataset.get("historical") or []
            if h.get("mean") is not None and h.get("sd") and h.get("n")]
    if not rows or not all(math.isfinite(w) and w > 0 for _, w in rows):
        return None
    prec = sum(w for _, w in rows)
    out = sum(m * w for m, w in rows) / prec, 1 / math.sqrt(prec)
    return out if all(math.isfinite(x) for x in out) else None


def _fmt(v: float) -> str:
    return f"{v:.3g}"


def _fmt_range(lo: float, hi: float) -> tuple[str, str]:
    """Both ends with enough decimals that the rounding is small against the width of the range."""
    width = abs(hi - lo)
    if not math.isfinite(width) or width >= 1e6:
        return f"{lo:.4g}", f"{hi:.4g}"
    d = max(0, math.ceil(-math.log10(width)) + 2) if width > 0 else 3
    return f"{lo:.{d}f}", f"{hi:.{d}f}"


def _count_range(lo: float, hi: float, n: int, tie: float = 1e-9) -> tuple[int, int] | None:
    """The event counts x out of n with lo < x / n < hi, or None when there are none. A boundary within `tie` of a
    whole count is that count (weight exactly 1/2 there, e.g. symmetric likelihoods), which is then left out."""
    a, b = math.floor(lo * n + tie) + 1, math.ceil(hi * n - tie) - 1
    a, b = max(a, 0), min(b, n)
    return (a, b) if a <= b else None


def npp_share_when_rates_match(dataset: dict, shift: float = 0.0) -> tuple[int, int] | None:
    """Binary endpoint, NPP's quadrature reference (one common a0, no covariates): (posterior mean of a0 times the number
    of external controls, rounded; that number) when the current control rate equals the pooled external rate plus
    `shift`; uniform prior on a0 (the plans' default). Not shown in the plan card (plan_guide).
    The first number is the posterior-mean discounted amount of external information, not an exact effective
    sample size."""
    if dataset["endpoint"]["type"] != "binary":
        return None
    xh, nh = _hist_binary(dataset)
    n_c = _arm(dataset).get("n")
    if not n_c or not sum(nh) or not all(nh):
        return None
    rate = sum(xh) / sum(nh) + shift
    if not 0 <= rate <= 1:
        return None
    a0 = _npp_a0(int(n_c), round(n_c * rate, 9), tuple(xh), tuple(nh))
    return (round(a0 * sum(nh)), int(sum(nh))) if a0 is not None else None


@functools.lru_cache(maxsize=256)
def _npp_a0(n_c: int, x_c: float, xh: tuple, nh: tuple) -> float | None:
    try:
        from ..validation.analytic import npp_quadrature
        ds = {"current": {"control": {"n": n_c, "x": x_c}}, "historical": [{"x": x, "n": n} for x, n in zip(xh, nh)]}
        return float(npp_quadrature(ds)["a0_mean"])
    except (ArithmeticError, ValueError, ImportError):
        return None


@functools.lru_cache(maxsize=256)
def _ttp_fisher_range(X: int, N: int, n_c: int, alpha: float) -> tuple[int, int] | None:
    """The current control counts x for which the two-sided Fisher exact test of x / n_c against X / N does not reject
    at alpha (the engine pools), as (lowest, highest); None when that set has gaps (e.g. 0/8 external against 119 current:
    44 and 45 reject, 46 pools) or is empty. alpha 0 pools every count, as the engine does. Cached: it runs on each render."""
    from scipy.stats import fisher_exact
    if alpha == 0:
        return 0, n_c
    pooled = [x for x in range(n_c + 1) if fisher_exact([[X, N - X], [x, n_c - x]]).pvalue > alpha]
    if not pooled or pooled[-1] - pooled[0] + 1 != len(pooled):
        return None
    return pooled[0], pooled[-1]


def ttp_pooling_range(dataset: dict, alpha: float = 0.05) -> tuple[float, float, float] | None:
    """Test-then-pool: (lowest, highest) current control count of events (binary) or mean (continuous) for which the
    equality test does not reject, so all external controls are pooled, and the pooled external rate or mean. Binary:
    two-sided Fisher exact test on the pooled historical counts (the engine's test, TEST_THEN_POOL 2.0); continuous:
    two-sided z-test against the external mean combined by patients (Li, Liu & Snavely 2020)."""
    from scipy.stats import norm
    ep = dataset["endpoint"]["type"]
    arm = _arm(dataset)
    n_c = arm.get("n")
    if not n_c:
        return None
    if ep == "binary":
        xh, nh = _hist_binary(dataset)
        X, N = sum(xh), sum(nh)
        if not N:
            return None
        rng = _ttp_fisher_range(int(X), int(N), int(n_c), float(alpha))
        return (rng[0], rng[1], X / N) if rng else None
    if ep == "continuous":
        hs = dataset.get("historical") or []
        if not hs or not arm.get("sd") or any(not h.get("n") or h.get("sd") is None or h.get("mean") is None for h in hs):
            return None
        N = sum(h["n"] for h in hs)
        m_h = sum(h["n"] * h["mean"] for h in hs) / N
        var = arm["sd"] * arm["sd"] / n_c + sum(h["n"] * h["sd"] ** 2 for h in hs) / N ** 2
        if not math.isfinite(var) or var <= 0:
            return None
        hw = norm.ppf(1 - alpha / 2) * math.sqrt(var)
        return m_h - hw, m_h + hw, m_h
    return None


def _logistic(log_r: float) -> float:
    """R / (1 + R) from log R, without overflow for large |log R|."""
    if log_r >= 0:
        return 1 / (1 + math.exp(-log_r))
    e = math.exp(log_r)
    return e / (1 + e)


def sam_weight_reading(dataset: dict, delta: float) -> tuple[float, float, float, float] | None:
    """SAM's likelihood-ratio weight w = R / (1 + R), R = L(theta_h) / max{L(theta_h - delta), L(theta_h + delta)} on the
    current controls (SAMprior's LRT; R inverted with respect to the register's notation, the same weight):
    (lowest, highest current control rate or mean with w above 1/2, theta_h, w when the current value equals theta_h).
    The range does not depend on the number of current controls. Binary: theta_h = mean of the pooled historical Beta
    with the plans' Beta(1, 1) vague prior, alternatives kept in [0.01, 0.99] as SAMprior does; continuous: theta_h =
    precision-weighted external mean, the range is theta_h +- delta / 2 exactly."""
    ep = dataset["endpoint"]["type"]
    arm = _arm(dataset)
    n = arm.get("n")
    if not n or not isinstance(delta, (int, float)) or delta <= 0:
        return None
    if ep == "binary":
        xh, nh = _hist_binary(dataset)
        th = (_VAGUE[0] + sum(xh)) / (_VAGUE[0] + _VAGUE[1] + sum(nh))
        if not 0.01 < th < 0.99 or delta > 1 or delta < 1e-6:
            return None
        hi_alt, lo_alt = min(th + delta, 0.99), max(th - delta, 0.01)

        def cut(t1, edge):     # the observed rate at which L(t1) = L(theta_h); no boundary on a side clipped onto theta_h
            if abs(t1 - th) < 1e-9:
                return edge
            a, b = math.log(t1 / th), math.log((1 - t1) / (1 - th))
            return b / (b - a)

        x = n * th

        def k(t):
            return x * math.log(t) + (n - x) * math.log(1 - t)
        return cut(lo_alt, 0.0), cut(hi_alt, 1.0), th, _logistic(k(th) - max(k(hi_alt), k(lo_alt)))
    if ep == "continuous":
        h = _hist_normal(dataset)
        if h is None or not arm.get("sd"):
            return None
        th = h[0]
        se = arm["sd"] / math.sqrt(n)
        if not (math.isfinite(se) and se > 0 and math.isfinite(delta)):
            return None
        z = delta / se
        return th - delta / 2, th + delta / 2, th, _logistic(0.5 * z * z)     # z * z may be inf: the weight is then 1
    return None


def does_line(method_id: str, dataset: dict) -> str:
    """What a method does to the control arm, in a dozen words or fewer."""
    ep = dataset["endpoint"]["type"]
    n_h = len(dataset.get("historical") or [])
    lines = {
        "NPP": f"Borrows more when the {_quantity(ep, True)} agree.",
        "SAM": ("One constant hazard per arm; borrows when the concurrent control hazard is close to the external one; δ sets "
                "how close." if ep == "survival" else
                f"Borrows when the concurrent {_quantity(ep)} is close to the external one; δ sets how close."),
        "PS_SAM": "Re-weights the external controls on the covariates, then works like SAM.",
        "TEST_THEN_POOL": "All or nothing: pools all external controls unless a test finds a difference.",
        "PSCL": "Borrows where current-trial patients and the external ones overlap on the covariates.",
        "PSKM": "Adds external controls to the control survival curve where the covariates overlap.",
        "PS_PP": "Power prior on external controls where the covariates overlap.",
        "RMAP": (("The external study itself" if n_h == 1 else f"Meta-analysis of the {n_h} external studies") +
                 "; a vague part takes weight when the concurrent controls disagree."),
        "EB_RMAP": (f"Robust MAP from {'the external study itself' if n_h == 1 else f'a meta-analysis of the {n_h} external studies'}; "
                    f"the vague weight is chosen from how well the concurrent controls fit."),
        "LEAP": "Borrows the external patients who look exchangeable with the current ones, given the covariates.",
        "SURV_EXNEX": "Borrows the control hazard interval by interval, where it fits.",
        "TAN_TWO_STEP": "One weight for all external controls, from their hazard ratio against the current controls; RMST SE by bootstrap.",
        "CWPP": ("Weights each external control by how typical its outcome is under the trial controls' regression; adjusted mean difference."
                 if ep == "continuous" else
                 "Weights each external control by how typical its time is under the trial's model; adjusted hazard ratio, RMST SE by bootstrap."),
        "PP_FIXED": "Counts a fixed share a0 of the external data.",
        "COMMENSURATE": "Pulls the concurrent control estimate toward the external one, less when they differ.",
        "DISCOUNT_PRIOR": "Discounts the external data by how different the two control groups look.",
        "EB_PP": "Discount set by the data: full borrowing when the means are close, less the further apart.",
        "ELASTIC_PRIOR": ("All or nothing on a proportional-hazards model: uses the external controls unless a log-rank test "
                          "makes them look too different; q0 sets how different." if ep == "survival" else
                          "All or nothing: uses the external controls unless they look too different; q0 sets how different."),
        "ADJ_REG": "Regression on the covariates with the external controls included.",
    }
    return lines.get(method_id) or METHOD_INFO.get(method_id, {}).get("how", "")


def plan_guide(method_id: str, dataset: dict, value: Any = None, params: dict | None = None) -> dict[str, str | None]:
    """{'does', 'set', 'note'} for the plan card, each short: what the method does, the value to pre-specify as a tag
    (None: nothing to set) and the one thing most likely to surprise (None: nothing to add). `value` is the analyst's
    current value of the method's one choice (ANALYST_CHOICES), if it has one; `params` the settings the next run uses
    (the numbers in the notes follow them)."""
    params = params or {}
    ep = dataset["endpoint"]["type"]
    n_c = _arm(dataset).get("n")
    shown = _fmt(value) if isinstance(value, (int, float)) and not isinstance(value, bool) else None
    s = note = None
    if method_id == "NPP":
        # no number: on patient records the engine (hdbayes, one a0 per study, covariates) is not the common-a0 quadrature
        # that npp_share_when_rates_match computes; from summaries (data_route.py) one a0 is common to all studies
        from ..data_route import RECORDS_ENGINE, routed_engine
        records = routed_engine("NPP", dataset, params) == RECORDS_ENGINE["NPP"]
        shared = "; one discount covers all external studies." if len(dataset.get("historical") or []) > 1 else "."
        if ep == "binary":
            note = "Never borrows all, even when the rates match" + ("; each external study gets its own discount." if records else shared)
        elif ep == "continuous":
            note = "Never borrows all, even when the means match" + ("; borrows less when the SDs differ too." if records else shared)
    elif method_id in ("SAM", "PS_SAM"):
        s = f"δ = {shown}" if shown else ("δ to set" if (method_id, ep) in REQUIRED_VALUES else "δ: method default")
        trim = params.get("trim") if isinstance(params.get("trim"), list) and len(params["trim"]) == 2 else [0.1, 0.9]
        note = ("Not monotone in δ: try two or three values." if method_id == "SAM" else
                f"Drops external controls with a propensity score outside {_fmt(trim[0])}–{_fmt(trim[1])}; its page shows how many.")
    elif method_id == "ELASTIC_PRIOR":
        # the exact value, not 3 significant digits: 0.5 and 0.5001 can give opposite all-or-nothing decisions
        s = f"q0 = {float(value)!r}" if shown else "q0 to set"
        note = "All or nothing, like test-then-pool: try two or three values of q0."
    elif method_id == "TEST_THEN_POOL":
        alpha = params.get("alpha_test", 0.05)
        alpha = alpha if isinstance(alpha, (int, float)) and not isinstance(alpha, bool) else 0.05
        s = f"test at {alpha * 100:g}%"
        try:   # the range is worked out for the chi-square test (the default); Fisher's test gets no numbers here
            rng = ttp_pooling_range(dataset, alpha) if params.get("test", "chisq") == "chisq" and 0 < alpha < 1 else None
        except ArithmeticError:
            rng = None
        if rng and ep == "binary":
            note = f"Pools all of them if {rng[0]}–{rng[1]} of the {n_c} concurrent controls have the outcome."
        elif rng:
            a, b = _fmt_range(rng[0], rng[1])
            note = f"Pools all of them if the concurrent control mean is between about {a} and {b}."
    elif method_id == "PSCL":
        s = f"up to {shown} patients" if shown else "amount to set"
        note = "Ignores differences in outcome: try two or three amounts."
    elif method_id == "PS_PP":
        s = f"up to {shown} patients" if shown else "amount to set"
        note = "Ignores differences in outcome: try two or three amounts."
    elif method_id == "PSKM":
        s = f"τ = {shown}" if shown else "time point τ to set"
        note = "The amount borrowed ignores differences in outcome: try two or three amounts."
    elif method_id == "PP_FIXED":
        s = f"a0 = {shown}" if shown else "a0 to set"
        note = "Ignores conflict; take a0 from the protocol."
    elif method_id == "RMAP" and len(dataset.get("historical") or []) >= 2:
        note = "Borrows less the more the external studies differ."
    elif method_id == "SURV_EXNEX":
        note = "Early and late follow-up can borrow different amounts."
    elif method_id == "TAN_TWO_STEP":
        s = f"c = {shown}" if shown else "c = 8.25 (the paper's)"
        note = f"The RMST SE is a bootstrap ({params.get('n_boot') or 100} resamples); choose c by simulating your design."
    elif method_id == "CWPP" and _endpoint(dataset) == "continuous":
        note = "Weights are not shrunk or discounted (the RWD_lang code); the weights also multiply sigma's part of the likelihood, which can make the interval narrow."
    elif method_id == "CWPP":
        s = "one cut at the median external censoring time"
        nb = params.get("n_boot") or 100
        note = (f"Hazard ratio adjusted for the covariates; RMST SE by bootstrap, {nb} full refits (about {max(1, round(nb * 3 / 60))} "
                "minutes); every interval needs external censorings.")
    if note is None:
        note = caution(method_id, dataset)
    return {"does": does_line(method_id, dataset), "set": s, "note": note}


def field_label(method_id: str, param: str, endpoint: str) -> str:
    """The label of an analyst value's field."""
    if (method_id, endpoint) in REQUIRED_VALUES and param == REQUIRED_VALUES[(method_id, endpoint)][0]:
        return REQUIRED_VALUES[(method_id, endpoint)][1]
    if param == "delta":
        return f"δ, clinically significant difference in the {_quantity(endpoint)}"
    return {"a0": "a0, the share of the external data counted",
            "total_borrow": "Patients' worth to borrow at most",
            "c": "c, how fast the Tan weight falls"}.get(param, param)


# ---------------------------------------------------------------------------------------------- analyst values
# Values without a default: the method is listed, the field starts empty and the run waits until the analyst chooses.
# The page holds the centre itself (a number, or HISTORICAL_MEAN); required_override() turns it into the plan parameter.
HISTORICAL_MEAN = "historical_mean"
REQUIRED_VALUES = {
    ("RMAP", "continuous"): ("beta_prior", "Centre of the prior on the mean control outcome (MAP intercept)"),
    ("EB_RMAP", "continuous"): ("beta_prior", "Centre of the prior on the mean control outcome (MAP intercept)"),
    ("PSKM", "survival"): ("tau", "τ, the time point of the comparison"),
    ("SAM", "survival"): ("delta", "δ, the clinically important difference of the control hazard"),
    ("ELASTIC_PRIOR", "binary"): ("q0", "q0, the target share of agreeing trials that borrow"),
    ("ELASTIC_PRIOR", "continuous"): ("q0", "q0, the target share of agreeing trials that borrow"),
    ("ELASTIC_PRIOR", "survival"): ("q0", "q0, the target share of agreeing trials that borrow"),
}
# what the field under a required value says before it is chosen
REQUIRED_NOTES = {
    ("RMAP", "continuous"): "no default: use the mean of all historical patients or enter your own number; the run waits for it",
    ("EB_RMAP", "continuous"): "no default: use the mean of all historical patients or enter your own number; the run waits for it",
    ("PSKM", "survival"): "no default: set the time point from your estimand; the run waits for it",
    ("SAM", "survival"): "no default: set it from the protocol, in events per unit of time; the run waits for it",
    ("ELASTIC_PRIOR", "binary"): "no default: choose q0 from your design (the paper's example: 0.91); the run waits for it",
    ("ELASTIC_PRIOR", "continuous"): "no default: choose q0 from your design (the paper's example: 0.987); the run waits for it",
    ("ELASTIC_PRIOR", "survival"): "no default: choose q0 from your design (the paper's survival example, as reproduced: 0.995); the run waits for it",
}


def required_methods(dataset: dict, register: MethodRegister) -> list[str]:
    """The compatible methods whose plan needs a value the analyst must choose (compare-all leaves them out until then)."""
    endpoint = dataset["endpoint"]["type"]
    ok = {r["method_id"] for r in register.compatibility(dataset) if r["compatible"]}
    return [m for (m, ep) in REQUIRED_VALUES if ep == endpoint and m in ok]


def required_override(method_id: str, param: str, value: Any) -> Any:
    """The plan parameter for a required value the page holds as a bare centre: RMAP's beta_prior {mean: value}."""
    if method_id in ("RMAP", "EB_RMAP") and param == "beta_prior" and not isinstance(value, dict):
        return {"mean": value}
    return value


def pooled_historical_mean(dataset: dict) -> float | None:
    h = [s for s in dataset.get("historical") or [] if s.get("n") and s.get("mean") is not None]
    n = sum(s["n"] for s in h)
    return sum(s["n"] * s["mean"] for s in h) / n if n else None


def historical_hazard(dataset: dict) -> float | None:
    """The external control hazard of SAM's exponential model: all historical events over all historical exposure, with
    the engine's default vague component Gamma(0.1, 0.1) (39_engine_sam_survival.R)."""
    h = dataset.get("historical") or []
    try:
        r = sum(sum(float(x) for x in s.get("interval_events") or []) for s in h)
        e = sum(sum(float(x) for x in s.get("interval_exposure") or []) for s in h)
    except (TypeError, ValueError):
        return None
    return (0.1 + r) / (0.1 + e) if h and e > 0 else None


def value_hint(method_id: str, param: str, dataset: dict) -> str:
    endpoint = dataset["endpoint"]["type"]
    if (method_id, endpoint) == ("PSKM", "survival") and param == "tau":
        unit = dataset["endpoint"].get("time_unit") or "time units"
        lim = pskm_tau_limit(dataset)
        return (f"No default: the time point at which survival and RMST are compared, in {unit}, from your estimand"
                + (f" (at most {floor_text(lim)}: within the current trial's follow-up and the last time break, so that "
                   f"every method is compared at it)." if lim else "."))
    if method_id == "ELASTIC_PRIOR" and param == "q0":
        return ("No default: the external controls are used in full when the agreement statistic is below its q0 quantile "
                "for agreeing controls, and not at all above it. A larger q0 borrows under larger differences; with a binary "
                "outcome the statistic takes few values, so agreeing trials may borrow more often than q0. Choose it "
                "from your design; the paper's examples use 0.91 (binary) and 0.987 (continuous), and the code that "
                "reproduces its survival example 0.995."
                + (" On survival the statistic is the log-rank test of the concurrent against the external controls, and "
                   "the model has proportional hazards with one hazard ratio." if endpoint == "survival" else ""))
    if endpoint == "continuous" and method_id in ("RMAP", "EB_RMAP") and param == "beta_prior":   # the centre of the MAP intercept
        return ("No default: choose the centre of the normal prior on the mean control outcome across studies, in outcome "
                "units: the pooled mean of all historical patients, or your own number. Its SD is one patient's information.")
    name = dataset["endpoint"].get("name", "outcome")
    n_hist = sum(h.get("n") or 0 for h in dataset.get("historical") or [])
    n_c = (dataset.get("current") or {}).get("control", {}).get("n")
    if param == "a0":
        return f"0 = ignore the external data, 1 = count it fully ({n_hist} external controls)." if n_hist else \
            "0 = ignore the external data, 1 = count it fully."
    if param == "delta":
        if endpoint == "survival":
            unit = dataset["endpoint"].get("time_unit") or "unit of time"
            lam = historical_hazard(dataset)
            return (f"No default: δ is the smallest difference of the control hazard, in events per {unit.rstrip('s')}, that you "
                    f"would call clinically important" + (f" (the external hazard is {lam:.3g} per {unit.rstrip('s')})." if lam else ".")
                    + " SAM's survival model has one constant hazard per arm (the paper's exponential model).")
        if endpoint == "binary":
            return ("δ: the smallest gap between the concurrent control rate and the external rate that you would call "
                    "clinically important (0.10 = 10 points). Not a non-inferiority margin.")
        return (f"δ: the smallest gap between the concurrent control mean and the external mean that you would call clinically "
                f"important, in units of {name}. Not a non-inferiority margin.")
    if param == "total_borrow":
        return (f"How many external patients' worth of information to borrow at most (the current control arm has {n_c})."
                if n_c else "How many external patients' worth of information to borrow at most.")
    if (method_id, param) == ("TAN_TWO_STEP", "c"):
        return ("Every external control gets the weight exp(-c |log HR of external vs trial controls|): 0 = pooled whatever "
                "the difference, larger = less borrowing for the same difference. The paper chose 8.25 by simulating its design.")
    return ""


def value_meaning(method_id: str, param: str, value: Any, dataset: dict, params: dict | None = None) -> str | None:
    """A live reading of the chosen value, e.g. a0 = 0.17 -> 'about 51 of the 300 external controls'."""
    if value == HISTORICAL_MEAN:
        m = pooled_historical_mean(dataset)
        return "the mean of all historical patients, patient-weighted" + (f" ({m:.4g})" if m is not None else "")
    if not isinstance(value, (int, float)) or isinstance(value, bool):
        return None
    n_hist = sum(h.get("n") or 0 for h in dataset.get("historical") or [])
    if param == "a0" and n_hist and 0 <= value <= 1:
        return f"counts about {round(value * n_hist)} of the {n_hist} external controls"
    if param == "delta" and value > 0:
        try:
            return delta_reading(method_id, value, dataset, params)
        except ArithmeticError:
            return None
    return None


def sam_uses_map(params: dict | None, dataset: dict | None) -> bool:
    """Whether SAM's informative component is a MAP prior: SAM 2.0 fits one by default with two or more historical studies
    (binary, continuous) and uses a single study directly, even when map is asked for (engines/R/15, 22)."""
    ip = (params or {}).get("informative_prior")
    if dataset is None:
        return ip == "map"
    if dataset["endpoint"]["type"] not in ("binary", "continuous"):
        return False
    return len(dataset.get("historical") or []) >= 2 and ip in (None, "map")


def sam_default_weight(params: dict | None, dataset: dict | None = None) -> str | None:
    """None when SAM's weight is the likelihood-ratio weight on the external data used directly (pooled, or the one
    study), else what changes it (the borrowing window on the page is worked out for that case only)."""
    params = params or {}
    q = params.get("prior_odds")
    why = []
    if isinstance(q, (int, float)) and not isinstance(q, bool) and q != 1:
        why.append("prior odds")
    if sam_uses_map(params, dataset):
        why.append("MAP prior")
    return " and ".join(why) or None


def delta_reading(method_id: str, value: float, dataset: dict, params: dict | None = None) -> str | None:
    """One short line under the SAM / PS-SAM delta field. SAM: where the weight on the history stays above one half
    (sam_weight_reading), as exact event counts for a binary endpoint. PS-SAM's historical value comes from the
    informative prior's mean (binary: (1 + sum w*y) / (2 + n*) after the initial Beta(1, 1)), known only after the run, so
    the line only says the rule is SAM's. The weight at an
    exact match and the approximations are in the 'How SAM uses delta' block."""
    ep = dataset["endpoint"]["type"]
    binary = ep == "binary"
    if binary and value > 1:
        return None
    head = f"{value * 100:.0f} points" if binary else None
    body = None
    changed = sam_default_weight(params, dataset) if method_id == "SAM" else None
    if changed == "MAP prior":
        # SAM 2.0: several historical studies take the MAP prior, whose mean is known only after the fit
        body = (f"borrows mostly if the concurrent control {'rate' if binary else 'mean'} is within about δ/2 of the MAP "
                "prior's mean, computed when the analysis runs.")
    elif changed:
        body = f"where it borrows depends on your {changed}; the results show the weight it used."
    elif method_id == "SAM":
        r = sam_weight_reading(dataset, value)
        if r:
            lo, hi = r[0], r[1]
            n = int(_arm(dataset).get("n") or 0)
            counts = _count_range(lo, hi, n) if binary else None
            if counts:
                body = f"borrows mostly if {counts[0]}–{counts[1]} of the {n} concurrent controls have the outcome."
            elif binary:
                body = f"borrows mostly if the concurrent control rate is between about {lo:.1%} and {hi:.1%}."
            else:
                x, y = _fmt_range(lo, hi)
                body = f"borrows mostly if the concurrent control mean is between about {x} and {y}."
    elif method_id == "PS_SAM":
        body = ("works like SAM around the informative prior's mean (re-weighted external controls plus Beta(1, 1))." if binary
                else "works like SAM around the informative prior's mean (the re-weighted external mean).")
    if body is None:
        return head
    if head:
        return f"{head}: {body}" if method_id == "SAM" else f"{head}; {body}"
    return body[0].upper() + body[1:]


def analyst_values(plan: dict, dataset: dict) -> dict[str, dict[str, Any]]:
    """method_id -> {param, value, label, hint}: the values an analyst must choose, prefilled with the platform's example
    value from the compare-all plan (screening.ANALYST_CHOICES)."""
    out = {}
    for c in plan.get("configurations", []):
        mid = c["method_id"]
        if mid in ANALYST_CHOICES and mid not in out:
            param, label = ANALYST_CHOICES[mid]
            if param == "delta":        # the register calls it a clinical margin; on the page it is SAM's own term
                label = field_label(mid, param, dataset["endpoint"]["type"])
            out[mid] = {"param": param, "value": (c.get("params") or {}).get(param), "label": label,
                        "hint": value_hint(mid, param, dataset)}
    return out


def initial_values(plan: dict, dataset: dict) -> tuple[dict[str, dict], dict[str, str]]:
    """The analyst's values as the page starts them: method_id -> {param: value}, and where each came from: 'example'
    (the platform's example value) or 'unset' (value None: the plan leaves it to the method's default, e.g. continuous
    PS-SAM's clinically significant difference). An unset value keeps its field, so the analyst can still enter the
    protocol's value."""
    vals, src = {}, {}
    for mid, v in analyst_values(plan, dataset).items():
        vals[mid] = {v["param"]: v["value"]}
        src[mid] = "unset" if v["value"] is None else "example"
    for (mid, ep), (param, _) in REQUIRED_VALUES.items():
        if ep == dataset["endpoint"]["type"] and mid not in vals:
            vals[mid] = {param: None}; src[mid] = "required"
    return vals, src


def value_source_note(source: str | None, method_id: str, endpoint: str | None) -> str:
    """The line under a value's field: who set the value the next run uses."""
    if source == "yours":
        return "your value"
    if source == "required":
        return REQUIRED_NOTES.get((method_id, endpoint), "no default: enter a value; the run waits for it")
    if source == "unset":
        detail = UNSET_DEFAULTS.get((method_id, endpoint))
        return "not set: the method's default applies" + (f" ({detail})" if detail else "") + "; enter a value to set your own"
    return "prefilled example: set your own"


def check_value(method_id: str, param: str, value: Any, register: MethodRegister, endpoint: str,
                dataset: dict | None = None) -> str | None:
    """None when the register accepts the value (and, given the dataset, PSKM's tau is within its limit), else the
    problem in one sentence."""
    if value is None or (isinstance(value, float) and math.isnan(value)):
        return "Enter a value."
    if (method_id, param) == ("PSKM", "tau") and dataset is not None and isinstance(value, (int, float)):
        lim = pskm_tau_limit(dataset)
        if lim is not None and value > lim:
            return (f"tau must be at most {floor_text(lim)}: within the current trial's follow-up and the last time break, "
                    "so that every method is compared at the same time point.")
    try:
        register.validate_params(method_id, {param: required_override(method_id, param, value)}, endpoint)
    except Exception as e:  # the register's schema message
        # another parameter that the page does not hold (PSKM's prefilled A next to its tau) is not this field's problem
        msg = "; ".join(x for x in str(e).split("\n")[0].split("; ")
                        if not re.search(r"'(\w+)' is a required property", x) or f"'{param}' is a required property" in x)
        msg = re.sub(r"^\w+ params: <root>: ", "", msg) if msg else msg
        return msg[:200] if msg and not msg.endswith("params:") else None
    return None


# ---------------------------------------------------------------------------------------------- settings panel
# Every setting with guide text can be changed on the method page. The fields come from the register's schema: a number
# (with its range), a choice, yes / no, or the numbers inside a prior (Beta(a, b), HalfNormal(scale), N(mean, sd) ...).
# The engine is the platform's choice (other engines need packages the Studio does not install); a constant is fixed.
FIXED_SETTINGS = {"engine"}
# a list of any length (NPP's a0 grid, CWPP's cut points): kept as the plan or the method's default sets it
LIST_SETTINGS = {"a0_grid", "cut_points"}
FIELD_WORDS = {"a": "a", "b": "b", "scale": "scale", "shape": "shape", "rate": "rate", "mean": "mean", "sd": "SD",
               "initial_mean": "mean of the first log hazard", "initial_sd": "SD of the first log hazard",
               "rho_mean": "mean of the change between intervals", "rho_sd": "SD of the change between intervals",
               "heterogeneity_sd": "between-study SD scale (half-normal)", "time_log_mean": "log mean of the time SD",
               "time_log_sd": "log SD of the time SD", "discount": "w range"}
DIST_WORDS = {"beta": "Beta", "halfnormal": "HalfNormal", "gamma": "Gamma", "normal": "Normal"}


def _number_branch(prop: dict) -> dict | None:
    """The number (or integer) form of a property, also inside oneOf (a scalar or one value per study / interval)."""
    if prop.get("type") in ("number", "integer"):
        return prop
    for o in (prop.get("oneOf") or []) + (prop.get("anyOf") or []):   # anyOf: a number or a named default
        if o.get("type") in ("number", "integer"):
            return o
    return None


def _leaf(path: list, label: str, prop: dict, value: Any, default: Any) -> dict | None:
    if "enum" in prop and len(prop["enum"]) > 1:
        return {"path": path, "label": label, "kind": "choice", "options": list(prop["enum"]), "value": value, "default": default}
    if prop.get("type") == "boolean":
        return {"path": path, "label": label, "kind": "yesno", "value": value, "default": default}
    num = _number_branch(prop)
    if num is None:
        return None
    numeric = lambda x: isinstance(x, (int, float)) and not isinstance(x, bool)
    if not numeric(default):          # a named default ('n_over_n0', 'current_control_sd'): the field stays empty
        default = None
    if not numeric(value) and not isinstance(value, list):
        value = None
    lo, lo_open = (num["exclusiveMinimum"], True) if "exclusiveMinimum" in num else (num.get("minimum"), False)
    hi, hi_open = (num["exclusiveMaximum"], True) if "exclusiveMaximum" in num else (num.get("maximum"), False)
    return {"path": path, "label": label, "kind": "integer" if num.get("type") == "integer" else "number",
            "min": lo, "min_open": lo_open, "max": hi, "max_open": hi_open,
            "value": value if not isinstance(value, list) else None, "list_value": value if isinstance(value, list) else None,
            "default": default}


def setting_fields(method_id: str, param: str, register: MethodRegister, endpoint: str, current: Any) -> dict:
    """How the settings panel edits one setting: {"editable", "prefix", "fields": [{"path", "label", "kind", ...}], "why"}.
    `current` is the value the next run uses (None: the method's default). A field's path is where its value sits inside
    the setting ([] for a plain number or choice, ["scale"] in HalfNormal(scale), ["discount", 0] for a range's lower end)."""
    schema = register.get(method_id).params_schema_for(endpoint) or {}
    prop = (schema.get("properties") or {}).get(param) or {}
    default = prop.get("default")
    if param in FIXED_SETTINGS:
        return {"editable": False, "fields": [], "why": "chosen by the platform"}
    if "const" in prop:
        return {"editable": False, "fields": [], "why": "fixed for this endpoint"}
    if param in LIST_SETTINGS:
        return {"editable": False, "fields": [], "why": "a list of values: the method's default"}
    if prop.get("type") == "object":
        cur = current if isinstance(current, dict) else (default if isinstance(default, dict) else {})
        dflt = default if isinstance(default, dict) else {}
        props = prop.get("properties") or {}
        dist = props.get("dist") or {}
        dist_name = cur.get("dist") or dist.get("const") or (dist.get("enum") or [None])[0]
        fields = []
        for k, sub in props.items():
            if k == "dist":
                continue
            sd = sub.get("default", dflt.get(k))
            if sub.get("type") == "array" and sub.get("minItems") == 2 and sub.get("maxItems") == 2:
                items = sub.get("items") or {}
                pair = cur.get(k, sd) if isinstance(cur.get(k, sd), list) else [None, None]
                for i, end in enumerate(("lower", "upper")):
                    f = _leaf([k, i], f"{FIELD_WORDS.get(k, k)}, {end}", items, pair[i] if len(pair) > i else None,
                              (sd or [None, None])[i] if isinstance(sd, list) else None)
                    if f:
                        fields.append(f)
                continue
            f = _leaf([k], FIELD_WORDS.get(k, k.replace("_", " ")), sub, cur.get(k, sd), sd)
            if f:
                fields.append(f)
        prefix = DIST_WORDS.get(str(dist_name).lower(), str(dist_name)) if dist_name else None
        if "enum" in dist and len(dist["enum"]) > 1:
            fields.insert(0, {"path": ["dist"], "label": "distribution", "kind": "choice", "options": list(dist["enum"]),
                              "value": dist_name, "default": dflt.get("dist")})
            prefix = None
        base = dict(dflt)                  # what a changed field starts from when the setting is not set yet
        for k, sub in props.items():
            if k != "dist" and k not in base and "default" in sub:
                base[k] = sub["default"]
        if dist_name and "dist" in props:
            base.setdefault("dist", dist_name)
        return {"editable": bool(fields), "prefix": prefix, "fields": fields, "base": base,
                "why": None if fields else "not editable here"}
    if prop.get("type") == "array" and prop.get("minItems") == 2 and prop.get("maxItems") == 2:
        items = prop.get("items") or {}
        pair = current if isinstance(current, list) else (default if isinstance(default, list) else [None, None])
        fields = [f for i, end in enumerate(("lower", "upper"))
                  if (f := _leaf([i], end, items, pair[i], default[i] if isinstance(default, list) else None))]
        return {"editable": True, "prefix": None, "fields": fields, "base": default if isinstance(default, list) else [None, None],
                "why": None}
    f = _leaf([], "value", prop, current if current is not None else default, default)
    if f is None:
        return {"editable": False, "fields": [], "why": "not editable here"}
    return {"editable": True, "prefix": None, "fields": [f], "why": None}


def field_problem(field: dict, value: Any) -> str | None:
    """None when one entered field is in its range, else the problem in words ('Enter a number greater than 0.')."""
    if field["kind"] in ("choice", "yesno"):
        ok = value in field.get("options", [True, False])
        return None if ok else "Choose one of the options."
    if value is None or (isinstance(value, float) and math.isnan(value)):
        return "Enter a number."
    if field["kind"] == "integer" and float(value) != int(value):
        return "Enter a whole number."
    lo, hi = field.get("min"), field.get("max")
    if lo is not None and (value <= lo if field.get("min_open") else value < lo):
        return f"Enter a number {'greater than' if field.get('min_open') else 'at least'} {lo:g}."
    if hi is not None and (value >= hi if field.get("max_open") else value > hi):
        return f"Enter a number {'below' if field.get('max_open') else 'at most'} {hi:g}."
    return None


def with_field(current: Any, path: list, value: Any, schema_default: Any = None) -> Any:
    """The setting after one field changes: a copy with `value` at `path` (path [] replaces the whole value)."""
    if not path:
        return value
    base = current if current is not None else schema_default
    base = json.loads(json.dumps(base)) if base is not None else ({} if isinstance(path[0], str) else [None, None])
    node = base
    for i, key in enumerate(path[:-1]):
        if isinstance(node, dict) and key not in node:
            node[key] = {} if isinstance(path[i + 1], str) else [None, None]
        node = node[key]
    node[path[-1]] = value
    return base


def missing_fields(spec: dict, value: Any) -> list[str]:
    """The fields of a prior or a range still empty in `value` (the run uses it only once every number is in)."""
    out = []
    for f in spec["fields"]:
        node = value
        for key in f["path"]:
            node = node.get(key) if isinstance(node, dict) else (node[key] if isinstance(node, list) and len(node) > key else None)
        if node is None:
            out.append(f["label"])
    return out


def range_problem(spec: dict, value: Any) -> str | None:
    """A range entered as two numbers (PS trim, the w range of EXNEX) must have its lower end below its upper end."""
    seen = set()
    for f in spec["fields"]:
        if not f["path"] or not isinstance(f["path"][-1], int):
            continue
        key = tuple(f["path"][:-1])
        if key in seen:
            continue
        seen.add(key)
        node = value
        for k in key:
            node = node.get(k) if isinstance(node, dict) else None
        if isinstance(node, list) and len(node) == 2 and all(isinstance(x, (int, float)) for x in node) and node[0] >= node[1]:
            return "The lower end must be below the upper end."
    return None


def setting_in_force(method_id: str, param: str, params: dict, register: MethodRegister, endpoint: str,
                     dataset: dict | None = None) -> bool:
    """False for a setting used only with another choice (its guide text says 'used only when X = Y') while that
    choice is not made, e.g. SAM's MAP settings with the pooled prior. With the dataset, SAM's informative prior is the
    one the engine fits (SAM 2.0: MAP by default with two or more studies, the study itself with one)."""
    m = register.get(method_id)
    hit = re.search(r"used only when (\w+) = (\w+)", (m.param_guide or {}).get(param, ""))
    if not hit:
        return True
    if method_id == "SAM" and hit.group(1) == "informative_prior" and dataset is not None \
            and dataset["endpoint"]["type"] in ("binary", "continuous"):
        return (hit.group(2) == "map") == sam_uses_map(params, dataset)
    try:
        effective = register.validate_params(method_id, {k: v for k, v in params.items() if v is not None}, endpoint)
    except Exception:
        schema = (m.params_schema_for(endpoint) or {}).get("properties") or {}
        effective = {k: (params[k] if k in params else p.get("default")) for k, p in schema.items()}
    return str(effective.get(hit.group(1))) == hit.group(2)


def check_settings(method_id: str, params: dict, register: MethodRegister, endpoint: str, dataset: dict | None = None) -> str | None:
    """None when the register accepts a method's whole set of settings, else its first problem in one sentence. With the
    dataset, also the settings that the calculation the data allow does not read (data_route.engine_data_issues)."""
    try:
        register.validate_params(method_id, {k: v for k, v in params.items() if v is not None}, endpoint)
    except Exception as e:
        msg = str(e).split("\n")[0]
        msg = re.sub(r"^\w+ params: ", "", msg).split("; ")[0]
        return msg[:200]
    if dataset is not None:
        from ..data_route import engine_data_issues
        issues = engine_data_issues(method_id, {k: v for k, v in params.items() if v is not None}, dataset)
        if issues:
            return issues[0]
    return None


def merged_values(values: dict[str, dict], extra: dict[str, dict]) -> dict[str, dict]:
    """The analyst's values for a run: the method's main value (values) plus every other setting changed on its page."""
    out = {m: dict(v or {}) for m, v in values.items()}
    for m, v in extra.items():
        if v:
            out.setdefault(m, {}).update(v)
    return out


# ---------------------------------------------------------------------------------------------- several settings
# "Try several settings" on a method page: up to two of the method's settings, each with a few values; every combination
# runs next to the method's own settings (the Next run column) in the same run, so settings that work together (SAM's
# margin and prior odds) are explored jointly rather than one at a time.
MAX_AXES = 2
MAX_AXIS_VALUES = 5
MAX_SETS = 12            # extra analyses per method, the method's own settings not counted
MAX_SETS_PER_RUN = 24    # extra analyses in one run, every method together


def axis_key(param: str, path: list) -> str:
    return f"{param}|{json.dumps(path)}"


def axis_options(method_id: str, params: dict, register: MethodRegister, endpoint: str, guided: list[str],
                 dataset: dict | None = None) -> list[dict]:
    """The settings a method's 'try several' card can vary: every editable field of the guided settings in force with
    these params ({"key", "label", "param", "path", "field"}). With the dataset, a method whose engine follows the data
    (data_route.py) offers only what that engine reads."""
    offered = None
    if dataset is not None:
        from ..data_route import offered_settings, routed_engine
        offered = offered_settings(method_id, endpoint, params.get("engine") or routed_engine(method_id, dataset, params))
    out = []
    for param in guided:
        if offered is not None and param not in offered:
            continue
        if (method_id, param) == ("PSKM", "tau"):      # one comparison has one time point t*: tau is not varied
            continue
        if not setting_in_force(method_id, param, params, register, endpoint, dataset):
            continue
        spec = setting_fields(method_id, param, register, endpoint, params.get(param))
        if not spec["editable"]:
            continue
        for f in spec["fields"]:
            if f.get("list_value") is not None:      # one value per study: varied as a whole on the settings card only
                continue
            label = setting_name(param) + (f": {f['label']}" if f["path"] else "")
            out.append({"key": axis_key(param, f["path"]), "label": label, "param": param, "path": f["path"], "field": f,
                        "base": spec.get("base")})
    return out


def parse_axis_values(field: dict, raw: str) -> tuple[list, str | None]:
    """The values typed for one axis ('0.1, 0.2, 0.5'; 'pooled, map'; 'yes, no'): (values, problem)."""
    tokens = [t for t in re.split(r"[,;\s]+", (raw or "").strip()) if t]
    if not tokens:
        return [], "Enter at least one value."
    out = []
    for t in tokens:
        if field["kind"] == "choice":
            hit = next((o for o in field["options"] if str(o).lower() == t.lower()), None)
            if hit is None:
                return [], f"'{t}' is not one of: {', '.join(map(str, field['options']))}."
            v = hit
        elif field["kind"] == "yesno":
            if t.lower() not in ("yes", "no", "true", "false"):
                return [], f"'{t}': enter yes or no."
            v = t.lower() in ("yes", "true")
        else:
            try:
                v = float(t)
            except ValueError:
                return [], f"'{t}' is not a number."
            if math.isnan(v) or math.isinf(v):
                return [], f"'{t}' is not a number."
            if field["kind"] == "integer" and v.is_integer():
                v = int(v)
            problem = field_problem(field, v)
            if problem:
                return [], f"{t}: {problem}"
        if v not in out:
            out.append(v)
    if len(out) > MAX_AXIS_VALUES:
        return [], f"At most {MAX_AXIS_VALUES} values."
    return out, None


def setting_sets(method_id: str, params: dict, axes: list[dict], register: MethodRegister, endpoint: str,
                 guided: list[str], dataset: dict | None = None) -> dict:
    """Every combination of the axes' values, as the changes to run next to `params` (the method's own settings):
    {"sets": [{param: value}], "labels": [[(axis label, value)]], "axes": [{"key", "label", "values", "problem"}],
    "problems": [...], "same": n}. A combination equal to the method's own settings is not added (it runs anyway);
    a combination the register refuses is named in problems and left out."""
    options = {o["key"]: o for o in axis_options(method_id, params, register, endpoint, guided, dataset)}
    used, problems = [], []
    for a in axes[:MAX_AXES]:
        o = options.get(a.get("key"))
        if o is None:
            continue
        values, problem = parse_axis_values(o["field"], a.get("raw", ""))
        used.append({"key": o["key"], "label": o["label"], "param": o["param"], "path": o["path"], "base": o["base"],
                     "values": values, "problem": problem})
    if len({u["key"] for u in used}) < len(used):
        problems.append("Choose two different settings.")
    out = {"sets": [], "labels": [], "axes": used, "problems": problems, "same": 0, "left_out": []}
    if problems or not used or any(u["problem"] for u in used):
        return out
    try:          # the method's own settings with its defaults filled in: a combination equal to them is not added
        effective = register.validate_params(method_id, {k: v for k, v in params.items() if v is not None}, endpoint)
    except Exception:
        effective = dict(params)
    if method_id == "SAM" and dataset is not None and endpoint in ("binary", "continuous") and sam_uses_map(params, dataset):
        # the MAP fit's engine defaults (engines/R/14_engine_rmap.R map_with_defaults): 4 components, binary tau HalfNormal(1)
        effective.setdefault("informative_prior", "map")
        effective.setdefault("n_components", 4)
        if endpoint == "binary":
            effective.setdefault("tau_prior", {"dist": "HalfNormal", "scale": 1})
    combos = [[]]
    for u in used:
        combos = [c + [(u, v)] for c in combos for v in u["values"]]
    for combo in combos:
        changed = {}
        for u, v in combo:
            current = changed.get(u["param"], params.get(u["param"]))
            changed[u["param"]] = with_field(current, u["path"], v, u["base"])
        full = dict(params, **changed)
        idle = [u for u, _ in combo if not setting_in_force(method_id, u["param"], full, register, endpoint, dataset)]
        if idle:      # e.g. a MAP setting next to the pooled prior: the engine ignores it, so the run would repeat another
            out["left_out"].append(" × ".join(f"{uu['label']} {show_axis_value(vv)}" for uu, vv in combo)
                                   + f": {setting_name(idle[0]['param'])} is not used with these settings, so it is left out")
            continue
        if all(_same_value(effective.get(k, params.get(k)), x) for k, x in changed.items()):
            out["same"] += 1
            continue
        for u in used:
            spec = setting_fields(method_id, u["param"], register, endpoint, full.get(u["param"]))
            gap = missing_fields(spec, full.get(u["param"])) if u["path"] else []
            if gap:
                problems.append(f"{setting_name(u['param'])}: fill in {', '.join(gap)} in the Next run column first.")
                break
            bad = range_problem(spec, full.get(u["param"]))
            if bad:
                problems.append(" × ".join(f"{uu['label']} {show_axis_value(vv)}" for uu, vv in combo) + f": {bad}")
                break
        else:
            bad = check_settings(method_id, full, register, endpoint, dataset)
            if bad:
                problems.append(" × ".join(f"{uu['label']} {show_axis_value(vv)}" for uu, vv in combo) + f": {bad}")
                continue
            out["sets"].append(changed)
            out["labels"].append([(uu["label"], vv) for uu, vv in combo])
    out["problems"] = list(dict.fromkeys(problems))
    if len(out["sets"]) > MAX_SETS:
        out["problems"].append(f"{len(out['sets'])} combinations; at most {MAX_SETS} can run with one method. Use fewer values.")
        out["sets"], out["labels"] = [], []
    return out


def _same_value(a: Any, b: Any) -> bool:
    """Equal settings, a missing HalfNormal dist counting as HalfNormal (the only one the MAP prior takes)."""
    if isinstance(a, dict) and isinstance(b, dict):
        return {"dist": "HalfNormal", **a} == {"dist": "HalfNormal", **b} if "scale" in a and "scale" in b else a == b
    return a == b


def show_axis_value(v: Any) -> str:
    if v is None:                 # not set: the method's own default applies
        return "default"
    if isinstance(v, bool):
        return "yes" if v else "no"
    if isinstance(v, float):
        return f"{v:g}"
    return str(v)


# ---------------------------------------------------------------------------------------------- run options
def run_options(available: list[str], selected: list[str], values: dict[str, dict], decision_probability: float,
                mode: str | None = None, register: MethodRegister | None = None, dataset: dict | None = None,
                sets: dict[str, list[dict]] | None = None) -> dict:
    """compare-all screen options for one run: every available non-anchor method that is not selected is excluded;
    the analyst's values become overrides (an unset value, None, is left to the method's default); the decision cut-off
    is the analyst's. The covariate answer `mode` reaches the methods whose covariates are optional on the
    `dataset` (covariates_optional: COMMENSURATE; PP_FIXED, NPP and the anchors NO_BORROW and FULL_POOL where their
    hdbayes engine can use the records) as params.adjust: 'ignore' (outcome-based) fits them without covariates,
    'adjust' and 'both' with (when the data have them); None (no answer passed) leaves the method's default. Without the
    dataset, the power priors and the anchors get no adjust. `sets`: per method, the other settings to run next to
    its own (no platform grids otherwise)."""
    exclude = [m for m in available if m not in ANCHORS and m not in selected]
    given = {m: {k: required_override(m, k, x) for k, x in (v or {}).items() if x is not None} for m, v in values.items() if m in selected}
    if mode in ("adjust", "ignore", "both"):
        reg = register or MethodRegister()
        for m in [*ANCHORS, *selected]:
            if (m in ANCHORS or m in available) and covariates_optional(reg, m, dataset):
                given[m] = {"adjust": mode != "ignore", **given.get(m, {})}   # a value set on the method's page wins
    overrides = {m: v for m, v in given.items() if v}
    out = {"exclude": exclude, "overrides": overrides, "decision_probability": float(decision_probability)}
    tried = {m: {"sets": list(v)} for m, v in (sets or {}).items() if v and m in selected}
    if tried:      # the platform's default grids stay off: only the analyst's sets run
        out["grids"] = {**{m: None for m in DEFAULT_GRIDS}, **tried}
    return out


def run_signature(selected: list[str], values: dict[str, dict], decision_probability: float, mode: str | None,
                  alpha: float | None = None, sets: dict[str, list[dict]] | None = None) -> str:
    """Identifies what a run was asked for, so the page can say when the results are out of date."""
    sig = {"sel": sorted(selected), "val": {m: values.get(m) for m in sorted(selected) if values.get(m)},
           "p": round(float(decision_probability), 6), "alpha": None if alpha is None else round(float(alpha), 6),
           "mode": mode}
    tried = {m: (sets or {}).get(m) for m in sorted(selected) if (sets or {}).get(m)}
    if tried:
        sig["sets"] = tried
    return json.dumps(sig, sort_keys=True, default=str)


# ---------------------------------------------------------------------------------------------- read-out
def _norm_cdf(z: float) -> float:
    return 0.5 * (1 + math.erf(z / math.sqrt(2)))


def frequentist_p(result: dict, rule: dict | None) -> tuple[float | None, str | None]:
    """One-sided p-value of a frequentist result for the plan's decision rule: the engine's own test when it reports
    one, else computed from the estimate and its standard error (Wald). (p, how) or (None, None): also when the engine
    marks the rule's quantity not estimable (estimable = false; Tan two-step, CWPP), which has no conclusion."""
    if not_estimable(result, rule):
        return None, None
    d = engine_decision(result, rule)
    if d is not None:
        return float(d["p_value"]), d.get("test") or "engine test"
    if not rule:
        return None, None
    major = str(result.get("method_version") or "").split(".")[0]
    if result.get("method_id") == "TEST_THEN_POOL" and major.isdigit() and int(major) >= 2 and "p_control" in (result.get("estimates") or {}):
        return None, None      # binary 2.0 tests only the paper's comparison; the engine gives no decision for this rule
    est = (result.get("estimates") or {}).get(rule.get("quantity")) or {}
    point = est.get("estimate", est.get("mean"))
    se = est.get("se")
    if point is None or not se or se <= 0:
        return None, None
    z = (float(point) - float(rule.get("threshold", 0))) / float(se)
    p = 1 - _norm_cdf(z) if rule.get("direction") == "greater" else _norm_cdf(z)
    return p, "one-sided Wald test from the estimate and its standard error"


QUANTITY_SYMBOLS = {"risk_difference": ("RD", "risk difference (treatment − control)"),
                    "mean_difference": ("MD", "mean difference (treatment − control)"),
                    "rmst_difference": ("ΔRMST", "RMST difference (treatment − control)"),
                    "log_hr": ("HR", "hazard ratio (treatment / control)")}


def hypothesis(rule: dict | None) -> dict[str, str]:
    """The tested hypothesis of a decision rule in plain symbols (Steve 2026-11-30: say what 'benefit' is):
    {'event': 'RD > 0', 'null': 'H₀: risk difference (treatment − control) ≤ 0.'}. A hazard ratio is shown against 1."""
    if not rule or rule.get("quantity") not in QUANTITY_SYMBOLS:
        return {"event": "benefit", "complement": "no benefit", "null": "H₀: the treatment is no better than control (one-sided).",
                "null_short": "the treatment is no better than control"}
    sym, name = QUANTITY_SYMBOLS[rule["quantity"]]
    t = float(rule.get("threshold") or 0.0)
    if rule["quantity"] == "log_hr":
        t = math.exp(t)
    greater = rule.get("direction", "greater") == "greater"
    tt = f"{t:g}"
    short = name.split(" (")[0]
    return {"event": f"{sym} {'>' if greater else '<'} {tt}", "complement": f"{sym} {'≤' if greater else '≥'} {tt}",
            "null": f"H₀: {name} {'≤' if greater else '≥'} {tt}.", "null_short": f"{short} {'≤' if greater else '≥'} {tt}"}


def plan_hypothesis(plan: dict | None) -> dict[str, str]:
    """hypothesis() of the plan's decision rule with a probability (the one the verdicts use)."""
    rules = (plan or {}).get("decision_rules") or []
    return hypothesis(next((r for r in rules if r.get("probability") is not None), rules[0] if rules else None))


SETTING_NAMES = {
    "a0": "power-prior weight a0", "a0_prior": "prior on the power parameter a0", "tau_prior": "heterogeneity prior",
    "robust_weight": "weight of the robust component", "robust_mean": "centre of the robust component",
    "beta_prior_sd": "prior SD of the MAP mean (logit scale)", "beta_prior": "prior on the MAP mean",
    "n_components": "mixture components of the MAP prior", "robust_n": "robust component worth (patients)",
    "delta": "δ", "informative_prior": "informative prior", "nf_prior": "non-informative prior",
    "prior_odds": "prior odds of no conflict", "total_borrow": "external patients to borrow at most",
    "n_strata": "PS strata", "allocation": "split of the borrowing across strata", "trim": "PS trim",
    "baseline_prior": "prior on the external control mean", "trt_prior": "prior on the treatment effect",
    "tau_fixed": "fixed commensurability", "drop_external": "external data dropped",
    "discount_function": "discount function", "alpha_max": "maximum discount weight", "weibull_shape": "Weibull shape",
    "weibull_scale": "Weibull scale", "fix_alpha": "fixed discount weight", "alpha_test": "test level",
    "test": "test", "ex_probability": "prior probability of exchangeability", "nex_mean": "non-exchangeable mean",
    "nex_sd": "non-exchangeable SD", "hyperpriors": "hyperpriors", "a0_grid": "grid of a0 values for log C(a0)",
    "cut_points": "cut points", "adjust": "covariate adjustment", "q0": "q0"}


def setting_name(param: str) -> str:
    """A setting's name in words, for tables (Steve 2026-11-30: no raw parameter names)."""
    return SETTING_NAMES.get(param, param.replace("_", " "))


def _vague_beta(plan: dict | None) -> tuple[float, float]:
    cp = ((plan or {}).get("estimand") or {}).get("control_vague_prior") or {}
    return float(cp.get("a", 1)), float(cp.get("b", 1))


def setting_lines(method_id: str, rows: list[dict], dataset: dict, plan: dict | None, tag_of) -> list[str]:
    """Each setting a configuration runs with, in words and with the value actually used: 'δ = 0.15 (prefilled
    example)', 'informative prior: pooled external controls, Beta(1 + Σx, 1 + Σ(n − x)) = Beta(144, 158)', 'chi-square
    test (default)'. `tag_of(row)` gives ' (input value)', ' (prefilled example)', ' (default)' or ''. Engine defaults
    are spelled out from the engines (engines/R/15, 14, 19, 22, 23, 24, 27) instead of 'not set'."""
    ep = dataset["endpoint"]["type"]
    hist = dataset.get("historical") or []
    out = []
    for r in rows:
        k, v, tag = r["param"], str(r["value"]), tag_of(r)
        unset = v in ("not set", "", "None")
        if v.endswith("not used: one historical study"):      # RMAP / SAM use the one study directly (parameter guide)
            continue
        if k == "engine" or (k == "drop_external" and (unset or v.lower() == "false")) or (k == "tau_fixed" and (unset or v in ("0", "0.0"))):
            continue
        if k == "a0":
            line = f"power-prior weight a0 = {v}"
        elif k == "a0_prior":
            line = f"prior on the power parameter a0: {v}"
        elif k == "tau_prior" and method_id == "COMMENSURATE_SURV":
            line = "commensurability prior τ ~ " + ("Gamma(0.001, 0.001)" if unset else v)
        elif k == "tau_prior":
            if method_id == "COMMENSURATE":
                line = "commensurability prior τ ~ " + ("Gamma(0.001, 0.001 σ²), σ the outcome's reference SD" if unset and ep == "continuous"
                                                      else "Gamma(0.001, 0.001)" if unset else v)
            else:
                line = "between-study heterogeneity τ ~ " + (v if not unset else "HalfNormal(1) on the logit scale" if ep == "binary"
                                                             else "HalfNormal(σ_h / 2), σ_h the external reference SD")
        elif k == "robust_weight":
            line = f"weight of the robust (vague) component = {v}"
        elif k == "robust_mean":
            line = "robust component centred at " + ("the MAP mean" if unset else v)
        elif k == "beta_prior_sd":
            line = f"prior SD of the MAP mean on the logit scale = {v}"
        elif k == "beta_prior":
            line = "prior on the MAP mean, N(mean, SD): " + ("N(0, 100 σ_h)" if unset else v)
        elif k == "n_components":
            line = f"MAP prior approximated by up to {'4' if unset else v} mixture components"
        elif k == "robust_n":
            line = f"robust component worth {v} patient{'s' if v != '1' else ''}"
        elif k == "delta":
            line = "δ = " + ("0.2 × the concurrent-control SD" if "current-control sd" in v else v)
        elif k == "informative_prior":
            # SAM 2.0's default by study count, as the parameter guide words it: map with two or more studies, the study itself with one
            if v.startswith("map") or v.startswith("the historical study itself"):
                v = "map" if len(hist) >= 2 else ("pooled_beta" if ep == "binary" else "pooled_normal")
            if v == "pooled_beta" and hist and all(h.get("x") is not None and h.get("n") for h in hist):
                a, b = _vague_beta(plan)
                X, N = sum(h["x"] for h in hist), sum(h["n"] for h in hist)
                line = (f"informative prior: pooled external controls, Beta({a:g} + Σx, {b:g} + Σ(n − x)) = "
                        f"Beta({a + X:g}, {b + N - X:g})")
            elif v == "pooled_normal":
                line = "informative prior: pooled external controls, a normal prior at the pooled external mean"
            elif v == "map":
                line = f"informative prior: MAP prior from {len(hist)} external stud{'y' if len(hist) == 1 else 'ies'}"
            else:
                line = f"informative prior: {v}"
        elif k == "nf_prior":
            if not unset:
                line = f"non-informative prior: {v}"
            elif ep == "binary":
                a, b = _vague_beta(plan)
                line = f"non-informative prior: Beta({a:g}, {b:g})" + (", the plan's control prior" if method_id == "PS_SAM" else "")
            elif method_id == "PS_SAM":       # engine 24: SAMprior's unit-information normal on the PS-weighted external data
                line = "non-informative prior: unit-information normal at the PS-weighted external mean and SD (SAMprior's)"
            else:
                line = "non-informative prior: unit-information normal, N(mean, SD) = N(θ_h, σ_h) (SAMprior's)"
        elif k == "prior_odds":
            line = "prior odds of no conflict = " + ("1" if unset else v)
        elif k == "total_borrow":
            line = f"borrows up to {v} external patients"
        elif k == "n_strata":
            line = f"{v} PS strata"
        elif k == "allocation":
            line = {"distance": "borrowing split across strata by PS overlap",
                    "inverse_distance": "borrowing split across strata by 1 / (1 − PS overlap)"}.get(v, f"borrowing split across strata: {v}")
        elif k == "trim":
            line = f"PS trim {v}"
        elif k == "baseline_prior" and ep == "survival" and method_id in ("NO_BORROW", "FULL_POOL", "PP_FIXED", "NPP"):
            line = "prior on each interval's baseline hazard: " + ("half-normal(0, 10), hdbayes' default" if unset else f"half-normal, {v}")
        elif k == "baseline_prior" and ep == "survival":
            line = "prior on the external control log hazard in each interval, N(mean, SD): " + ("N(0, 10)" if unset else v)
        elif k == "baseline_prior":
            line = "prior on the external control " + ("mean: the plan's control prior" if unset and ep == "continuous"
                                                         else "log-odds, N(mean, SD): N(0, 10)" if unset
                                                         else ("log-odds, N(mean, SD): " if ep == "binary" else "mean, N(mean, SD): ") + v)
        elif k == "trt_prior":
            line = "prior on the treatment effect, N(mean, SD): " + ("N(0, 100 σ)" if unset and ep == "continuous" else "N(0, 10)" if unset else v)
        elif k == "drop_external":
            line = "external data dropped (no borrowing)"
        elif k == "tau_fixed":
            line = f"commensurability fixed at τ = {v}"
        elif k == "discount_function":
            line = f"{v.capitalize()} discount function"
        elif k == "alpha_max":
            line = f"maximum discount weight = {v}"
        elif k == "weibull_shape":
            line = f"Weibull shape = {v}"
        elif k == "weibull_scale":
            line = f"Weibull scale = {v}"
        elif k == "fix_alpha":
            line = "discount weight fixed at its maximum" if v.lower() == "true" else "discount weight estimated from the data"
        elif k == "alpha_test":
            line = f"test at α = {v}"
        elif k == "test":
            line = {"chisq": "chi-square test", "fisher": "Fisher's exact test", "z": "z-test"}.get(v, f"{v} test")
        elif k == "ex_probability":
            line = f"prior probability of exchangeability = {v}"
        elif k == "nex_mean":
            line = "non-exchangeable mean: " + ("the MAP posterior mean of the log hazards" if unset else v)
        elif k == "nex_sd":
            line = f"non-exchangeable SD = {v}"
        elif k == "hyperpriors":
            line = "hyperpriors: " + ("the reference paper's" if unset else v)
        else:     # a setting the engine fills in when the plan leaves it out (NPP's a0 grid, CWPP's cut points, ...)
            line = f"{setting_name(k)}: the method's default" if unset else f"{setting_name(k)} = {v}"
        out.append(line + tag)
    return out


def not_estimable(result: dict, rule: dict | None) -> str | None:
    """Why the engine marks the rule's quantity not estimable on these data (its estimate has estimable = false), else None."""
    est = (result.get("estimates") or {}).get((rule or {}).get("quantity")) or {}
    if est.get("estimable") is False:
        return est.get("not_estimable") or "not estimable on these data"
    return None


def engine_decision(result: dict, rule: dict | None) -> dict | None:
    """The engine's own test of this decision rule: the same quantity, direction and threshold, and the same name when
    both have one (plans may repeat a name); a test that names neither a rule nor a quantity counts for any rule; with
    no rule, the first test that has a p-value."""
    for d in result.get("frequentist_decisions") or []:
        if d.get("p_value") is None:
            continue
        if rule is None or (d.get("name") is None and d.get("quantity") is None):
            return d
        same = (d.get("quantity"), d.get("direction"), float(d.get("threshold") or 0)) == \
            (rule.get("quantity"), rule.get("direction"), float(rule.get("threshold") or 0))
        if same and (d.get("name") is None or rule.get("name") is None or d["name"] == rule["name"]):
            return d
    return None


def two_sided(result: dict, rule: dict | None) -> dict | None:
    """{'favourable': bool} when the engine's test of the rule is two-sided (PSKM test_sides two_sided), else None."""
    d = engine_decision(result, rule)
    if d is None or d.get("sides") != "two-sided":
        return None
    z = d.get("statistic") or 0.0
    return {"favourable": (z > 0) if d.get("direction") == "greater" else (z < 0)}


def survival_tests_line(result: dict) -> str | None:
    """PSKM's three tests at tau in one line (RMST difference first), or None for a result without them."""
    surv = result.get("survival") or {}
    tests = surv.get("tests") or []
    if not tests:
        return None
    names = {"rmst_difference": "RMST difference", "survival_difference": "survival difference", "logrank": "log-rank O − E"}
    parts = []
    for t in tests:
        head = f"{names.get(t['statistic'], t['statistic'])} {t['estimate']:+.3g} (SE {t['se']:.3g}"
        parts.append(head + (f", {t['sides']} p {t['p_value']:.3f})" if t.get("p_value") is not None else ", not tested: SE 0)"))
    return f"At τ = {time_text(surv.get('t_star'))}, jackknife SE: " + "; ".join(parts) + ". Log-rank: negative = fewer treated events than expected."


PS_FIT = {
    "PS_SAM": "PS-SAM: current controls vs external controls",
    "PSCL": "PSCL: trial membership (both current arms vs the external controls), strata on both current arms, overlap from the current controls",
    "PSKM": "PSKM: trial membership (both current arms vs the external controls), strata on both current arms, overlap from the current controls",
    "PS_PP": "PS power prior: trial membership (both current arms vs the external controls)",
}


def ps_fit_words(method_ids) -> str | None:
    """How each propensity-score method in the plan fits its score, one clause per method; None when none does."""
    parts = [PS_FIT[m] for m in dict.fromkeys(method_ids) if m in PS_FIT]
    return "; ".join(parts) if parts else None


def p_words(v: dict) -> str:
    """'one-sided p 0.012' or 'two-sided p 0.040' for a frequentist verdict."""
    return f"{v.get('sides') or 'one-sided'} p {v['value']:.3f}"


def time_text(x) -> str:
    """A number as entered (shortest round-trip form), so 13.164399999 never shows as 13.1644: time points, and the
    values in editable fields (a rounded field would change the value when saved again)."""
    from ..survival import _num
    return _num(x) if isinstance(x, (int, float)) and not isinstance(x, bool) else str(x)


def floor_text(x: float, digits: int = 6) -> str:
    """x written with `digits` significant digits, rounded down in decimal (from the float's shortest repr), so that the
    number shown is never above x."""
    from decimal import ROUND_FLOOR, Decimal
    d = Decimal(repr(float(x)))
    if d <= 0:
        return f"{x:g}"
    q = Decimal(1).scaleb(d.adjusted() - digits + 1)
    v = d.quantize(q, rounding=ROUND_FLOOR)
    if float(v) > x:                         # cannot happen from repr; kept as the guarantee
        v -= q
    t = format(v, "f")
    return t.rstrip("0").rstrip(".") if "." in t else t


def frequentist_level(alpha: float | None, cut: float | None) -> float | None:
    """The one-sided level frequentist methods are judged at: the analyst's own `alpha`, else 1 - the Bayesian cut-off.
    The verdicts and every line that states the rule use this, so the two cannot disagree."""
    if alpha is not None:
        return float(alpha)
    return None if cut is None else 1 - float(cut)


def verdicts(rows: list[dict], results: list[dict], plan: dict, alpha: float | None = None) -> list[dict]:
    """Per executed configuration: does it meet the decision rule? Bayesian: P(benefit) above the plan's cut-off.
    Frequentist: one-sided p below `alpha`, the analyst's own level (1 - cut-off when not given). Numbers copied from the
    engine results (p computed when the engine gives an estimate and SE but no test)."""
    rule = next((r for r in plan.get("decision_rules", []) if r.get("probability") is not None), None)
    cut = rule.get("probability") if rule else None
    level = frequentist_level(alpha, cut)
    by_id = {r["config_id"]: r for r in results}
    out = []
    for row in rows:
        v = {"config_id": row["config_id"], "method_id": row["method_id"], "status": row["status"], "kind": None,
             "value": None, "meets": None, "how": None}
        if row["status"] == "ok" and cut is not None:
            if row.get("decision_probability") is not None:
                v.update(kind="probability", value=float(row["decision_probability"]),
                         meets=float(row["decision_probability"]) > cut)
            else:
                res = by_id.get(row["config_id"], {})
                why = not_estimable(res, rule)
                if why:
                    v.update(how=f"no conclusion: the {rule.get('quantity')} is not estimable on these data ({why})")
                p, how = frequentist_p(res, rule)
                if p is not None and level is not None:
                    # a two-sided p (PSKM's test_sides two_sided) is judged at twice the one-sided level, in the rule's
                    # direction only: the same threshold for benefit (one-sided 0.025 / two-sided 0.05)
                    two = two_sided(res, rule)
                    ok = p < 2 * level and two["favourable"] if two else p < level
                    v.update(kind="p_value", value=p, meets=ok, how=how, sides="two-sided" if two else "one-sided",
                             level=2 * level if two else level)
        out.append(v)
    return out


def readout(rows: list[dict], verdict_rows: list[dict], plan: dict, register: MethodRegister | None = None) -> dict:
    """The headline of a comparison: how many methods meet the rule, which ones, and where the two anchors stand."""
    rule = next((r for r in plan.get("decision_rules", []) if r.get("probability") is not None), None)
    base = [v for v, r in zip(verdict_rows, rows) if not r.get("base_config_id")]
    judged = [v for v in base if v["meets"] is not None]
    meeting = [v for v in judged if v["meets"]]
    anchors = {v["method_id"]: v for v in base if v["method_id"] in ANCHORS}
    names = [method_name(v["method_id"], register) for v in meeting if v["method_id"] not in ANCHORS]
    failed = [v for v in base if v["status"] != "ok"]
    if not judged:
        headline = "No configuration could be judged against the decision rule."
    elif not meeting:
        headline = f"None of the {len(judged)} methods meets the decision rule."
    else:
        headline = f"{len(meeting)} of {len(judged)} methods meet the decision rule"
        headline += (": " + ", ".join(names) + "." if names else ".")
    nb = anchors.get("NO_BORROW")
    anchor_line = None
    if nb and nb["meets"] is not None:
        anchor_line = ("Without borrowing the trial already meets the rule." if nb["meets"]
                       else "Without borrowing the trial does not meet the rule.")
    return {"headline": headline, "anchor_line": anchor_line, "n_judged": len(judged), "n_meeting": len(meeting),
            "failed": [v["config_id"] for v in failed], "cut": rule.get("probability") if rule else None}


def rule_text(plan: dict, dataset: dict) -> str:
    """The decision rule in words, e.g. 'P(treatment response rate higher than control) > 0.975'."""
    rule = next((r for r in plan.get("decision_rules", []) if r.get("probability") is not None), None)
    if not rule:
        return "no decision rule"
    endpoint = dataset["endpoint"]["type"]
    better = "higher" if rule.get("direction") == "greater" else "lower"
    name = str(dataset["endpoint"].get("name") or "").strip()
    what = {"binary": f"rate of {name}" if name else "response rate", "continuous": "mean",
            "survival": "restricted mean survival time"}.get(endpoint, "outcome")
    return f"P(treatment {what} {better} than control) > {rule['probability']:g}"


# ---------------------------------------------------------------------------------------------- outcome direction
# Whether a higher or a lower value is better is decided by a model from what the outcome is (its name, the disease, the
# file and column names), never from the data's results: the direction sets which side the decision rule tests, so it must
# not depend on which arm looks better. The analyst sees the answer and its reason and can turn it round.
DIRECTION_INSTRUCTIONS = """You decide, for one outcome of a two-arm clinical trial, which way is better for the patient, so
that the analysis tests the right side. "higher_is_better" means a larger value of the compared quantity is good for the
patient; "lower_is_better" means a smaller value is.

- Binary outcome: the compared quantity is the proportion of patients whose outcome is recorded as 1 (yes). A response,
  remission, cure, success or responder definition (for example ASAS20, ACR20, PASI 75) is higher_is_better. Death, an
  adverse event, relapse, infection, hospitalisation, treatment failure or any other harm is lower_is_better.
- Continuous outcome: the compared quantity is the mean of the measured value. Use what the scale measures in the named
  disease: a symptom, disease-activity or severity score where a higher score means worse disease (for example CDAI in
  Crohn's disease, PASI, HAM-D, pain on a visual analogue scale, HbA1c in diabetes, viral load, systolic blood pressure in
  hypertension) is lower_is_better; a function, capacity or quality-of-life measure (for example FEV1, 6-minute walk
  distance, SF-36, haemoglobin in anaemia) is higher_is_better. A change from baseline keeps the direction of the scale.
- Time to event: the compared quantity is the time until the event. When the event is harmful (death, progression,
  relapse, a cardiovascular event) a longer time is better: higher_is_better. When the event is wanted (healing, response,
  recovery, discharge) a shorter time is better: lower_is_better.

Decide only from what the outcome is and the disease. You are shown no results, and the direction must never depend on
which arm looks better. Answer "unsure" when the name does not tell which way is better, for example a generic name such as
"outcome", "score" or "value", an abbreviation you do not know, or a measure whose good direction depends on a disease that
is not given; then write in `question` the one short question to ask the analyst, and leave it empty otherwise. Write
`compared` as what the analysis compares, in plain words (for example "the proportion of patients with an ASAS20
response"), and `reason` in one or two plain sentences."""

DIRECTION_SCHEMA = {
    "type": "object",
    "additionalProperties": False,
    "required": ["direction", "compared", "reason", "question"],
    "properties": {
        "direction": {"enum": ["higher_is_better", "lower_is_better", "unsure"]},
        "compared": {"type": "string", "description": "what the analysis compares, in plain words"},
        "reason": {"type": "string", "description": "one or two plain sentences"},
        "question": {"type": "string", "description": "when unsure, the one question to ask the analyst; otherwise empty"},
    },
}

_COMPARED = {"binary": "the proportion of patients whose outcome below is recorded as 1 (yes)",
             "continuous": "the mean of the outcome below",
             "survival": "the time until the event below (patients without it are censored)"}


def direction_context(*, endpoint: str, outcome_name: str, disease: str | None = None, file_name: str | None = None,
                      other_columns: list[str] | None = None, time_unit: str | None = None) -> dict[str, Any]:
    """What the model may read to decide the direction: what the outcome is, never any result of the trial."""
    ctx: dict[str, Any] = {"endpoint_type": endpoint, "the_analysis_compares": _COMPARED[endpoint],
                           "outcome": str(outcome_name or "").strip(),
                           "disease_or_condition": str(disease or "").strip() or "(not given)"}
    if file_name:
        ctx["file_name"] = file_name
    if other_columns:
        ctx["other_columns_in_the_table"] = [str(c) for c in other_columns][:40]
    if endpoint == "survival" and time_unit:
        ctx["time_unit"] = time_unit
    return ctx


# whole endpoint names whose event is plainly adverse; anything else (a longer name, a condition, a good event) goes to the
# model. Bare 'progression' is not here: it can be progression of labour, a good event.
_ADVERSE_EVENTS = frozenset((
    "death", "death from any cause", "all cause death", "all cause mortality", "mortality", "disease progression",
    "progression or death", "disease progression or death", "death or progression", "relapse", "first relapse", "relapse or death",
    "recurrence", "first recurrence", "disease recurrence", "recurrence or death", "treatment failure", "metastasis",
    "distant metastasis"))
_ADVERSE_SURVIVAL = frozenset((
    "survival", "overall survival", "progression free survival", "event free survival", "disease free survival",
    "relapse free survival", "recurrence free survival", "metastasis free survival", "distant metastasis free survival"))
# an abbreviation alone can mean something else (TTP is also time to pregnancy): it counts only in brackets after a full name
_ADVERSE_ABBREVIATIONS = frozenset(("os", "pfs", "efs", "dfs", "rfs", "mfs", "ttp"))


def _plain_adverse(phrase: str) -> bool:
    phrase = phrase.strip()
    if phrase in _ADVERSE_SURVIVAL or phrase in _ADVERSE_EVENTS:
        return True
    for lead in ("time to ", "time until "):
        if phrase.startswith(lead):
            return phrase[len(lead):].strip() in _ADVERSE_EVENTS
    return False


def survival_direction_by_rule(outcome_name: str | None) -> dict[str, str] | None:
    """Time to a plainly adverse event (death, progression, relapse, recurrence, treatment failure, or an overall / '...-free'
    survival endpoint): a longer time is better, set by rule without a model call. Only a whole name from the list counts,
    with an optional bracket that is itself on the list or a usual abbreviation ('death (overall survival)', 'overall
    survival (OS)'); a bare abbreviation, a longer name ('time to clinical stabilization in acute heart failure'), a good
    event or anything unclear is left to the model."""
    name = " ".join(re.sub(r"[-\u2010-\u2015]", " ", str(outcome_name or "")).lower().split()).rstrip(".").strip()
    m = re.fullmatch(r"([^()]+?)\s*(?:\(([^()]+)\))?", name)
    bracket = None if m is None or m.group(2) is None else m.group(2).strip()
    if not m or not _plain_adverse(m.group(1)) or (bracket is not None and not (_plain_adverse(bracket)
                                                                               or bracket in _ADVERSE_ABBREVIATIONS)):
        return None
    return {"by": "rule", "direction": "higher_is_better",
            "reason": f"the event behind '{m.group(1).strip()}' is adverse, so a longer time to it is better."}


def check_direction_reply(data: Any) -> dict[str, str]:
    """The model's answer in a fixed shape: an answer without a clear direction, or 'unsure' without a question, counts as
    unsure, so the analyst is asked."""
    if not isinstance(data, dict):
        return {"direction": "unsure", "compared": "", "reason": "",
                "question": "Is a higher or a lower value of this outcome better for the patient?"}
    out = {k: " ".join(str(data.get(k) or "").split())[:600] for k in ("direction", "compared", "reason", "question")}
    if out["direction"] not in ("higher_is_better", "lower_is_better"):
        out["direction"] = "unsure"
        out["question"] = out["question"] or "Is a higher or a lower value of this outcome better for the patient?"
    else:
        out["question"] = ""
    return out


def direction_words(direction: str) -> str:
    return "higher is better" if direction == "higher_is_better" else "lower is better"


# ---------------------------------------------------------------------------------------------- assistant
ASSISTANT_SCHEMA = {
    "type": "object",
    "additionalProperties": False,
    "required": ["reply", "actions"],
    "properties": {
        "reply": {"type": "string", "description": "Answer to the analyst, short Markdown. A number from the results is "
                                                   "written as {{path}}; never type it."},
        "actions": {
            "type": "array",
            "items": {
                "type": "object", "additionalProperties": False,
                "required": ["type", "method_ids", "method_id", "param", "value", "label"],
                "properties": {
                    "type": {"type": "string", "enum": ["select_methods", "open_method", "set_value", "show_comparison"]},
                    "method_ids": {"type": "array", "items": {"type": "string"}},
                    "method_id": {"type": "string"},
                    "param": {"type": "string"},
                    "value": {"type": ["number", "string", "null"], "description": "a number; or \"historical_mean\" for a value marked no default that offers it"},
                    "label": {"type": "string", "description": "Button text, at most 6 words"},
                },
            },
        },
    },
}

ASSISTANT_INSTRUCTIONS = """You are the assistant inside a dashboard for borrowing external controls in a clinical trial.
The analyst sees: their data, a list of methods on the left (some selected; two benchmarks, no borrowing and full
pooling, always run), and the results of the last run. The analyst is a trial statistician who may not have used
borrowing methods: explain a term the first time you use it.

Answer the analyst's message in plain words, briefly (at most about 120 words), as a statistician colleague would.
- Use only the context below. If something is not in it, say so.
- Numbers from the results: write {{path}} (the path of the number in `results`, keys joined by '/', list items by their
  config_id), never type them. The program fills them in. Numbers that are not results (a parameter value the analyst
  may choose, a probability cut-off) may be typed.
- Recommending methods: base it on the design of the data (endpoint, number of external studies, covariates, the
  analyst's covariate answer), never on which method gives the more favourable result.
- Asked which method to report: there is no primary analysis in this studio; every method is tested against the same
  decision rule. Say what each method assumes and how the results differ, and that a confirmatory analysis must be the
  one its analysis plan prespecified. Do not pick a method because of its result.
- When the context has `test_results`, state the test results exactly as given there (reject / do not reject H₀ per
  method); never call one method the conclusion. `checks` lists the six checks and their status.
- A value marked "no default" (robust MAP's centre of the prior on the mean control outcome, continuous endpoint) has
  to be chosen by the analyst; the method does not run without it. Never choose it on your own: when the analyst says
  how they want it chosen, propose set_value with "historical_mean" (the pooled mean of all historical patients) or
  with their number.
- A value marked "prefilled example" was not chosen by the analyst: say so when it matters (a clinically significant
  difference δ, a fixed discount, a borrowing amount must come from the protocol). δ is a difference in the control
  arm, not a non-inferiority margin.
- Use the methods' names as the page shows them (`name`), not their ids.
- You cannot run anything. Running needs the analyst to press Run. You may propose up to four actions as buttons:
  select_methods (method_ids = the methods to select; the two benchmarks always run), open_method (method_id), set_value
  (method_id, param, value: only for the values listed under `values_to_choose`), show_comparison.
  Fill every field of an action; use "" or [] or null for the fields an action does not use.
- If the question is about what a parameter does, use `parameter_guide`.
"""


def assistant_context(*, dataset: dict, question: dict | None, mode: str | None, methods: list[dict],
                      values: dict[str, dict], decision_rule: str, guide: list[dict] | None,
                      facts: dict | None, history: list[dict]) -> dict:
    """What the assistant reads: compact and free of patient-level data."""
    cur = dataset.get("current") or {}
    return {
        "data": {"endpoint": dataset["endpoint"], "current_trial": cur,
                 "historical_studies": [{k: h.get(k) for k in ("study_id", "n", "x", "mean", "sd") if k in h}
                                        for h in dataset.get("historical") or []],
                 "covariates": (question or {}).get("covariates"), "covariate_balance": (question or {}).get("why"),
                 "covariate_answer": mode},
        "decision_rule": decision_rule,
        "methods": methods,
        "values_to_choose": values,
        "parameter_guide": guide or [],
        "results": facts,
        "conversation": history[-8:],
    }


def check_actions(actions: list[dict], available: list[str], values: dict[str, dict]) -> list[dict]:
    """Keep the actions the page can apply: known methods, and set_value only for a value the analyst chooses."""
    ok = []
    for a in actions or []:
        t = a.get("type")
        if t == "select_methods":
            ids = [m for m in a.get("method_ids") or [] if m in available and m not in ANCHORS]
            if ids:
                ok.append({"type": t, "method_ids": ids, "label": a.get("label") or "Select these methods"})
        elif t == "open_method" and a.get("method_id") in available:
            ok.append({"type": t, "method_id": a["method_id"], "label": a.get("label") or "Open"})
        elif t == "set_value" and a.get("method_id") in values and a.get("param") == values[a["method_id"]]["param"] \
                and ((isinstance(a.get("value"), (int, float)) and not isinstance(a.get("value"), bool))
                     or (a.get("value") == HISTORICAL_MEAN and values[a["method_id"]].get("required"))):
            shown = a["value"] if isinstance(a["value"], str) else f"{a['value']:g}"
            ok.append({"type": t, "method_id": a["method_id"], "param": a["param"], "value": a["value"],
                       "label": a.get("label") or f"Set {a['param']} = {shown}"})
        elif t == "show_comparison":
            ok.append({"type": t, "label": a.get("label") or "Show the comparison"})
    return ok[:4]


def _as_number(token: str) -> float | None:
    try:
        return float(token.replace("−", "-").rstrip("%").strip())
    except ValueError:
        return None


def render_reply(text: str, box, allowed_numbers: set[float] | None = None) -> dict:
    """Fill the {{references}} of a reply from the results (agent.explain.render_explanation). A typed number is
    accepted only when it is one the analyst chooses (a parameter value, the cut-off: `allowed_numbers`); any other typed
    number, an unknown reference or a number placed next to another method is listed as unverified. Without results the
    text is returned as written. Returns {'text', 'verified', 'unverified'}."""
    if box is None:
        return {"text": text, "verified": None, "unverified": []}
    from ..agent.explain import render_explanation
    study_ids = tuple(h.get("study_id") for h in box.dataset.get("historical") or [] if h.get("study_id"))
    out = render_explanation(text, box.quotable(), box._configs(), identifiers=study_ids)
    allowed = {round(x, 9) for x in (allowed_numbers or set())}
    problems = [p for p in out["problems"]
                if not (p["kind"] == "typed_number" and (n := _as_number(p["token"])) is not None
                        and (round(n, 9) in allowed or round(n / 100, 9) in allowed and p["token"].endswith("%")))]
    unverified = list(dict.fromkeys(p["token"] for p in problems))
    return {"text": out["text"], "verified": not problems, "unverified": unverified}


# ---------------------------------------------------------------------------------------------- cautions
SERIOUS_WORDS = ("divergent", "r-hat", "rhat", "did not converge", "not converge", "failed", "unstable", "singular", "non-finite")


def _false_anywhere(obj, key: str) -> bool:
    if isinstance(obj, dict):
        return obj.get(key) is False or any(_false_anywhere(v, key) for v in obj.values())
    if isinstance(obj, list):
        return any(_false_anywhere(v, key) for v in obj)
    return False


def unresolved_a0_grid(result: dict | None) -> str | None:
    """NPP on engine hdbayes (binary glm.npp, survival pwe.npp): when the a0 grid of log C(a0) was still too coarse
    where the a0 posterior sits after the last refinement (a0_grid_resolved false), the engine's warning about it (or a
    short line); None otherwise. The numbers are returned, warned, not refused: the run checks fail it as convergence."""
    if not _false_anywhere(result or {}, "a0_grid_resolved"):
        return None
    said = [" ".join(str(w).split()) for w in (result or {}).get("warnings") or [] if "a0 grid" in str(w)]
    return said[0] if said else "log C(a0): the a0 grid does not resolve where the a0 posterior sits; the a0 posterior may be inaccurate"


def after_text(ps: dict) -> str:
    """How a PS method's after-adjustment SMD is described: 'after weighting', or 'after matching' for a matching route."""
    return "after matching" if ps.get("route") == "matching" else "after weighting"


def cautions(result: dict | None, row: dict | None = None) -> list[str]:
    """Short warnings to show next to a method's verdict: too many external controls dropped for poor overlap, a
    covariate still imbalanced after the adjustment, a clear conflict between the current controls and the prior the
    method borrowed, and engine warnings about the fit itself (divergences, convergence). Informational engine notes are
    not cautions (engine_notes lists them all)."""
    out: list[str] = []
    if not result or result.get("status") != "ok":
        return out
    b = result.get("borrowing") or {}
    ps = b.get("ps_diagnostics") or {}
    if ps:
        thr = ps.get("thresholds") or {}
        trim = ps.get("trimming") or {}
        n_ext, n_trim = trim.get("n_external"), trim.get("n_trimmed", 0)
        if n_ext and n_trim / n_ext > thr.get("trimmed_fraction", 0.2):
            out.append(f"{n_trim} of {n_ext} external controls ({n_trim / n_ext:.0%}) were dropped for poor overlap.")
        after = [(abs(x[k]), x.get("covariate"), k) for x in (ps.get("smd") or {}).get("rows", [])
                 for k in ("after_weighting", "within_strata") if x.get(k) is not None]
        worst = max(after, default=None)
        if worst and worst[0] > thr.get("abs_smd", 0.1):
            where = after_text(ps) if worst[2] == "after_weighting" else "within the strata"
            out.append(f"{worst[1]} is still imbalanced {where} (|SMD| {worst[0]:.2f}; limit {thr.get('abs_smd', 0.1):g}).")
    p = (row or {}).get("prior_predictive_p")
    if (row or {}).get("method_id") not in ("NO_BORROW", "FULL_POOL") and isinstance(p, (int, float)) and p < 0.05:
        out.append(f"The current controls conflict with the prior this method borrowed (prior-predictive p = {p:.3f}).")
    grid = unresolved_a0_grid(result)
    if grid:
        out.append(grid[:200])
    for w in result.get("warnings") or []:
        text = str(w).strip()
        if any(s in text.lower() for s in SERIOUS_WORDS) and text not in out and " ".join(text.split()) != grid:
            out.append(text[:200])
    return out


def engine_notes(result: dict | None) -> list[str]:
    """Every warning the engine attached to the result, as written."""
    return [str(w).strip() for w in (result or {}).get("warnings") or [] if str(w).strip()]


_EXTERNAL_WORDS = ((re.compile(r"\bHistorical\b"), "External"), (re.compile(r"\bhistorical\b"), "external"),
                   (re.compile(r"\bThe history\b"), "The external data"), (re.compile(r"\bthe history\b"), "the external data"))


def external_words(text):
    """Text that the engines or the shared code wrote, in the Studio's words (Steve 2026-11-29: "external controls"
    everywhere): 'historical' as a word becomes 'external' and 'the history' 'the external data'; package names such as
    historicalborrow and keys such as historical_n stay. Display only: result files, R calls and the review table keep
    the original words."""
    if not isinstance(text, str) or not text:
        return text
    for rx, word in _EXTERNAL_WORDS:
        text = rx.sub(word, text)
    return text


def weight_words(weight: dict | None) -> str | None:
    """'SAM data-dependent weight 0.561' from a borrowing weight, or None when the method has no weight."""
    from ..agent.explain import WEIGHT_LABELS
    if not weight or weight.get("value") is None or weight.get("definition") in (None, "", "none"):
        return None
    label = WEIGHT_LABELS.get(weight["definition"], weight["definition"].replace("_", " "))
    v = weight["value"]
    return f"{label[:1].upper()}{label[1:]}: {v:.3g}" if isinstance(v, (int, float)) else f"{label}: {v}"


# ---------------------------------------------------------------------------------------------- display of AI text
def display_text(text: str, register: MethodRegister | None = None) -> str:
    """Make a verified explanation readable on screen: method ids become the methods' names, and a bracketed definition
    after a number ('(ELIR definition, effective control prior)') is kept at its first appearance only. Display only:
    the check has already run on the text the agent submitted."""
    import re
    ids = "|".join(re.escape(m) for m in sorted(METHOD_INFO, key=len, reverse=True))
    out = re.sub(rf"(?<![\w(-])({ids})(?![\w)-])", lambda m: METHOD_INFO[m.group(1)]["name"], text)   # one pass; "(PSCL)" stays
    seen: set[str] = set()

    def once(m):
        key = m.group(0)
        if key in seen:
            return ""
        seen.add(key)
        return key

    return re.sub(r" \((?:[^()]*definition[^()]*)\)", once, out)


# ---------------------------------------------------------------------------------------------- comparison summary
INTERVAL_KIND = {"equal_tailed_credible": "credible", "hpd_credible": "credible"}


def interval_kind(summary: dict | None) -> str:
    t = (summary or {}).get("interval_type") or ""
    return INTERVAL_KIND.get(t, "credible" if "credible" in t else ("confidence" if t else ""))


def favours(rule: dict | None) -> tuple[str, str]:
    """(left, right) labels of an effect axis: which side favours the treatment under the decision rule."""
    if rule and rule.get("direction") == "less":
        return "favours treatment", "favours control"
    return "favours control", "favours treatment"


def summary_lines(rows: list[dict], verdict_rows: list[dict], plan: dict, results: list[dict],
                  register: MethodRegister | None = None) -> dict:
    """The top of a comparison: the range of effect estimates first (how much the conclusion moves with borrowing), then
    which analyses meet the decision rule and how, then the cautions to check before reporting. Numbers are the engines'."""
    base = [r for r in rows if not r.get("base_config_id") and r["status"] == "ok" and (r.get("effect") or {}).get("point") is not None]
    by_cfg = {v["config_id"]: v for v in verdict_rows}
    res = {r["config_id"]: r for r in results}
    cont = bool(rows) and rows[0]["control_quantity"] in ("mean_control", "rmst_control")
    from .views import _decimals  # local: views imports plotly

    def fmt(x, width=None):
        d = _decimals(width) if cont and width else 3
        return f"{x:+.{d}f}"

    out: dict[str, Any] = {"effect": None, "met": None, "cautions": []}
    if base:
        width = max((r["effect"].get("upper", 0) - r["effect"].get("lower", 0)) for r in base) or None
        nb = next((r for r in base if r["method_id"] == "NO_BORROW"), None)

        def span(group, words):
            if not group:
                return ""
            lo = min(group, key=lambda r: r["effect"]["point"]); hi = max(group, key=lambda r: r["effect"]["point"])
            if lo is hi:
                return f"{words}: {fmt(lo['effect']['point'], width)} ({method_name(lo['method_id'], register)})."
            return (f"{words}: from {fmt(lo['effect']['point'], width)} ({method_name(lo['method_id'], register)}) to "
                    f"{fmt(hi['effect']['point'], width)} ({method_name(hi['method_id'], register)}).")

        unadj = [r for r in base if adjustment_label(r["method_id"], r.get("uses_covariates")) == "unadjusted"]
        adj = [r for r in base if adjustment_label(r["method_id"], r.get("uses_covariates")) != "unadjusted"]
        if adj:
            text = " ".join(x for x in (span(unadj, f"Treatment effect, {len(unadj)} unadjusted analyses"),
                                        span(adj, f"{len(adj)} covariate-adjusted")) if x)
        else:
            text = span(base, f"Treatment effect across {len(base)} analyses")
        if nb and nb["effect"].get("lower") is not None:
            text += (f" Without borrowing: {fmt(nb['effect']['point'], width)}, 95% {interval_kind(nb['effect'])} interval "
                     f"{fmt(nb['effect']['lower'], width)} to {fmt(nb['effect']['upper'], width)}.")
        out["effect"] = text
    met = []
    for r in base:
        v = by_cfg.get(r["config_id"]) or {}
        if v.get("meets"):
            how = f"P({plan_hypothesis(plan)['event']}) {v['value']:.3f}" if v["kind"] == "probability" else p_words(v)
            concern = "; diagnostic concerns unresolved" if cautions(res.get(r["config_id"]), r) else ""
            met.append(f"{method_name(r['method_id'], register)} ({how}{concern})")
    judged = [r for r in base if (by_cfg.get(r["config_id"]) or {}).get("meets") is not None]
    nb_v = next((by_cfg.get(r["config_id"]) for r in base if r["method_id"] == "NO_BORROW"), None)
    if judged:
        out["met"] = ("Decision rule met by " + ", ".join(met) if met else f"Decision rule met by none of the {len(judged)} analyses") \
            + ("; without borrowing it is " + ("met." if nb_v and nb_v.get("meets") else "not met.") if nb_v and nb_v.get("meets") is not None else ".")
    for r in base:
        cs = cautions(res.get(r["config_id"]), r)
        if cs:
            out["cautions"].append({"method_id": r["method_id"], "name": method_name(r["method_id"], register), "items": cs})
    return out



def short_name(method_id: str, register: MethodRegister | None = None) -> str:
    """The method's short label (PSCL, PS-SAM, NPP ...) for places where the full name would crowd the line."""
    return METHOD_INFO.get(method_id, {}).get("short") or method_name(method_id, register)


# ---------------------------------------------------------------------------------------------- data check before borrowing
# The page shown right after the data are loaded, before any method is chosen (professor, 2026-11-23: show how far the
# history's outcome and covariates are from the current trial before borrowing, not after it). Covariates first, without
# any outcome; then the outcome of the control arms only, never the treatment effect. Every number is worked out here from
# the dataset, so the tests check them against hand computations.
Z95 = 1.959963984540054
SMD_FLAG, SMD_MARK = SMD_NEGLIGIBLE, SMD_SUBSTANTIAL     # |SMD| worth a look (0.1), and substantial (0.25)
VR_LOW, VR_HIGH = 0.5, 2.0       # variance ratios outside this range: the spreads differ (Rubin 2001; Austin 2009)
SAME_RMST = 0.005                # RMSTs closer than half a percent of t* count as about the same (any time unit)


def wilson(x: float, n: float, z: float = Z95) -> tuple[float, float]:
    """Wilson score interval for x of n (the intervals of the Studio's data plots)."""
    if not n:
        return (math.nan, math.nan)
    p = x / n
    d = 1 + z * z / n
    c = (p + z * z / (2 * n)) / d
    h = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / d
    return (max(0.0, c - h), min(1.0, c + h))


def newcombe_difference(x1: float, n1: float, x2: float, n2: float, z: float = Z95) -> tuple[float, float, float]:
    """p1 - p2 for two independent proportions with Newcombe's hybrid score interval (Newcombe 1998, Stat Med 17:873,
    method 10), built from the two Wilson intervals."""
    p1, p2 = x1 / n1, x2 / n2
    l1, u1 = wilson(x1, n1, z)
    l2, u2 = wilson(x2, n2, z)
    d = p1 - p2
    return d, d - math.sqrt((p1 - l1) ** 2 + (u2 - p2) ** 2), d + math.sqrt((u1 - p1) ** 2 + (p2 - l2) ** 2)


def pwe_hazard_ratio(events_h: list, exposure_h: list, events_c: list, exposure_c: list,
                     z: float = Z95) -> tuple[float, float, float] | None:
    """Hazard ratio of group h to group c in a piecewise-exponential model with a free hazard in each interval and one
    common ratio: the maximum-likelihood estimate and a Wald interval on the log scale. Given an interval's total events
    d_k, group h's events are Binomial(d_k, psi T_hk / (psi T_hk + T_ck)), whose likelihood has the same maximum as the
    full Poisson likelihood. Intervals in which either group has no follow-up carry no information and are left out.
    None when either group has no events in the intervals both were followed in."""
    rows = [(float(dh), float(th), float(dc), float(tc)) for dh, th, dc, tc in zip(events_h, exposure_h, events_c, exposure_c)
            if th and tc and th > 0 and tc > 0]
    dh_sum, dc_sum = sum(r[0] for r in rows), sum(r[2] for r in rows)
    if not rows or dh_sum <= 0 or dc_sum <= 0:
        return None
    # the crude ratio to start, on the log scale (tiny exposures would overflow a rate)
    b = (math.log(dh_sum) - math.log(sum(r[1] for r in rows))) - (math.log(dc_sum) - math.log(sum(r[3] for r in rows)))

    def score_info(beta):
        u, i = dh_sum, 0.0
        for dh, th, dc, tc in rows:
            q = _logistic(beta + math.log(th) - math.log(tc))     # psi T_h / (psi T_h + T_c), without overflow
            u -= (dh + dc) * q
            i += (dh + dc) * q * (1 - q)
        return u, i

    for _ in range(200):          # the log-likelihood is concave in beta; steps capped at 1 on the log scale
        u, i = score_info(b)
        if i <= 0:
            return None
        step = max(-1.0, min(1.0, u / i))
        b += step
        if abs(step) < 1e-12:
            break
    u, i = score_info(b)
    if i <= 0 or not math.isfinite(b) or not math.isfinite(i):
        return None
    se = 1 / math.sqrt(i)

    def exp(x):                   # a very wide interval ends at infinity instead of overflowing
        return math.exp(x) if x < 700 else math.inf
    return exp(b), exp(b - z * se), exp(b + z * se)


def _ratio(x: float) -> str:
    return "∞" if math.isinf(x) else f"{x:.2f}"


def _pct(p: float) -> str:
    return f"{100 * p:.1f}%"


def _pts(d: float, signed: bool = True) -> str:
    v = 100 * d
    if not signed or round(v, 1) == 0:
        return f"{abs(v):.1f}"
    return f"{v:+.1f}"


def _num_dec(v: float, width: float) -> str:
    from .views import _decimals  # local: views imports plotly
    return f"{v:.{_decimals(width)}f}"


def _did(hist_higher: bool, higher_is_better: bool) -> str:
    return "better" if hist_higher == higher_is_better else "worse"


def _survival_groups(dataset: dict) -> tuple[dict, list[dict], dict]:
    """(current control, external studies, pooled history) as interval events and exposure."""
    cc = _arm(dataset)
    hs = [h for h in dataset.get("historical") or [] if h.get("interval_events") is not None]
    k = len(dataset["endpoint"].get("time_breaks") or []) - 1
    pooled = {"interval_events": [sum(h["interval_events"][j] for h in hs) for j in range(k)],
              "interval_exposure": [sum(h["interval_exposure"][j] for h in hs) for j in range(k)],
              "n": sum(h["n"] for h in hs) if hs and all(h.get("n") for h in hs) else None}
    return cc, hs, pooled


def _rmst(obj: dict, breaks: list[float], t: float) -> float | None:
    """Restricted mean survival up to t of the piecewise-exponential model fitted to one group's interval counts (hazard =
    events / exposure); None when the group was not followed in an interval that starts before t."""
    from ..survival import pwe_rmst
    hz = []
    for j, (r, e) in enumerate(zip(obj["interval_events"], obj["interval_exposure"])):
        if breaks[j] >= t:
            hz.append(0.0)
        elif not e or e <= 0:
            return None
        else:
            hz.append(r / e)
    return pwe_rmst(t, hz, breaks)


def survival_curve(obj: dict, breaks: list[float], until: float | None = None, steps: int = 12) -> tuple[list, list]:
    """S(t) of the piecewise-exponential model fitted to one group's interval counts (hazard = events / exposure in each
    interval), up to `until` or the end of the last interval with follow-up."""
    xs, ys, cum = [0.0], [1.0], 0.0
    for j, (r, e) in enumerate(zip(obj["interval_events"], obj["interval_exposure"])):
        a, b = float(breaks[j]), float(breaks[j + 1])
        if not e or e <= 0:
            break
        if until is not None and a >= until:
            break
        lam = r / e
        end = min(b, until) if until is not None else b
        for i in range(1, steps + 1):
            t = a + (end - a) * i / steps
            xs.append(t)
            ys.append(math.exp(-(cum + lam * (t - a))))
        cum += lam * (end - a)
    return xs, ys


def outcome_check(dataset: dict, t_star: float | None = None) -> dict | None:
    """How the outcome of the external controls compares with the current control arm, before any borrowing: a
    one-sentence headline, three tiles and short notes. Binary: rates with the Newcombe interval of the difference
    (historical pooled minus current); continuous: means with a normal interval, the arm sds treated as known as the
    engines do, the history pooled with precision weights as full pooling does; time to event: the hazard ratio of the
    pooled history to the current control in the piecewise-exponential model on the dataset's intervals. None when the
    data hold no external controls to compare."""
    ep = dataset["endpoint"]
    kind = ep["type"]
    hib = ep.get("direction", "higher_is_better") == "higher_is_better"
    name = (ep.get("name") or "the outcome").strip()
    cc = _arm(dataset)
    hs = dataset.get("historical") or []
    n_c = cc.get("n")
    if not hs or not n_c:
        return None
    k = len(hs)
    studies = "1 study" if k == 1 else f"{k} studies pooled"
    out: dict[str, Any] = {"endpoint": kind, "n_control": n_c, "studies": k}
    notes: list[str] = []
    if kind == "binary":
        xs = [(h.get("x"), h.get("n")) for h in hs]
        if any(x is None or not n for x, n in xs):
            return None
        X, N = sum(x for x, _ in xs), sum(n for _, n in xs)
        x_c = cc["x"]
        p_c, p_h = x_c / n_c, X / N
        d, lo, hi = newcombe_difference(X, N, x_c, n_c)
        same = X * n_c == x_c * N
        out.update(rate_control=p_c, rate_history=p_h, difference=d, lower=lo, upper=hi,
                   better=None if same else ("historical" if (p_h > p_c) == hib else "yours"))
        headline = (f"The external controls had the same rate as the concurrent controls ({_pct(p_c)})." if same else
                    f"The external controls did {_did(p_h > p_c, hib)} than the concurrent controls by {_pts(d, False)} percentage points.")
        tiles = [{"label": "Concurrent controls", "value": _pct(p_c), "sub": f"{x_c} of {n_c} with {name}", "tone": "plain"},
                 {"label": "External controls", "value": _pct(p_h), "sub": f"{X} of {N} · {studies}", "tone": "plain"},
                 {"label": "Difference, external − concurrent", "value": f"{_pts(d)} points",
                  "sub": f"95% CI {_pts(lo)} to {_pts(hi)} (Newcombe)", "tone": "plain", "hide": True}]
        includes = lo <= 0 <= hi
        toward = f"toward the external {_pct(p_h)}"
        what = "rate"
    elif kind == "continuous":
        rows = [(h.get("mean"), h.get("sd"), h.get("n")) for h in hs]
        if any(m is None or not sd or not n for m, sd, n in rows) or not cc.get("sd"):
            return None
        pooled = _hist_normal(dataset)
        if pooled is None:
            return None
        m_h, se_h = pooled
        m_c, sd_c = cc["mean"], cc["sd"]
        N = sum(n for _, _, n in rows)
        se = math.hypot(se_h, sd_c / math.sqrt(n_c))      # no squares: a huge sd would overflow
        d = m_h - m_c
        lo, hi = d - Z95 * se, d + Z95 * se
        if not all(math.isfinite(v) for v in (d, lo, hi)):
            return None
        w = hi - lo
        same = abs(d) < 0.005 * w           # unit-free, and the shown precision (about 3 digits of w) resolves anything larger
        out.update(mean_control=m_c, mean_history=m_h, difference=d, lower=lo, upper=hi, se=se, in_sd=d / sd_c,
                   better=None if same else ("historical" if (d > 0) == hib else "yours"))
        sd_words = f"{abs(d) / sd_c:.2f} of the concurrent controls' SD"
        headline = (f"The external controls had about the same mean as the concurrent controls ({_num_dec(m_c, w)})." if same else
                    f"The external controls did {_did(d > 0, hib)} than the concurrent controls by {_num_dec(abs(d), w)} ({sd_words}).")
        hsub = (f"mean of {N} · SD {_num_dec(rows[0][1], w)}" if k == 1 else f"mean of {N} · {k} studies, precision-weighted")
        tiles = [{"label": "Concurrent controls", "value": _num_dec(m_c, w), "sub": f"mean of {n_c} · SD {_num_dec(sd_c, w)}", "tone": "plain"},
                 {"label": "External controls", "value": _num_dec(m_h, w), "sub": hsub, "tone": "plain"},
                 {"label": "Difference, external − concurrent", "value": ("+" if d > 0 else "") + _num_dec(d, w),
                  "sub": f"95% CI {_num_dec(lo, w)} to {_num_dec(hi, w)} · {d / sd_c:+.2f} SD", "tone": "plain", "hide": True}]
        includes = lo <= 0 <= hi
        toward = f"toward the external {_num_dec(m_h, w)}"
        what = "mean"
    elif kind == "survival":
        # The Studio's survival comparison is RMST up to t*: it decides "better / worse" and which way borrowing moves the
        # control arm (with crossing hazards a common hazard ratio can point the other way). The hazard ratio is shown too.
        from ..survival import default_t_star
        breaks = ep.get("time_breaks") or []
        cc_s, hs_s, pooled = _survival_groups(dataset)
        if not hs_s or cc_s.get("interval_events") is None:
            return None
        unit = (ep.get("time_unit") or "").strip()
        u = f" {unit}" if unit else ""
        e_c, e_h = sum(cc_s["interval_events"]), sum(pooled["interval_events"])
        hr = pwe_hazard_ratio(pooled["interval_events"], pooled["interval_exposure"], cc_s["interval_events"], cc_s["interval_exposure"])
        if t_star is None:
            try:
                t_star = float(default_t_star(dataset)[0])
            except (KeyError, TypeError, ValueError):
                t_star = None
        both = {k: [a + b for a, b in zip(cc_s[k], pooled[k])] for k in ("interval_events", "interval_exposure")}
        rm_c, rm_h, rm_pool = ((_rmst(g, breaks, t_star) if t_star else None) for g in (cc_s, pooled, both))
        from .views import _decimals  # local: views imports plotly
        dec = _decimals(t_star) if t_star else 1          # about three significant digits of t*, in any time unit

        def tm(x):
            return f"{x:.{dec}f}{u}"
        hist_n = f"{e_h} events in {pooled['n']}" if pooled["n"] else f"{e_h} events"
        upto = f"RMST up to {t_star:.3g}{u}" if t_star else ""
        tiles = [{"label": "Concurrent controls", "value": tm(rm_c) if rm_c is not None else f"{e_c} of {n_c}",
                  "sub": f"{upto} · {e_c} events in {n_c}" if rm_c is not None else "had the event", "tone": "plain"},
                 {"label": "External controls", "value": tm(rm_h) if rm_h is not None else hist_n,
                  "sub": f"{upto} · {hist_n} · {studies}" if rm_h is not None else
                  (f"{studies} · not followed up to {t_star:.3g}{u}" if t_star else studies), "tone": "plain"}]
        if hr is None:
            tiles.append({"label": "Hazard ratio, external / concurrent", "value": "—", "sub": "no events in one group", "tone": "plain"})
        else:
            tiles.append({"label": "Hazard ratio, external / concurrent", "value": _ratio(hr[0]),
                          "sub": f"95% CI {_ratio(hr[1])} to {_ratio(hr[2])} · on the model's time intervals", "tone": "plain"})
        out.update(events_control=e_c, events_history=e_h, breaks=breaks, t_star=t_star, rmst_control=rm_c, rmst_history=rm_h,
                   rmst_full_pooling=rm_pool, hazard_ratio=hr[0] if hr else None, lower=hr[1] if hr else None,
                   upper=hr[2] if hr else None)
        if rm_c is not None and rm_h is not None:
            d = rm_h - rm_c
            same = abs(d) < SAME_RMST * t_star            # unit-free; the shown precision resolves anything larger
            hist_better = (d > 0) == hib
            headline = (f"The external controls had about the same RMST as the concurrent controls ({tm(rm_c)})." if same else
                        f"The external controls did {'better' if hist_better else 'worse'} than the concurrent controls: RMST {tm(abs(d))} "
                        f"{'longer' if d > 0 else 'shorter'}.")
            if not same and hr is not None and abs(hr[0] - 1) > 1e-12 and (hr[0] < 1) != (d > 0):
                notes.append("The hazards cross: the hazard ratio and the RMST point different ways.")
        elif hr is not None:
            # no RMST for the history up to t* (not followed that long): the hazard ratio is reported, without a verdict,
            # because hazards that differ by interval can make it point the other way
            same, hist_better = True, False
            headline = (f"Hazard ratio {_ratio(hr[0])}, external / concurrent" +
                        (f"; the external controls were not followed up to {t_star:.3g}{u}." if t_star else "."))
        else:
            same, hist_better = True, False
            headline = "The two groups cannot be compared: one has no events in the intervals both were followed in."
        out["better"] = None if same else ("historical" if hist_better else "yours")
        # full pooling only: with hazards that differ by interval, partial borrowing can move the RMST the other way
        if rm_c is not None and rm_pool is not None:
            if abs(rm_pool - rm_c) < SAME_RMST * t_star:
                notes.insert(0, f"Full pooling would hardly change the concurrent control RMST ({tm(rm_c)}).")
            else:
                up = rm_pool > rm_c
                notes.insert(0, f"Full pooling would move the concurrent control RMST to {tm(rm_pool)}, so the treatment would look "
                                f"{'worse' if up == hib else 'better'}.")
        if hr is not None and hr[1] <= 1 <= hr[2]:
            notes.append(f"The hazard ratio's interval includes 1, but with {e_c} events in the concurrent controls that does not show "
                         "the two groups are alike.")
        out.update(headline=headline, tiles=tiles, notes=notes)
        return out
    else:
        return None
    if not same:
        hist_better = out["better"] == "historical"
        # full pooling only: with several studies, a method that weights them differently can move the other way
        notes.append(f"Full pooling would pull the concurrent control {what} {toward}, so the treatment would look "
                     f"{'worse' if hist_better else 'better'}.")
    if includes:
        notes.append(f"The interval includes 0, but with {n_c} controls that does not show the two groups are alike.")
    out.update(headline=headline, tiles=tiles, notes=notes)
    return out


def _variance_ratio(va: float, vb: float, binary: bool) -> float | None:
    """Historical / current variance of a continuous covariate: infinite when only the history varies, None when neither
    does or a variance is undefined (a group of one)."""
    if binary or math.isnan(va) or math.isnan(vb) or (va == 0 and vb == 0):
        return None
    return math.inf if va == 0 else float(vb / va)


def covariate_check(dataset: dict, dataset_dir=None) -> dict | None:
    """The covariates of the external controls against the current trial, before any weighting: a Table 1 by group
    (current treatment, current control, external controls), the standardized mean difference of the historical
    controls against the whole current trial with the variance ratio, and the overlap of a propensity score for being in
    the current trial. The SMDs, the propensity model and its c-statistic are screening.assess_covariates' own (same
    functions, same data), so they match the covariate question. None without patient-level covariates and historical
    controls."""
    import warnings

    import numpy as np

    from ..screening import _auc, _logistic, _participants, _smd
    loaded = _participants(dataset, dataset_dir)
    if loaded is None:
        return None
    df, cols = loaded
    covs = list(cols.get("covariates") or [])
    src = df[cols["source"]].astype(str)
    arm = df[cols["arm"]].astype(str)
    cur = df[src == "current"]
    ext = df[(src == "historical") & (arm == "control")]
    if not covs or cur.empty or ext.empty:
        return None
    trt = cur[arm[cur.index] == "treatment"]
    ctl = cur[arm[cur.index] == "control"]

    def describe(v: np.ndarray, binary: bool) -> dict:
        if not len(v):
            return {"mean": None, "sd": None}
        return {"mean": float(v.mean()), "sd": None if binary or len(v) < 2 else float(v.std(ddof=1))}

    rows = []
    for c in covs:
        a, b = cur[c].to_numpy(float), ext[c].to_numpy(float)
        binary = set(np.unique(np.concatenate([a, b]))) <= {0.0, 1.0}
        with warnings.catch_warnings():         # a group of one has no standard deviation: nan, shown as "—"
            warnings.simplefilter("ignore", RuntimeWarning)
            smd = _smd(a, b)
            va, vb = a.var(ddof=1), b.var(ddof=1)
        rows.append({"covariate": c, "type": "binary" if binary else "continuous",
                     "treatment": describe(trt[c].to_numpy(float), binary), "control": describe(ctl[c].to_numpy(float), binary),
                     "historical": describe(b, binary), "smd": float(smd),
                     "variance_ratio": _variance_ratio(va, vb, binary)})
    idx = cur.index.union(ext.index)
    X = np.column_stack([df.loc[idx, c].to_numpy(float) for c in covs])
    y = (df.loc[idx, cols["source"]].astype(str) == "current").to_numpy(float)
    ps = _logistic((X - X.mean(0)) / np.where(X.std(0) > 0, X.std(0), 1), y)
    ps_cur, ps_ext = ps[y == 1], ps[y == 0]
    auc = _auc(ps_cur, ps_ext)
    lo, hi = float(ps_cur.min()), float(ps_cur.max())
    outside = float(np.mean((ps_ext < lo) | (ps_ext > hi)))
    edges = np.linspace(0, 1, 21)
    hist = {"edges": [float(e) for e in edges],
            "current": np.histogram(ps_cur, bins=edges)[0].tolist(),
            "historical": np.histogram(ps_ext, bins=edges)[0].tolist()}
    # an SMD is undefined (nan) when a group is too small for a standard deviation, infinite when both groups are constant
    # at different values: undefined ones are left out of the counts, infinite ones count as different
    defined = [r for r in rows if not math.isnan(r["smd"])]
    flagged = sorted([r for r in defined if abs(r["smd"]) >= SMD_FLAG], key=lambda r: -abs(r["smd"]))
    worst = flagged[0] if flagged else max(defined, key=lambda r: abs(r["smd"]), default=None)
    m = len(rows)
    if worst is None:
        headline = "The covariate differences cannot be worked out: too few patients in a group."
    elif len(flagged) == m and m > 2:
        headline = f"The external controls differ on all {m} covariates, most on {worst['covariate']}."
    elif len(flagged) > 3:
        headline = f"The external controls differ on {len(flagged)} of {m} covariates, most on {worst['covariate']}."
    elif flagged:
        names = [r["covariate"] for r in flagged]
        listed = names[0] if len(names) == 1 else ", ".join(names[:-1]) + " and " + names[-1]
        headline = f"The external controls differ on {listed}."
    else:
        headline = f"The external controls match the current trial in the mean of {'the covariate' if m == 1 else f'all {len(defined)} covariates'}."
    w = abs(worst["smd"]) if worst else math.nan
    poor = auc >= AUC_POOR_OVERLAP or outside > OUTSIDE_SUPPORT_POOR     # the flags of the covariate question
    tiles = [{"label": "Largest |SMD|", "value": "—" if worst is None else (f"{w:.2f}" if math.isfinite(w) else "∞"),
              "sub": f"{worst['covariate']} (standardized mean difference)" if worst else "not computable",
              "tone": "plain" if worst is None else ("bad" if w >= SMD_MARK else ("warn" if w >= SMD_FLAG else "good"))},
             {"label": "Covariates that differ", "value": f"{len(flagged)} of {m}", "sub": f"|SMD| ≥ {SMD_FLAG:g}",
              "tone": "warn" if flagged else "good"},
             {"label": "Separation by covariates (c-statistic)", "value": f"{auc:.2f}",
              "sub": f"0.5 = not separated, 1 = completely · {outside:.0%} of external controls outside the current trial's range",
              "tone": "warn" if poor else "plain"}]
    notes = []
    spread = [r for r in rows if r["variance_ratio"] is not None and not VR_LOW <= r["variance_ratio"] <= VR_HIGH]
    if len(spread) == 1:
        vr = spread[0]["variance_ratio"]
        notes.append(f"{spread[0]['covariate']} differs in spread: variance ratio {'∞' if math.isinf(vr) else f'{vr:.2f}'} "
                     f"(external / the current trial).")
    elif spread:
        notes.append(f"{len(spread)} covariates differ in spread (variance ratio outside {VR_LOW:g}–{VR_HIGH:g}): "
                     + ", ".join(r["covariate"] for r in spread) + ".")
    if poor:
        notes.append("Overlap is limited: the covariate-adjusted methods will rely on part of the external controls only.")
    return {"rows": rows, "n": {"treatment": len(trt), "control": len(ctl), "historical": len(ext)},
            "c_statistic": auc, "outside_current_range": outside, "ps_histogram": hist, "headline": headline,
            "tiles": tiles, "notes": notes, "flagged": [r["covariate"] for r in flagged]}


# ---------------------------------------------------------------------------------------------- safe Markdown
_SAFE_MD = None


def render_markdown(text: str | None) -> str:
    """Markdown to HTML for text that comes from a model or from uploaded data. Raw HTML is escaped, never passed
    through (shiny.ui.markdown lets `<script>` and `<img onerror=...>` through), and only http, https and mailto links
    become links. The result is safe to wrap in ui.HTML."""
    global _SAFE_MD
    if _SAFE_MD is None:
        from markdown_it import MarkdownIt
        md = MarkdownIt("commonmark", {"html": False}).enable("table")
        md.validateLink = lambda url: url.strip().lower().startswith(("http://", "https://", "mailto:"))
        _SAFE_MD = md
    return _SAFE_MD.render(text or "")
