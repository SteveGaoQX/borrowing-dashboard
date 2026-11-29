"""Plain-Python side of the Studio dashboard (app/studio.py): no Shiny here, so every rule is tested directly.

- the method catalogue in plain words (standard names, one sentence on how each method borrows);
- typical run times, so the page can say how long a method takes before it is run;
- the covariate question asked up front, and which methods each answer keeps;
- a suggested starting set of methods, from the design of the data only (endpoint, number of historical studies,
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
from typing import Any

from ..register import MethodRegister
from ..screening import ANALYST_CHOICES, ANCHORS, UNSET_DEFAULTS

# ---------------------------------------------------------------------------------------------- method catalogue
# Standard names (as the literature calls the methods) and one sentence on how each one borrows.
METHOD_INFO: dict[str, dict[str, str]] = {
    "NO_BORROW": {"name": "No borrowing", "short": "No borrowing",
        "how": "Uses only the current trial's controls. Every other method is read against it."},
    "FULL_POOL": {"name": "Full pooling", "short": "Full pooling",
        "how": "Counts every historical control as if it were in the current trial: the opposite end from no "
               "borrowing."},
    "PP_FIXED": {"name": "Power prior (fixed a0)", "short": "Fixed power prior",
        "how": "Discounts the historical data by a fixed factor a0 that you choose. It does not react when the "
               "historical and current controls disagree."},
    "NPP": {"name": "Normalized power prior", "short": "NPP",
        "how": "Puts a prior on the discount factor a0 and lets the data update it: a0 falls when the historical and "
               "current controls conflict, but even when they agree it does not reach full borrowing."},
    "RMAP": {"name": "Robust MAP prior", "short": "Robust MAP",
        "how": "A meta-analysis of the historical studies predicts the current control (the "
               "meta-analytic-predictive, MAP, prior), mixed with a vague component; when the current controls "
               "disagree with the prediction, the data shift weight towards the vague component. A robust weight of "
               "0 gives the plain MAP prior."},
    "SAM": {"name": "Self-adapting mixture (SAM) prior", "short": "SAM",
        "how": "Mixes the historical information with a vague prior. The weight is a smooth function of a likelihood "
               "ratio on the current controls: 'same as the historical estimate' against 'off by the clinically "
               "significant difference δ'. Nothing is accepted or rejected."},
    "COMMENSURATE": {"name": "Commensurate prior", "short": "Commensurate",
        "how": "Pulls the current control towards the historical one; how strongly is learned from how close the two "
               "are."},
    "DISCOUNT_PRIOR": {"name": "Bayesian discount prior", "short": "Bayesian discount prior",
        "how": "Compares the current and historical controls with a two-sided posterior tail probability (it behaves "
               "like a p-value: near 1 when they look alike, but not the probability that they agree) and turns it "
               "into the power-prior weight through a discount function (Weibull by default)."},
    "TEST_THEN_POOL": {"name": "Test-then-pool", "short": "Test-then-pool",
        "how": "Tests whether the two sets of controls differ: pools them when the test does not reject (which does "
               "not show that they agree), otherwise uses the current trial only. Frequentist."},
    "PSCL": {"name": "Propensity score-integrated composite likelihood (PSCL)", "short": "PSCL",
        "how": "Groups patients into propensity-score strata and borrows up to a number of external patients' worth "
               "of information that you set, allocated by how well the populations overlap and capped in each "
               "stratum. The amount does not react to a difference in outcomes. Frequentist."},
    "PS_SAM": {"name": "PS-SAM prior", "short": "PS-SAM",
        "how": "The SAM prior built from external controls re-weighted by propensity score to resemble the current "
               "controls."},
    "ADJ_REG": {"name": "Covariate-adjusted regression", "short": "Adjusted regression",
        "how": "Regression on the covariates with the external controls included, averaged over the current trial's "
               "patients. A frequentist benchmark."},
    "SURV_EXNEX": {"name": "Robust MAP prior for survival (EXNEX per interval)", "short": "EXNEX (survival)",
        "how": "A MAP prior for the control hazard in each time interval. In each interval the current control is "
               "exchangeable with the history with a preset probability that the data update; otherwise it gets a "
               "weak prior of its own (by default centred on the historical estimate)."},
    # not runnable in the Studio yet: only their names show, under 'Not listed here'
    "PS_PP": {"name": "Propensity score-integrated power prior (PSPP)", "short": "PSPP",
        "how": ""},
    "PS_COMMENSURATE": {"name": "Propensity score-adjusted commensurate prior", "short": "PS commensurate",
        "how": ""},
    "COMMENSURATE_SURV": {"name": "Commensurate prior (piecewise-exponential survival)", "short": "Commensurate (survival)",
        "how": ""},
    "EB_PP": {"name": "Empirical Bayes power prior", "short": "EB power prior",
        "how": ""},
    "EB_RMAP": {"name": "Empirical Bayes robust MAP prior (EB-rMAP)", "short": "EB-rMAP",
        "how": ""},
    "BHM_EXNEX": {"name": "Bayesian hierarchical model (BHM) with EXNEX", "short": "BHM / EXNEX",
        "how": ""},
    "LEAP": {"name": "Latent exchangeability prior (LEAP)", "short": "LEAP",
        "how": ""},
    "MEM": {"name": "Multisource exchangeability model (MEM)", "short": "MEM",
        "how": ""},
}

FREQUENTIST = {"TEST_THEN_POOL", "PSCL", "ADJ_REG"}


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
# the propensity-score methods about 3; COMMENSURATE (rstan) runs on Rockfish in about 10 seconds, SURV_EXNEX (JAGS) on
# Rockfish in about a minute and a half. Rockfish times exclude any wait in the cluster's queue.
TYPICAL_SECONDS = {"RMAP": 3, "PSCL": 3, "PS_SAM": 3, "ADJ_REG": 3, "COMMENSURATE": 10, "SURV_EXNEX": 90}


def _default_engine(method_id: str, register: MethodRegister, endpoint: str | None) -> str | None:
    """The engine a method runs with by default on this endpoint (continuous COMMENSURATE: quadrature, not rstan)."""
    try:
        return register.validate_params(method_id, {}, endpoint).get("engine")
    except Exception:
        return None


def typical_runtime(method_id: str, register: MethodRegister, endpoint: str | None = None) -> dict[str, Any]:
    """{'seconds', 'label', 'remote'}: how long one fit usually takes and whether it runs on the cluster."""
    engine = _default_engine(method_id, register, endpoint)
    try:
        site = register.get(method_id).site_for(engine)
    except Exception:
        site = "local"
    seconds = TYPICAL_SECONDS.get(method_id, 2)
    if method_id == "COMMENSURATE" and site == "local":
        seconds = 2
    remote = site == "rockfish"
    if seconds < 60:
        label = f"≈{seconds} s"
    else:
        label = f"≈{seconds / 60:.1f} min".replace(".0 min", " min")
    if remote:
        label += " · cluster"
    return {"seconds": seconds, "label": label, "remote": remote}


def batch_seconds(method_ids: list[str], register: MethodRegister, workers: int = 4, endpoint: str | None = None) -> int:
    """Rough time of one run of these methods (local fits in parallel batches, cluster fits in parallel with them)."""
    rts = [typical_runtime(m, register, endpoint) for m in method_ids]
    local = [r["seconds"] for r in rts if not r["remote"]]
    remote = [r["seconds"] for r in rts if r["remote"]]
    t_local = sum(sorted(local, reverse=True)[i] for i in range(0, len(local), max(workers, 1))) if local else 0
    return int(max(t_local, max(remote) if remote else 0))


# ---------------------------------------------------------------------------------------------- covariates
COVARIATE_MODES = {"adjust": "Adjusted only", "ignore": "Unadjusted only", "both": "Both"}
# How a method uses the covariates; every other method compares the external controls as they are.
ADJUSTMENT = {"PSCL": "PS-stratified", "PS_SAM": "PS-weighted", "ADJ_REG": "regression-adjusted", "PS_PP": "PS-stratified"}


def adjustment_label(method_id: str) -> str:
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
    return {"covariates": list(cov["covariates"]), "verdict": verdict, "why": why,
            "default": "both" if verdict in ("moderate", "substantial") else "ignore", "choices": COVARIATE_MODES}


def uses_covariates(register: MethodRegister, method_id: str) -> bool:
    return register.get(method_id).data_requirements.get("participant_level") is True


def keep_for_mode(method_id: str, mode: str | None, register: MethodRegister) -> bool:
    """Whether a method belongs to the list under the analyst's covariate answer (anchors always do)."""
    if method_id in ANCHORS or mode in (None, "both"):
        return True
    cov = uses_covariates(register, method_id)
    return cov if mode == "adjust" else not cov


# ---------------------------------------------------------------------------------------------- starting set
def starting_set(available: list[str], dataset: dict, mode: str | None) -> dict[str, str]:
    """Suggested methods (method_id -> why), from the design of the data only: endpoint, number of historical studies
    and the covariate answer. The anchors are always run and are not listed here."""
    endpoint = dataset["endpoint"]["type"]
    n_hist = len(dataset.get("historical") or [])
    out: dict[str, str] = {}

    def add(mid: str, why: str):
        if mid in available:
            out[mid] = why

    if endpoint == "survival":
        add("SURV_EXNEX", does_line("SURV_EXNEX", dataset))
        return out
    if mode in ("adjust", "both"):
        add("PS_SAM", does_line("PS_SAM", dataset))
        add("PSCL", does_line("PSCL", dataset))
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
        return "One historical study: the between-study spread comes from its prior."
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
ENDPOINT_PHRASE = {"binary": "a binary endpoint", "continuous": "a continuous endpoint", "survival": "a time-to-event endpoint"}
_VAGUE = (1.0, 1.0)     # the plans' control vague prior for a binary endpoint, Beta(1, 1) (plans.py)


def inference_word(method_id: str) -> str | None:
    """'Bayesian' or 'Frequentist' for a borrowing method (None for the two benchmarks)."""
    if method_id in ANCHORS:
        return None
    return "Frequentist" if method_id in FREQUENTIST else "Bayesian"


def covariate_chip(method_id: str) -> str | None:
    return "adjusts for covariates" if method_id in ADJUSTMENT else None


def design_words(dataset: dict, covariates: bool) -> str:
    """'a binary endpoint, one historical study, patient-level covariates'."""
    n_h = len(dataset.get("historical") or [])
    parts = [ENDPOINT_PHRASE.get(dataset["endpoint"]["type"], dataset["endpoint"]["type"]),
             "one historical study" if n_h == 1 else f"{n_h} historical studies"]
    if covariates:
        parts.append("patient-level covariates")
    return ", ".join(parts)


def benchmark_lines(dataset: dict) -> list[tuple[str, str]]:
    hs = dataset.get("historical") or []
    known = bool(hs) and all(h.get("n") for h in hs)       # interval summaries of a survival study may have no count
    whom = f"all {sum(h['n'] for h in hs)} historical controls" if known else "all the historical data"
    return [("NO_BORROW", "uses only your trial's controls; this is the result you would report without historical data."),
            ("FULL_POOL", f"counts {whom} as if they were randomized in your trial; the opposite end from no borrowing.")]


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
    """Precision-weighted pooled historical mean and its standard error (arm sds treated as known, as the engines do)."""
    rows = [(h["mean"], h["sd"] * h["sd"] / h["n"]) for h in dataset.get("historical") or []
            if h.get("mean") is not None and h.get("sd") and h.get("n")]
    if not rows or not all(math.isfinite(v) and v > 0 for _, v in rows):
        return None
    prec = sum(1 / v for _, v in rows)
    out = sum(m / v for m, v in rows) / prec, math.sqrt(1 / prec)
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
    """Binary endpoint: (posterior mean of a0 times the number of historical controls, rounded; that number) when the
    current control rate equals the pooled historical rate plus `shift`; uniform prior on a0 (the plans' default).
    The first number is the posterior-mean discounted amount of historical information, not an exact effective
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


def ttp_pooling_range(dataset: dict, alpha: float = 0.05) -> tuple[float, float, float] | None:
    """Test-then-pool: (lowest, highest) current control count of events (binary) or mean (continuous) for which the
    equality test does not reject, so all historical controls are pooled, and the pooled historical rate or mean. Binary: Pearson chi-square without continuity
    correction on the pooled historical counts (the engine's default test); continuous: two-sided z-test against the
    precision-weighted historical mean."""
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
        pooled = []
        for x in range(int(n_c) + 1):
            pp = (x + X) / (n_c + N)
            if pp <= 0 or pp >= 1:
                pv = 1.0
            else:
                z = (x / n_c - X / N) / math.sqrt(pp * (1 - pp) * (1 / n_c + 1 / N))
                pv = 2 * norm.sf(abs(z))
            if pv > alpha:
                pooled.append(x)
        return (min(pooled), max(pooled), X / N) if pooled else None
    if ep == "continuous":
        h = _hist_normal(dataset)
        if h is None or not arm.get("sd"):
            return None
        m_h, se_h = h
        var = arm["sd"] * arm["sd"] / n_c + se_h * se_h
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
    precision-weighted historical mean, the range is theta_h +- delta / 2 exactly."""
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
    """What a method does to the control arm, in one plain sentence."""
    ep = dataset["endpoint"]["type"]
    q = _quantity(ep)
    are = "are" if ep == "survival" else "is"
    n_h = len(dataset.get("historical") or [])
    lines = {
        "NPP": f"The data decide how much to borrow: more when the historical {q} {are} close to yours.",
        "SAM": (f"Borrows when your {q} is close to the historical one and less as the gap grows; the difference δ you "
                f"set decides how close counts as close."),
        "PS_SAM": ("Re-weights the external controls to resemble your controls on the covariates, then borrows like the "
                   "SAM prior."),
        "TEST_THEN_POOL": (f"Tests whether the two {_quantity(ep, True)} differ: if the test is not significant it pools all historical "
                           f"controls, otherwise it uses your trial alone."),
        "PSCL": ("Sorts patients into groups by how alike they are on the covariates (propensity score) and borrows mostly "
                 "where your patients and the external ones overlap."),
        "RMAP": (f"Combines {'the historical study' if n_h == 1 else f'the {n_h} historical studies'} in a meta-analysis that predicts your {q}, with a vague part "
                 f"added; when your controls disagree with the prediction, the data move weight to the vague part."),
        "SURV_EXNEX": ("For each follow-up interval, borrows the historical control hazard when it looks exchangeable with "
                       "yours; otherwise that interval gets a weak prior of its own."),
        "PP_FIXED": "Counts a fixed share a0 of the historical data, whatever the data show.",
    }
    return lines.get(method_id) or METHOD_INFO.get(method_id, {}).get("how", "")


def plan_guide(method_id: str, dataset: dict, value: Any = None) -> dict[str, str | None]:
    """{'does', 'set', 'note'} for the plan card: what the method does, the value to pre-specify (None: nothing to
    set), and the behaviour most likely to surprise (None: nothing to add). `value` is the analyst's current value of
    the method's one choice (ANALYST_CHOICES), if it has one."""
    ep = dataset["endpoint"]["type"]
    q = _quantity(ep)
    n_c = _arm(dataset).get("n")
    shown = _fmt(value) if isinstance(value, (int, float)) and not isinstance(value, bool) else None
    s = note = None
    if method_id == "NPP":
        s = "nothing; it starts with no preference about how much to borrow (a uniform prior on the discount a0)."
        share = npp_share_when_rates_match(dataset)
        if share:
            up, down = npp_share_when_rates_match(dataset, 0.10), npp_share_when_rates_match(dataset, -0.10)
            if up and down and up[0] == down[0]:
                apart = [f"{up[0]} when your rate is 10 percentage points higher or lower"]
            else:
                apart = [f"{v[0]} when your rate is 10 percentage points {w}" for v, w in ((up, "higher"), (down, "lower")) if v]
            note = (f"it never borrows everything: even when the two control rates match exactly it counts on average "
                    f"about {share[0]} of the {share[1]} historical controls"
                    + (f", and still about {' or '.join(apart)}." if apart else "."))
        elif ep == "continuous":
            note = "it never borrows everything: even when the two control means match it stops short of full borrowing."
    elif method_id in ("SAM", "PS_SAM"):
        what = f"δ{' = ' + shown if shown else ''}, the smallest difference in the {q} that you would consider clinically important"
        s = (what + "." if shown else what + " (not set: the method's default applies).") if method_id == "PS_SAM" \
            else what + "."
        if method_id == "SAM":
            note = "how much it borrows does not move steadily with δ: try two or three values."
        else:
            note = ("external controls very unlike yours are dropped first (propensity score outside 0.1 to 0.9), which "
                    "can be a large share; its page shows how many.")
    elif method_id == "TEST_THEN_POOL":
        s = "the test's significance level (5% by default)."
        try:
            rng = ttp_pooling_range(dataset)
        except ArithmeticError:
            rng = None
        if rng and ep == "binary":
            note = (f"it pools all the historical controls whenever {rng[0]} to {rng[1]} of your {n_c} controls have the "
                    f"outcome ({rng[0] / n_c:.0%} to {rng[1] / n_c:.0%}; the historical rate is {rng[2]:.0%}). Simple to "
                    f"explain, so a useful comparator.")
        elif rng:
            a, b = _fmt_range(rng[0], rng[1])
            note = (f"with your {n_c} controls it pools all the historical controls whenever your control mean is between "
                    f"about {a} and {b} (the historical mean is {_fmt(rng[2])}). Simple to explain, so a useful "
                    f"comparator.")
    elif method_id == "PSCL":
        s = ("how many external patients' worth of information to borrow at most"
             + (f" (now {shown}; your trial has {n_c} controls)." if shown and n_c else "."))
        note = "the amount does not react to a difference in outcomes: run two or three amounts as a sensitivity analysis."
    elif method_id == "PP_FIXED":
        s = f"a0{' = ' + shown if shown else ''}: 0 = ignore the history, 1 = count it fully."
        note = "it does not react when the two sets of controls disagree, so a0 must come from the protocol."
    elif method_id == "RMAP" and len(dataset.get("historical") or []) >= 2:
        note = "the more the historical studies differ from each other, the less it can borrow."
    elif method_id == "SURV_EXNEX":
        note = "borrowing is decided interval by interval, so early and late follow-up can borrow different amounts."
    if note is None:
        c = caution(method_id, dataset)
        note = (c[0].lower() + c[1:]) if c else None
    return {"does": does_line(method_id, dataset), "set": s, "note": note}


def field_label(method_id: str, param: str, endpoint: str) -> str:
    """The label of an analyst value's field."""
    if param == "delta":
        return f"δ, clinically significant difference in the {_quantity(endpoint)}"
    return {"a0": "a0, the share of the historical data counted",
            "total_borrow": "Patients' worth to borrow at most"}.get(param, param)


# ---------------------------------------------------------------------------------------------- analyst values
def value_hint(method_id: str, param: str, dataset: dict) -> str:
    endpoint = dataset["endpoint"]["type"]
    name = dataset["endpoint"].get("name", "outcome")
    n_hist = sum(h.get("n") or 0 for h in dataset.get("historical") or [])
    n_c = (dataset.get("current") or {}).get("control", {}).get("n")
    if param == "a0":
        return f"0 = ignore the history, 1 = count it fully ({n_hist} historical controls)." if n_hist else \
            "0 = ignore the history, 1 = count it fully."
    if param == "delta":
        if endpoint == "binary":
            return ("The smallest gap between your control response rate and the historical rate that you would "
                    "consider clinically important (0.10 = 10 percentage points). It is about clinical importance, not "
                    "statistical significance, and it concerns the control arm only: not the treatment effect, not a "
                    "non-inferiority margin.")
        return (f"The smallest gap between your control mean and the historical mean that you would consider clinically "
                f"important, in units of {name}. It is about clinical importance, not statistical significance, and it "
                f"concerns the control arm only: not the treatment effect, not a non-inferiority margin.")
    if param == "total_borrow":
        return (f"How many external patients' worth of information to borrow at most (the current control arm has {n_c})."
                if n_c else "How many external patients' worth of information to borrow at most.")
    return ""


def value_meaning(method_id: str, param: str, value: Any, dataset: dict) -> str | None:
    """A live reading of the chosen value, e.g. a0 = 0.17 -> 'about 51 of the 300 historical controls'."""
    if not isinstance(value, (int, float)) or isinstance(value, bool):
        return None
    n_hist = sum(h.get("n") or 0 for h in dataset.get("historical") or [])
    if param == "a0" and n_hist and 0 <= value <= 1:
        return f"counts about {round(value * n_hist)} of the {n_hist} historical controls"
    if param == "delta" and value > 0:
        try:
            return delta_reading(method_id, value, dataset)
        except ArithmeticError:
            return None
    return None


def delta_reading(method_id: str, value: float, dataset: dict) -> str | None:
    """SAM / PS-SAM: where the weight on the history stays above one half, worked out from the design (sam_weight_reading).
    PS-SAM's historical value comes from the re-weighted external controls, known only after the run, so only the width
    is given."""
    ep = dataset["endpoint"]["type"]
    binary = ep == "binary"
    if binary and value > 1:
        return None
    head = f"{value * 100:.0f} percentage points" if binary else None
    if method_id == "SAM":
        r = sam_weight_reading(dataset, value)
        if r:
            lo, hi, _, w0 = r
            n = int(_arm(dataset).get("n") or 0)
            counts = _count_range(lo, hi, n) if binary else None
            if counts:
                where = (f"while {counts[0]} to {counts[1]} of your {n} controls have the outcome "
                         f"(about {lo:.1%} to {hi:.1%})")
            elif binary:
                where = f"while your control rate is between about {lo:.1%} and {hi:.1%}"
            else:
                a, b = _fmt_range(lo, hi)
                where = f"while your control mean is between about {a} and {b}"
            body = f"leans on the history (weight above ½) {where}; at an exact match the weight is {w0:.2f}"
            return f"{head}: {body}" if head else body
    elif method_id == "PS_SAM":
        if binary:
            lo_ok, hi_ok = 0.01 + value, 0.99 - value       # theta_h +- delta stays inside SAMprior's [0.01, 0.99]
            if lo_ok >= hi_ok:
                return head
            body = (f"leans on the history while your control rate is within about ±{value * 50:.1f} points of the "
                    f"re-weighted external rate, when that rate is between {lo_ok:.0%} and {hi_ok:.0%}")
        else:
            body = f"leans on the history while your control mean is within about ±{_fmt(value / 2)} of the re-weighted external one"
        return f"{head}: {body}" if head else body
    return head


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
    return vals, src


def value_source_note(source: str | None, method_id: str, endpoint: str | None) -> str:
    """The line under a value's field: who set the value the next run uses."""
    if source == "yours":
        return "your value"
    if source == "unset":
        detail = UNSET_DEFAULTS.get((method_id, endpoint))
        return "not set: the method's default applies" + (f" ({detail})" if detail else "") + "; enter a value to set your own"
    return "prefilled example: set your own"


def check_value(method_id: str, param: str, value: Any, register: MethodRegister, endpoint: str) -> str | None:
    """None when the register accepts the value, else the problem in one sentence."""
    if value is None or (isinstance(value, float) and math.isnan(value)):
        return "Enter a value."
    try:
        register.validate_params(method_id, {param: value}, endpoint)
    except Exception as e:  # the register's schema message
        return str(e).split("\n")[0][:200]
    return None


# ---------------------------------------------------------------------------------------------- run options
def run_options(available: list[str], selected: list[str], values: dict[str, dict], decision_probability: float) -> dict:
    """compare-all screen options for one run: every available non-anchor method that is not selected is excluded;
    the analyst's values become overrides (an unset value, None, is left to the method's default); the decision cut-off
    is the analyst's."""
    exclude = [m for m in available if m not in ANCHORS and m not in selected]
    given = {m: {k: x for k, x in (v or {}).items() if x is not None} for m, v in values.items() if m in selected}
    overrides = {m: v for m, v in given.items() if v}
    return {"exclude": exclude, "overrides": overrides, "decision_probability": float(decision_probability)}


def run_signature(selected: list[str], values: dict[str, dict], decision_probability: float, mode: str | None,
                  alpha: float | None = None) -> str:
    """Identifies what a run was asked for, so the page can say when the results are out of date."""
    return json.dumps({"sel": sorted(selected), "val": {m: values.get(m) for m in sorted(selected) if values.get(m)},
                       "p": round(float(decision_probability), 6), "alpha": None if alpha is None else round(float(alpha), 6),
                       "mode": mode}, sort_keys=True, default=str)


# ---------------------------------------------------------------------------------------------- read-out
def _norm_cdf(z: float) -> float:
    return 0.5 * (1 + math.erf(z / math.sqrt(2)))


def frequentist_p(result: dict, rule: dict | None) -> tuple[float | None, str | None]:
    """One-sided p-value of a frequentist result for the plan's decision rule: the engine's own test when it reports
    one, else computed from the estimate and its standard error (Wald). (p, how) or (None, None)."""
    for d in result.get("frequentist_decisions") or []:
        if d.get("p_value") is not None:
            return float(d["p_value"]), d.get("test") or "engine test"
    if not rule:
        return None, None
    est = (result.get("estimates") or {}).get(rule.get("quantity")) or {}
    point = est.get("estimate", est.get("mean"))
    se = est.get("se")
    if point is None or not se or se <= 0:
        return None, None
    z = (float(point) - float(rule.get("threshold", 0))) / float(se)
    p = 1 - _norm_cdf(z) if rule.get("direction") == "greater" else _norm_cdf(z)
    return p, "one-sided Wald test from the estimate and its standard error"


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
                p, how = frequentist_p(by_id.get(row["config_id"], {}), rule)
                if p is not None and level is not None:
                    v.update(kind="p_value", value=p, meets=p < level, how=how)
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
                    "value": {"type": ["number", "null"]},
                    "label": {"type": "string", "description": "Button text, at most 6 words"},
                },
            },
        },
    },
}

ASSISTANT_INSTRUCTIONS = """You are the assistant inside a dashboard for borrowing historical controls in a clinical trial.
The analyst sees: their data, a list of methods on the left (some selected; two benchmarks, no borrowing and full
pooling, always run), and the results of the last run. The analyst is a trial statistician who may not have used
borrowing methods: explain a term the first time you use it.

Answer the analyst's message in plain words, briefly (at most about 120 words), as a statistician colleague would.
- Use only the context below. If something is not in it, say so.
- Numbers from the results: write {{path}} (the path of the number in `results`, keys joined by '/', list items by their
  config_id), never type them. The program fills them in. Numbers that are not results (a parameter value the analyst
  may choose, a probability cut-off) may be typed.
- Recommending methods: base it on the design of the data (endpoint, number of historical studies, covariates, the
  analyst's covariate answer), never on which method gives the more favourable result.
- Asked which method to report: say that the primary analysis should be the one the analysis plan prespecified, with
  its settings; if the context does not say which one that is, say so and ask. Do not pick a method because of its
  result. You may describe what each method assumes and how the results differ.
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
                and isinstance(a.get("value"), (int, float)) and not isinstance(a.get("value"), bool):
            ok.append({"type": t, "method_id": a["method_id"], "param": a["param"], "value": a["value"],
                       "label": a.get("label") or f"Set {a['param']} = {a['value']:g}"})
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
            where = "after weighting" if worst[2] == "after_weighting" else "within the strata"
            out.append(f"{worst[1]} is still imbalanced {where} (|SMD| {worst[0]:.2f}; limit {thr.get('abs_smd', 0.1):g}).")
    p = (row or {}).get("prior_predictive_p")
    if (row or {}).get("method_id") not in ("NO_BORROW", "FULL_POOL") and isinstance(p, (int, float)) and p < 0.05:
        out.append(f"The current controls conflict with the prior this method borrowed (prior-predictive p = {p:.3f}).")
    for w in result.get("warnings") or []:
        text = str(w).strip()
        if any(s in text.lower() for s in SERIOUS_WORDS) and text not in out:
            out.append(text[:200])
    return out


def engine_notes(result: dict | None) -> list[str]:
    """Every warning the engine attached to the result, as written."""
    return [str(w).strip() for w in (result or {}).get("warnings") or [] if str(w).strip()]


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

        unadj = [r for r in base if adjustment_label(r["method_id"]) == "unadjusted"]
        adj = [r for r in base if adjustment_label(r["method_id"]) != "unadjusted"]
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
            how = f"P(benefit) {v['value']:.3f}" if v["kind"] == "probability" else f"one-sided p {v['value']:.3f}"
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


def results_header(rows: list[dict], verdict_rows: list[dict], results: list[dict],
                   register: MethodRegister | None = None) -> dict:
    """The top of a comparison, kept short: one sentence on the decision rule with and without borrowing, three number
    tiles (no borrowing; the range across the borrowing methods; full pooling) and the cautions by short name. Every
    number is the engines' (the same rows and verdicts as the table below)."""
    base = [r for r in rows if not r.get("base_config_id") and r["status"] == "ok" and (r.get("effect") or {}).get("point") is not None]
    by_cfg = {v["config_id"]: v for v in verdict_rows}
    res = {r["config_id"]: r for r in results}
    cont = bool(rows) and rows[0]["control_quantity"] in ("mean_control", "rmst_control")
    from .views import _decimals  # local: views imports plotly
    width = max(((r["effect"].get("upper") or 0) - (r["effect"].get("lower") or 0) for r in base), default=0) or None

    def fmt(x):
        d = _decimals(width) if cont and width else 3
        return f"{x:+.{d}f}"

    def verdict_words(v):
        if not v or v.get("meets") is None:
            return None
        how = f"P(benefit) {v['value']:.3f}" if v["kind"] == "probability" else f"one-sided p {v['value']:.3f}"
        return f"{how}, {'met' if v['meets'] else 'not met'}"

    nb = next((r for r in base if r["method_id"] == "NO_BORROW"), None)
    fp = next((r for r in base if r["method_id"] == "FULL_POOL"), None)
    nb_v = by_cfg.get(nb["config_id"]) if nb else None
    fp_v = by_cfg.get(fp["config_id"]) if fp else None
    borrowing = [r for r in base if r["method_id"] not in ANCHORS]
    judged = [r for r in borrowing if (by_cfg.get(r["config_id"]) or {}).get("meets") is not None]
    meeting = [r for r in judged if by_cfg[r["config_id"]]["meets"]]
    k, m = len(meeting), len(judged)
    nb_meets = (nb_v or {}).get("meets")
    methods = "borrowing method" if m == 1 else "borrowing methods"
    fp_meets = (fp_v or {}).get("meets")
    # no borrowing either met the rule, did not (False), or could not be judged (None: failed or no verdict)
    nb_words = {False: "without borrowing it is not met", None: "the no-borrowing analysis could not be judged"}
    if m == 0 and nb_meets is None and fp_meets is None:
        headline = "No analysis could be judged against the decision rule."
    elif nb_meets:
        headline = ("The decision rule is met without borrowing" + (
            ("; the borrowing method meets it too." if m == 1 else f", and by all {m} borrowing methods.") if m and k == m else
            f"; {k} of {m} {methods} {'meets' if k == 1 else 'meet'} it too." if m else "."))
    elif k:
        headline = f"{k} of {m} {methods} {'meets' if k == 1 else 'meet'} the decision rule; {nb_words[nb_meets]}."
    elif fp_meets:
        headline = "; ".join(["Only full pooling meets the decision rule"] + (["no borrowing method does"] if m else [])
                             + [nb_words[nb_meets]]) + "."
    elif nb_meets is False:
        headline = ("No analysis meets the decision rule, with or without borrowing." if m else
                    "Without borrowing the decision rule is not met; no borrowing method could be judged.")
    else:
        headline = (f"None of the {m} {methods} meets the decision rule; {nb_words[None]}." if m else
                    f"No analysis meets the decision rule; {nb_words[None]}.")

    tiles = []
    if nb:
        e = nb["effect"]
        ci = (f"95% {'CrI' if interval_kind(e) == 'credible' else 'CI'} {fmt(e['lower'])} to {fmt(e['upper'])}"
              if e.get("lower") is not None and e.get("upper") is not None else None)
        tiles.append({"label": "No borrowing", "value": fmt(e["point"]),
                      "sub": " · ".join(x for x in (ci, verdict_words(nb_v)) if x), "tone": "good" if nb_meets else "plain"})
    if borrowing:
        pts = [r["effect"]["point"] for r in borrowing]
        value = fmt(min(pts)) if len(pts) == 1 else f"{fmt(min(pts))} to {fmt(max(pts))}"
        names = ", ".join(short_name(r["method_id"], register) for r in meeting)
        sub = (f"{k} of {m} {'meets' if k == 1 else 'meet'} the rule" + (f": {names}" if names else "")) if m else "not judged"
        tiles.append({"label": f"{len(borrowing)} borrowing method{'s' if len(borrowing) != 1 else ''}", "value": value,
                      "sub": sub, "tone": "good" if k else "plain"})
    if fp:
        tiles.append({"label": "Full pooling", "value": fmt(fp["effect"]["point"]),
                      "sub": verdict_words(fp_v) or "", "tone": "plain"})
    cauts = []
    for r in base:
        cs = cautions(res.get(r["config_id"]), r)
        if cs:
            cauts.append({"method_id": r["method_id"], "name": short_name(r["method_id"], register), "items": cs})
    return {"headline": headline, "tiles": tiles, "cautions": cauts}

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
