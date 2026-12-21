"""Track S of the fair-start benchmark, binary endpoint (docs/design/BENCHMARK_TRACK_S_BINARY.md).

One place for everything the three Track-S scripts share, so the history bank, the screening grid and the certification
grid cannot drift apart:
  - the history designs and their population model, and the history bank (K realized histories per design, each with
    its recorded seed): scripts/make_history_bank.py writes examples/oc_full/history_bank/<design>/manifest.json;
  - the two experiments a realized history can enter (Codex design review, round 1, finding 5): "conditional" = a stress
    test centred on that history, drift measured from its realized pooled rate; "repeated" = the population parameters
    fixed, drift measured from the population rate, the realized history only one draw of many;
  - the drift unit and the declared domain: drift on the risk scale in units of the agreement-reference SD
    sqrt(p (1 - p)) at the population control rate (fixed, not drift-dependent); every true rate of a scenario (current
    control, current treatment, each historical study's population rate) must lie strictly inside DOMAIN, otherwise the
    scenario is refused and recorded, never clipped (round 1, finding 9; round 2, finding 7); a history whose realized
    anchor leaves part of the protocol's window outside the domain is counted as "conditional window unavailable", never
    redrawn;
  - the hyperparameter ladders, each ending in a zero-borrowing limit of the method's own analysis (round 1, Q8), and
    the trial-only reference family R2 (no borrowing with the posterior-probability threshold on a ladder; the 0.975 rule
    is one of its members; round 1, finding 2, and Steve's decision of 2026-10-31);
  - the joint grids beside the ladders (joint_configurations): every tuning parameter of a method moved jointly, with
    configuration ids that read back to their values (benchmark/param_sensitivity/JOINT_DESIGN.md);
  - three disjoint seed streams (screening, certification, evaluation), data and engine seeds separate.
Pure Python, no R: the specs are run by engines/exec/simulate.R (engines/R/80_simulate.R)."""
from __future__ import annotations

import json
import math
import re
from pathlib import Path
from statistics import NormalDist

import numpy as np

# ---- designs and the population model ---------------------------------------------------------------------------
P_POP = 0.30                                    # population control rate of every synthetic design (grid_v1's p_c)
SD_REF = math.sqrt(P_POP * (1 - P_POP))         # agreement-reference SD, 0.4583: one SD of a control outcome at P_POP
SD_REF_RULE = "sqrt(p (1 - p)) at the population control rate 0.30, the same in both experiments and at every drift"
DOMAIN = (0.02, 0.98)                           # declared domain: every true rate strictly inside (a design restriction)
EFFECT_SD = 0.4                                 # the power scenarios: risk difference 0.4 SD_REF = 0.1833
N_CONTROL = (20, 50)                            # current control sizes; treatment arm 2 n_c
K_BANK = 30                                     # realized histories per design
K_MAX = 50                                      # seed layout limit (slots per design)

DESIGNS = {
    "homog3": {"label": "3 studies x 100 at the same rate 0.30 (spread = sampling noise only)",
               "studies": (("H1", 100, 0.30), ("H2", 100, 0.30), ("H3", 100, 0.30))},
    "hetero3": {"label": "3 studies x 100 at fixed study rates 0.25 / 0.30 / 0.35 (grid_v1's spread of +-0.05 around the rate)",
                "studies": (("H1", 100, 0.25), ("H2", 100, 0.30), ("H3", 100, 0.35))},
    "single1": {"label": "1 study x 300 at 0.30 (the pooled information of homog3 in one study)",
                "studies": (("H1", 300, 0.30),)},
    # appended (the design index fixes the seeds, so existing designs keep theirs): homog3 and hetero3 split into five
    # studies, the same 300 patients and the same range of study rates, so the contrast is the number of studies only
    "homog5": {"label": "5 studies x 60 at the same rate 0.30 (homog3's 300 patients in five studies)",
               "studies": tuple((f"H{j}", 60, 0.30) for j in range(1, 6))},
    "hetero5": {"label": "5 studies x 60 at fixed study rates 0.25 / 0.275 / 0.30 / 0.325 / 0.35 (hetero3's range in five studies)",
                "studies": (("H1", 60, 0.25), ("H2", 60, 0.275), ("H3", 60, 0.30), ("H4", 60, 0.325), ("H5", 60, 0.35))},
    # the rare-event family (family "rare", population control rate p0): 600 historical patients at p0 = 0.05 or 0.10
    "single1r_p05": {"label": "1 study x 600 at 0.05", "studies": (("H1", 600, 0.05),), "family": "rare", "p0": 0.05},
    "homog3r_p05": {"label": "3 studies x 200 at the same rate 0.05", "studies": (("H1", 200, 0.05), ("H2", 200, 0.05), ("H3", 200, 0.05)),
                    "family": "rare", "p0": 0.05},
    "hetero3r_p05": {"label": "3 studies x 200 at fixed study rates 0.0375 / 0.05 / 0.0625 (0.05 x 0.75, 1, 1.25)",
                     "studies": (("H1", 200, 0.0375), ("H2", 200, 0.05), ("H3", 200, 0.0625)), "family": "rare", "p0": 0.05},
    "single1r_p10": {"label": "1 study x 600 at 0.10", "studies": (("H1", 600, 0.10),), "family": "rare", "p0": 0.10},
    "homog3r_p10": {"label": "3 studies x 200 at the same rate 0.10", "studies": (("H1", 200, 0.10), ("H2", 200, 0.10), ("H3", 200, 0.10)),
                    "family": "rare", "p0": 0.10},
    "hetero3r_p10": {"label": "3 studies x 200 at fixed study rates 0.075 / 0.10 / 0.125 (0.10 x 0.75, 1, 1.25)",
                     "studies": (("H1", 200, 0.075), ("H2", 200, 0.10), ("H3", 200, 0.125)), "family": "rare", "p0": 0.10},
}
DESIGN_INDEX = {name: i for i, name in enumerate(DESIGNS)}
CALIBRATION_DESIGNS = ("homog3", "hetero3", "single1")      # the one-parameter ladders' default designs (the pilot's)
JOINT_DESIGNS = ("homog3", "hetero3", "single1", "homog5", "hetero5")   # the joint grids' default designs (common-rate family)
RARE_DESIGNS = ("single1r_p05", "homog3r_p05", "hetero3r_p05", "single1r_p10", "homog3r_p10", "hetero3r_p10")
POPULATION_MODEL = ("each study's count x_j ~ Binomial(n_j, p_j) independently, with the study rates p_j fixed by the design "
                    "(no random study effect); the population pooled control rate is sum n_j p_j / sum n_j = 0.30 in every design")
RARE_POPULATION_MODEL = ("each study's count x_j ~ Binomial(n_j, p_j) independently, with the study rates p_j fixed by the design "
                         "(no random study effect); the population pooled control rate is sum n_j p_j / sum n_j = p0")
BANK_SEED_BASE = 31_000_000                     # history k of design d: numpy RandomState(BANK_SEED_BASE + 1000 d + k)
BANK_RNG = "numpy.random.RandomState (legacy Mersenne Twister; its stream is frozen by numpy's compatibility policy, NEP 19)"
BANK_DIR = Path("examples") / "oc_full" / "history_bank"

# ---- drifts ------------------------------------------------------------------------------------------------------
WINDOW = 0.5
WINDOW_DRIFTS = tuple(k / 8 for k in range(-4, 5))          # the calibration window: -0.5 .. +0.5 SD in steps of SD / 8
G_DRIFTS = tuple(k / 16 for k in range(-8, 9))              # certification acceptance set G: the window's drifts and midpoints (17)
STRESS_DRIFTS = (-0.75, 0.75)                               # out-of-window stress points, reported but outside pass / fail
EXPERIMENTS = {"conditional": "realized pooled rate of the history (sum x / sum n)",
               "repeated": "population pooled control rate of the design (0.30)"}

# ---- the rare-event family ------------------------------------------------------------------------------------------
# Designs with "family": "rare" (the others are the common-rate family above, whose constants and functions are
# unchanged). Drift on the log-odds scale, logit(p_c) = logit(anchor) - drift x ln 4, so the drift coordinate every
# tool reads keeps its points: the window -0.5 .. +0.5 is an odds ratio of 2 .. 1/2 between the anchor and the current
# control (G and the stress points as in the common family). Effect: the risk difference that gives 50% power without
# borrowing at n_c = 50 (n_t = 100) under the 0.975 rule, by the normal approximation (unpooled Wald), the same at
# every drift. sd_ref = sqrt(p0 (1 - p0)) is the unit of the effect (effect_sd = RD / sd_ref) and of SAM's delta, and
# v = p0 (1 - p0) is the commensurate prior's. The declared domain is (0.005, 0.995): (0.02, 0.98) would refuse
# current-control rates the family is for (0.013 at an odds ratio of 1/2 from a realised rate of 0.025).
RARE_DRIFT_UNIT = math.log(4)
RARE_DOMAIN = (0.005, 0.995)
RARE_N_CONTROL = (50, 100)
RARE_POWER_N = (50, 100)                        # (n_c, n_t) at which the effect gives 50% power without borrowing


def family_of(design: str) -> str:
    return DESIGNS[design].get("family", "common")


def p0_of(design: str) -> float:
    """The family's population control rate: P_POP for the common family, the design's p0 for the rare one."""
    return DESIGNS[design]["p0"] if family_of(design) == "rare" else P_POP


def sd_ref_of(design: str) -> float:
    return math.sqrt(p0_of(design) * (1 - p0_of(design))) if family_of(design) == "rare" else SD_REF


def variance_unit_of(design: str) -> float:
    """v = p0 (1 - p0): one current-control patient's information on the logit scale (the commensurate prior's unit)."""
    return p0_of(design) * (1 - p0_of(design)) if family_of(design) == "rare" else P_POP * (1 - P_POP)


def domain_of(design: str) -> tuple:
    return RARE_DOMAIN if family_of(design) == "rare" else DOMAIN


def n_control_of(design: str) -> tuple:
    return RARE_N_CONTROL if family_of(design) == "rare" else N_CONTROL


def rare_effect_rd(p0: float, n_c: int = RARE_POWER_N[0], n_t: int = RARE_POWER_N[1], probability: float = 0.975) -> float:
    """The risk difference d with d = z sqrt((p0 + d)(1 - p0 - d) / n_t + p0 (1 - p0) / n_c), z the 0.975 normal quantile:
    50% power for the one-sided Wald test without borrowing (normal approximation), by bisection."""
    z = NormalDist().inv_cdf(probability)
    f = lambda d: d - z * math.sqrt((p0 + d) * (1 - p0 - d) / n_t + p0 * (1 - p0) / n_c)
    lo, hi = 1e-12, 1 - p0 - 1e-12
    for _ in range(200):
        mid = (lo + hi) / 2
        lo, hi = (mid, hi) if f(mid) < 0 else (lo, mid)
    return (lo + hi) / 2


def effect_sd_of(design: str) -> float:
    """The power scenarios' effect in sd_ref units: EFFECT_SD (common), the 50%-power risk difference / sd_ref (rare)."""
    return rare_effect_rd(p0_of(design)) / sd_ref_of(design) if family_of(design) == "rare" else EFFECT_SD


def anchor_text(design: str, experiment: str) -> str:
    if family_of(design) == "rare" and experiment == "repeated":
        return f"population pooled control rate of the design ({p0_of(design):g})"
    return EXPERIMENTS[experiment]


def _logit(p: float) -> float:
    return math.log(p / (1 - p)) if 0 < p < 1 else math.nan


def _expit(x: float) -> float:
    return 1 / (1 + math.exp(-x)) if math.isfinite(x) else math.nan

# ---- seed streams --------------------------------------------------------------------------------------------------
# simulate.R: replicate i (1-based) of a spec with seed s draws its data with seed s * 1000 + i and runs the engines with
# (s * 1000 + i + engine_seed_offset) mod (2^31 - 1). Spec seed = STREAM + 1000 * slot, slot = 50 d + (k - 1), so the
# data seeds of a stream are STREAM * 1000 + slot * 1e6 + i: screening 100,000,001 .. 299,999,999, certification
# 300,000,001 .. 499,999,999, evaluation 500,000,001 .. 699,999,999 (for at most 4 designs x 50 histories and 1e6
# replicates), and the engine seeds are 1e9 higher (1.1e9 .. 1.7e9 < 2^31 - 1): six disjoint ranges. Every scenario of one
# history and stage (drifts, effects, n_c, configurations) shares its seed: common random numbers within a history,
# independent current trials across histories.
STREAMS = {"screen": 100_000, "certify": 300_000, "evaluate": 500_000}
ENGINE_SEED_OFFSET = 1_000_000_000
MAX_REPS = 1_000_000
# The layout above holds the first 4 designs (index 0..3). Designs from index 4 on use the extended layout in the free
# data-seed range 700,000,001 .. 1,000,000,000 (engine seeds 1.7e9 .. 2.0e9, below 2^31 - 1): spec seed = STREAMS_EXT +
# 100 x slot, slot = 50 (d - 4) + (k - 1), so a history holds 100,000 replicate seeds; screening 700,000,001 ..
# 800,000,000, certification .. 900,000,000, evaluation .. 1,000,000,000, for at most 20 such designs x 50 histories.
ORIGINAL_LAYOUT_DESIGNS = 4
STREAMS_EXT = {"screen": 700_000, "certify": 800_000, "evaluate": 900_000}
SLOT_STEP_EXT = 100
MAX_REPS_EXT = 100_000
EXT_LAYOUT_DESIGNS = 20
if len(DESIGNS) > ORIGINAL_LAYOUT_DESIGNS + EXT_LAYOUT_DESIGNS:
    raise RuntimeError("the seed layouts hold at most 24 designs")

# ---- methods -------------------------------------------------------------------------------------------------------
R2_THRESHOLDS = (0.99, 0.985, 0.98, 0.975) + tuple(round(0.97 - 0.005 * i, 3) for i in range(19))   # 0.99 .. 0.88
COMMENSURATE_MCMC = {"chains": 2, "iter": 1500, "warmup": 500, "adapt_delta": 0.95}                   # grid_v1's settings
RMAP_TAU = {"dist": "HalfNormal", "scale": 0.5}                                                         # the engine default until RMAP 1.3; kept so stored runs stay comparable
RMAP_N_COMPONENTS = 3                    # the engine default until RMAP 1.4 (now 4), written out so the grids stay comparable
# the zero-borrowing limit of each ladder: a configuration of the method's own analysis that borrows nothing. SAM (weight
# 0: the vague Beta(1, 1) component alone) and NPP (a0 = 0: the Beta(1, 1) initial prior alone) reduce exactly to the
# no-borrowing analysis, which their parameters can approach but not reach (prior odds > 0, Beta(1, b) with b finite), so
# their limit is the no_borrow configuration itself (scripts/calibrate_oc.py adds it to their ladder as <method>_zero_limit).
# The commensurate end is the model's own analysis with the external likelihood removed (drop_external, tau fixed at 1),
# not the literal tau -> 0 limit: that limit's flat logit prior can leave the posterior improper with no control events,
# and a small fixed tau still centres the current control on the history-informed external log-odds (Codex design review
# of the pilot, 2026-10-31).
ZERO_LIMITS = {"PP_FIXED": "pp_a0_0", "RMAP": "rmap_w1", "SAM": "no_borrow", "TEST_THEN_POOL": "ttp_a1",
               "DISCOUNT_PRIOR": "discount_amax0", "NPP": "no_borrow", "COMMENSURATE": "commensurate_noext"}
ZERO_LIMIT_ALIASES = {m: c for m, c in ZERO_LIMITS.items() if c == "no_borrow"}


def _cfg(cid: str, mid: str, params: dict, probability: float | None = None) -> dict:
    out = {"config_id": cid, "method_id": mid, "params": params}
    if probability is not None:
        out["rule"] = {"probability": probability}
    return out


def calibration_configurations() -> list:
    """The screening ladders, each from more to less borrowing and ending in its zero-borrowing limit; no_borrow (the
    0.975 rule) first, the paired reference of every scenario. Units: risk scale, deltas in multiples of SD_REF;
    commensurate tau ~ Gamma(1, 1 / (T v)) with v = P_POP (1 - P_POP), a prior mean of T current-control patients' worth
    of precision on the logit scale (the binary analogue of the continuous ladder's Gamma(1, sigma^2 / T))."""
    v = P_POP * (1 - P_POP)
    out = [_cfg("no_borrow", "NO_BORROW", {"engine": "analytic"})]
    out += [_cfg(f"nb_p{t:g}", "NO_BORROW", {"engine": "analytic"}, t) for t in R2_THRESHOLDS if t != 0.975]
    # NO_BORROW and PP_FIXED: the analytic engine written out (the register default is hdbayes since NO_BORROW 2.0 and
    # PP_FIXED 2.0), so the grids stay comparable with the stored results
    out += [_cfg(f"pp_a0_{a:g}", "PP_FIXED", {"a0": a, "engine": "analytic"}) for a in (0.5, 0.3, 0.2, 0.1, 0.05, 0.02, 0.01, 0.005, 0.002, 0)]
    out += [_cfg(f"rmap_w{w:g}", "RMAP", {"robust_weight": w, "tau_prior": dict(RMAP_TAU), "n_components": RMAP_N_COMPONENTS}) for w in (0.05, 0.1, 0.2, 0.3, 0.5, 0.7, 0.9, 1)]
    out += [_cfg(f"sam_d{d:g}sd", "SAM", {"delta": round(d * SD_REF, 6), "informative_prior": "pooled_beta"})
            for d in (0.5, 0.35, 0.25, 0.2, 0.15, 0.1, 0.05)]
    out += [_cfg(f"sam_d{d:g}sd_q{q:g}", "SAM", {"delta": round(d * SD_REF, 6), "informative_prior": "pooled_beta", "prior_odds": q})
            for d in (0.5, 0.35, 0.2, 0.1) for q in (0.3, 0.1, 0.03, 0.01)]
    out += [_cfg(f"ttp_a{a:g}", "TEST_THEN_POOL", {"alpha_test": a, "test": "chisq"}) for a in (0.05, 0.1, 0.2, 0.3, 0.5, 0.7, 0.8, 0.9, 0.95, 1)]
    out += [_cfg(f"discount_scale{s:g}", "DISCOUNT_PRIOR", {"discount_function": "weibull", "alpha_max": 1, "weibull_scale": s})
            for s in (0.135, 0.2, 0.3, 0.5, 0.7, 1.0, 1.5, 2.0, 3.0, 5.0)]
    out.append(_cfg("discount_amax0", "DISCOUNT_PRIOR", {"discount_function": "weibull", "alpha_max": 0}))
    out += [_cfg(f"npp_b{b:g}", "NPP", {"a0_prior": {"dist": "beta", "a": 1, "b": b}, "engine": "quadrature"}) for b in (1, 2, 5, 10, 30, 100, 300, 1000)]
    # COMMENSURATE: the rstan reference engine written out (the register default is psborrow2), so
    # the grids stay comparable with the stored results
    out += [_cfg(f"commensurate_T{t:g}", "COMMENSURATE", {"tau_prior": {"dist": "gamma", "shape": 1, "rate": round(1 / (t * v), 10)},
                                                          "mcmc": dict(COMMENSURATE_MCMC), "engine": "rstan"}) for t in (100, 30, 10, 3, 1, 0.3)]
    # no borrowing in the commensurate analysis: the external likelihood dropped, tau fixed at 1, so the current control
    # log-odds has the proper prior N(0, 10^2 + 1) of the model's own baseline prior (COMMENSURATE 1.2)
    out.append(_cfg("commensurate_noext", "COMMENSURATE", {"drop_external": True, "tau_fixed": 1, "mcmc": dict(COMMENSURATE_MCMC), "engine": "rstan"}))
    return out


def configurations_by_id() -> dict:
    return {c["config_id"]: c for c in calibration_configurations()}


def r2_grid(step: float) -> list:
    """Trial-only thresholds from the ladder's highest to its lowest member in steps of `step`, never outside them."""
    hi, lo = max(R2_THRESHOLDS), min(R2_THRESHOLDS)
    if not 0 < step <= hi - lo:
        raise ValueError(f"the R2 grid step must lie in (0, {hi - lo:g}]")
    out, i = [], 0
    while round(hi - i * step, 6) >= lo - 1e-12:
        out.append(round(hi - i * step, 6)); i += 1
    return out


def r2_config(t: float) -> dict:
    """A trial-only member at threshold t outside the stored ladder (retuned from replicate-level scores): nb_s<t>."""
    return _cfg(f"nb_s{t:g}", "NO_BORROW", {"engine": "analytic"}, t)


def resolve_config(config_id: str) -> dict:
    """A ladder setting by id, or a retuned trial-only member nb_s<t>."""
    by = configurations_by_id()
    if config_id in by:
        return by[config_id]
    if config_id.startswith("nb_s"):
        t = float(config_id[4:])
        if not min(R2_THRESHOLDS) - 1e-12 <= t <= max(R2_THRESHOLDS) + 1e-12:
            raise KeyError(f"{config_id}: threshold outside the declared R2 domain")
        return r2_config(t)
    raise KeyError(f"unknown configuration {config_id}")


# ---- joint grids (benchmark/param_sensitivity/JOINT_DESIGN.md) ------------------------------------------------------
# Every tuning parameter of a method moved jointly with the others, beside the one-parameter ladders above (which stay as
# they are). A configuration id names its parameter values, so joint_parameters() reads them back and joint_config()
# rebuilds the configuration from the id alone (with the design for the power prior, whose a0 is a patient count over the
# design's total historical size). Units as in the ladders: SAM delta in multiples of the design's sd_ref on the risk
# scale (SD_REF; sqrt(p0 (1 - p0)) for the rare-event family), commensurate tau ~ Gamma(shape, shape / (T v)) with v =
# p (1 - p) at the family's control rate, so the prior mean stays T current-control patients' worth of logit-scale
# precision whatever the shape.
JOINT_GRID = {
    "PP_FIXED": {"borrowed_patients": (0, 1, 2, 3, 5, 8, 12, 20, 30, 50)},
    "NPP": {"a0_mean": (0.02, 0.05, 0.1, 0.2, 0.5), "a0_concentration": (2, 10, 50, 250)},
    "RMAP": {"tau_scale": (0.125, 0.25, 0.5, 1.0), "robust_weight": (0.05, 0.1, 0.2, 0.3, 0.5, 0.7, 0.9)},
    "SAM": {"delta_sd": (0.05, 0.1, 0.2, 0.35, 0.5), "prior_odds": (0.01, 0.03, 0.1, 0.3, 1, 3)},
    "DISCOUNT_PRIOR": {"alpha_max": (0.1, 0.25, 0.5, 1), "weibull_scale": (0.05, 0.1, 0.135, 0.2, 0.35, 0.6),
                       "weibull_shape": (1, 3, 10)},
    "COMMENSURATE": {"T": (0.3, 1, 3, 10, 30, 100), "gamma_shape": (0.3, 1, 3)},
    # alpha 1 never pools, so the test is never used there: it is run once, as ttp_a1, the method's zero-borrowing end
    "TEST_THEN_POOL": {"alpha_test": (0.05, 0.1, 0.2, 0.3, 0.5, 0.7, 0.8, 0.9), "test": ("chisq", "fisher")},
}
JOINT_ZERO_ENDS = {"PP_FIXED": "pp_m0", "NPP": "no_borrow", "RMAP": "rmap_w1", "SAM": "no_borrow", "DISCOUNT_PRIOR": "discount_amax0",
                   "COMMENSURATE": "commensurate_noext", "TEST_THEN_POOL": "ttp_a1"}
# zero ends that are another analysis, with their own error rates (the others give the no-borrowing decisions exactly or
# are the no-borrowing analysis): the joint summaries measure these methods from them, and the frontier certification
# bundle runs them beside the listed settings and pairs them in the evaluation
JOINT_OWN_REFERENCES = {"COMMENSURATE": "commensurate_noext", "TEST_THEN_POOL": "ttp_a1"}
JOINT_METHODS = ("NO_BORROW", "FULL_POOL", "PP_FIXED", "NPP", "RMAP", "SAM", "DISCOUNT_PRIOR", "COMMENSURATE", "TEST_THEN_POOL")
# the binary pilot's methods (Steve, 2026-11-29): the anchors (no borrowing with the trial-only threshold family, full
# pooling) and five borrowing methods; the commensurate and discount priors are left out of the pilot
PILOT_METHODS = ("NO_BORROW", "FULL_POOL", "PP_FIXED", "NPP", "RMAP", "SAM", "TEST_THEN_POOL")
_NUM = r"\d+(?:\.\d+)?"
_JOINT_IDS = (   # (method, id pattern); fixed ids first. Group names are joint_parameters() keys.
    ("NO_BORROW", re.compile(r"no_borrow")),
    ("NO_BORROW", re.compile(rf"nb_p(?P<threshold>{_NUM})")),
    ("FULL_POOL", re.compile(r"full_pool")),
    ("PP_FIXED", re.compile(r"pp_m(?P<borrowed_patients>\d+)")),
    ("PP_FIXED", re.compile(rf"pp_a0_(?P<a0>{_NUM})")),
    ("NPP", re.compile(rf"npp_m(?P<a0_mean>{_NUM})_c(?P<a0_concentration>{_NUM})")),
    ("RMAP", re.compile(r"rmap_w1")),
    ("RMAP", re.compile(rf"rmap_t(?P<tau_scale>{_NUM})_w(?P<robust_weight>{_NUM})")),
    ("SAM", re.compile(rf"sam_d(?P<delta_sd>{_NUM})sd_q(?P<prior_odds>{_NUM})")),
    ("DISCOUNT_PRIOR", re.compile(r"discount_amax0")),
    ("DISCOUNT_PRIOR", re.compile(rf"discount_a(?P<alpha_max>{_NUM})_s(?P<weibull_scale>{_NUM})_k(?P<weibull_shape>{_NUM})")),
    ("COMMENSURATE", re.compile(r"commensurate_noext")),
    ("COMMENSURATE", re.compile(rf"commensurate_T(?P<T>{_NUM})_g(?P<gamma_shape>{_NUM})")),
    ("TEST_THEN_POOL", re.compile(r"ttp_a1")),
    ("TEST_THEN_POOL", re.compile(rf"ttp_a(?P<alpha_test>{_NUM})_(?P<test>chisq|fisher)")),
)
_FIXED_PARAMETERS = {"no_borrow": {"threshold": 0.975}, "full_pool": {"a0": 1.0}, "rmap_w1": {"tau_scale": RMAP_TAU["scale"], "robust_weight": 1.0},
                     "discount_amax0": {"alpha_max": 0.0}, "commensurate_noext": {"external": "dropped"}, "ttp_a1": {"alpha_test": 1.0}}


def joint_config_ids() -> list:
    """Every configuration id of the joint grids, in a fixed order: no_borrow (the paired reference) first, then the
    trial-only threshold family R2, full pooling (the other anchor), then each method's grid and its zero-borrowing end."""
    g = JOINT_GRID
    ids = ["no_borrow"] + [f"nb_p{t:g}" for t in R2_THRESHOLDS if t != 0.975] + ["full_pool"]
    ids += [f"pp_m{m}" for m in g["PP_FIXED"]["borrowed_patients"]]
    ids += [f"npp_m{m:g}_c{c:g}" for m in g["NPP"]["a0_mean"] for c in g["NPP"]["a0_concentration"]]
    ids += [f"rmap_t{s:g}_w{w:g}" for s in g["RMAP"]["tau_scale"] for w in g["RMAP"]["robust_weight"]] + ["rmap_w1"]
    ids += [f"sam_d{d:g}sd_q{q:g}" for d in g["SAM"]["delta_sd"] for q in g["SAM"]["prior_odds"]]
    ids += [f"discount_a{a:g}_s{s:g}_k{k:g}" for a in g["DISCOUNT_PRIOR"]["alpha_max"] for s in g["DISCOUNT_PRIOR"]["weibull_scale"]
            for k in g["DISCOUNT_PRIOR"]["weibull_shape"]] + ["discount_amax0"]
    ids += [f"commensurate_T{t:g}_g{s:g}" for t in g["COMMENSURATE"]["T"] for s in g["COMMENSURATE"]["gamma_shape"]] + ["commensurate_noext"]
    ids += [f"ttp_a{a:g}_{t}" for a in g["TEST_THEN_POOL"]["alpha_test"] for t in g["TEST_THEN_POOL"]["test"]] + ["ttp_a1"]
    return ids


def joint_parameters(config_id: str) -> tuple:
    """(method_id, {parameter: value}) read back from a joint configuration id; ValueError if it is not one."""
    for method, rx in _JOINT_IDS:
        m = rx.fullmatch(config_id)
        if m:
            vals = {k: (v if k == "test" else int(v) if k == "borrowed_patients" else float(v)) for k, v in m.groupdict().items()}
            return method, (vals or dict(_FIXED_PARAMETERS[config_id]))
    raise ValueError(f"{config_id} is not a joint-grid configuration id")


def joint_config(config_id: str, design: str) -> dict:
    """The configuration a joint id names, for this design (the power prior's a0 = patients / the design's total n)."""
    method, p = joint_parameters(config_id)
    v = variance_unit_of(design)
    if method == "NO_BORROW":
        return _cfg(config_id, method, {"engine": "analytic"}, None if config_id == "no_borrow" else p["threshold"])
    if method == "FULL_POOL":
        return _cfg(config_id, method, {"engine": "analytic"})
    if method == "PP_FIXED":
        if "a0" in p:                                   # an a0 value (the add-on grid; the calibration ladder's ids and params)
            return _cfg(config_id, method, {"a0": p["a0"], "engine": "analytic"})
        return _cfg(config_id, method, {"a0": round(p["borrowed_patients"] / history_total(design), 12), "engine": "analytic"})
    if method == "NPP":
        m, c = p["a0_mean"], p["a0_concentration"]
        return _cfg(config_id, method, {"a0_prior": {"dist": "beta", "a": round(m * c, 10), "b": round((1 - m) * c, 10)}, "engine": "quadrature"})
    if method == "RMAP":
        return _cfg(config_id, method, {"robust_weight": 1 if config_id == "rmap_w1" else p["robust_weight"],
                                        "tau_prior": {"dist": "HalfNormal", "scale": p["tau_scale"]}, "n_components": RMAP_N_COMPONENTS})
    if method == "SAM":
        return _cfg(config_id, method, {"delta": round(p["delta_sd"] * sd_ref_of(design), 6), "informative_prior": "pooled_beta",
                                        "prior_odds": p["prior_odds"]})
    if method == "DISCOUNT_PRIOR":
        if config_id == "discount_amax0":
            return _cfg(config_id, method, {"discount_function": "weibull", "alpha_max": 0})
        return _cfg(config_id, method, {"discount_function": "weibull", "alpha_max": p["alpha_max"], "weibull_scale": p["weibull_scale"],
                                        "weibull_shape": p["weibull_shape"]})
    if method == "COMMENSURATE":
        if config_id == "commensurate_noext":
            return _cfg(config_id, method, {"drop_external": True, "tau_fixed": 1, "mcmc": dict(COMMENSURATE_MCMC), "engine": "rstan"})
        t, s = p["T"], p["gamma_shape"]
        return _cfg(config_id, method, {"tau_prior": {"dist": "gamma", "shape": s, "rate": round(s / (t * v), 10)}, "mcmc": dict(COMMENSURATE_MCMC),
                                        "engine": "rstan"})
    if config_id == "ttp_a1":
        return _cfg(config_id, method, {"alpha_test": 1, "test": "chisq"})
    return _cfg(config_id, method, {"alpha_test": p["alpha_test"], "test": p["test"]})


def joint_configurations(design: str, methods=None) -> list:
    """The joint grids for one history design (the power prior's a0 depends on its total historical size); methods: None
    for every method, or the method ids to keep (joint_methods)."""
    if design not in DESIGNS:
        raise KeyError(f"unknown design {design}")
    keep = None if methods is None else set(methods)
    return [c for c in (joint_config(i, design) for i in joint_config_ids()) if keep is None or c["method_id"] in keep]


def joint_methods(spec: str | None) -> tuple | None:
    """'all' (or None) = every method, 'pilot' = PILOT_METHODS, or comma-separated method ids; NO_BORROW must stay (its
    0.975 member is every scenario's paired reference)."""
    if spec in (None, "", "all"):
        return None
    ms = PILOT_METHODS if spec == "pilot" else tuple(dict.fromkeys(m.strip() for m in spec.split(",") if m.strip()))
    unknown = sorted(set(ms) - set(JOINT_METHODS))
    if unknown:
        raise ValueError(f"unknown methods {unknown} (known: {', '.join(JOINT_METHODS)}, or 'pilot' / 'all')")
    if "NO_BORROW" not in ms:
        raise ValueError("keep NO_BORROW: no_borrow is the paired reference of every scenario")
    return ms


# Steve's points the pilot lacks (2026-11-30): SAM prior odds 0.5 and 0.75 at every delta of the grid, and the fixed
# power prior at a0 = 0.2, 0.3, 0.5 (as a0 values, the calibration ladder's ids), with no_borrow so the bundle is paired.
JOINT_ADDON = {"SAM": {"prior_odds": (0.5, 0.75)}, "PP_FIXED": {"a0": (0.2, 0.3, 0.5)},
               "RMAP": {"tau_scale": (0.01,), "robust_weight": (0.2, 0.5, 0.8)}}
# The binary analogue of the WOW paper's Mix50 (WAIC_gated, Simulation/8): the pooled history with its full standard error
# (no between-study heterogeneity, tau = 0), robustified with weight 0.5. The 711db47 robust MAP engine always fits gMAP,
# so tau = 0 is approximated by a HalfNormal(0.01) tau prior: the MAP prior is then close to the pooled history (informative
# ESS near the historical patients). Labels name a setting in the summaries; the configuration id stays rmap_t0.01_w0.5.
CONFIG_LABELS = {"rmap_t0.01_w0.5": "wow_mix50"}


def joint_addon_config_ids() -> list:
    ids = ["no_borrow"] + [f"sam_d{d:g}sd_q{q:g}" for d in JOINT_GRID["SAM"]["delta_sd"] for q in JOINT_ADDON["SAM"]["prior_odds"]]
    ids += [f"pp_a0_{a:g}" for a in JOINT_ADDON["PP_FIXED"]["a0"]]
    return ids + [f"rmap_t{s:g}_w{w:g}" for s in JOINT_ADDON["RMAP"]["tau_scale"] for w in JOINT_ADDON["RMAP"]["robust_weight"]]


def joint_addon_configurations(design: str) -> list:
    if design not in DESIGNS:
        raise KeyError(f"unknown design {design}")
    return [joint_config(i, design) for i in joint_addon_config_ids()]


def resolve_joint_config(config_id: str, design: str) -> dict:
    """A joint-grid setting by id for this design (the joint set or the add-on), or a retuned trial-only member nb_s<t>."""
    if config_id in set(joint_config_ids()) | set(joint_addon_config_ids()):
        return joint_config(config_id, design)
    if config_id.startswith("nb_s"):
        return resolve_config(config_id)
    raise KeyError(f"unknown joint configuration {config_id}")


# ---- history bank --------------------------------------------------------------------------------------------------
def slot(design: str, k: int) -> int:
    """History k's slot within its design's seed layout (the original one for designs 0..3, the extended one after)."""
    if not 1 <= k <= K_MAX:
        raise ValueError(f"history index k = {k} outside 1..{K_MAX} (the seed layout holds {K_MAX} histories per design)")
    d = DESIGN_INDEX[design]
    return K_MAX * (d if d < ORIGINAL_LAYOUT_DESIGNS else d - ORIGINAL_LAYOUT_DESIGNS) + (k - 1)


def max_reps(design: str) -> int:
    """Replicates a spec of this design may hold without touching the next history's seeds."""
    return MAX_REPS if DESIGN_INDEX[design] < ORIGINAL_LAYOUT_DESIGNS else MAX_REPS_EXT


def history_seed(design: str, k: int) -> int:
    return BANK_SEED_BASE + 1000 * DESIGN_INDEX[design] + k


def draw_history(design: str, k: int) -> dict:
    seed = history_seed(design, k)
    rs = np.random.RandomState(seed)
    studies = [{"study_id": sid, "n": n, "x": int(rs.binomial(n, p))} for sid, n, p in DESIGNS[design]["studies"]]
    return {"k": k, "history_id": f"{design}_k{k:02d}", "seed": seed, "studies": studies}


def population_rate(design: str) -> float:
    st = DESIGNS[design]["studies"]
    return sum(n * p for _, n, p in st) / sum(n for _, n, _ in st)


def history_total(design: str) -> int:
    return sum(n for _, n, _ in DESIGNS[design]["studies"])


def realized_rate(history: dict) -> float:
    return sum(s["x"] for s in history["studies"]) / sum(s["n"] for s in history["studies"])


def anchor_rate(design: str, history: dict, experiment: str) -> float:
    if experiment == "conditional":
        return realized_rate(history)
    if experiment == "repeated":
        return population_rate(design)
    raise ValueError(f"experiment must be one of {sorted(EXPERIMENTS)}")


def true_rates(design: str, anchor: float, drift: float, effect_sd: float) -> dict:
    """Every true rate of a scenario: history better than the current control by `drift` SDs (positive = the history's
    rate is higher, as the treatment's benefit is a higher rate; negative drift favours the treatment). Rare-event
    designs: by drift x ln 4 on the log-odds scale, the effect in units of their own sd_ref."""
    if family_of(design) == "rare":
        p_c = _expit(_logit(anchor) - drift * RARE_DRIFT_UNIT)
        rates = {"current control": p_c, "current treatment": p_c + effect_sd * sd_ref_of(design)}
        rates.update({f"historical population {sid}": p for sid, _, p in DESIGNS[design]["studies"]})
        return rates
    p_c = anchor - drift * SD_REF
    rates = {"current control": p_c, "current treatment": p_c + effect_sd * SD_REF}
    rates.update({f"historical population {sid}": p for sid, _, p in DESIGNS[design]["studies"]})
    return rates


def refusal(rates: dict, domain: tuple = DOMAIN) -> str | None:
    """None if every rate lies inside the declared domain; otherwise why the scenario is refused: an invalid probability
    (outside (0, 1)) or a valid one outside the declared domain (a design restriction, stated as such). The rare-event
    family passes its own domain (domain_of)."""
    for name, p in rates.items():
        if not 0 < p < 1:
            return f"invalid probability: {name} = {p:.4f}"
    for name, p in rates.items():
        if not domain[0] < p < domain[1]:
            return f"outside the declared domain {domain}: {name} = {p:.4f}"
    return None


def protocol_points(effect_sd: float = EFFECT_SD) -> list:
    """(drift, effect_sd) of every scenario the protocol runs for one history and n_c: screening (window drifts under the
    null, power at drift 0), certification (G under the null), evaluation (power at the window drifts)."""
    pts = {(d, 0.0) for d in WINDOW_DRIFTS + G_DRIFTS} | {(d, effect_sd) for d in WINDOW_DRIFTS}
    return sorted(pts)


def window_status(design: str, history: dict, experiment: str) -> dict:
    """Is the protocol's whole window inside the domain for this history (all-or-nothing), and which stress points are?"""
    anchor = anchor_rate(design, history, experiment)
    refused = []
    for d, e in protocol_points(effect_sd_of(design)):
        why = refusal(true_rates(design, anchor, d, e), domain_of(design))
        if why:
            refused.append({"drift_sd": d, "effect_sd": e, "reason": why})
    stress = {}
    for d in STRESS_DRIFTS:
        why = refusal(true_rates(design, anchor, d, 0.0), domain_of(design))
        stress[f"{d:+g}"] = "available" if why is None else why
    return {"anchor_rate": round(anchor, 10), "window_available": not refused, "refused": refused, "stress_points": stress}


def bank_manifest(design: str, k_total: int = K_BANK) -> dict:
    hs = []
    for k in range(1, k_total + 1):
        h = draw_history(design, k)
        h["pooled_rate"] = round(realized_rate(h), 10)
        h["experiments"] = {exp: window_status(design, h, exp) for exp in EXPERIMENTS}
        hs.append(h)
    unavailable = {exp: [h["history_id"] for h in hs if not h["experiments"][exp]["window_available"]] for exp in EXPERIMENTS}
    rates = [h["pooled_rate"] for h in hs]
    domain_rule = ("every true rate of a scenario (current control, current treatment, each historical study's population rate) "
                   "strictly inside the domain; a scenario outside it is refused, never clipped")
    rare = family_of(design) == "rare"
    drift = {"sd_reference": SD_REF, "sd_reference_rule": SD_REF_RULE, "domain": list(DOMAIN), "domain_rule": domain_rule, "anchors": EXPERIMENTS}
    if rare:
        drift = {"family": "rare", "scale": "log-odds", "unit_log_odds": RARE_DRIFT_UNIT,
                 "rule": "logit(current control rate) = logit(anchor) - drift x ln 4: the window -0.5 .. +0.5 is an odds ratio of 2 .. 1/2",
                 "sd_reference": sd_ref_of(design), "sd_reference_rule": "sqrt(p0 (1 - p0)) at the population control rate: the unit of the effect and of SAM's delta",
                 "effect_rd": rare_effect_rd(p0_of(design)), "effect_rule": "50% power without borrowing at n_c 50, n_t 100, 0.975 rule, normal approximation",
                 "domain": list(RARE_DOMAIN), "domain_rule": domain_rule, "anchors": {e: anchor_text(design, e) for e in EXPERIMENTS}}
    return {
        "design": design, "label": DESIGNS[design]["label"], "K": k_total,
        "population_model": {"studies": [{"study_id": s, "n": n, "p": p} for s, n, p in DESIGNS[design]["studies"]],
                             "pooled_rate": population_rate(design), "description": RARE_POPULATION_MODEL if rare else POPULATION_MODEL},
        "generator": {"rng": BANK_RNG, "seed_rule": f"seed of history k = {BANK_SEED_BASE} + 1000 x {DESIGN_INDEX[design]} + k",
                      "draw_order": "one binomial draw per study, in study order"},
        "drift": drift,
        "summary": {"pooled_rate_min": min(rates), "pooled_rate_median": float(np.median(rates)), "pooled_rate_max": max(rates),
                    "conditional_window_unavailable": unavailable["conditional"], "repeated_window_unavailable": unavailable["repeated"],
                    "note": "a history whose window is unavailable is counted and reported, never redrawn: redrawing would change the history distribution"},
        "histories": hs, "created_by": "scripts/make_history_bank.py",
    }


def load_bank(repo_root: Path, design: str) -> dict:
    path = repo_root / BANK_DIR / design / "manifest.json"
    if not path.exists():
        raise SystemExit(f"{path} not found: run scripts/make_history_bank.py first")
    return json.loads(path.read_text())


# ---- specs ---------------------------------------------------------------------------------------------------------
def spec_seed(stage: str, design: str, k: int) -> int:
    if DESIGN_INDEX[design] < ORIGINAL_LAYOUT_DESIGNS:
        return STREAMS[stage] + 1000 * slot(design, k)
    return STREAMS_EXT[stage] + SLOT_STEP_EXT * slot(design, k)


# ---- the percentage-point drift scale (joint grids, common-rate family) ---------------------------------------------
# Steve (2026-11-29): binary drift in percentage points of the control rate, p_c = anchor - d / 100, d = the history's
# advantage in the good direction (the sign convention above). The effect stays 0.4 SD_REF = 18.33 points, so the drifts
# are 0.136, 0.273, 0.409, 0.546, 0.818 and 1.091 times it (about 1/8, 1/4, 3/8, 1/2, 3/4 and 1). The pilot's dense grid;
# the summaries read symmetric windows of it (PP_WINDOWS, in points). The rare-event family keeps its log-odds scale.
JOINT_PP_DRIFTS = (-20.0, -15.0, -10.0, -7.5, -5.0, -2.5, 0.0, 2.5, 5.0, 7.5, 10.0, 15.0, 20.0)
PP_WINDOWS = (7.5, 15.0, 20.0)
EFFECT_PP = 100 * EFFECT_SD * SD_REF


def true_rates_pp(design: str, anchor: float, drift_pp: float, effect_sd: float) -> dict:
    """true_rates on the percentage-point scale: the current control at anchor - drift_pp / 100, the treatment effect_sd
    SD_REF above it (common-rate family only)."""
    if family_of(design) != "common":
        raise ValueError(f"{design}: the percentage-point drift scale is for the common-rate family (the rare-event family drifts on the log-odds scale)")
    p_c = anchor - drift_pp / 100
    rates = {"current control": p_c, "current treatment": p_c + effect_sd * SD_REF}
    rates.update({f"historical population {sid}": p for sid, _, p in DESIGNS[design]["studies"]})
    return rates


def pp_window_status(design: str, history: dict, experiment: str, drifts=JOINT_PP_DRIFTS) -> dict:
    """The null and the effect at every percentage-point drift checked against the declared domain: the history is
    unavailable if any is refused (all-or-nothing, as window_status), and is counted, never redrawn."""
    anchor = anchor_rate(design, history, experiment)
    refused = []
    for d in drifts:
        for e in (0.0, EFFECT_SD):
            why = refusal(true_rates_pp(design, anchor, d, e), domain_of(design))
            if why:
                refused.append({"drift_pp": d, "drift_sd": d / 100 / SD_REF, "effect_sd": e, "reason": why})
    return {"anchor_rate": round(anchor, 10), "window_available": not refused, "refused": refused}


def _tag_pp(d: float) -> str:
    return f"{d:+05.1f}".replace("+", "p").replace("-", "m")


def _tag(x: float) -> str:
    return f"{x:+.4f}".replace("+", "p").replace("-", "m")


def scenario_spec(design: str, history: dict, experiment: str, n_c: int, drift: float, effect_sd: float, stage: str,
                  role: str, reps: int, configurations: list, paired_references: list | None = None) -> dict:
    if not 1 <= reps <= max_reps(design):
        raise ValueError(f"reps must lie in 1..{max_reps(design)} (the seed streams are disjoint up to that many replicates)")
    anchor = anchor_rate(design, history, experiment)
    rates = true_rates(design, anchor, drift, effect_sd)
    why = refusal(rates, domain_of(design))
    if why:
        raise ValueError(f"{history['history_id']} drift {drift:+g} effect {effect_sd:g}: {why}")
    p_c, p_t = rates["current control"], rates["current treatment"]
    sid = f"{stage}_{history['history_id']}_{experiment[:4]}_nc{n_c}_eff{effect_sd:.1f}_drift{_tag(drift)}"
    spec = {
        "scenario_id": sid, "seed": spec_seed(stage, design, history["k"]), "reps": reps, "engine_seed_offset": ENGINE_SEED_OFFSET,
        "endpoint": {"type": "binary", "name": "response"}, "history_mode": "fixed",
        "n_treatment": 2 * n_c, "n_control": n_c, "p_treatment": round(p_t, 10), "p_control": round(p_c, 10),
        "historical": [dict(s) for s in history["studies"]],
        "design": {"track": "S", "stage": stage, "role": role, "experiment": experiment, "anchor": anchor_text(design, experiment),
                   "anchor_rate": round(anchor, 10), "population_rate": population_rate(design),
                   "realized_rate": round(realized_rate(history), 10), "sd_reference": sd_ref_of(design), "hist_shift_sd": drift, "effect_sd": effect_sd,
                   "bank": {"design": design, "k": history["k"], "history_id": history["history_id"], "history_seed": history["seed"],
                            "manifest": str(BANK_DIR / design / "manifest.json")},
                   "note": "hist_shift_sd: the anchor's rate exceeds the true current-control rate by this many SD_REF "
                           "(positive = history better; negative favours the treatment); anchor per the experiment"},
        "configurations": configurations,
        "estimand": {"quantities": ["p_control", "p_treatment", "risk_difference"],
                     "treatment_prior": {"dist": "beta", "a": 1, "b": 1}, "control_vague_prior": {"dist": "beta", "a": 1, "b": 1}},
        "execution": {"n_draws": 4000, "credible_level": 0.95},
        "rule": {"threshold": 0.0, "probability": 0.975, "direction": "greater"},
    }
    if family_of(design) == "rare":
        spec["design"].update({"family": "rare", "drift_scale": "log-odds", "drift_log_odds": drift * RARE_DRIFT_UNIT, "effect_rd": effect_sd * sd_ref_of(design),
                               "note": "hist_shift_sd: logit(anchor) - logit(true current-control rate) in units of ln 4 (positive = history "
                                       "better; -0.5 .. +0.5 = odds ratio 2 .. 1/2); effect_sd: the risk difference in units of sd_reference"})
    if paired_references:
        spec["paired_references"] = list(paired_references)
    return spec


def _histories(bank: dict, k: int) -> list:
    if k > bank["K"]:
        raise SystemExit(f"{bank['design']}: the bank holds {bank['K']} histories, {k} requested")
    return bank["histories"][:k]


MAP_SETTINGS = ("tau_prior", "n_components", "mcmc", "beta_prior_sd")   # what keys a MAP fit (engines/R/14_engine_rmap.R)


def scenario_spec_pp(design: str, history: dict, experiment: str, n_c: int, drift_pp: float, effect_sd: float, stage: str,
                     role: str, reps: int, configurations: list, paired_references: list | None = None) -> dict:
    """scenario_spec on the percentage-point scale: p_c = anchor - drift_pp / 100 exactly. hist_shift_sd keeps its meaning
    (the same drift in SD_REF units); the design block adds drift_scale "pp", drift_pp and effect_pp."""
    rates = true_rates_pp(design, anchor_rate(design, history, experiment), drift_pp, effect_sd)
    why = refusal(rates, domain_of(design))
    if why:
        raise ValueError(f"{history['history_id']} drift {drift_pp:+g} points, effect {effect_sd:g}: {why}")
    spec = scenario_spec(design, history, experiment, n_c, drift_pp / 100 / SD_REF, effect_sd, stage, role, reps, configurations, paired_references)
    spec["scenario_id"] = f"{stage}_{history['history_id']}_{experiment[:4]}_nc{n_c}_eff{effect_sd:.1f}_pp{_tag_pp(drift_pp)}"
    spec["p_control"], spec["p_treatment"] = round(rates["current control"], 10), round(rates["current treatment"], 10)
    spec["design"].update({"drift_scale": "pp", "drift_pp": drift_pp, "effect_pp": round(100 * effect_sd * SD_REF, 6),
                           "note": "drift_pp: the anchor's rate exceeds the true current-control rate by this many percentage points "
                                   "(positive = history better; negative favours the treatment); hist_shift_sd: the same drift in SD_REF units"})
    return spec


def map_prefit_configs(configs: list) -> list:
    """One RMAP configuration per distinct MAP prior: the prefit cache is keyed by the history and the MAP settings (not
    the robust weight), so a grid over the tau scale needs one fit per scale and history."""
    out, seen = [], set()
    for c in configs:
        if c["method_id"] != "RMAP":
            continue
        key = json.dumps({k: c["params"].get(k) for k in MAP_SETTINGS}, sort_keys=True)
        if key not in seen:
            seen.add(key); out.append(c)
    return out


def _screening(banks: dict, k: int, experiment: str, n_controls, reps: int, configs_for, design_note: dict | None = None) -> tuple:
    specs, refused, prefit = [], [], []
    for design, bank in banks.items():
        configs = configs_for(design)
        ncs, eff = (n_control_of(design) if n_controls is None else tuple(n_controls)), effect_sd_of(design)
        if not configs or configs[0]["config_id"] != "no_borrow":
            raise SystemExit("keep no_borrow: it is the paired reference of every scenario")
        rmap = map_prefit_configs(configs)
        for h in _histories(bank, k):
            st = window_status(design, h, experiment)
            if not st["window_available"]:
                refused += [{"history": h["history_id"], "experiment": experiment, "status": "conditional window unavailable"
                             if experiment == "conditional" else "window unavailable", **r} for r in st["refused"]]
                continue
            out = []
            for n_c in ncs:
                for d in WINDOW_DRIFTS:
                    out.append(scenario_spec(design, h, experiment, n_c, d, 0.0, "screen", "window", reps, configs))
                out.append(scenario_spec(design, h, experiment, n_c, 0.0, eff, "screen", "power", reps, configs))
            if rmap:   # the MAP prior depends on the history and the MAP settings only: one fit per history and MAP prior
                pf = scenario_spec(design, h, experiment, ncs[0], 0.0, 0.0, "screen", "map_prefit", 1, rmap)
                pf["scenario_id"] = "prefit_" + pf["scenario_id"]
                out.append(pf)
            for s in out:
                s["design"].update(design_note or {})
            specs += [s for s in out if s["design"]["role"] != "map_prefit"]
            prefit += [s for s in out if s["design"]["role"] == "map_prefit"]
    return specs, refused, prefit


def screening_bundle(banks: dict, k: int, experiment: str, n_controls, reps: int, config_ids=None) -> tuple:
    """Screening specs (seed stream 'screen'): every ladder configuration, the null at the window drifts and the power
    at drift 0, for the first k histories of each design. Returns (specs, refused, prefit_specs): a history whose
    window is unavailable is skipped whole and listed in `refused`; prefit_specs holds one RMAP-only spec per history
    for engines/exec/prefit_map.R."""
    rare = sorted(d for d in banks if family_of(d) != "common")
    if rare:
        raise SystemExit(f"the one-parameter ladders are set in the common-rate family's units (SD_REF at 0.30): not for {', '.join(rare)}")
    configs = [c for c in calibration_configurations() if config_ids is None or c["config_id"] in config_ids]
    return _screening(banks, k, experiment, n_controls, reps, lambda design: configs)


def joint_screening_bundle(banks: dict, k: int, experiment: str, n_controls, reps: int, config_ids=None, config_set: str = "joint") -> tuple:
    """Screening specs of the joint grids (seed stream 'screen', the same scenarios and seeds as screening_bundle, so a
    setting both sets hold gives identical results): every joint configuration of the history's design. n_controls None
    = each design family's sizes (20, 50 common; 50, 100 rare). prefit_specs holds one spec per history with one RMAP
    configuration per tau scale. Returns (specs, refused, prefit_specs)."""
    keep = None if config_ids is None else set(config_ids)
    pool = joint_addon_configurations if config_set == "addon" else joint_configurations
    return _screening(banks, k, experiment, n_controls, reps,
                      lambda design: [c for c in pool(design) if keep is None or c["config_id"] in keep],
                      {"config_set": "joint"})


def joint_pp_screening_bundle(banks: dict, k: int, experiment: str, n_controls, reps: int, config_ids=None, methods=None,
                              drifts=JOINT_PP_DRIFTS, config_set: str = "joint") -> tuple:
    """Screening specs of the joint grids on the percentage-point scale (common-rate family; seed stream 'screen', the
    calibration bundle's seeds): the null and the effect at every drift, 26 cells per history and n_c with the 13 default
    drifts, so power is known on both sides. methods: None, or the method ids to keep (joint_methods). Every scenario also
    pairs each configuration with the own zero ends it holds (ttp_a1, commensurate_noext; simulate.R paired_references),
    so the summaries' differences against them are paired. A history with any scenario outside the domain is skipped and
    listed. config_set "addon" runs joint_addon_configurations instead, on the same scenarios and seeds (its results pair
    with the joint run's replicate by replicate). Returns (specs, refused, prefit_specs)."""
    if config_set not in ("joint", "addon"):
        raise ValueError(f"config_set must be 'joint' or 'addon', not {config_set!r}")
    keep = None if config_ids is None else set(config_ids)
    specs, refused, prefit = [], [], []
    for design, bank in banks.items():
        if family_of(design) != "common":
            raise SystemExit(f"{design}: the percentage-point drift scale is for the common-rate family (the rare-event family drifts on the log-odds scale)")
        pool = joint_addon_configurations(design) if config_set == "addon" else joint_configurations(design, methods)
        configs = [c for c in pool if keep is None or c["config_id"] in keep]
        if not configs or configs[0]["config_id"] != "no_borrow":
            raise SystemExit("keep no_borrow: it is the paired reference of every scenario")
        refs = [c["config_id"] for c in configs if c["config_id"] in JOINT_OWN_REFERENCES.values()]
        rmap = map_prefit_configs(configs)
        ncs = n_control_of(design) if n_controls is None else tuple(n_controls)
        for h in _histories(bank, k):
            st = pp_window_status(design, h, experiment, drifts)
            if not st["window_available"]:
                refused += [{"history": h["history_id"], "experiment": experiment, "status": "conditional window unavailable"
                             if experiment == "conditional" else "window unavailable", **r} for r in st["refused"]]
                continue
            out = []
            for n_c in ncs:
                for d in drifts:
                    for e, role in ((0.0, "window"), (EFFECT_SD, "power")):
                        out.append(scenario_spec_pp(design, h, experiment, n_c, d, e, "screen", role, reps, configs, refs or None))
            if rmap:
                pf = scenario_spec_pp(design, h, experiment, ncs[0], 0.0, 0.0, "screen", "map_prefit", 1, rmap)
                pf["scenario_id"] = "prefit_" + pf["scenario_id"]
                out.append(pf)
            for x in out:
                x["design"]["config_set"] = "joint"
            specs += [x for x in out if x["design"]["role"] != "map_prefit"]
            prefit += [x for x in out if x["design"]["role"] == "map_prefit"]
    return specs, refused, prefit


def certification_bundle(banks: dict, frozen: dict, experiment: str, reps_certify: int, reps_evaluate: int,
                         resolve=None, design_note: dict | None = None) -> tuple:
    """Certification (stream 'certify': the null at every point of G, plus the stress points inside the domain) and
    evaluation (stream 'evaluate': the power at the window drifts) of frozen settings. frozen maps (history_id, n_c) to
    {"configs": [config ids], "paired_references": [config ids]}; the configurations are rebuilt by id, no_borrow first
    (the default paired reference): from the ladders, or with resolve(config_id, design) (resolve_joint_config for the
    joint grids). A history whose window is unavailable in this experiment (possible when the settings were frozen in the
    other one) is skipped and recorded, as in screening. Returns (specs, refused)."""
    hist = {h["history_id"]: (design, h) for design, bank in banks.items() for h in bank["histories"]}
    specs, refused = [], []
    for (hid, n_c), fz in sorted(frozen.items()):
        design, h = hist[hid]
        st = window_status(design, h, experiment)
        if not st["window_available"]:
            refused += [{"history": hid, "n_control": n_c, "status": f"window unavailable in the {experiment} experiment", **r} for r in st["refused"]]
            continue
        ids = ["no_borrow"] + sorted(set(fz["configs"]) - {"no_borrow"})
        configs = [resolve_config(c) if resolve is None else resolve(c, design) for c in ids]
        n_before = len(specs)
        for d in G_DRIFTS:
            specs.append(scenario_spec(design, h, experiment, n_c, d, 0.0, "certify", "acceptance", reps_certify, configs))
        for d in STRESS_DRIFTS:
            why = refusal(true_rates(design, anchor_rate(design, h, experiment), d, 0.0), domain_of(design))
            if why:
                refused.append({"history": hid, "n_control": n_c, "drift_sd": d, "effect_sd": 0.0, "status": "stress point refused", "reason": why})
            else:
                specs.append(scenario_spec(design, h, experiment, n_c, d, 0.0, "certify", "stress", reps_certify, configs))
        refs = [c for c in dict.fromkeys(fz.get("paired_references", [])) if c in ids]
        for d in WINDOW_DRIFTS:
            specs.append(scenario_spec(design, h, experiment, n_c, d, effect_sd_of(design), "evaluate", "evaluation", reps_evaluate, configs, refs))
        for s in specs[n_before:]:
            s["design"].update(design_note or {})
    return specs, refused


COST_LEDGER = Path("examples") / "oc_full" / "track_s_binary_pilot" / "cost_ledger.csv"


LEDGER_PROXY = {"FULL_POOL": "PP_FIXED"}   # full pooling runs the power prior's analytic engine at a0 = 1


def engine_cost_estimate(specs: list, ledger_rows: list) -> list:
    """Fits and engine hours per method and n_c of a spec bundle, at the engine seconds per 1,000 fits the pilot measured
    (cost_ledger.csv, screening rows, every design pooled; at an n_c the ledger lacks, its nearest n_c; full pooling at the
    power prior's rate, the same engine). Engine time only: R start-up, data generation and the MAP prefit are not in it.
    A method the ledger lacks gets no estimate."""
    led: dict = {}
    for r in ledger_rows:
        if r["stage"] == "screen":
            e = led.setdefault((r["method"], int(float(r["n_control"]))), [0.0, 0.0])
            e[0] += float(r["engine_seconds"]); e[1] += float(r["fits"])
    fits: dict = {}
    for s in specs:
        for c in s["configurations"]:
            key = (c["method_id"], int(s["n_control"]))
            f = fits.setdefault(key, {"fits": 0, "configs": set(), "specs": 0})
            f["fits"] += int(s["reps"]); f["configs"].add(c["config_id"])
        for m in {c["method_id"] for c in s["configurations"]}:
            fits[(m, int(s["n_control"]))]["specs"] += 1
    out = []
    for (m, n_c), f in sorted(fits.items()):
        lm = LEDGER_PROXY.get(m, m) if not any(mm == m for mm, _ in led) else m
        have = sorted(n for mm, n in led if mm == lm)
        src = min(have, key=lambda n: (abs(n - n_c), n)) if have else None
        rate = 1000 * led[(lm, src)][0] / led[(lm, src)][1] if src is not None else None
        out.append({"method": m, "n_control": n_c, "configurations": len(f["configs"]), "specs": f["specs"], "fits": f["fits"],
                    "seconds_per_1000_fits": round(rate, 2) if rate is not None else None, "ledger_method": lm, "ledger_n_control": src,
                    "engine_hours": round(f["fits"] * rate / 1000 / 3600, 2) if rate is not None else None})
    return out


def write_bundle(out: Path, specs: list, name: str = "specs.jsonl") -> None:
    """One spec per line (rockfish/oc_bundle.slurm reads line k) and index.txt in the same order."""
    out.mkdir(parents=True, exist_ok=True)
    ids = [s["scenario_id"] for s in specs]
    if len(set(ids)) != len(ids):
        raise SystemExit("duplicate scenario ids in the bundle")
    (out / name).write_text("".join(json.dumps(s, separators=(",", ":")) + "\n" for s in specs))
    if name == "specs.jsonl":
        (out / "index.txt").write_text("\n".join(ids) + "\n")
