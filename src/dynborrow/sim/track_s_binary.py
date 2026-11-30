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
  - three disjoint seed streams (screening, certification, evaluation), data and engine seeds separate.
Pure Python, no R: the specs are run by engines/exec/simulate.R (engines/R/80_simulate.R)."""
from __future__ import annotations

import json
import math
from pathlib import Path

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
}
DESIGN_INDEX = {name: i for i, name in enumerate(DESIGNS)}
CALIBRATION_DESIGNS = ("homog3", "hetero3", "single1")      # the one-parameter ladders' default designs (the pilot's)
JOINT_DESIGNS = ("homog3", "hetero3", "single1", "homog5", "hetero5")   # the joint grids' default designs
POPULATION_MODEL = ("each study's count x_j ~ Binomial(n_j, p_j) independently, with the study rates p_j fixed by the design "
                    "(no random study effect); the population pooled control rate is sum n_j p_j / sum n_j = 0.30 in every design")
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
RMAP_TAU = {"dist": "HalfNormal", "scale": 0.5}                                                         # the engine's default, written out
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
    out = [_cfg("no_borrow", "NO_BORROW", {})]
    out += [_cfg(f"nb_p{t:g}", "NO_BORROW", {}, t) for t in R2_THRESHOLDS if t != 0.975]
    out += [_cfg(f"pp_a0_{a:g}", "PP_FIXED", {"a0": a}) for a in (0.5, 0.3, 0.2, 0.1, 0.05, 0.02, 0.01, 0.005, 0.002, 0)]
    out += [_cfg(f"rmap_w{w:g}", "RMAP", {"robust_weight": w, "tau_prior": dict(RMAP_TAU)}) for w in (0.05, 0.1, 0.2, 0.3, 0.5, 0.7, 0.9, 1)]
    out += [_cfg(f"sam_d{d:g}sd", "SAM", {"delta": round(d * SD_REF, 6), "informative_prior": "pooled_beta"})
            for d in (0.5, 0.35, 0.25, 0.2, 0.15, 0.1, 0.05)]
    out += [_cfg(f"sam_d{d:g}sd_q{q:g}", "SAM", {"delta": round(d * SD_REF, 6), "informative_prior": "pooled_beta", "prior_odds": q})
            for d in (0.5, 0.35, 0.2, 0.1) for q in (0.3, 0.1, 0.03, 0.01)]
    out += [_cfg(f"ttp_a{a:g}", "TEST_THEN_POOL", {"alpha_test": a, "test": "chisq"}) for a in (0.05, 0.1, 0.2, 0.3, 0.5, 0.7, 0.8, 0.9, 0.95, 1)]
    out += [_cfg(f"discount_scale{s:g}", "DISCOUNT_PRIOR", {"discount_function": "weibull", "alpha_max": 1, "weibull_scale": s})
            for s in (0.135, 0.2, 0.3, 0.5, 0.7, 1.0, 1.5, 2.0, 3.0, 5.0)]
    out.append(_cfg("discount_amax0", "DISCOUNT_PRIOR", {"discount_function": "weibull", "alpha_max": 0}))
    out += [_cfg(f"npp_b{b:g}", "NPP", {"a0_prior": {"dist": "beta", "a": 1, "b": b}}) for b in (1, 2, 5, 10, 30, 100, 300, 1000)]
    out += [_cfg(f"commensurate_T{t:g}", "COMMENSURATE", {"tau_prior": {"dist": "gamma", "shape": 1, "rate": round(1 / (t * v), 10)},
                                                          "mcmc": dict(COMMENSURATE_MCMC)}) for t in (100, 30, 10, 3, 1, 0.3)]
    # no borrowing in the commensurate analysis: the external likelihood dropped, tau fixed at 1, so the current control
    # log-odds has the proper prior N(0, 10^2 + 1) of the model's own baseline prior (COMMENSURATE 1.2)
    out.append(_cfg("commensurate_noext", "COMMENSURATE", {"drop_external": True, "tau_fixed": 1, "mcmc": dict(COMMENSURATE_MCMC)}))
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
    return _cfg(f"nb_s{t:g}", "NO_BORROW", {}, t)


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
    rate is higher, as the treatment's benefit is a higher rate; negative drift favours the treatment)."""
    p_c = anchor - drift * SD_REF
    rates = {"current control": p_c, "current treatment": p_c + effect_sd * SD_REF}
    rates.update({f"historical population {sid}": p for sid, _, p in DESIGNS[design]["studies"]})
    return rates


def refusal(rates: dict) -> str | None:
    """None if every rate lies inside the declared domain; otherwise why the scenario is refused: an invalid probability
    (outside (0, 1)) or a valid one outside the declared domain (a design restriction, stated as such)."""
    for name, p in rates.items():
        if not 0 < p < 1:
            return f"invalid probability: {name} = {p:.4f}"
    for name, p in rates.items():
        if not DOMAIN[0] < p < DOMAIN[1]:
            return f"outside the declared domain {DOMAIN}: {name} = {p:.4f}"
    return None


def protocol_points() -> list:
    """(drift, effect_sd, role) of every scenario the protocol runs for one history and n_c: screening (window drifts
    under the null, power at drift 0), certification (G under the null), evaluation (power at the window drifts)."""
    pts = {(d, 0.0) for d in WINDOW_DRIFTS + G_DRIFTS} | {(d, EFFECT_SD) for d in WINDOW_DRIFTS}
    return sorted(pts)


def window_status(design: str, history: dict, experiment: str) -> dict:
    """Is the protocol's whole window inside the domain for this history (all-or-nothing), and which stress points are?"""
    anchor = anchor_rate(design, history, experiment)
    refused = []
    for d, e in protocol_points():
        why = refusal(true_rates(design, anchor, d, e))
        if why:
            refused.append({"drift_sd": d, "effect_sd": e, "reason": why})
    stress = {}
    for d in STRESS_DRIFTS:
        why = refusal(true_rates(design, anchor, d, 0.0))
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
    return {
        "design": design, "label": DESIGNS[design]["label"], "K": k_total,
        "population_model": {"studies": [{"study_id": s, "n": n, "p": p} for s, n, p in DESIGNS[design]["studies"]],
                             "pooled_rate": population_rate(design), "description": POPULATION_MODEL},
        "generator": {"rng": BANK_RNG, "seed_rule": f"seed of history k = {BANK_SEED_BASE} + 1000 x {DESIGN_INDEX[design]} + k",
                      "draw_order": "one binomial draw per study, in study order"},
        "drift": {"sd_reference": SD_REF, "sd_reference_rule": SD_REF_RULE, "domain": list(DOMAIN),
                  "domain_rule": "every true rate of a scenario (current control, current treatment, each historical study's population rate) strictly inside the domain; a scenario outside it is refused, never clipped",
                  "anchors": EXPERIMENTS},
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


def _tag(x: float) -> str:
    return f"{x:+.4f}".replace("+", "p").replace("-", "m")


def scenario_spec(design: str, history: dict, experiment: str, n_c: int, drift: float, effect_sd: float, stage: str,
                  role: str, reps: int, configurations: list, paired_references: list | None = None) -> dict:
    if not 1 <= reps <= max_reps(design):
        raise ValueError(f"reps must lie in 1..{max_reps(design)} (the seed streams are disjoint up to that many replicates)")
    anchor = anchor_rate(design, history, experiment)
    rates = true_rates(design, anchor, drift, effect_sd)
    why = refusal(rates)
    if why:
        raise ValueError(f"{history['history_id']} drift {drift:+g} effect {effect_sd:g}: {why}")
    p_c, p_t = rates["current control"], rates["current treatment"]
    sid = f"{stage}_{history['history_id']}_{experiment[:4]}_nc{n_c}_eff{effect_sd:.1f}_drift{_tag(drift)}"
    spec = {
        "scenario_id": sid, "seed": spec_seed(stage, design, history["k"]), "reps": reps, "engine_seed_offset": ENGINE_SEED_OFFSET,
        "endpoint": {"type": "binary", "name": "response"}, "history_mode": "fixed",
        "n_treatment": 2 * n_c, "n_control": n_c, "p_treatment": round(p_t, 10), "p_control": round(p_c, 10),
        "historical": [dict(s) for s in history["studies"]],
        "design": {"track": "S", "stage": stage, "role": role, "experiment": experiment, "anchor": EXPERIMENTS[experiment],
                   "anchor_rate": round(anchor, 10), "population_rate": population_rate(design),
                   "realized_rate": round(realized_rate(history), 10), "sd_reference": SD_REF, "hist_shift_sd": drift, "effect_sd": effect_sd,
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
    if paired_references:
        spec["paired_references"] = list(paired_references)
    return spec


def _histories(bank: dict, k: int) -> list:
    if k > bank["K"]:
        raise SystemExit(f"{bank['design']}: the bank holds {bank['K']} histories, {k} requested")
    return bank["histories"][:k]


def screening_bundle(banks: dict, k: int, experiment: str, n_controls, reps: int, config_ids=None) -> tuple:
    """Screening specs (seed stream 'screen'): every ladder configuration, the null at the window drifts and the power
    at drift 0, for the first k histories of each design. Returns (specs, refused, prefit_specs): a history whose
    window is unavailable is skipped whole and listed in `refused`; prefit_specs holds one RMAP-only spec per history
    for engines/exec/prefit_map.R."""
    configs = [c for c in calibration_configurations() if config_ids is None or c["config_id"] in config_ids]
    if configs[0]["config_id"] != "no_borrow":
        raise SystemExit("keep no_borrow: it is the paired reference of every scenario")
    rmap = [c for c in configs if c["method_id"] == "RMAP"][:1]
    specs, refused, prefit = [], [], []
    for design, bank in banks.items():
        for h in _histories(bank, k):
            st = window_status(design, h, experiment)
            if not st["window_available"]:
                refused += [{"history": h["history_id"], "experiment": experiment, "status": "conditional window unavailable"
                             if experiment == "conditional" else "window unavailable", **r} for r in st["refused"]]
                continue
            for n_c in n_controls:
                for d in WINDOW_DRIFTS:
                    specs.append(scenario_spec(design, h, experiment, n_c, d, 0.0, "screen", "window", reps, configs))
                specs.append(scenario_spec(design, h, experiment, n_c, 0.0, EFFECT_SD, "screen", "power", reps, configs))
            if rmap:   # the MAP prior depends on the history and the MAP settings only: one fit per history
                pf = scenario_spec(design, h, experiment, n_controls[0], 0.0, 0.0, "screen", "map_prefit", 1, rmap)
                pf["scenario_id"] = "prefit_" + pf["scenario_id"]
                prefit.append(pf)
    return specs, refused, prefit


def certification_bundle(banks: dict, frozen: dict, experiment: str, reps_certify: int, reps_evaluate: int) -> tuple:
    """Certification (stream 'certify': the null at every point of G, plus the stress points inside the domain) and
    evaluation (stream 'evaluate': the power at the window drifts) of frozen settings. frozen maps (history_id, n_c) to
    {"configs": [config ids], "paired_references": [config ids]}; the configurations are rebuilt from the ladders by id,
    no_borrow first (the default paired reference). A history whose window is unavailable in this experiment (possible
    when the settings were frozen in the other one) is skipped and recorded, as in screening. Returns (specs, refused)."""
    hist = {h["history_id"]: (design, h) for design, bank in banks.items() for h in bank["histories"]}
    specs, refused = [], []
    for (hid, n_c), fz in sorted(frozen.items()):
        design, h = hist[hid]
        st = window_status(design, h, experiment)
        if not st["window_available"]:
            refused += [{"history": hid, "n_control": n_c, "status": f"window unavailable in the {experiment} experiment", **r} for r in st["refused"]]
            continue
        ids = ["no_borrow"] + sorted(set(fz["configs"]) - {"no_borrow"})
        configs = [resolve_config(c) for c in ids]
        for d in G_DRIFTS:
            specs.append(scenario_spec(design, h, experiment, n_c, d, 0.0, "certify", "acceptance", reps_certify, configs))
        for d in STRESS_DRIFTS:
            why = refusal(true_rates(design, anchor_rate(design, h, experiment), d, 0.0))
            if why:
                refused.append({"history": hid, "n_control": n_c, "drift_sd": d, "effect_sd": 0.0, "status": "stress point refused", "reason": why})
            else:
                specs.append(scenario_spec(design, h, experiment, n_c, d, 0.0, "certify", "stress", reps_certify, configs))
        refs = [c for c in dict.fromkeys(fz.get("paired_references", [])) if c in ids]
        for d in WINDOW_DRIFTS:
            specs.append(scenario_spec(design, h, experiment, n_c, d, EFFECT_SD, "evaluate", "evaluation", reps_evaluate, configs, refs))
    return specs, refused


def write_bundle(out: Path, specs: list, name: str = "specs.jsonl") -> None:
    """One spec per line (rockfish/oc_bundle.slurm reads line k) and index.txt in the same order."""
    out.mkdir(parents=True, exist_ok=True)
    ids = [s["scenario_id"] for s in specs]
    if len(set(ids)) != len(ids):
        raise SystemExit("duplicate scenario ids in the bundle")
    (out / name).write_text("".join(json.dumps(s, separators=(",", ":")) + "\n" for s in specs))
    if name == "specs.jsonl":
        (out / "index.txt").write_text("\n".join(ids) + "\n")
