"""Covariate-aware methods (PSCL, PS_SAM) compared at a matched type I error, with a fixed history, on participant-level
data (binary and continuous). Results: examples/oc_full/covariate_calib_v1/ (FINDINGS.md has the design and the
findings); the summary-level methods are calibrated separately (docs/design/OC_CONTINUOUS.md section 9, Steve 2026-10-27:
covariate methods are compared only with each other).

Criterion (Steve: "漂移±0.5内≤5%", the same as for the summary-level methods): for each history and method, among the
method's hyperparameter settings, those whose largest type I error over the drifts -0.5, -0.375, ..., +0.5 SD is at most
0.05; of these, the one with the highest power at drift 0 (effect 0.4 SD). The decision threshold stays 0.975 for every
method (PSCL, frequentist: the same rule in Wald form); only the hyperparameters move. scripts/calibrate_oc.py does the
selection.

Design (FINDINGS.md has the reasons):
- Fixed history: one realised sample of 300 external controls per endpoint and history ("balanced": same covariate
  distribution as the current trial; "imbalanced": covariates shifted 0.5 SD), drawn once by dynborrow.sim.participants
  with a fixed seed; every replicate draws only the current trial (100 treated, 50 controls).
- Drift anchor = what the history shows: the outcome model's intercept refitted on the history with the true slopes
  (continuous: mean of y - beta'x; binary: the maximum-likelihood intercept with beta'x as offset), evaluated over the
  current trial's covariate distribution. Drift s: the history is better than the true current-control mean / rate by s
  SDs of the current-control outcome (continuous: the marginal SD 7.11; binary: sqrt(p(1 - p)) at the anchor), so the
  current-trial intercept is moved, not the history.
- Ladders: PS_SAM delta in {0.05, ..., 0.5} SDs x trim {[0.1, 0.9], [0.01, 0.99]} (continuous also x vague component
  {the plan's N(0, (100 sigma)^2), a unit-information N(raw history mean, history sd^2), i.e. a fallback centred on the
  unadjusted history, so that procedure is not plain no borrowing when the weight vanishes}); PSCL total_borrow A in
  {0, ..., 100} (allocation distance, 5 strata: the register defaults).
- Prior odds (Steve, 2026-10-29, after the first comparison; as opened for SAM on 2026-10-28): PS_SAM delta in {0.1, 0.2,
  0.35, 0.5} SDs x prior odds {0.3, 0.1, 0.03, 0.01} (SAMprior's PPR weight 1 / (1 + R / odds)) x the same trims and vague
  components. calibration.csv chooses over every setting; calibration_without_odds.csv repeats the 2026-10-28 choice
  (likelihood-ratio weight only); calibration_ps_sam_odds_default.csv keeps the default trim and vague component and moves
  delta and the odds, the analogue of the summary-level SAM ladder. PSCL also gets A in {3, 4, 6, 7, 8, 9} (tasks
  160-199, run after the others).
- Every replicate counts: a replicate without a decision (a failed fit, or PSCL with no standard error, which happens when
  a stratum holds a single treated patient: 1 of 2,000 continuous replicates) counts as "not rejected", as a trial that
  cannot compute its test cannot claim success. Rates over the decided replicates only are kept as *_fitted.
- Validation (design review round 1): the settings chosen are rerun on fresh current-trial data (replicate seeds +
  500,000; the engines' posterior-draw seed is still the replicate number), with every replicate's decision saved, so
  that the reported power is not the one used to choose and the PSCL - PS_SAM difference has a paired MC SE.

    .venv/bin/python scripts/calibrate_oc_covariate.py tasks                     # list the array tasks
    .venv/bin/python scripts/calibrate_oc_covariate.py run <index> <out_dir> [reps=2000]
    .venv/bin/python scripts/calibrate_oc_covariate.py collect <out_dir> [reps=2000]   # oc_summary.csv + calibration*.csv
    .venv/bin/python scripts/calibrate_oc_covariate.py validate-tasks              # after collect: the 40 validation tasks
    .venv/bin/python scripts/calibrate_oc_covariate.py validate <index> <out_dir> [reps=2000]
    .venv/bin/python scripts/calibrate_oc_covariate.py collect-validation <out_dir> [reps=2000]   # validation.csv
Rockfish: sbatch --array=0-199 --export=ALL,SCRIPT=scripts/calibrate_oc_covariate.py,OUT_DIR=<dir>,REPS=2000 rockfish/oc_ps_sam.slurm
          sbatch --array=0-39 --export=ALL,SCRIPT=scripts/calibrate_oc_covariate.py,MODE=validate,OUT_DIR=<dir2>,REPS=2000 rockfish/oc_ps_sam.slurm
"""
import importlib.util
import json
import re
import math
import subprocess
import sys
import tempfile
from dataclasses import asdict, replace
from functools import lru_cache
from pathlib import Path

import numpy as np
import pandas as pd

from dynborrow import ENGINES_DIR, REPO_ROOT
from dynborrow.sim.participants import (COVARIATES, CONTINUOUS_PSCL_SCENARIOS, PSCL_SCENARIOS, expit, marginal_mean,
                                        marginal_rate, simulate_participants)

GRID = "covariate_calib_v1"
DEST = REPO_ROOT / "examples" / "oc_full" / GRID
DRIFTS = (-0.5, -0.375, -0.25, -0.125, 0.0, 0.125, 0.25, 0.375, 0.5)
EFFECT_SD = 0.4
N_CONTROL = 50
HISTORIES = {"binary": {"balanced": PSCL_SCENARIOS["balanced"], "imbalanced": PSCL_SCENARIOS["imbalanced"]},
             "continuous": {"balanced": CONTINUOUS_PSCL_SCENARIOS["continuous_balanced"], "imbalanced": CONTINUOUS_PSCL_SCENARIOS["continuous_imbalanced"]}}
HISTORY_SEED = {"binary": 4101, "continuous": 4201}      # + index of the history
REP_SEED0 = {"binary": 61_000_000, "continuous": 62_000_000}   # replicate r: seed0 + r, shared by drifts, effects, histories
VALIDATION_SEED_OFFSET = 500_000                                 # validation replicates: seed0 + 500,000 + r (fresh data)
PS_SAM_DELTA_SD = (0.05, 0.1, 0.15, 0.2, 0.25, 0.35, 0.5)
# PS_SAM 1.2 changed the binary prior and the continuous default vague component; result files without this version
# (the committed runs, 1.0 / 1.1) are not collected together with new ones
PS_SAM_VERSION = "1.2"
TRIMS = {"t10": [0.1, 0.9], "t01": [0.01, 0.99]}
PSCL_A = (0, 2, 5, 10, 15, 20, 30, 40, 50, 75, 100)
# PS_SAM's prior odds (Steve, 2026-10-29, as for SAM): the PPR weight 1 / (1 + R / odds); the same delta x odds grid as the
# summary-level SAM ladder (docs/design/OC_CONTINUOUS.md section 9), crossed with the trims (and vague components)
ODDS = (0.3, 0.1, 0.03, 0.01)
ODDS_DELTA_SD = (0.1, 0.2, 0.35, 0.5)
FAMILIES = ("ps_sam", "pscl", "ps_sam_odds_t10", "ps_sam_odds_t01")   # the odds ladder split by trim: one task stays under an hour
# PSCL between A = 2, 5 and 10 (design review of the odds rerun: the coarse step from 5 to 10 could hide a better
# qualifying setting); its tasks come after the others so that the earlier task numbers do not move
PSCL_A_FINE = (3, 4, 6, 7, 8, 9)
LATE_FAMILIES = ("pscl_fine",)
ALL_FAMILIES = FAMILIES + LATE_FAMILIES
EXEC = {"n_draws": 20000, "credible_level": 0.95}
RULE = {"threshold": 0, "probability": 0.975}


@lru_cache(maxsize=None)
def _run_oc():
    spec = importlib.util.spec_from_file_location("_run_oc_ps_sam", Path(__file__).with_name("run_oc_ps_sam.py"))
    mod = importlib.util.module_from_spec(spec); spec.loader.exec_module(mod)
    return mod


def _root(f, lo=-15.0, hi=15.0) -> float:
    """Root of an increasing function by bisection (to 1e-12)."""
    flo = f(lo)
    if not (flo < 0 < f(hi)):
        raise ValueError(f"target not attainable in [{lo}, {hi}]")
    for _ in range(200):
        mid = 0.5 * (lo + hi); fm = f(mid)
        if (fm > 0) == (flo > 0):
            lo, flo = mid, fm
        else:
            hi = mid
        if hi - lo < 1e-12:
            break
    return 0.5 * (lo + hi)


@lru_cache(maxsize=None)
def history(endpoint: str, name: str) -> dict:
    """The fixed history (300 external controls) and the drift anchor it implies."""
    base = HISTORIES[endpoint][name]
    j = list(HISTORIES[endpoint]).index(name)
    rows = simulate_participants(base, HISTORY_SEED[endpoint] + j)
    rows = rows[rows.source == "historical"].reset_index(drop=True)
    lin = rows[COVARIATES].to_numpy() @ np.asarray(base.beta); y = rows.outcome.to_numpy(dtype=float)
    if endpoint == "continuous":
        c = float(np.mean(y - lin))                                         # realised intercept, true slopes
        anchor = marginal_mean(base.current, c, base.beta); sd = _run_oc().marginal_sd(base)
    else:
        c = _root(lambda c: float(np.sum(expit(c + lin) - y)))            # ML intercept with beta'x as offset
        anchor = marginal_rate(base.current, c, base.beta); sd = math.sqrt(anchor * (1 - anchor))
    return {"rows": rows, "base": base, "intercept": c, "anchor": anchor, "sd": sd,
            "mean": float(y.mean()), "sd_observed": float(y.std(ddof=1)), "n": len(rows)}


def scenario(endpoint: str, name: str, drift: float, effect_sd: float) -> dict:
    """Current-trial scenario at drift s (history better by s SDs) and effect (in SDs); truth on the current trial."""
    h = history(endpoint, name); base = h["base"]
    target_c = h["anchor"] - drift * h["sd"]
    if endpoint == "continuous":
        b0 = h["intercept"] - drift * h["sd"]; gamma = effect_sd * h["sd"]
        truth_c = marginal_mean(base.current, b0, base.beta); truth_t = marginal_mean(base.current, b0, base.beta, offset=gamma)
    else:
        b0 = _root(lambda c: marginal_rate(base.current, c, base.beta) - target_c)
        target_t = target_c + effect_sd * h["sd"]
        gamma = 0.0 if effect_sd == 0 else _root(lambda g: marginal_rate(base.current, b0, base.beta, offset=g) - target_t)
        truth_c = marginal_rate(base.current, b0, base.beta); truth_t = marginal_rate(base.current, b0, base.beta, offset=gamma)
    return {"scenario_obj": replace(base, b0=b0, gamma=gamma), "true_control": truth_c, "true_effect": truth_t - truth_c}


def configurations(endpoint: str, name: str, family: str) -> list[dict]:
    h = history(endpoint, name)
    cfgs = [{"config_id": "no_borrow", "method_id": "NO_BORROW", "params": {"engine": "analytic"}}]
    if family in ("pscl", "pscl_fine"):
        return cfgs + [{"config_id": f"pscl_A{a}", "method_id": "PSCL", "params": {"total_borrow": a}} for a in (PSCL_A if family == "pscl" else PSCL_A_FINE)]
    # continuous "": the plan's vague component, pinned since PS_SAM 1.2 made SAMprior's unit-information prior the default
    vague = {"": None} if endpoint == "binary" else {"": plan_vague(h), "_ui": {"mean": round(h["mean"], 6), "sd": round(h["sd_observed"], 6)}}
    if family.startswith("ps_sam_odds_"):
        tname = family.rsplit("_", 1)[1]
        for k in ODDS_DELTA_SD:
            for vname, nf in vague.items():
                for o in ODDS:
                    p = {"delta": round(k * h["sd"], 8), "trim": TRIMS[tname], "prior_odds": o}
                    if nf:
                        p["nf_prior"] = nf
                    cfgs.append({"config_id": f"ps_sam_d{k:g}sd_{tname}{vname}_o{o:g}", "method_id": "PS_SAM", "params": p})
        return cfgs
    cfgs.append({"config_id": "full_pool", "method_id": "FULL_POOL", "params": {"engine": "analytic"}})
    for k in PS_SAM_DELTA_SD:
        for tname, trim in TRIMS.items():
            for vname, nf in vague.items():
                p = {"delta": round(k * h["sd"], 8), "trim": trim}
                if nf:
                    p["nf_prior"] = nf
                cfgs.append({"config_id": f"ps_sam_d{k:g}sd_{tname}{vname}", "method_id": "PS_SAM", "params": p})
    return cfgs


def tasks() -> list[dict]:
    out = []
    for families in (FAMILIES, LATE_FAMILIES):
        for endpoint in HISTORIES:
            for name in HISTORIES[endpoint]:
                for drift, eff in [(d, 0.0) for d in DRIFTS] + [(0.0, EFFECT_SD)]:
                    for family in families:
                        out.append({"endpoint": endpoint, "history": name, "drift": drift, "effect_sd": eff, "family": family,
                                    "task_id": f"{endpoint}_{name}_s{drift:+g}_e{eff:g}_{family}"})
    return out


def plan_vague(h: dict) -> dict:
    """The continuous plan's vague component N(0, (100 sd)^2) as a PS_SAM nf_prior (the default before PS_SAM 1.2)."""
    return {"mean": 0, "sd": float(f"{100 * h['sd']:.6g}")}


def _estimand(endpoint: str, h: dict) -> dict:
    if endpoint == "continuous":
        flat = {"dist": "normal", "mean": 0, "sd": float(f"{100 * h['sd']:.6g}")}
        return {"quantities": ["mean_control", "mean_treatment", "mean_difference"], "treatment_prior": dict(flat), "control_vague_prior": dict(flat)}
    return {"quantities": ["p_control", "p_treatment", "risk_difference"], "treatment_prior": {"dist": "beta", "a": 1, "b": 1},
            "control_vague_prior": {"dist": "beta", "a": 1, "b": 1}}


def spec_for(t: dict, reps: int) -> dict:
    h = history(t["endpoint"], t["history"]); sc = scenario(t["endpoint"], t["history"], t["drift"], t["effect_sd"])
    cfgs = t["configurations"] if "configurations" in t else configurations(t["endpoint"], t["history"], t["family"])
    return {"cell_id": t["task_id"], "grid": GRID, "endpoint": t["endpoint"], "history": t["history"], "drift_sd": t["drift"],
            "effect_sd": t["effect_sd"], "family": t["family"], "seed": REP_SEED0[t["endpoint"]] + t.get("seed_offset", 0), "reps": reps,
            "history_seed": HISTORY_SEED[t["endpoint"]] + list(HISTORIES[t["endpoint"]]).index(t["history"]),
            "history_summary": {"n": h["n"], "mean": h["mean"], "sd": h["sd_observed"], "intercept": h["intercept"], "anchor": h["anchor"], "sd_unit": h["sd"]},
            "scenario_parameters": asdict(sc["scenario_obj"]),
            "truth": {"true_effect": sc["true_effect"], "true_control": sc["true_control"], "sigma": h["sd"] if t["endpoint"] == "continuous" else None},
            "configurations": cfgs, "estimand": _estimand(t["endpoint"], h), "execution": dict(EXEC), "rule": dict(RULE),
            "ps_sam_version": PS_SAM_VERSION}


def _run(t: dict, out_dir: Path, reps: int, reps_out: bool = False) -> int:
    spec = dict(spec_for(t, reps), code_commit=_run_oc().code_commit())
    out_dir = out_dir.resolve(); out_dir.mkdir(parents=True, exist_ok=True)   # R runs with cwd = engines/
    sc = scenario(t["endpoint"], t["history"], t["drift"], t["effect_sd"])["scenario_obj"]
    with tempfile.TemporaryDirectory(prefix="oc_cov_calib_") as tmp:
        tmp = Path(tmp)
        cur = pd.concat([simulate_participants(sc, spec["seed"] + r).query("source == 'current'").assign(rep=r)
                         for r in range(1, reps + 1)], ignore_index=True)
        cur.to_csv(tmp / "reps.csv", index=False)
        history(t["endpoint"], t["history"])["rows"].to_csv(tmp / "history.csv", index=False)
        (tmp / "spec.json").write_text(json.dumps(spec, indent=1))
        print(f"== {t['task_id']}: {reps} replicates of the current trial + {history(t['endpoint'], t['history'])['n']} fixed external controls", flush=True)
        extra = ["--reps-out", str(out_dir / f"{t['task_id']}.reps.csv.gz")] if reps_out else []
        p = subprocess.run(["Rscript", str(ENGINES_DIR / "exec" / "simulate_participant_level.R"), "--spec", str(tmp / "spec.json"),
                            "--reps", str(tmp / "reps.csv"), "--history", str(tmp / "history.csv"),
                            "--out", str(out_dir / f"{t['task_id']}.oc.json"), *extra], cwd=str(ENGINES_DIR), check=False)
    return p.returncode


def run_task(index: int, out_dir: Path, reps: int, reps_out: bool = False) -> int:
    return _run(tasks()[index], out_dir, reps, reps_out)


def check_result(t: dict, oc: dict, reps: int) -> None:
    """A stale or foreign result file must not be collected: its design has to be the one this script writes now."""
    same = _run_oc().same; cell = oc["cell"]; want = spec_for(t, reps)
    for key in ("seed", "reps", "history_seed", "history_summary", "scenario_parameters", "truth", "estimand", "execution", "rule", "drift_sd", "effect_sd", "ps_sam_version"):
        if not same(cell.get(key), json.loads(json.dumps(want[key]))):
            raise ValueError(f"{key} differs from the current design")
    if not same([[r["config_id"], r["method_id"], r.get("params") or {}] for r in oc["results"]],
                [[x["config_id"], x["method_id"], x["params"]] for x in want["configurations"]]):
        raise ValueError("configurations differ from the current design")
    if oc.get("reps") != reps or any(r["reps"] != reps or r["fitted"] + r["failed"] != reps for r in oc["results"]):
        raise ValueError("replicate counts differ from the current design")


# Results recorded as "<commit>+dirty" that are accepted, each with the reason. bc7ff4c+dirty (2026-10-29): 129 tasks of
# the prior-odds grid started while src/dynborrow/register/methods.yaml and two test files had uncommitted edits (committed
# next, in b67157a); none of these files is read by the simulation, whose code (engines/, the drivers, the generator) was
# bc7ff4c's. Checked: every setting also in the 2026-10-28 grid reproduces its committed numbers exactly (64 of the 129
# tasks are in those families; the other 65 ran the odds ladder, with no earlier counterpart). Accepted for this incident only.
ACCEPTED_DIRTY = {"bc7ff4c+dirty": "bc7ff4c"}


def check_commits(commits: set) -> None:
    """Collected results must come from one committed revision (a dirty tree or a mix of revisions could mix designs)."""
    commits = {ACCEPTED_DIRTY.get(c, c) for c in commits}
    if len(commits) != 1 or any(not re.fullmatch(r"[0-9a-f]{7,40}", str(c)) for c in commits):   # no "+dirty", no "unknown"
        raise SystemExit(f"results must come from one committed revision, got {sorted(map(str, commits))}")


def check_anchor_pair(a: dict, b: dict) -> None:
    """NO_BORROW runs in both families of a scenario on the same data and seeds: the two copies must agree."""
    for k in ("rejection_rate", "bias", "coverage", "fitted"):
        if not _run_oc().same(a.get(k), b.get(k)):
            raise ValueError(f"no_borrow differs between the two families ({k})")


def decisions(r: dict) -> int:
    """Replicates with a decision: the fitted ones, less any where the rule could not be evaluated (80_simulate.R metric_n)."""
    return int((r.get("metric_n") or {}).get("rejection", r["fitted"]))


SUMMARY_FIELDS = ["rejection_rate", "rejection_mc_se", "rejection_diff_vs_reference", "rejection_diff_mc_se", "bias", "bias_mc_se",
                  "bias_control", "rmse", "coverage", "coverage_mc_se", "mean_interval_width", "mean_weight", "mean_posterior_informative_weight",
                  "mean_kish_ess", "mean_trimmed_frac", "mean_max_abs_smd_after", "mean_borrowed_fraction", "mean_effect_sd"]


def summary_row(t: dict, oc: dict, r: dict) -> dict:
    row = {"endpoint": t["endpoint"], "history": f"{t['endpoint']}_{t['history']}", "n_control": N_CONTROL,
           "current_sd": "sampled", "hist_shift_sd": t["drift"], "effect_sd": t["effect_sd"], "family": t["family"],
           "config": r["config_id"], "method": r["method_id"], "params": json.dumps(r.get("params") or {}, sort_keys=True),
           "true_effect": oc["cell"]["truth"]["true_effect"], "true_control": oc["cell"]["truth"]["true_control"],
           "reps": r["reps"], "fitted": r["fitted"], "failed": r["failed"], "decisions": decisions(r),
           "rejection_rule": r.get("rejection_rule", ""),
           **{("rejection_rate_mc_se" if k == "rejection_mc_se" else k): r.get(k) for k in SUMMARY_FIELDS},
           "first_error": r.get("first_error") or "", "seconds": r.get("seconds"), "code_commit": oc["cell"].get("code_commit", "")}
    # every replicate counts; one without a decision is "not rejected" (rate over the decided ones kept as *_fitted)
    row["rejection_rate_fitted"] = row["rejection_rate"]; row["no_decision"] = row["reps"] - row["decisions"]
    if row["rejection_rate"] is not None and row["no_decision"]:
        p = row["rejection_rate"] * row["decisions"] / row["reps"]
        row["rejection_rate"] = p; row["rejection_rate_mc_se"] = math.sqrt(p * (1 - p) / row["reps"])
    return row


def _round(tab: pd.DataFrame) -> pd.DataFrame:
    num = tab.select_dtypes("number").columns.difference(["reps", "fitted", "failed", "decisions", "no_decision", "n_control"])
    tab[num] = tab[num].apply(lambda s: s.map(lambda v: float(f"{v:.6g}") if pd.notna(v) else v))
    return tab


def collect(out_dir: Path, reps: int) -> pd.DataFrame:
    rows = []; ref = {}; commits = {False: set(), True: set()}   # one committed revision per group: main grid, late families
    for t in tasks():
        f = out_dir / f"{t['task_id']}.oc.json"
        if not f.exists():
            raise SystemExit(f"missing {f}")
        oc = json.loads(f.read_text())
        try:
            check_result(t, oc, reps)
            for r in oc["results"]:
                key = (t["endpoint"], t["history"], t["drift"], t["effect_sd"])
                if r["config_id"] == "no_borrow":
                    if key in ref:
                        check_anchor_pair(ref[key], r)
                        continue
                    ref[key] = r
                rows.append(summary_row(t, oc, r))
        except ValueError as e:
            raise SystemExit(f"{f.name}: {e}")
        commits[t["family"] in LATE_FAMILIES].add(oc["cell"].get("code_commit"))
    for group in commits.values():
        check_commits(group)
    return _round(gains_all_replicates(pd.DataFrame(rows)))


def gains_all_replicates(tab: pd.DataFrame) -> pd.DataFrame:
    """The gain over no borrowing under the every-replicate rule: the difference of the all-replicate rejection rates of
    the same scenario (exact for the mean; no_borrow decides every replicate). Its SE stays the paired SE from R, over the
    replicates both decided (at most one replicate fewer here)."""
    ref = tab[tab.config == "no_borrow"].set_index(["history", "hist_shift_sd", "effect_sd"]).rejection_rate
    assert (tab[tab.config == "no_borrow"].no_decision == 0).all()
    key = list(zip(tab.history, tab.hist_shift_sd, tab.effect_sd))
    tab["rejection_diff_vs_reference"] = tab.rejection_rate.values - ref.loc[key].values
    return tab


def calibration_tables(tab: pd.DataFrame) -> dict:
    """Steve's criterion on every setting of each method; for PS_SAM also restricted to the register defaults other than
    delta (trim [0.1, 0.9], the plan's vague component, pinned), and every setting under a cap of 0.10 (as `calibrate_oc.py --cap
    0.1` for the summary-level methods); both labelled sensitivities, the second not validated on fresh seeds."""
    cal = _calibrate_module()
    tab = tab[tab.method != "FULL_POOL"]          # an anchor with nothing to tune; its rows stay in oc_summary.csv
    full = cal.calibrate(tab, required_drifts=DRIFTS).assign(ladder="all settings")
    dflt = tab[(tab.method != "PS_SAM") | (tab.config.str.endswith("_t10"))]
    dflt = cal.calibrate(dflt[dflt.method.isin(["NO_BORROW", "PS_SAM"])], required_drifts=DRIFTS).assign(ladder="delta only (default trim, the plan's vague component)")
    odds = tab[(tab.method != "PS_SAM") | tab.config.str.fullmatch(r"ps_sam_d[0-9.]+sd_t10(_o[0-9.]+)?")]
    odds = cal.calibrate(odds[odds.method.isin(["NO_BORROW", "PS_SAM"])], required_drifts=DRIFTS).assign(ladder="delta x prior odds (default trim, the plan's vague component)")
    lrt = cal.calibrate(tab[~tab.config.str.contains(r"_o[0-9.]+$")], required_drifts=DRIFTS).assign(ladder="all settings without prior odds (as 2026-10-28)")
    cap10 = cal.calibrate(tab, cap=0.10, required_drifts=DRIFTS).assign(ladder="all settings, cap 0.10 (sensitivity, not validated)")
    return {"calibration.csv": full, "calibration_ps_sam_delta_only.csv": dflt[dflt.method == "PS_SAM"],
            "calibration_ps_sam_odds_default.csv": odds[odds.method == "PS_SAM"], "calibration_without_odds.csv": lrt,
            "calibration_cap0.1.csv": cap10}


# ---- validation of the chosen settings on fresh seeds --------------------------------------------------------------

# the choices rerun on fresh data: every setting, the 2026-10-28 choice without prior odds (a paired before / after), and
# PS_SAM with the default trim and vague component (delta only; delta x odds); the cap-10% file is not validated
VALIDATED_FILES = ("calibration.csv", "calibration_without_odds.csv", "calibration_ps_sam_delta_only.csv", "calibration_ps_sam_odds_default.csv")


def read_calibration(name: str) -> pd.DataFrame:
    """A calibration table made with the current PS_SAM; the committed tables predate PS_SAM 1.2 and must be rerun first."""
    cal = pd.read_csv(DEST / name)
    if "ps_sam_version" not in cal or set(cal.ps_sam_version.astype(str)) != {PS_SAM_VERSION}:
        raise SystemExit(f"{name} was calibrated before PS_SAM {PS_SAM_VERSION}; rerun the calibration (run + collect) before validating")
    return cal


def chosen_settings(endpoint: str, name: str) -> list[dict]:
    """NO_BORROW, then the setting calibration.csv chose for PSCL and PS_SAM (or the least-inflated one when none met the
    cap), then the delta-only PS_SAM choice if it differs; full configuration dicts from the ladders."""
    ladder = {x["config_id"]: x for fam in ALL_FAMILIES for x in configurations(endpoint, name, fam)}
    hist = f"{endpoint}_{name}"; out = [ladder["no_borrow"]]
    for f in VALIDATED_FILES:
        cal = read_calibration(f)
        for cid in cal[(cal.history == hist) & cal.method.isin(["PSCL", "PS_SAM"])].config:
            if all(x["config_id"] != cid for x in out):
                out.append(ladder[cid])
    return out


def validation_tasks() -> list[dict]:
    return [dict(t, family="validation", task_id=f"val_{t['endpoint']}_{t['history']}_s{t['drift']:+g}_e{t['effect_sd']:g}",
                 seed_offset=VALIDATION_SEED_OFFSET, configurations=chosen_settings(t["endpoint"], t["history"]))
            for t in tasks() if t["family"] == "ps_sam"]


def check_saved_decisions(prob: pd.Series, row: dict) -> pd.Series:
    """The saved per-replicate probabilities must reproduce the summary: as many decided replicates as the summary says,
    and the same all-replicate rejection rate (an undecided replicate is not rejected). Returns the 0/1 decisions."""
    if int(prob.notna().sum()) != row["decisions"]:
        raise ValueError(f"{int(prob.notna().sum())} decided replicates saved, the summary says {row['decisions']}")
    rej = (prob > RULE["probability"]).astype(float)                         # NaN prob: not rejected
    if row["rejection_rate"] is None or abs(rej.mean() - row["rejection_rate"]) > 1e-9:
        raise ValueError(f"saved decisions give {rej.mean()}, the summary {row['rejection_rate']}")
    return rej


def collect_validation(out_dir: Path, reps: int) -> pd.DataFrame:
    """Per history and chosen setting: the largest type I error over the nine drifts and the power at drift 0 on fresh
    replicates, and the paired power difference of each PSCL - PS_SAM pair with its MC SE (from the per-replicate
    decisions), next to the calibration run's numbers."""
    rows = []; dec = {}; commits = set()
    for t in validation_tasks():
        f = out_dir / f"{t['task_id']}.oc.json"
        oc = json.loads(f.read_text())
        try:
            check_result(t, oc, reps)
        except ValueError as e:
            raise SystemExit(f"{f.name}: {e}")
        commits.add(oc["cell"].get("code_commit"))
        reps_tab = pd.read_csv(out_dir / f"{t['task_id']}.reps.csv.gz")
        for r in oc["results"]:
            d = reps_tab[reps_tab.config_id == r["config_id"]].set_index("rep").prob
            if sorted(d.index) != list(range(1, reps + 1)):
                raise SystemExit(f"{t['task_id']}: replicates of {r['config_id']} incomplete or duplicated in the per-replicate file")
            row = summary_row(t, oc, r)
            try:
                rej = check_saved_decisions(d, row)
            except ValueError as e:
                raise SystemExit(f"{t['task_id']}, {r['config_id']}: {e}")
            dec[(t["endpoint"], t["history"], t["drift"], t["effect_sd"], r["config_id"])] = rej
            rows.append(row)
    check_commits(commits)
    tab = pd.DataFrame(rows)
    for i, r in tab.iterrows():                                              # exact paired gains under the same rule
        ep, name = r.history.split("_", 1)
        diff = dec[(ep, name, r.hist_shift_sd, r.effect_sd, r.config)] - dec[(ep, name, r.hist_shift_sd, r.effect_sd, "no_borrow")]
        tab.loc[i, "rejection_diff_vs_reference"] = diff.mean(); tab.loc[i, "rejection_diff_mc_se"] = diff.std(ddof=1) / math.sqrt(len(diff))
    main_commit = sorted(set(pd.read_csv(DEST / "oc_summary.csv").code_commit))
    cal = pd.concat([read_calibration(f) for f in VALIDATED_FILES])
    out = []
    for (hist, cfg), g in tab.groupby(["history", "config"], sort=False):
        null = g[g.effect_sd == 0]; pw = g[g.effect_sd > 0].iloc[0]
        worst = null.loc[null.rejection_rate.idxmax()]
        c = cal[(cal.history == hist) & (cal.config == cfg)]
        out.append({"history": hist, "method": pw.method, "config": cfg,
                    "ladder": "; ".join(sorted(set(c.ladder))) if len(c) else "baseline",
                    "calibration_status": c.status.iloc[0] if len(c) else "",
                    "max_type1_calibration": c.max_type1.iloc[0] if len(c) else None,
                    "power_calibration": c.power_drift0.iloc[0] if len(c) else None,
                    "max_type1_validation": worst.rejection_rate, "max_type1_drift_validation": worst.hist_shift_sd,
                    "max_type1_mc_se": worst.rejection_rate_mc_se, "no_decision": int(g.no_decision.sum()),
                    "power_validation": pw.rejection_rate, "power_mc_se": pw.rejection_rate_mc_se,
                    "power_gain_vs_no_borrow": pw.rejection_diff_vs_reference, "power_gain_mc_se": pw.rejection_diff_mc_se,
                    "code_commit": pw.code_commit, "calibration_commit": ";".join(main_commit)})
    val = pd.DataFrame(out)
    pairs = []
    for hist, g in val.groupby("history", sort=False):
        ep, name = hist.split("_", 1)
        for a in g[g.method == "PSCL"].config:
            for b in g[g.method == "PS_SAM"].config:
                d = dec[(ep, name, 0.0, EFFECT_SD, a)] - dec[(ep, name, 0.0, EFFECT_SD, b)]
                pairs.append({"history": hist, "pscl_config": a, "ps_sam_config": b, "paired_n": len(d),
                              "power_difference_pscl_minus_ps_sam": d.mean(), "mc_se": d.std(ddof=1) / math.sqrt(len(d))})
    return _round(val), _round(pd.DataFrame(pairs))


@lru_cache(maxsize=None)
def _calibrate_module():
    spec = importlib.util.spec_from_file_location("_calibrate_oc", Path(__file__).with_name("calibrate_oc.py"))
    mod = importlib.util.module_from_spec(spec); spec.loader.exec_module(mod)
    return mod


if __name__ == "__main__":
    cmd = sys.argv[1] if len(sys.argv) > 1 else "tasks"
    reps = int(sys.argv[4]) if cmd in ("run", "validate") and len(sys.argv) > 4 else int(sys.argv[3]) if cmd.startswith("collect") and len(sys.argv) > 3 else 2000
    if cmd == "tasks":
        for i, t in enumerate(tasks()):
            print(i, t["task_id"], len(configurations(t["endpoint"], t["history"], t["family"])), "configurations")
    elif cmd == "run":
        sys.exit(run_task(int(sys.argv[2]), Path(sys.argv[3]), reps))
    elif cmd == "collect":
        tab = collect(Path(sys.argv[2]), reps)
        DEST.mkdir(parents=True, exist_ok=True)
        tab.assign(ps_sam_version=PS_SAM_VERSION).to_csv(DEST / "oc_summary.csv", index=False)
        for name, cal in calibration_tables(tab).items():
            cal.assign(ps_sam_version=PS_SAM_VERSION).to_csv(DEST / name, index=False)
        print(f"wrote {DEST.relative_to(REPO_ROOT)}: oc_summary.csv ({len(tab)} rows, {int(tab.failed.sum())} failed fits), calibration.csv")
        pd.set_option("display.width", 220)
        for name in ("calibration.csv", "calibration_ps_sam_delta_only.csv", "calibration_ps_sam_odds_default.csv"):
            print(f"\n{name}")
            print(pd.read_csv(DEST / name)[["history", "method", "config", "max_type1", "max_type1_drift", "power_drift0", "power_mc_se",
                                            "power_gain_vs_no_borrow", "settings_meeting_cap", "status"]].to_string(index=False, float_format=lambda x: f"{x:.3f}"))
    elif cmd == "validate-tasks":
        for i, t in enumerate(validation_tasks()):
            print(i, t["task_id"], [x["config_id"] for x in t["configurations"]])
    elif cmd == "validate":
        sys.exit(_run(validation_tasks()[int(sys.argv[2])], Path(sys.argv[3]), reps, reps_out=True))
    elif cmd == "collect-validation":
        val, pairs = collect_validation(Path(sys.argv[2]), reps)
        val.to_csv(DEST / "validation.csv", index=False); pairs.to_csv(DEST / "validation_pairs.csv", index=False)
        pd.set_option("display.width", 220)
        print(val.to_string(index=False, float_format=lambda x: f"{x:.3f}")); print(pairs.to_string(index=False, float_format=lambda x: f"{x:.3f}"))
    else:
        raise SystemExit(__doc__)
