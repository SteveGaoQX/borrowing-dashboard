"""PS_SAM operating characteristics on participant-level data: scenarios x treatment effect {0, positive} x configurations
{NO_BORROW, FULL_POOL, PS_SAM trim [0.1, 0.9] (default), PS_SAM trim [0.01, 0.99]; continuous also PS_SAM with a 10 times
narrower vague component}, every configuration on the same replicates. Results and design: examples/oc_demo_ps_sam/.

    .venv/bin/python scripts/run_oc_ps_sam.py cells                                  # list the cells (index, grid, cell_id)
    .venv/bin/python scripts/run_oc_ps_sam.py run <index> <out_dir> [reps=1000]      # one cell -> <out_dir>/<cell>.oc.json
    .venv/bin/python scripts/run_oc_ps_sam.py collect <out_dir> [reps=1000]          # -> examples/oc_demo_ps_sam/oc_ps_sam_summary.csv

Rockfish: one array task per cell, `rockfish/oc_ps_sam.slurm` (examples/oc_demo_ps_sam/FINDINGS.md has the command).
Replicates are drawn by dynborrow.sim.participants (the only implementation of the data-generating process) into a
temporary folder; engines/exec/simulate_participant_level.R fits them through the platform dispatcher run_configuration.

Two grids. "main": the five PSCL shapes (PSCL_SCENARIOS; CONTINUOUS_PSCL_SCENARIOS for the continuous counterparts). Its
binary cells use the seeds of scripts/run_oc_pscl.py (seed0 = 11: cell seed 1100 + 10 j + k, replicate seed
cell seed x 10000 + r), so their replicates are exactly those of examples/oc_demo_pscl and the PSCL results there are on
the same data; continuous seed0 = 31. "sweep" (design review round 1): outcome drift of several sizes with balanced
covariates, 150 and 600 external controls, a large covariate shift with equal SDs (no PS-model misspecification), the
balanced case with non-prognostic covariates (the mechanism check), and for binary a low event rate; seed0 12 / 32.
"""
import json
import math
import subprocess
import sys
import tempfile
from dataclasses import asdict, replace
from pathlib import Path

import pandas as pd

from dynborrow import ENGINES_DIR, REPO_ROOT
from dynborrow.sim.participants import CONTINUOUS_PSCL_SCENARIOS, PSCL_SCENARIOS, logit, marginal_rate, scenario_truth, simulate_participants

BINARY_DELTA = 0.15            # the example plans' clinical margin (PS_SAM requires delta for a binary endpoint)
TRIMS = {"ps_sam": None, "ps_sam_trim01": [0.01, 0.99]}   # None = the register default [0.1, 0.9]
CONTINUOUS_ORDER = ["continuous_balanced", "continuous_imbalanced", "continuous_poor_overlap",
                    "continuous_imbalanced_drift", "continuous_imbalanced_drift_neg"]
EXEC = {"n_draws": 4000, "credible_level": 0.95}
RULE = {"threshold": 0, "probability": 0.975}
OUT_CSV = REPO_ROOT / "examples" / "oc_demo_ps_sam" / "oc_ps_sam_summary.csv"
# PS_SAM 1.2 changed the binary prior and the continuous defaults; result files without this version (the committed
# 1.0 run) are not collected together with new ones
PS_SAM_VERSION = "1.2"


def marginal_sd(sc) -> float:
    """SD of the current-control outcome (continuous): residual variance plus the variance of the covariate part."""
    c, b = sc.current, sc.beta
    v = sc.sigma_e ** 2 + (b[0] * c.sd[0]) ** 2 + (b[1] * c.sd[1]) ** 2 + b[2] ** 2 * c.prev[0] * (1 - c.prev[0]) + b[3] ** 2 * c.prev[1] * (1 - c.prev[1])
    return math.sqrt(v)


def sweep_binary() -> dict:
    base = PSCL_SCENARIOS["balanced"]
    out = {f"balanced_drift_{d:+.1f}": replace(base, outcome_drift=d) for d in (-1.0, -0.6, -0.3, 0.3, 0.6, 1.0)}
    out["balanced_ext150"] = replace(base, n_external=150)
    out["balanced_ext600"] = replace(base, n_external=600)
    out["shift1.5_equal_sd"] = replace(base, ext_shift=1.5)
    # same marginal control rate, outcome independent of the covariates
    out["balanced_nonprognostic"] = replace(base, b0=float(logit(marginal_rate(base.current, base.b0, base.beta))), beta=(0.0, 0.0, 0.0, 0.0))
    out["balanced_low_rate"] = replace(base, b0=-2.6)
    return out


def sweep_continuous() -> dict:
    base = CONTINUOUS_PSCL_SCENARIOS["continuous_balanced"]
    out = {f"continuous_balanced_drift_{d:+.1f}": replace(base, outcome_drift=d) for d in (-6.0, -3.0, -1.5, 1.5, 3.0, 6.0)}
    out["continuous_balanced_ext150"] = replace(base, n_external=150)
    out["continuous_balanced_ext600"] = replace(base, n_external=600)
    out["continuous_shift1.5_equal_sd"] = replace(base, ext_shift=1.5)
    mean_c = scenario_truth(base)["mean_control"]   # same marginal mean and SD, outcome independent of the covariates
    out["continuous_balanced_nonprognostic"] = replace(base, b0=mean_c, beta=(0.0, 0.0, 0.0, 0.0), sigma_e=marginal_sd(base))
    return out


def cells() -> list[dict]:
    out = []
    families = [("main", "binary", PSCL_SCENARIOS, {"null": 0.0, "alt": 0.7}, 11),
                ("main", "continuous", {k: CONTINUOUS_PSCL_SCENARIOS[k] for k in CONTINUOUS_ORDER}, {"null": 0.0, "alt": 3.0}, 31),
                ("sweep", "binary", sweep_binary(), {"null": 0.0, "alt": 0.7}, 12),
                ("sweep", "continuous", sweep_continuous(), {"null": 0.0, "alt": 3.0}, 32)]
    for grid, endpoint, table, gammas, seed0 in families:
        for j, (name, sc) in enumerate(table.items()):
            for k, (eff, gamma) in enumerate(gammas.items()):
                out.append({"grid": grid, "endpoint": endpoint, "scenario": name, "effect": eff, "gamma": gamma, "seed": seed0 * 100 + 10 * j + k,
                            "scenario_obj": replace(sc, gamma=gamma), "cell_id": f"{name}_{eff}"})
    return out


def spec_for(c: dict, reps: int) -> dict:
    sc = c["scenario_obj"]; t = scenario_truth(sc); cont = c["endpoint"] == "continuous"
    if cont:
        sigma = marginal_sd(sc)
        flat = {"dist": "normal", "mean": 0, "sd": float(f"{100 * sigma:.6g}")}
        truth = {"true_effect": t["mean_difference"], "true_control": t["mean_control"], "external_control": t["historical_mean"][0], "sigma": sigma}
        estimand = {"quantities": ["mean_control", "mean_treatment", "mean_difference"], "treatment_prior": dict(flat), "control_vague_prior": dict(flat)}
        # PS_SAM 1.2 requires delta and defaults to SAMprior's unit-information vague component. The recorded runs
        # (examples/oc_demo_ps_sam, 1.0) used delta = 0.2 x each replicate's current-control sd and the plan's vague prior;
        # these settings pin the vague prior and take 0.2 x the true marginal SD, so a rerun is close to, not equal to, them.
        base = {"delta": float(f"{0.2 * sigma:.6g}"), "nf_prior": {"mean": 0, "sd": flat["sd"]}}
        ps = {cid: (dict(base) if trim is None else {**base, "trim": trim}) for cid, trim in TRIMS.items()}
        # sensitivity: vague component N(0, (10 sigma)^2) instead of the plan's N(0, (100 sigma)^2); RWD_lang's N(0, 5^2) was 10 outcome SDs
        ps["ps_sam_nf10"] = {"delta": base["delta"], "nf_prior": {"mean": 0, "sd": float(f"{10 * sigma:.6g}")}}
    else:
        truth = {"true_effect": t["risk_difference"], "true_control": t["p_control"], "external_control": t["historical_p"][0], "sigma": None}
        estimand = {"quantities": ["p_control", "p_treatment", "risk_difference"], "treatment_prior": {"dist": "beta", "a": 1, "b": 1},
                    "control_vague_prior": {"dist": "beta", "a": 1, "b": 1}, "clinical_margin": BINARY_DELTA}
        ps = {cid: ({"delta": BINARY_DELTA} if trim is None else {"delta": BINARY_DELTA, "trim": trim}) for cid, trim in TRIMS.items()}
    cfgs = [{"config_id": "no_borrow", "method_id": "NO_BORROW", "params": {"engine": "analytic"}}, {"config_id": "full_pool", "method_id": "FULL_POOL", "params": {"engine": "analytic"}}]
    cfgs += [{"config_id": cid, "method_id": "PS_SAM", "params": p} for cid, p in ps.items()]
    return {"cell_id": c["cell_id"], "grid": c["grid"], "endpoint": c["endpoint"], "scenario": c["scenario"], "effect": c["effect"], "gamma": c["gamma"],
            "seed": c["seed"], "reps": reps, "scenario_parameters": asdict(sc), "truth": truth, "configurations": cfgs, "estimand": estimand,
            "execution": dict(EXEC), "rule": dict(RULE), "ps_sam_version": PS_SAM_VERSION}


def code_commit() -> str:
    p = subprocess.run(["git", "rev-parse", "--short", "HEAD"], cwd=str(REPO_ROOT), capture_output=True, text=True, check=False)
    dirty = subprocess.run(["git", "status", "--porcelain", "--untracked-files=no"], cwd=str(REPO_ROOT), capture_output=True, text=True, check=False).stdout.strip()
    return (p.stdout.strip() or "unknown") + ("+dirty" if dirty else "")


def run_cell(index: int, out_dir: Path, reps: int) -> int:
    c = cells()[index]; spec = dict(spec_for(c, reps), code_commit=code_commit())
    out_dir = out_dir.resolve(); out_dir.mkdir(parents=True, exist_ok=True)   # R runs with cwd = engines/
    with tempfile.TemporaryDirectory(prefix="oc_ps_sam_") as tmp:
        tmp = Path(tmp)
        df = pd.concat([simulate_participants(c["scenario_obj"], c["seed"] * 10_000 + r).assign(rep=r) for r in range(1, reps + 1)], ignore_index=True)
        (tmp / "reps.csv").write_text(df.to_csv(index=False))
        (tmp / "spec.json").write_text(json.dumps(spec, indent=1))
        print(f"== {c['cell_id']}: {reps} replicates, {len(df)} rows", flush=True)
        p = subprocess.run(["Rscript", str(ENGINES_DIR / "exec" / "simulate_participant_level.R"), "--spec", str(tmp / "spec.json"),
                            "--reps", str(tmp / "reps.csv"), "--out", str(out_dir / f"{c['cell_id']}.oc.json"),
                            "--reps-out", str(out_dir / f"{c['cell_id']}.reps.csv.gz")], cwd=str(ENGINES_DIR), check=False)
    return p.returncode


COLUMNS = ["grid", "endpoint", "scenario", "effect", "true_effect", "true_control", "external_control", "n_external", "config_id", "method_id",
           "trim", "delta", "delta_sd", "nf_prior_sd", "reps", "fitted", "failed", "rejection_rate", "rejection_mc_se",
           "rejection_diff_vs_no_borrow", "rejection_diff_mc_se", "bias", "bias_mc_se", "rmse", "sd_estimate", "mean_posterior_sd",
           "coverage", "coverage_mc_se", "mean_interval_width", "bias_control", "mse_diff_vs_no_borrow", "mean_weight", "weight_mc_se",
           "weight_q10", "weight_q50", "weight_q90", "mean_posterior_informative_weight", "mean_kish_ess", "mean_trimmed_frac",
           "mean_max_abs_smd_after", "mean_smd_after_x1", "mean_smd_after_x2", "mean_smd_after_x3", "mean_smd_after_x4",
           "first_error", "seconds", "code_commit"]


def same(a, b, tol: float = 1e-12) -> bool:
    """Equal JSON values; numbers to a relative tolerance (R writes 15 significant digits, Python 17)."""
    if isinstance(a, dict) and isinstance(b, dict):
        return a.keys() == b.keys() and all(same(a[k], b[k], tol) for k in a)
    if isinstance(a, list) and isinstance(b, list):
        return len(a) == len(b) and all(same(x, y, tol) for x, y in zip(a, b))
    if isinstance(a, (int, float)) and isinstance(b, (int, float)) and not isinstance(a, bool) and not isinstance(b, bool):
        return abs(a - b) <= tol * max(1.0, abs(a), abs(b))
    return a == b


def check_result(c: dict, oc: dict, reps: int) -> None:
    """A stale or foreign result file must not be collected: its design has to be the one this script writes now."""
    cell = oc["cell"]; want = spec_for(c, reps)
    for key in ("seed", "reps", "scenario_parameters", "truth", "estimand", "execution", "rule", "ps_sam_version"):
        if not same(cell.get(key), json.loads(json.dumps(want[key]))):
            raise ValueError(f"{key} differs from the current design")
    if not same([[r["config_id"], r["method_id"], r.get("params") or {}] for r in oc["results"]],
                [[x["config_id"], x["method_id"], x["params"]] for x in want["configurations"]]):
        raise ValueError("configurations differ from the current design")
    if oc.get("reps") != reps or any(r["reps"] != reps or r["fitted"] + r["failed"] != reps for r in oc["results"]):
        raise ValueError("replicate counts differ from the current design")


def collect(out_dir: Path, reps: int) -> None:
    rows = []
    for c in cells():
        f = out_dir / f"{c['cell_id']}.oc.json"
        if not f.exists():
            raise SystemExit(f"missing {f}")
        oc = json.loads(f.read_text()); cell = oc["cell"]
        try:
            check_result(c, oc, reps)
        except ValueError as e:
            raise SystemExit(f"{f.name}: {e}")
        tr = cell["truth"]
        for r in oc["results"]:
            p = r.get("params") or {}; wq = r.get("weight_quantiles") or {}
            ps_sam = r["method_id"] == "PS_SAM"
            rows.append({
                "grid": c["grid"], "endpoint": c["endpoint"], "scenario": c["scenario"], "effect": c["effect"], "true_effect": tr["true_effect"],
                "true_control": tr["true_control"], "external_control": tr["external_control"], "n_external": cell["scenario_parameters"]["n_external"],
                "config_id": r["config_id"], "method_id": r["method_id"],
                "trim": ("-".join(f"{x:g}" for x in p.get("trim", [0.1, 0.9]))) if ps_sam else "",
                "delta": (p.get("delta") if "delta" in p else r.get("mean_delta")) if ps_sam else None,
                "delta_sd": r.get("sd_delta", 0.0 if "delta" in p else None) if ps_sam else None,
                "nf_prior_sd": ((p.get("nf_prior") or {}).get("sd") or (cell["estimand"]["control_vague_prior"].get("sd"))) if ps_sam and c["endpoint"] == "continuous" else None,
                "reps": r["reps"], "fitted": r["fitted"], "failed": r["failed"],
                "rejection_rate": r.get("rejection_rate"), "rejection_mc_se": r.get("rejection_mc_se"),
                "rejection_diff_vs_no_borrow": r.get("rejection_diff_vs_reference"), "rejection_diff_mc_se": r.get("rejection_diff_mc_se"),
                "bias": r.get("bias"), "bias_mc_se": r.get("bias_mc_se"), "rmse": r.get("rmse"), "sd_estimate": r.get("sd_estimate"),
                "mean_posterior_sd": r.get("mean_effect_sd"),
                "coverage": r.get("coverage"), "coverage_mc_se": r.get("coverage_mc_se"), "mean_interval_width": r.get("mean_interval_width"),
                "bias_control": r.get("bias_control"), "mse_diff_vs_no_borrow": r.get("mse_diff_vs_reference"),
                "mean_weight": r.get("mean_weight") if ps_sam else None, "weight_mc_se": r.get("weight_mc_se") if ps_sam else None,
                "weight_q10": wq.get("q10"), "weight_q50": wq.get("q50"), "weight_q90": wq.get("q90"),
                "mean_posterior_informative_weight": r.get("mean_posterior_informative_weight"), "mean_kish_ess": r.get("mean_kish_ess"),
                "mean_trimmed_frac": r.get("mean_trimmed_frac"), "mean_max_abs_smd_after": r.get("mean_max_abs_smd_after"),
                **{f"mean_smd_after_x{i}": r.get(f"mean_smd_after_x{i}") for i in range(1, 5)},
                "first_error": r.get("first_error") or "", "seconds": r.get("seconds"), "code_commit": cell.get("code_commit", "")})
    tab = pd.DataFrame(rows, columns=COLUMNS)
    num = tab.select_dtypes("number").columns.difference(["reps", "fitted", "failed", "n_external"])
    tab[num] = tab[num].apply(lambda s: s.map(lambda v: float(f"{v:.6g}") if pd.notna(v) else v))
    OUT_CSV.parent.mkdir(parents=True, exist_ok=True)
    tab.to_csv(OUT_CSV, index=False)
    print(f"wrote {OUT_CSV} ({len(tab)} rows, {tab.failed.sum()} failed fits, code {sorted(set(tab.code_commit))})")


if __name__ == "__main__":
    cmd = sys.argv[1] if len(sys.argv) > 1 else "cells"
    if cmd == "cells":
        for i, c in enumerate(cells()):
            print(i, c["grid"], c["cell_id"])
    elif cmd == "run":
        sys.exit(run_cell(int(sys.argv[2]), Path(sys.argv[3]), int(sys.argv[4]) if len(sys.argv) > 4 else 1000))
    elif cmd == "collect":
        collect(Path(sys.argv[2]), int(sys.argv[3]) if len(sys.argv) > 3 else 1000)
    else:
        raise SystemExit(__doc__)
