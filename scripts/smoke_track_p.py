"""Smoke runs of the fair-start benchmark's participant-level options (docs/design/BENCHMARK_TRACK_P.md, section "Smoke").
Not a grid and not a calibration: 200 replicates per scenario point, two (shape: three) points per option, every point a
null effect (marginal effect 0 in the current trial), to show that each option runs end to end and that the truth, the
stored residual drift d and the realized replicates agree. Results: examples/oc_full/track_p_smoke_v1/.

    .venv/bin/python scripts/smoke_track_p.py tasks                        # list the points (index, option, point)
    .venv/bin/python scripts/smoke_track_p.py run <index> <out_dir> [reps=200]
    .venv/bin/python scripts/smoke_track_p.py collect <out_dir> [reps=200]  # -> smoke_summary.csv, smoke_checks.csv, smoke_reps.csv.gz
Rockfish: sbatch --array=0-12 --export=ALL,SCRIPT=scripts/smoke_track_p.py,OUT_DIR=<dir>,REPS=200 rockfish/oc_ps_sam.slurm

Design (declared before running; the design note has the reasons):
- History redrawn in every replicate (repeated-history experiment), so the population d is the right label; the current
  population is fixed within an option and the drift is created on the external side only (hidden family: hidden_ext_shift
  at a fixed hidden_beta; constant family: outcome_drift). Replicate r uses seed SEED0 + 100,000 x option + r for every
  point of the option (common random numbers across the option's points).
- Options and points: hidden covariate, binary (hidden_beta 1 logit, ext_shift 0.5) and continuous (hidden_beta 3, ext_shift
  0.5), d in {0, -0.25}; drift shape, continuous (ext_shift 0.5): constant drift d = -0.25, the same d with drift_x1 = 0.25
  s_C, and drift_x1 = 0.25 s_C with d = 0; effect modifier, binary (ext_shift 0.5, gamma_x1 0.5 logit, gamma solved for a
  marginal risk difference of 0), d in {0, -0.25}; mixture misspecification, binary (ext_x1_mix (0.35, 1.5, 1)), d in {0,
  -0.25}; x1-x3 dependence, continuous (ext_x1_x3_dep 1), d in {0, -0.25}. Base models: the PSCL family's (binary b0 -0.85,
  beta (0.6, -0.4, 0.5, 0.3); continuous b0 20, beta (3, -2, 2, 1.5), sigma_e 6), 100 treated, 50 current controls, 300
  external controls.
- Configurations, all on the same replicates: NO_BORROW; PSCL with total_borrow 0 and 5; PS_SAM (delta 0.2 s_C with the
  point's population s_C, trim [0.01, 0.99], prior odds 0.3, the plan's vague component); ADJ_REG adjusted trial only (the
  paired reference, R2's family), unadjusted trial only, adjusted and unadjusted full pooling, adjusted full pooling with PS
  odds weights, full pooling with the generator's covariate slopes fixed (known structural slopes), and adjusted with an
  arm-by-x1 term (trial only, full pooling).
- Checks written next to each result (<cell>.check.json): realized arm and source means against the truth, the history mean
  residual e_H against 0 and its theoretical SD, d + e_H against d, the transported residual, and the PS misspecification
  actually produced (RMS error of the fitted main-effects logistic PS against the true log odds; balance of x1, x1^2 and
  x1 x3 after odds weighting with the fitted and with the true PS), plus generation, check and fit times (cost ledger).
"""
import json
import math
import subprocess
import sys
import tempfile
import time
from dataclasses import asdict, replace
from pathlib import Path

import numpy as np
import pandas as pd

from dynborrow import ENGINES_DIR, REPO_ROOT
from dynborrow.sim.participants import (COVARIATES, BenchmarkScenario, _bisect, current_control_sd, history_residual_sd,
                                        history_sampling_error, residual_drift, scenario_rates, scenario_truth, simulate_participants, true_ps_logit,
                                        with_residual_drift)

GRID = "track_p_smoke_v1"
DEST = REPO_ROOT / "examples" / "oc_full" / GRID
D = -0.25
SEED0 = 71_000_000
CONT = dict(outcome="continuous", b0=20.0, beta=(3.0, -2.0, 2.0, 1.5), gamma=0.0, sigma_e=6.0)
EXEC = {"n_draws": 4000, "credible_level": 0.95}
RULE = {"threshold": 0, "probability": 0.975}
OPTIONS = ["hidden_binary", "hidden_continuous", "shape_continuous", "heterogeneity_binary", "mixture_binary", "dependence_continuous"]


def _marginal_null(sc: BenchmarkScenario) -> BenchmarkScenario:
    """gamma that makes the marginal effect in the current trial 0 (binary with an effect modifier; identity link: 0)."""
    if sc.outcome == "continuous" or sc.gamma_x1 == 0.0:
        return replace(sc, gamma=0.0)
    rd = lambda t: (lambda r: r["p_treatment"] - r["p_control"])(scenario_rates(replace(sc, gamma=t)))   # evaluator: never raises
    g = _bisect(rd, -5.0, 5.0)
    return replace(sc, gamma=g)


def points() -> list[dict]:
    out = []

    def add(option, point, sc, note):
        out.append({"option": option, "point": point, "scenario_obj": sc, "note": note, "cell_id": f"{option}_{point}",
                    "seed": SEED0 + 100_000 * OPTIONS.index(option)})

    hb = BenchmarkScenario(ext_shift=0.5, hidden_beta=1.0, gamma=0.0)
    add("hidden_binary", "d0", hb, "hidden covariate present, same distribution in both sources")
    add("hidden_binary", "d-0.25", with_residual_drift(hb, D, "hidden_ext_shift"), "hidden covariate shifted in the external source")
    hc = BenchmarkScenario(**CONT, ext_shift=0.5, hidden_beta=3.0)
    add("hidden_continuous", "d0", hc, "hidden covariate present, same distribution in both sources")
    add("hidden_continuous", "d-0.25", with_residual_drift(hc, D, "hidden_ext_shift"), "hidden covariate shifted in the external source")
    sb = BenchmarkScenario(**CONT, ext_shift=0.5)
    slope = 0.25 * current_control_sd(sb)
    add("shape_continuous", "constant_d-0.25", with_residual_drift(sb, D), "constant drift, no shape")
    add("shape_continuous", "shape_d-0.25", with_residual_drift(replace(sb, drift_x1=slope), D), "same d, drift varies with x1")
    add("shape_continuous", "shape_d0", replace(sb, drift_x1=slope), "average drift 0, drift varies with x1")
    tb = _marginal_null(BenchmarkScenario(ext_shift=0.5, gamma_x1=0.5))
    add("heterogeneity_binary", "d0", tb, "effect modified by x1, marginal effect 0")
    add("heterogeneity_binary", "d-0.25", with_residual_drift(tb, D), "effect modified by x1, constant drift")
    mb = BenchmarkScenario(ext_x1_mix=(0.35, 1.5, 1.0), gamma=0.0)
    add("mixture_binary", "d0", mb, "external x1 a two-component mixture (true PS nonlinear)")
    add("mixture_binary", "d-0.25", with_residual_drift(mb, D), "mixture plus constant drift")
    dc = BenchmarkScenario(**CONT, ext_x1_x3_dep=1.0)
    add("dependence_continuous", "d0", dc, "external x3 depends on x1 (true PS nonlinear)")
    add("dependence_continuous", "d-0.25", with_residual_drift(dc, D), "dependence plus constant drift")
    return out


# PS_SAM 1.2 changed the binary prior and the continuous default vague component; result files without this version
# are not collected together with new ones
PS_SAM_VERSION = "1.2"


def configurations(sc: BenchmarkScenario) -> list[dict]:
    s_c = current_control_sd(sc)
    slopes = dict(zip(COVARIATES, sc.beta))
    ps_sam = {"delta": round(0.2 * s_c, 8), "trim": [0.01, 0.99], "prior_odds": 0.3}
    if sc.outcome == "continuous":   # the plan's vague component, as designed (PS_SAM 1.2's default is SAMprior's unit-information prior)
        ps_sam["nf_prior"] = {"mean": 0, "sd": float(f"{100 * s_c:.6g}")}
    adj = lambda cid, p: {"config_id": cid, "method_id": "ADJ_REG", "params": p}
    return [{"config_id": "no_borrow", "method_id": "NO_BORROW", "params": {"engine": "analytic"}},
            {"config_id": "pscl_A0", "method_id": "PSCL", "params": {"total_borrow": 0}},
            {"config_id": "pscl_A5", "method_id": "PSCL", "params": {"total_borrow": 5}},
            {"config_id": "ps_sam", "method_id": "PS_SAM", "params": ps_sam},
            adj("adj_trial", {}), adj("unadj_trial", {"adjust": False}), adj("adj_pool", {"external_weight": 1}),
            adj("unadj_pool", {"adjust": False, "external_weight": 1}), adj("adj_pool_psw", {"external_weight": 1, "ps_weight": "odds"}),
            adj("known_slopes_pool", {"external_weight": 1, "covariate_slopes": slopes}),
            adj("adj_trial_x1", {"interactions": ["x1"]}), adj("adj_pool_x1", {"external_weight": 1, "interactions": ["x1"]})]


def spec_for(c: dict, reps: int) -> dict:
    sc = c["scenario_obj"]; t = scenario_truth(sc); cont = sc.outcome == "continuous"; rd = t["residual_drift"]
    if cont:
        flat = {"dist": "normal", "mean": 0, "sd": float(f"{100 * rd['s_c']:.6g}")}
        truth = {"true_effect": t["mean_difference"], "true_control": t["mean_control"], "external_control": t["historical_mean"][0], "sigma": rd["s_c"]}
        estimand = {"quantities": ["mean_control", "mean_treatment", "mean_difference"], "treatment_prior": dict(flat), "control_vague_prior": dict(flat)}
    else:
        truth = {"true_effect": t["risk_difference"], "true_control": t["p_control"], "external_control": t["historical_p"][0], "sigma": None}
        estimand = {"quantities": ["p_control", "p_treatment", "risk_difference"], "treatment_prior": {"dist": "beta", "a": 1, "b": 1},
                    "control_vague_prior": {"dist": "beta", "a": 1, "b": 1}, "clinical_margin": 0.15}
    truth.update({"residual_drift": rd["d"], "shape_sd": rd["shape_sd"], "s_c": rd["s_c"], "external_transported_to_current": rd["external_transported_to_current"]})
    return {"cell_id": c["cell_id"], "grid": GRID, "endpoint": sc.outcome, "option": c["option"], "point": c["point"], "note": c["note"],
            "seed": c["seed"], "reps": reps, "scenario_class": "BenchmarkScenario", "scenario_parameters": asdict(sc), "truth": truth,
            "configurations": configurations(sc), "estimand": estimand, "execution": dict(EXEC), "rule": dict(RULE),
            "reference_config": "adj_trial", "benchmark_outputs": True, "ps_sam_version": PS_SAM_VERSION}


def _logistic_fit(X: np.ndarray, y: np.ndarray) -> np.ndarray:
    b = np.zeros(X.shape[1])
    for _ in range(100):
        mu = 1 / (1 + np.exp(-(X @ b)))
        step = np.linalg.solve((X * (mu * (1 - mu))[:, None]).T @ X, X.T @ (y - mu))
        b += step
        if np.max(np.abs(step)) < 1e-10:
            break
    return X @ b


def replicate_checks(sc: BenchmarkScenario, df: pd.DataFrame, rd: dict, res_sd: float) -> dict:
    cur = df.source == "current"; ext = ~cur
    hist = history_sampling_error(sc, df[ext], drift=rd, residual_sd=res_sd)
    X = np.column_stack([np.ones(len(df)), df[COVARIATES].to_numpy(dtype=float)])
    fitted = _logistic_fit(X, cur.to_numpy(dtype=float))
    true = true_ps_logit(sc, df, int(cur.sum()), int(ext.sum()))
    feats = {"x1": df.x1, "x1sq": df.x1 ** 2, "x1x3": df.x1 * df.x3}
    out = {"mean_current_treatment": float(df[cur & (df.arm == "treatment")].outcome.mean()), "mean_current_control": float(df[cur & (df.arm == "control")].outcome.mean()),
           "mean_external": float(df[ext].outcome.mean()), "e_h": hist["mean_residual"], "oracle_residual_shift": hist["oracle_residual_shift"],
           "transported_residual": hist["transported_residual"], "ps_rms_logit_error": float(np.sqrt(np.mean((fitted - true) ** 2)))}
    for which, lg in (("fitted", fitted), ("true", true)):
        w = np.exp(lg[ext.to_numpy()])                                   # odds e / (1 - e) of the external records
        for k, f in feats.items():
            fc = f[cur].to_numpy(); fe = f[ext].to_numpy()
            out[f"smd_{k}_{which}_ps"] = float((np.sum(w * fe) / np.sum(w) - fc.mean()) / fc.std(ddof=1))
    return out


def code_commit() -> str:
    p = subprocess.run(["git", "rev-parse", "--short", "HEAD"], cwd=str(REPO_ROOT), capture_output=True, text=True, check=False)
    dirty = subprocess.run(["git", "status", "--porcelain", "--untracked-files=no"], cwd=str(REPO_ROOT), capture_output=True, text=True, check=False).stdout.strip()
    return (p.stdout.strip() or "unknown") + ("+dirty" if dirty else "")


def run_point(index: int, out_dir: Path, reps: int) -> int:
    c = points()[index]; sc = c["scenario_obj"]
    spec = dict(spec_for(c, reps), code_commit=code_commit())
    out_dir = out_dir.resolve(); out_dir.mkdir(parents=True, exist_ok=True)
    t0 = time.time()
    dfs = [simulate_participants(sc, c["seed"] + r) for r in range(1, reps + 1)]
    t_gen = time.time() - t0
    rd = residual_drift(sc); res_sd = history_residual_sd(sc, sc.n_external)
    t1 = time.time()
    checks = [replicate_checks(sc, df, rd, res_sd) for df in dfs]
    t_chk = time.time() - t1
    with tempfile.TemporaryDirectory(prefix="smoke_track_p_") as tmp:
        tmp = Path(tmp)
        pd.concat([df.assign(rep=r) for r, df in enumerate(dfs, start=1)], ignore_index=True).to_csv(tmp / "reps.csv", index=False)
        (tmp / "spec.json").write_text(json.dumps(spec, indent=1))
        print(f"== {c['cell_id']}: {reps} replicates", flush=True)
        t2 = time.time()
        p = subprocess.run(["Rscript", str(ENGINES_DIR / "exec" / "simulate_participant_level.R"), "--spec", str(tmp / "spec.json"),
                            "--reps", str(tmp / "reps.csv"), "--out", str(out_dir / f"{c['cell_id']}.oc.json"),
                            "--reps-out", str(out_dir / f"{c['cell_id']}.reps.csv.gz")], cwd=str(ENGINES_DIR), check=False)
        t_fit = time.time() - t2
    ck = pd.DataFrame(checks)
    summary = {k: {"mean": float(ck[k].mean()), "sd": float(ck[k].std(ddof=1))} for k in ck.columns}
    (out_dir / f"{c['cell_id']}.check.json").write_text(json.dumps({
        "cell_id": c["cell_id"], "reps": reps, "residual_drift": rd, "history_residual_sd_theory": res_sd, "truth": spec["truth"],
        "replicate_summaries": summary, "seconds": {"generation": t_gen, "checks": t_chk, "fits_end_to_end": t_fit},
        "code_commit": spec["code_commit"]}, indent=1))
    return p.returncode


def _same(a, b, tol: float = 1e-12) -> bool:
    """Equal JSON values; numbers to a relative tolerance."""
    if isinstance(a, dict) and isinstance(b, dict):
        return a.keys() == b.keys() and all(_same(a[k], b[k], tol) for k in a)
    if isinstance(a, list) and isinstance(b, list):
        return len(a) == len(b) and all(_same(x, y, tol) for x, y in zip(a, b))
    if isinstance(a, (int, float)) and isinstance(b, (int, float)) and not isinstance(a, bool) and not isinstance(b, bool):
        return abs(a - b) <= tol * max(1.0, abs(a), abs(b))
    return a == b


REPS_COLUMNS = ["option", "point", "rep", "config_id", "est", "lo", "hi", "prob", "effect_se"]
SUMMARY_COLUMNS = ["option", "point", "endpoint", "d", "shape_sd", "config", "method", "reps", "fitted", "failed", "decisions", "no_decision",
                   "rejection_rate_defined", "rejection_rate_all_replicates", "rejection_rate_all_replicates_mc_se",
                   "rejection_diff_vs_adj_trial_all_replicates", "rejection_diff_mc_se", "bias", "bias_mc_se", "rmse", "sd_estimate",
                   "mean_effect_se", "coverage", "mean_weight", "mean_kish_ess", "mean_trimmed_frac", "seconds_per_fit", "code_commit"]


def collect(out_dir: Path, reps: int) -> None:
    rows, checks, commits, reps_tabs = [], [], set(), []
    for c in points():
        oc = json.loads((out_dir / f"{c['cell_id']}.oc.json").read_text())
        ck = json.loads((out_dir / f"{c['cell_id']}.check.json").read_text())
        want = json.loads(json.dumps(spec_for(c, reps)))
        for key in ("seed", "reps", "scenario_parameters", "truth", "estimand", "execution", "rule", "reference_config", "benchmark_outputs", "ps_sam_version"):
            if not _same(oc["cell"].get(key), want[key]):                 # R writes 15 significant digits, Python 17
                raise SystemExit(f"{c['cell_id']}: {key} differs from the current design")
        if not _same([[r["config_id"], r["method_id"], r.get("params") or {}] for r in oc["results"]],
                     [[x["config_id"], x["method_id"], x["params"]] for x in want["configurations"]]):
            raise SystemExit(f"{c['cell_id']}: configurations (ids, methods or parameters) differ from the current design")
        if oc.get("reps") != reps or any(r["reps"] != reps or r["fitted"] + r["failed"] != reps for r in oc["results"]):
            raise SystemExit(f"{c['cell_id']}: replicate counts differ from the current design")
        commits.add(oc["cell"].get("code_commit")); commits.add(ck["code_commit"])
        rt = pd.read_csv(out_dir / f"{c['cell_id']}.reps.csv.gz")
        if len(rt) != reps * len(want["configurations"]):
            raise SystemExit(f"{c['cell_id']}: per-replicate table has {len(rt)} rows")
        reps_tabs.append(rt[REPS_COLUMNS[2:]].assign(option=c["option"], point=c["point"])[REPS_COLUMNS])
        tr = want["truth"]
        for r in oc["results"]:
            rows.append({"option": c["option"], "point": c["point"], "endpoint": oc["endpoint"], "d": tr["residual_drift"], "shape_sd": tr["shape_sd"],
                         "config": r["config_id"], "method": r["method_id"], "reps": r["reps"], "fitted": r["fitted"], "failed": r["failed"],
                         "decisions": r.get("decisions"), "no_decision": r.get("no_decision"), "rejection_rate_defined": r.get("rejection_rate_defined"),
                         "rejection_rate_all_replicates": r.get("rejection_rate_all_replicates"),
                         "rejection_rate_all_replicates_mc_se": r.get("rejection_rate_all_replicates_mc_se"),
                         "rejection_diff_vs_adj_trial_all_replicates": r.get("rejection_diff_vs_reference_all_replicates"),
                         "rejection_diff_mc_se": r.get("rejection_diff_all_replicates_mc_se"), "bias": r.get("bias"), "bias_mc_se": r.get("bias_mc_se"),
                         "rmse": r.get("rmse"), "sd_estimate": r.get("sd_estimate"), "mean_effect_se": r.get("mean_effect_se"), "coverage": r.get("coverage"),
                         "mean_weight": r.get("mean_weight"), "mean_kish_ess": r.get("mean_kish_ess"), "mean_trimmed_frac": r.get("mean_trimmed_frac"),
                         "seconds_per_fit": r["seconds"] / r["reps"], "code_commit": oc["cell"].get("code_commit")})
        s = ck["replicate_summaries"]; R = ck["reps"]
        t = scenario_truth(c["scenario_obj"]); cont = c["scenario_obj"].outcome == "continuous"
        truth_arm = {"mean_current_control": t["mean_control" if cont else "p_control"], "mean_current_treatment": t["mean_treatment" if cont else "p_treatment"],
                     "mean_external": t["historical_mean" if cont else "historical_p"][0]}
        row = {"option": c["option"], "point": c["point"], "endpoint": oc["endpoint"], "d": tr["residual_drift"], "shape_sd": tr["shape_sd"], "s_c": tr["s_c"]}
        for k, v in truth_arm.items():
            row[f"truth_{k}"] = v; row[f"realized_{k}"] = s[k]["mean"]; row[f"z_{k}"] = (s[k]["mean"] - v) / (s[k]["sd"] / math.sqrt(R))
        row.update({"mean_e_h": s["e_h"]["mean"], "z_e_h": s["e_h"]["mean"] / (s["e_h"]["sd"] / math.sqrt(R)), "sd_e_h": s["e_h"]["sd"],
                    "sd_e_h_theory": ck["history_residual_sd_theory"], "mean_oracle_residual_shift": s["oracle_residual_shift"]["mean"],
                    "mean_transported_residual": s["transported_residual"]["mean"], "ps_rms_logit_error": s["ps_rms_logit_error"]["mean"],
                    **{f"{k}": s[k]["mean"] for k in s if k.startswith("smd_")},
                    "seconds_generation": ck["seconds"]["generation"], "seconds_checks": ck["seconds"]["checks"], "seconds_fits": ck["seconds"]["fits_end_to_end"]})
        checks.append(row)
    if len(commits) != 1 or any("dirty" in str(x) or x in (None, "unknown") for x in commits):
        raise SystemExit(f"results must come from one committed revision, got {sorted(map(str, commits))}")
    DEST.mkdir(parents=True, exist_ok=True)
    for name, tab in (("smoke_summary.csv", pd.DataFrame(rows, columns=SUMMARY_COLUMNS)), ("smoke_checks.csv", pd.DataFrame(checks))):
        num = tab.select_dtypes("number").columns.difference(["reps", "fitted", "failed", "decisions", "no_decision"])
        tab[num] = tab[num].apply(lambda col: col.map(lambda v: float(f"{v:.6g}") if pd.notna(v) else v))
        tab.to_csv(DEST / name, index=False)
    # per-replicate paired outcomes (every configuration on the same replicates): decisions can be recomputed at any
    # threshold (prob = Phi(z) for the Wald rules) and paired gains bounded later without refitting
    pd.concat(reps_tabs, ignore_index=True).to_csv(DEST / "smoke_reps.csv.gz", index=False, compression={"method": "gzip", "mtime": 0})
    print(f"wrote {DEST.relative_to(REPO_ROOT)}: smoke_summary.csv ({len(rows)} rows), smoke_checks.csv ({len(checks)} rows), smoke_reps.csv.gz, code {sorted(commits)}")


if __name__ == "__main__":
    cmd = sys.argv[1] if len(sys.argv) > 1 else "tasks"
    if cmd == "tasks":
        for i, c in enumerate(points()):
            print(i, c["option"], c["point"])
    elif cmd == "run":
        sys.exit(run_point(int(sys.argv[2]), Path(sys.argv[3]), int(sys.argv[4]) if len(sys.argv) > 4 else 200))
    elif cmd == "collect":
        collect(Path(sys.argv[2]), int(sys.argv[3]) if len(sys.argv) > 3 else 200)
    else:
        raise SystemExit(__doc__)
