"""PS_SAM on continuous data with the register defaults other than delta (trim [0.1, 0.9], the plan's vague component)
and prior odds below 0.01, at the matched-type-I criterion of examples/oc_full/covariate_calib_v1 (B4 todo: on
2026-10-29 the odds went down to 0.01 and the best setting still had a largest type I error of 0.0685-0.0785).

Same design as scripts/calibrate_oc_covariate.py (that module supplies the histories, scenarios, seeds, estimand and the
R driver): the two continuous histories, the nine drifts -0.5 ... +0.5 SD under the null and the power scenario (drift 0,
effect 0.4 SD), 2,000 replicates, threshold 0.975. Settings: delta in {0.1, 0.2, 0.35, 0.5} SDs x prior odds in
{0.003, 0.001, 0.0003, 0.0001}, plus no_borrow. Each scenario is run twice: on the calibration seeds (the same current
trials as covariate_calib_v1, so its no_borrow rows must equal the committed ones) and on the validation seeds
(+500,000, fresh data, every replicate's decision saved).

    python scripts/calibrate_oc_covariate_low_odds.py tasks
    python scripts/calibrate_oc_covariate_low_odds.py run <index> <out_dir> [reps=2000]
    python scripts/calibrate_oc_covariate_low_odds.py collect <out_dir> [reps=2000]
collect writes examples/oc_full/covariate_calib_v1/low_odds/: oc_summary_low_odds.csv (the new calibration rows),
calibration_ps_sam_odds_low.csv (the criterion over the committed default-trim / plan-vague ladder plus these odds) and
validation_low_odds.csv (each new setting on the validation seeds).
Cannon (Harvard FASRC): examples/oc_full/covariate_calib_v1/low_odds/cannon_setup.sh and cannon.slurm. Without git
(a bundle made by git archive), the commit recorded with the results is read from the bundle's COMMIT file.
"""
import importlib.util
import json
import math
import os
import sys
from pathlib import Path

import pandas as pd

_spec = importlib.util.spec_from_file_location("_cov_calib", Path(__file__).with_name("calibrate_oc_covariate.py"))
base = importlib.util.module_from_spec(_spec); _spec.loader.exec_module(base)

LOW_ODDS = (0.003, 0.001, 0.0003, 0.0001)
FAMILY = "ps_sam_odds_low_t10"
ENDPOINT = "continuous"
DEST = base.DEST / "low_odds"
DEFAULT_LADDER = r"ps_sam_d[0-9.]+sd_t10(_o[0-9.]+)?"      # PS_SAM, default trim, the plan's vague component


def _commit() -> str:
    f = base.REPO_ROOT / "COMMIT"
    if f.exists() and not (base.REPO_ROOT / ".git").exists():
        return f.read_text().strip()
    return _orig_commit()


_orig_commit = base._run_oc().code_commit
base._run_oc().code_commit = _commit


def configurations(name: str) -> list[dict]:
    h = base.history(ENDPOINT, name)
    cfgs = [{"config_id": "no_borrow", "method_id": "NO_BORROW", "params": {"engine": "analytic"}}]
    for k in base.ODDS_DELTA_SD:
        for o in LOW_ODDS:
            cfgs.append({"config_id": f"ps_sam_d{k:g}sd_t10_o{o:g}", "method_id": "PS_SAM",
                         "params": {"delta": round(k * h["sd"], 8), "trim": base.TRIMS["t10"], "prior_odds": o, "nf_prior": base.plan_vague(h)}})
    return cfgs


def tasks() -> list[dict]:
    out = []
    for kind, offset, prefix in (("calibration", 0, ""), ("validation", base.VALIDATION_SEED_OFFSET, "val_")):
        for name in base.HISTORIES[ENDPOINT]:
            for drift, eff in [(d, 0.0) for d in base.DRIFTS] + [(0.0, base.EFFECT_SD)]:
                out.append({"endpoint": ENDPOINT, "history": name, "drift": drift, "effect_sd": eff, "family": FAMILY,
                            "kind": kind, "seed_offset": offset, "configurations": configurations(name),
                            "task_id": f"{prefix}{ENDPOINT}_{name}_s{drift:+g}_e{eff:g}_{FAMILY}"})
    return out


def _load(t: dict, out_dir: Path, reps: int) -> dict:
    f = out_dir / f"{t['task_id']}.oc.json"
    if not f.exists():
        raise SystemExit(f"missing {f}")
    oc = json.loads(f.read_text())
    try:
        base.check_result(t, oc, reps)
    except ValueError as e:
        raise SystemExit(f"{f.name}: {e}")
    return oc


def collect(out_dir: Path, reps: int) -> None:
    DEST.mkdir(parents=True, exist_ok=True)
    rows, commits = [], set()
    for t in [t for t in tasks() if t["kind"] == "calibration"]:
        oc = _load(t, out_dir, reps); commits.add(oc["cell"].get("code_commit"))
        rows += [base.summary_row(t, oc, r) for r in oc["results"]]
    base.check_commits(commits)
    new = base.gains_all_replicates(pd.DataFrame(rows))
    old = pd.read_csv(base.DEST / "oc_summary.csv")
    if "ps_sam_version" not in old or set(old.ps_sam_version.astype(str)) != {base.PS_SAM_VERSION}:
        raise SystemExit(f"oc_summary.csv was made before PS_SAM {base.PS_SAM_VERSION}; rerun the base calibration (run + collect) first")
    old = old[(old.endpoint == ENDPOINT) & ((old.method == "NO_BORROW") | old.config.str.fullmatch(DEFAULT_LADDER))]
    old = old.drop_duplicates(["history", "hist_shift_sd", "effect_sd", "config"])
    # the calibration seeds are covariate_calib_v1's: no_borrow must give the committed numbers (stored to 6 digits)
    key = ["history", "hist_shift_sd", "effect_sd"]; cols = ["rejection_rate", "bias", "rmse", "coverage", "mean_interval_width"]
    a = new[new.config == "no_borrow"].set_index(key)[cols].sort_index()
    b = old[old.config == "no_borrow"].set_index(key)[cols].sort_index()
    worst = float(((a - b.loc[a.index]).abs() / b.loc[a.index].abs().clip(lower=1e-12)).max().max())
    print(f"no_borrow on the calibration seeds vs the committed covariate_calib_v1: largest relative difference {worst:.2e}")
    if worst > 1e-5 and reps == 2000:
        raise SystemExit("the calibration replicates are not those of covariate_calib_v1")
    new = base._round(new)
    new.to_csv(DEST / "oc_summary_low_odds.csv", index=False)
    both = pd.concat([old, new[new.method == "PS_SAM"]], ignore_index=True)
    cal = base._calibrate_module().calibrate(both, required_drifts=base.DRIFTS)
    cal = cal[cal.method == "PS_SAM"].assign(ladder="delta x prior odds incl. 0.003-0.0001 (default trim, the plan's vague component)",
                                             ps_sam_version=base.PS_SAM_VERSION)
    cal.to_csv(DEST / "calibration_ps_sam_odds_low.csv", index=False)
    # every new setting on the validation seeds: largest type I error over the drifts, power, paired gain over no_borrow
    dec, vrows, vcommits = {}, [], set()
    for t in [t for t in tasks() if t["kind"] == "validation"]:
        oc = _load(t, out_dir, reps); vcommits.add(oc["cell"].get("code_commit"))
        rt = pd.read_csv(out_dir / f"{t['task_id']}.reps.csv.gz")
        for r in oc["results"]:
            row = base.summary_row(t, oc, r)
            d = rt[rt.config_id == r["config_id"]].set_index("rep").prob
            if sorted(d.index) != list(range(1, reps + 1)):
                raise SystemExit(f"{t['task_id']}: replicates of {r['config_id']} incomplete in the per-replicate file")
            dec[(t["history"], t["drift"], t["effect_sd"], r["config_id"])] = base.check_saved_decisions(d, row)
            vrows.append(row)
    base.check_commits(vcommits)
    v = pd.DataFrame(vrows); out = []
    for (hist, cfg), g in v.groupby(["history", "config"], sort=False):
        null = g[g.effect_sd == 0]; pw = g[g.effect_sd > 0].iloc[0]; w = null.loc[null.rejection_rate.idxmax()]
        name = hist.split("_", 1)[1]
        diff = dec[(name, 0.0, base.EFFECT_SD, cfg)] - dec[(name, 0.0, base.EFFECT_SD, "no_borrow")]
        c = cal[(cal.history == hist) & (cal.config == cfg)]
        out.append({"history": hist, "method": pw.method, "config": cfg, "chosen_in_calibration": bool(len(c)),
                    "max_type1_validation": w.rejection_rate, "max_type1_drift_validation": w.hist_shift_sd,
                    "max_type1_mc_se": w.rejection_rate_mc_se, "power_validation": pw.rejection_rate, "power_mc_se": pw.rejection_rate_mc_se,
                    "power_gain_vs_no_borrow": diff.mean(), "power_gain_mc_se": diff.std(ddof=1) / math.sqrt(len(diff)),
                    "code_commit": pw.code_commit})
    base._round(pd.DataFrame(out)).to_csv(DEST / "validation_low_odds.csv", index=False)
    pd.set_option("display.width", 220)
    print(cal[["history", "config", "max_type1", "max_type1_drift", "power_drift0", "power_mc_se", "settings_tried",
               "settings_meeting_cap", "status"]].to_string(index=False, float_format=lambda x: f"{x:.4f}"))
    print(pd.read_csv(DEST / "validation_low_odds.csv").to_string(index=False, float_format=lambda x: f"{x:.4f}"))


if __name__ == "__main__":
    cmd = sys.argv[1] if len(sys.argv) > 1 else "tasks"
    if cmd == "tasks":
        for i, t in enumerate(tasks()):
            print(i, t["task_id"], len(t["configurations"]), "configurations")
    elif cmd == "run":
        reps = int(sys.argv[4]) if len(sys.argv) > 4 else 2000; t = tasks()[int(sys.argv[2])]
        sys.exit(base._run(t, Path(sys.argv[3]), reps, reps_out=t["kind"] == "validation"))
    elif cmd == "collect":
        collect(Path(sys.argv[2]), int(sys.argv[3]) if len(sys.argv) > 3 else 2000)
    else:
        raise SystemExit(__doc__)
