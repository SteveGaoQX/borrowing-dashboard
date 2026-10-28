"""Calibrated comparison of the continuous methods (docs/design/OC_CONTINUOUS.md, section 9).

Steve (2026-10-27): compare the methods at a matched type I error by tuning each method's hyperparameter. Criterion: the
largest type I error over the drifts within +-0.5 current-control SDs <= 0.05 (fixed history, threshold 0.975). For each
history, current-control size and method, the setting chosen is the one with the highest power at drift 0 (effect
0.4 SD) among the settings that meet the criterion; no_borrow is the baseline. The selection uses the same replicates as
the reported power (2,000 per cell), so the chosen power is slightly optimistic; the MC SEs are reported.
A setting qualifies only with a type I error at every PLANNED drift of the window (the generator's DRIFTS, not the drifts
that happen to be in the CSV: a whole missing scenario would otherwise go unnoticed) and a power at drift 0. A method none
of whose settings qualifies is reported with its least-inflated setting among those with complete null results ("no
setting met the cap"), or as "no complete results".
Reads examples/oc_full/<grid>/oc_summary.csv (scripts/collect_oc.py on the --calibration bundle of
scripts/make_oc_grid_continuous.py) and writes <grid>/calibration.csv (Steve's criterion; another --cap / --drift writes
calibration_cap<cap>_drift<drift>.csv, a sensitivity check, so the committed file is never overwritten).
Usage: python scripts/calibrate_oc.py [continuous_calib_v1] [--cap 0.05] [--drift 0.5]"""
import argparse, importlib.util
from pathlib import Path
import pandas as pd
from dynborrow import REPO_ROOT

METHOD_ORDER = ["NO_BORROW", "PP_FIXED", "RMAP", "SAM", "TEST_THEN_POOL", "DISCOUNT_PRIOR", "NPP", "COMMENSURATE", "PSCL", "PS_SAM"]   # the last two: scripts/calibrate_oc_covariate.py
KEYS = ["history", "n_control", "config"]
GROUP = ["history", "n_control", "method"]


def planned_drifts(drift: float) -> tuple:
    spec = importlib.util.spec_from_file_location("_oc_grid", Path(__file__).with_name("make_oc_grid_continuous.py"))
    grid = importlib.util.module_from_spec(spec); spec.loader.exec_module(grid)
    return tuple(d for d in grid.DRIFTS if abs(d) <= drift + 1e-9)


def calibrate(df: pd.DataFrame, cap: float = 0.05, drift: float = 0.5, required_drifts=None) -> pd.DataFrame:
    need = frozenset(round(d, 9) for d in (planned_drifts(drift) if required_drifts is None else required_drifts))
    df = df[(df.current_sd == "sampled") & (df.hist_shift_sd.abs() <= drift + 1e-9)]
    inventory = df[KEYS + ["method"]].drop_duplicates(KEYS)          # every setting, with or without usable results
    null = df[(df.effect_sd == 0) & df.rejection_rate.notna()]       # an all-failed setting has no finite rate
    worst = null.loc[null.groupby(KEYS).rejection_rate.idxmax(), KEYS + ["rejection_rate", "rejection_rate_mc_se", "hist_shift_sd"]]
    worst = worst.rename(columns={"rejection_rate": "max_type1", "rejection_rate_mc_se": "max_type1_mc_se", "hist_shift_sd": "max_type1_drift"})
    done = null.groupby(KEYS).hist_shift_sd.agg(lambda s: frozenset(round(x, 9) for x in s)).rename("drifts_done")
    pw = df[(df.effect_sd > 0) & (df.hist_shift_sd.abs() < 1e-9) & df.rejection_rate.notna()][
        KEYS + ["rejection_rate", "rejection_rate_mc_se", "rejection_diff_vs_reference", "rejection_diff_mc_se"]]
    pw = pw.rename(columns={"rejection_rate": "power_drift0", "rejection_rate_mc_se": "power_mc_se",
                            "rejection_diff_vs_reference": "power_gain_vs_no_borrow", "rejection_diff_mc_se": "power_gain_mc_se"})
    tab = inventory.merge(worst, on=KEYS, how="left").merge(pw, on=KEYS, how="left").join(done, on=KEYS)
    tab["null_complete"] = [isinstance(s, frozenset) and need <= s for s in tab.drifts_done]
    tab["meets_cap"] = tab.null_complete & (tab.max_type1 <= cap) & tab.power_drift0.notna()
    tab = tab.drop(columns="drifts_done")
    ok = tab[tab.meets_cap]
    chosen = ok.loc[ok.groupby(GROUP).power_drift0.idxmax()].assign(status="meets the cap")
    rest = []
    for key, g in tab.groupby(GROUP):
        if key in set(map(tuple, chosen[GROUP].values)):
            continue
        complete = g[g.null_complete]
        if len(complete):   # least-inflated setting, flagged
            rest.append(complete.loc[[complete.max_type1.idxmin()]].assign(status="no setting met the cap"))
        else:
            rest.append(g.iloc[[0]][GROUP].assign(status="no complete results"))
    chosen = pd.concat([chosen, *rest])
    chosen = chosen.join(tab.groupby(GROUP).config.count().rename("settings_tried"), on=GROUP)
    chosen = chosen.join(ok.groupby(GROUP).config.count().rename("settings_meeting_cap"), on=GROUP)
    chosen["settings_meeting_cap"] = chosen.settings_meeting_cap.fillna(0).astype(int)
    chosen["method"] = pd.Categorical(chosen.method, METHOD_ORDER, ordered=True)
    return chosen.sort_values(GROUP).reset_index(drop=True)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("grid", nargs="?", default="continuous_calib_v1")
    ap.add_argument("--cap", type=float, default=0.05)
    ap.add_argument("--drift", type=float, default=0.5)
    a = ap.parse_args()
    dest = REPO_ROOT / "examples" / "oc_full" / a.grid
    chosen = calibrate(pd.read_csv(dest / "oc_summary.csv"), a.cap, a.drift)
    name = "calibration.csv" if (a.cap, a.drift) == (0.05, 0.5) else f"calibration_cap{a.cap:g}_drift{a.drift:g}.csv"
    chosen.to_csv(dest / name, index=False)
    pd.set_option("display.width", 200)
    for (h, n), sub in chosen.groupby(["history", "n_control"], sort=False):
        print(f"\n{h}, n_c = {n}: settings with the largest type I error over |drift| <= {a.drift} SD at most {a.cap}; the highest power at drift 0")
        print(sub[["method", "config", "max_type1", "max_type1_drift", "power_drift0", "power_mc_se", "power_gain_vs_no_borrow", "settings_meeting_cap", "status"]]
              .to_string(index=False, float_format=lambda x: f"{x:.3f}"))
    print(f"\nwrote {(dest / name).relative_to(REPO_ROOT)}")


if __name__ == "__main__":
    main()
