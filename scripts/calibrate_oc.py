"""Calibrated comparison of the continuous methods (docs/design/OC_CONTINUOUS.md, section 9).

Steve (2026-10-27): compare the methods at a matched type I error by tuning each method's hyperparameter. Criterion: the
largest type I error over the drifts within +-0.5 current-control SDs <= 0.05 (fixed history, threshold 0.975). For each
history, current-control size and method, the setting chosen is the one with the highest power at drift 0 (effect
0.4 SD) among the settings that meet the criterion; no_borrow is the baseline. The selection uses the same replicates as
the reported power (2,000 per cell), so the chosen power is slightly optimistic; the MC SEs are reported.
Reads examples/oc_full/<grid>/oc_summary.csv (scripts/collect_oc.py on the --calibration bundle of
scripts/make_oc_grid_continuous.py) and writes <grid>/calibration.csv (Steve's criterion; another --cap / --drift writes
calibration_cap<cap>_drift<drift>.csv, a sensitivity check, so the committed file is never overwritten).
Usage: python scripts/calibrate_oc.py [continuous_calib_v1] [--cap 0.05] [--drift 0.5]"""
import argparse
import pandas as pd
from dynborrow import REPO_ROOT

METHOD_ORDER = ["NO_BORROW", "PP_FIXED", "RMAP", "SAM", "TEST_THEN_POOL", "DISCOUNT_PRIOR", "NPP", "COMMENSURATE"]


def calibrate(df: pd.DataFrame, cap: float = 0.05, drift: float = 0.5) -> pd.DataFrame:
    df = df[(df.current_sd == "sampled") & (df.hist_shift_sd.abs() <= drift + 1e-9)]
    null = df[df.effect_sd == 0]
    worst = null.loc[null.groupby(["history", "n_control", "config"]).rejection_rate.idxmax(),
                     ["history", "n_control", "config", "method", "rejection_rate", "rejection_rate_mc_se", "hist_shift_sd"]]
    worst = worst.rename(columns={"rejection_rate": "max_type1", "rejection_rate_mc_se": "max_type1_mc_se", "hist_shift_sd": "max_type1_drift"})
    pw = df[(df.effect_sd > 0) & (df.hist_shift_sd.abs() < 1e-9)][["history", "n_control", "config", "rejection_rate", "rejection_rate_mc_se",
                                                                  "rejection_diff_vs_reference", "rejection_diff_mc_se"]]
    pw = pw.rename(columns={"rejection_rate": "power_drift0", "rejection_rate_mc_se": "power_mc_se",
                            "rejection_diff_vs_reference": "power_gain_vs_no_borrow", "rejection_diff_mc_se": "power_gain_mc_se"})
    # a setting qualifies only with a finite type I error at every null drift of its (history, n_c): a missing cell
    # (e.g. collected with --allow-incomplete) could hide the largest one
    fin = null[null.rejection_rate.notna()]
    n_cells = fin.groupby(["history", "n_control", "config"]).hist_shift_sd.nunique().rename("null_drifts")
    need = null.groupby(["history", "n_control"]).hist_shift_sd.nunique().rename("null_drifts_required")
    tab = worst.merge(pw, on=["history", "n_control", "config"]).join(n_cells, on=["history", "n_control", "config"]).join(need, on=["history", "n_control"])
    tab["meets_cap"] = (tab.max_type1 <= cap) & (tab.null_drifts == tab.null_drifts_required) & tab.power_drift0.notna()
    ok = tab[tab.meets_cap]
    chosen = ok.loc[ok.groupby(["history", "n_control", "method"]).power_drift0.idxmax()].copy()
    n_settings = tab.groupby(["history", "n_control", "method"]).config.count().rename("settings_tried")
    n_ok = ok.groupby(["history", "n_control", "method"]).config.count().rename("settings_meeting_cap")
    chosen = chosen.join(n_settings, on=["history", "n_control", "method"]).join(n_ok, on=["history", "n_control", "method"])
    missing = set(map(tuple, tab[["history", "n_control", "method"]].drop_duplicates().values)) - set(map(tuple, chosen[["history", "n_control", "method"]].values))
    if missing:   # a method none of whose settings meets the cap: report its least-inflated setting, flagged
        least = tab.loc[tab.groupby(["history", "n_control", "method"]).max_type1.idxmin()]
        least = least[[tuple(x) in missing for x in least[["history", "n_control", "method"]].values]]
        chosen = pd.concat([chosen, least.assign(settings_tried=None, settings_meeting_cap=0)])
    chosen["method"] = pd.Categorical(chosen.method, METHOD_ORDER, ordered=True)
    return chosen.sort_values(["history", "n_control", "method"]).reset_index(drop=True)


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
        print(sub[["method", "config", "max_type1", "max_type1_drift", "power_drift0", "power_mc_se", "power_gain_vs_no_borrow", "settings_meeting_cap"]]
              .to_string(index=False, float_format=lambda x: f"{x:.3f}"))
    print(f"\nwrote {(dest / name).relative_to(REPO_ROOT)}")


if __name__ == "__main__":
    main()
