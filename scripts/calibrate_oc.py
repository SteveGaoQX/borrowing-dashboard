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

Track-S binary grids (2026-10-31, docs/design/BENCHMARK_TRACK_S_BINARY.md; scripts/make_oc_grid.py --calibration) use the
same selection with three additions: the error budget --cap is an argument of the selection only, so the stored
screening results are reselected at any budget (0.025 / 0.05 / 0.08) without new fits; --slack s screens with a margin
(a setting qualifies if its largest observed type I error is at most cap - s, so that the frozen choice has room to pass
certification, scripts/certify_calibration.py); every ladder ends in its zero-borrowing limit, and for SAM and NPP, whose
limit is the no-borrowing analysis itself, the no_borrow row joins their ladder as <method>_zero_limit (config_run names
the configuration actually run). The NO_BORROW group is the trial-only reference family R2 (the no-borrowing analysis
with its posterior-probability threshold on a ladder; its 0.975 member is R1): its row is R2's choice at the same budget,
and every row carries both references (r1_*, r2_*) and the gains over them (power_gain_vs_no_borrow is the paired gain
over R1; gain_vs_r2 is unpaired on screening data, the paired one comes from the evaluation run). Histories whose window
is unavailable (refused.csv next to the summary) are listed with that status. ladder_outcome says, per method and
budget, whether no setting qualified, every setting qualified, the choice sits at an end of the ladder's declared domain,
or inside it; these are reported as outcomes, never repaired by adding points or by moving the 0.975 threshold.
--r2-step d (needs reps_scores.csv.gz, scripts/collect_oc.py with REPS_OUT=1) retunes R2 on a threshold grid of step d
between the ladder's ends from the stored replicate-level scores, without refitting; the added members are nb_s<t>.
Output name: calibration_cap<cap>_drift<drift>[_slack<s>][_r2step<d>].csv.
Usage: python scripts/calibrate_oc.py [continuous_calib_v1] [--cap 0.05] [--drift 0.5] [--slack 0 | --slack-fraction 0.2] [--r2-step 0.001]"""
import argparse, importlib.util
from pathlib import Path
import pandas as pd
from dynborrow import REPO_ROOT

METHOD_ORDER = ["NO_BORROW", "PP_FIXED", "RMAP", "SAM", "TEST_THEN_POOL", "DISCOUNT_PRIOR", "NPP", "COMMENSURATE", "PSCL", "PS_SAM"]   # the last two: scripts/calibrate_oc_covariate.py
KEYS = ["history", "n_control", "config"]
GROUP = ["history", "n_control", "method"]


def planned_drifts(drift: float, endpoint: str = "continuous") -> tuple:
    if endpoint == "binary":   # Track S: the window drifts of src/dynborrow/sim/track_s_binary.py
        from dynborrow.sim import track_s_binary as ts
        return tuple(d for d in ts.WINDOW_DRIFTS if abs(d) <= drift + 1e-9)
    spec = importlib.util.spec_from_file_location("_oc_grid", Path(__file__).with_name("make_oc_grid_continuous.py"))
    grid = importlib.util.module_from_spec(spec); spec.loader.exec_module(grid)
    return tuple(d for d in grid.DRIFTS if abs(d) <= drift + 1e-9)


def with_zero_limits(df: pd.DataFrame, aliases: dict) -> pd.DataFrame:
    """Add each aliased method's zero-borrowing limit: the rows of the configuration it reduces to (no_borrow), relabelled
    as that method's setting <method>_zero_limit; config_run keeps the configuration that was actually run."""
    df = df.assign(config_run=df.config)
    add = [df[df.config == c].assign(method=m, config=f"{m.lower()}_zero_limit") for m, c in aliases.items()
           if m in set(df.method) and c in set(df.config)]
    return pd.concat([df, *add], ignore_index=True)


def calibrate(df: pd.DataFrame, cap: float = 0.05, drift: float = 0.5, required_drifts=None, slack: float = 0.0,
              zero_limit_aliases: dict | None = None, references: bool = False) -> pd.DataFrame:
    need = frozenset(round(d, 9) for d in (planned_drifts(drift) if required_drifts is None else required_drifts))
    keep = df.hist_shift_sd.abs() <= drift + 1e-9
    if "current_sd" in df:   # continuous grids: the known-SD benchmark block is not part of the comparison
        keep &= df.current_sd == "sampled"
    df = df[keep]
    if zero_limit_aliases:
        df = with_zero_limits(df, zero_limit_aliases)
    extra = [c for c in ("config_run", "rule_probability") if c in df]
    inventory = df[KEYS + ["method"] + extra].drop_duplicates(KEYS)  # every setting, with or without usable results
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
    tab["meets_cap"] = tab.null_complete & (tab.max_type1 <= round(cap - slack, 12)) & tab.power_drift0.notna()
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
    chosen = chosen.sort_values(GROUP).reset_index(drop=True)
    return add_references(chosen, tab, cap, slack) if references else chosen


def r2_from_scores(df: pd.DataFrame, scores: pd.DataFrame, thresholds) -> pd.DataFrame:
    """Rows of trial-only members at further thresholds, computed from the stored replicate-level posterior probabilities
    of the screening replicates (every member shares them; only the threshold differs). Same definitions as the
    simulator: the rate over the replicates with a decision, and the paired difference with no_borrow at 0.975."""
    sc = scores[(scores.stage == "screen") & (scores.config == "no_borrow")]
    base = df[df.config == "no_borrow"].set_index("scenario")
    missing = set(base.index) - set(sc.scenario)
    if missing:   # checked first: a scores file without these screening replicates must not fall back to the stored ladder
        raise SystemExit(f"{len(missing)} screening scenarios have no stored scores; R2 cannot be retuned on them")
    have = set(df[df.method == "NO_BORROW"].rule_probability.round(6))
    members = df[df.method == "NO_BORROW"].groupby("scenario")
    rows = []
    for sid, g in sc.groupby("scenario"):
        b = base.loc[sid]; p = g.prob[g.prob.notna()].to_numpy()
        ref = p > 0.975
        # the scores must be this summary's replicates: as many as attempted, and every stored member's rate exactly
        if ("attempted" in b and pd.notna(b["attempted"]) and len(g) != b["attempted"]) or any(abs((p > m.rule_probability).mean() - m.rejection_rate) > 1e-12 for m in members.get_group(sid).itertuples()):
            raise SystemExit(f"{sid}: the stored replicate-level scores do not reproduce this summary (another run?); recollect with REPS_OUT=1")
        for t in thresholds:
            if round(t, 6) in have:
                continue
            rej = p > t; d = rej.astype(float) - ref
            rows.append({**b.to_dict(), "scenario": sid, "config": f"nb_s{t:g}", "rule_probability": t, "rejection_rate": rej.mean(),
                         "rejection_rate_mc_se": (rej.mean() * (1 - rej.mean()) / len(p)) ** 0.5, "rejection_diff_vs_reference": d.mean(),
                         "rejection_diff_mc_se": d.std(ddof=1) / len(p) ** 0.5 if len(p) > 1 else float("nan"), "seconds": 0.0})
    return pd.concat([df, pd.DataFrame(rows)], ignore_index=True) if rows else df


def ladder_outcomes(chosen: pd.DataFrame, tab: pd.DataFrame) -> list:
    """Per chosen row: no qualifying setting / every setting qualifies / chosen at an end of the ladder's declared domain
    (its most-borrowing setting, or its declared zero-borrowing limit) / at an end of a truncated ladder (the screening ran
    a subset, --configs) / interior. The declared order is track_s_binary.calibration_configurations (most borrowing
    first) and the zero limits are track_s_binary.ZERO_LIMITS; for R2 the ends are its highest and lowest thresholds tried."""
    from dynborrow.sim import track_s_binary as ts
    order = {}
    for c in ts.calibration_configurations():
        order.setdefault(c["method_id"], []).append(c["config_id"])
    zero = {m: (f"{m.lower()}_zero_limit" if c == "no_borrow" else c) for m, c in ts.ZERO_LIMITS.items()}
    out = []
    for r in chosen.itertuples():
        if r.status != "meets the cap":
            out.append("no qualifying setting" if r.status == "no setting met the cap" else r.status)
            continue
        if r.settings_meeting_cap == r.settings_tried:
            out.append("every setting qualifies (domain boundary reached)")
            continue
        if r.method == "NO_BORROW":
            tried = tab[(tab.history == r.history) & (tab.n_control == r.n_control) & (tab.method == "NO_BORROW")].rule_probability
            end = "lowest" if r.rule_probability == tried.min() else "highest" if r.rule_probability == tried.max() else None
            out.append(f"chosen at the {end} threshold of the ladder" if end else "interior")
            continue
        m = str(r.method); declared = order.get(m, [])
        tried = tab[(tab.history == r.history) & (tab.n_control == r.n_control) & (tab.method == r.method)].config.tolist()
        ranked = [c for c in declared + [zero.get(m)] if c in tried]
        if declared and r.config == declared[0]:
            out.append("chosen at the most-borrowing end of the ladder")
        elif r.config == zero.get(m):
            out.append("chosen at the zero-borrowing end of the ladder")
        elif ranked and r.config == ranked[0]:
            out.append("chosen at the most-borrowing setting tried (ladder truncated)")
        elif ranked and r.config == ranked[-1]:
            out.append("chosen at the least-borrowing setting tried (ladder truncated)")
        else:
            out.append("interior")
    return out


def add_references(chosen: pd.DataFrame, tab: pd.DataFrame, cap: float, slack: float) -> pd.DataFrame:
    """Both trial-only references on every row: R1 = no_borrow at the 0.975 rule, R2 = the NO_BORROW family's choice at
    the same budget (its row in `chosen`), with their largest type I error and power at drift 0, and the gains over them."""
    on = ["history", "n_control"]
    r1 = tab[(tab.config == "no_borrow") & (tab.method == "NO_BORROW")][on + ["max_type1", "power_drift0"]]
    r1 = r1.rename(columns={"max_type1": "r1_max_type1", "power_drift0": "r1_power"})
    r2 = chosen[chosen.method == "NO_BORROW"][on + ["config", "rule_probability", "status", "max_type1", "power_drift0"]]
    r2 = r2.rename(columns={"config": "r2_config", "rule_probability": "r2_rule_probability", "status": "r2_status",
                            "max_type1": "r2_max_type1", "power_drift0": "r2_power"})
    out = chosen.merge(r1, on=on, how="left").merge(r2, on=on, how="left")
    out["gain_vs_r2"] = (out.power_drift0 - out.r2_power).where(out.r2_status == "meets the cap")   # no R2 at this budget: no gain
    out["ladder_outcome"] = ladder_outcomes(out, tab)
    out.insert(0, "role", ["trial-only reference R2" if m == "NO_BORROW" else "borrowing method" for m in out.method])
    # R1 (the 0.975 rule) is one candidate of R2's ladder and a labelled, uncalibrated orientation point; gains are
    # claimed only over the same-budget R2
    out.insert(0, "slack", slack)
    out.insert(0, "cap", cap)
    return out


def refused_rows(path: Path) -> pd.DataFrame | None:
    """Histories the screening grid skipped (window unavailable), one row each, for the calibration output."""
    if not path.exists():
        return None
    ref = pd.read_csv(path)
    if ref.empty:
        return None
    first = ref.groupby("history", sort=True).first().reset_index()
    return pd.DataFrame({"history": first.history, "status": first.status + ": " + first.reason})


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("grid", nargs="?", default="continuous_calib_v1")
    ap.add_argument("--cap", type=float, default=0.05, help="the error budget of the selection")
    ap.add_argument("--drift", type=float, default=0.5)
    ap.add_argument("--slack", type=float, default=0.0, help="screening margin: qualify if the largest observed type I error is <= cap - slack")
    ap.add_argument("--slack-fraction", type=float, default=None, help="slack = this fraction of the cap (the protocol's per-cap slack, reference 0.2); overrides --slack")
    ap.add_argument("--r2-step", type=float, default=None, help="Track S: retune R2 on a threshold grid of this step from reps_scores.csv.gz")
    a = ap.parse_args()
    if a.slack_fraction is not None:
        a.slack = round(a.cap * a.slack_fraction, 10)
    dest = REPO_ROOT / "examples" / "oc_full" / a.grid
    df = pd.read_csv(dest / "oc_summary.csv")
    binary = "track" in df and (df.track == "S").all()
    if binary:
        from dynborrow.sim import track_s_binary as ts
        if a.r2_step:
            df = r2_from_scores(df, pd.read_csv(dest / "reps_scores.csv.gz"), ts.r2_grid(a.r2_step))
        chosen = calibrate(df, a.cap, a.drift, planned_drifts(a.drift, "binary"), a.slack, ts.ZERO_LIMIT_ALIASES, references=True)
        skipped = refused_rows(dest / "refused.csv")
        if skipped is not None:
            chosen = pd.concat([chosen, skipped.assign(cap=a.cap, slack=a.slack)], ignore_index=True)
    else:
        chosen = calibrate(df, a.cap, a.drift, slack=a.slack)
    name = ("calibration.csv" if (a.cap, a.drift, a.slack) == (0.05, 0.5, 0.0) and not a.r2_step
            else f"calibration_cap{a.cap:g}_drift{a.drift:g}" + (f"_slack{a.slack:g}" if a.slack else "") + (f"_r2step{a.r2_step:g}" if a.r2_step else "") + ".csv")
    chosen.to_csv(dest / name, index=False)
    pd.set_option("display.width", 220)
    cols = ["method", "config", "max_type1", "max_type1_drift", "power_drift0", "power_mc_se", "power_gain_vs_no_borrow", "settings_meeting_cap", "status"]
    if binary:
        cols = ["method", "config", "max_type1", "power_drift0", "power_gain_vs_no_borrow", "gain_vs_r2", "settings_meeting_cap", "status"]
    for (h, n), sub in chosen.dropna(subset=["n_control"]).groupby(["history", "n_control"], sort=False):
        if not binary:
            print(f"\n{h}, n_c = {n}: settings with the largest type I error over |drift| <= {a.drift} SD at most {a.cap}; the highest power at drift 0")
        else:
            print(f"\n{h}, n_c = {n:g}: settings with the largest type I error over |drift| <= {a.drift} SD at most {a.cap} - {a.slack} (slack); the highest power at drift 0")
            r = sub.iloc[0]
            print(f"  R1 (no borrowing, 0.975): largest type I {r.r1_max_type1:.3f}, power {r.r1_power:.3f};  "
                  f"R2 (trial-only threshold family): {r.r2_config} ({r.r2_status}), largest type I {r.r2_max_type1:.3f}, power {r.r2_power:.3f}")
        print(sub[cols].to_string(index=False, float_format=lambda x: f"{x:.3f}"))
    if binary and "n_control" in chosen and chosen.n_control.isna().any():
        print("\nnot calibrated:", "; ".join(f"{r.history} ({r.status})" for r in chosen[chosen.n_control.isna()].itertuples()))
    print(f"\nwrote {(dest / name).relative_to(REPO_ROOT)}")


if __name__ == "__main__":
    main()
