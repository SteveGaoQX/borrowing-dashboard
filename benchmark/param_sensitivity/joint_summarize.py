"""Joint tuning grids: every setting of each method's joint grid, its empirical frontier, budget read-offs over all its
settings, heat maps and a frontier list for certification (benchmark/param_sensitivity/JOINT_DESIGN.md).

Reads the ``oc_summary.csv`` of a joint run (scripts/make_oc_grid.py --joint, collected by scripts/collect_oc.py) and
reuses summarize.py's metric helpers. Per method, history and current-control size, one row per setting:

- the worst type I error over the drift window (the largest of the rates at the simulated drifts inside it, and where)
  and the power at drift 0, both absolute;
- the largest type I increase over no borrowing (no_borrow: Beta(1, 1), 0.975) at the same drift and the power gain
  over it at drift 0, paired (the simulator's default reference). No borrowing is the one baseline every method is
  measured against, so that methods compare like with like. SAM and NPP reach no borrowing only in the limit, so the
  no-borrowing analysis joins their settings as their zero end;
- a diagnostic only, in the diag_ columns: the method's own zero end when it is another analysis with its own error
  rates (test-then-pool at alpha 1, the current-only Wald test; the commensurate model without the external data), its
  absolute worst type I error and power, and the setting measured from it. Measured from its own end, test-then-pool
  looks cheaper than it is: the Wald end already sits 2-7 points above no borrowing at n_c = 20;
- the borrowed patients of the current-control posterior at drift 0 (engines/R/80_simulate.R, sim_borrowed_patients),
  over no borrowing at the same drift (over the own end in a diag_ column), and the half-borrowing drift on each side:
  the smallest |drift| at which they fall below half the drift-0 value, at the simulated drifts and linearly
  interpolated between them;
- whether the setting is on the method's empirical frontier: no other complete setting has a lower or equal worst type I
  error and a higher or equal power at drift 0, one of them strictly.

Per method and group: the budget read-offs (the largest power gain over no borrowing among all settings whose largest type I
increase over it is at most +1 / +2.5 / +5 points, with the cost spent and where and the absolute worst type I error
beside it), two heat maps per method with two or more parameters (worst
type I error, power at drift 0; rows = the knob that sets how much is borrowed at most, columns = the knob that sets how
fast borrowing backs off; the discount prior faceted by its Weibull shape), and the frontier list for certification: up
to --frontier-max frontier settings with worst type I error at most --frontier-max-type1, spread evenly in worst type I
error from the lowest to the highest (both ends kept; with --frontier-max 1, the most powerful), with the MAP priors the
screening run's robust MAP results held (digest and cache). scripts/certify_calibration.py frontier-specs turns the list
into a certification bundle.

Read-offs and the frontier are empirical: restricted to the simulated settings and drifts, chosen and reported on the same
replicates (so optimistic), the SE of a maximum is the pointwise SE where it occurs.

Percentage-point scale (a joint run made with make_oc_grid.py --joint --drift-scale pp, the common family's default; the
summary says so in drift_scale), in each symmetric window of +-W points (--windows, default 7.5, 15, 20). The budget check
is the two-sided same-drift paired rise over no borrowing, the largest t1(d) - t1_nb(d) over every grid drift in [-W, W]
(type1_rise), with the worst type I error over the window beside it (type1_worst); the budgets (+2.5 and +5 primary, +1
extra), the frontier, the tolerable drift and the window rules all use it. The left side alone (left_type1_rise,
left_worst_type1) is descriptive. Right side (history better, 0 .. +W): the lowest power and the largest power loss
against no borrowing at the same drift, paired. Power at drift 0 and its gain, the borrowed patients at 0 and the
half-borrowing drift on each side, in points; the own-end comparison in the diag_ columns. Heat maps of the 15-point
window (--heatmap-windows).

Both scales: the realistic-range table (realistic_ranges.yaml, --ranges) flags each setting in_realistic_range; settings
outside stay in every table but enter no ranking. Its method classes say which methods are static (the amount borrowed does
not respond to conflict: the fixed power prior, full pooling) and which dynamic. The tolerable drift
(_joint_tolerable.csv): per setting and budget, the widest symmetric window, widened one grid point at a time, whose
two-sided rise stays within the budget (last passing and first failing grid points, no interpolation), worst-vs-worst as
a check column with a flag where it would pick another window, and the whole-grid worst type I error and lowest right-side
power. The window rules (_joint_window_rules.csv): candidate windows from the dynamic methods' realistic defaults (tightest,
median) and from a quarter and a half of the effect, and each method's pick under each; --include-static lets static
methods set the window. Robust MAP is read at each tau scale on its own, with its informative ESS (--map-priors). Several
oc_summary files of the same scenarios (a run and its add-on) are read together; rows of two engine commits never are
(--engine-commit fills rows that do not record one; <grid>_joint_header.json names it).

Usage:
    python benchmark/param_sensitivity/joint_summarize.py <oc_summary.csv> [<oc_summary.csv> ...] --grid <name> --out <folder>
        [--window 0.5] [--drifts -0.5,...,0.5 (default: the Track-S window)] [--frontier-max 8] [--frontier-max-type1 0.10]
        [--heatmap-group history,n_control]... [--no-heatmaps] [--ranges realistic_ranges.yaml | none]
        [--recommend-methods SAM,NPP,...] [--include-static] [--map-priors map_priors.json]... [--engine-commit 711db472]
"""
from __future__ import annotations

import argparse
import importlib.util
import json
import math
import sys
from pathlib import Path

from dynborrow.sim import track_s_binary as ts


def _load_summarize():
    path = Path(__file__).resolve().with_name("summarize.py")
    have = sys.modules.get("ps_summarize")
    if have is not None and Path(getattr(have, "__file__", "")).resolve() == path:
        return have
    spec = importlib.util.spec_from_file_location("ps_summarize", path)
    mod = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = mod          # dataclasses look the module up
    spec.loader.exec_module(mod)
    return mod


S = _load_summarize()
BUDGETS = S.BUDGETS
GROUP_KEYS = S.GROUP_KEYS
METHODS = ts.JOINT_METHODS
OWN_REFERENCE = ts.JOINT_OWN_REFERENCES                                             # zero ends that are another analysis
# Every method is measured against one shared baseline, no borrowing (no_borrow: Beta(1, 1), 0.975) at the same drift:
# the type I rise, the power gain and loss, the budgets and the frontier lists. A method's own zero end that is another
# analysis (ttp_a1: the current-only Wald test; commensurate_noext) has its own error rates, so a comparison with it is
# only a diagnostic, in the diag_ columns (test-then-pool's Wald end already sits 2-7 points above no borrowing at
# n_c = 20, so measured from it the method looks cheaper than it is against the common baseline).
PRIMARY_REFERENCE = "no_borrow"
ZERO_LIMIT = {"SAM": "no_borrow", "NPP": "no_borrow"}                               # zero end = no borrowing itself
# heat-map layout: (rows: how much is borrowed at most, columns: how fast borrowing backs off[, facets])
HEATMAP_AXES = {"NPP": ("a0_mean", "a0_concentration"), "RMAP": ("robust_weight", "tau_scale"), "SAM": ("prior_odds", "delta_sd"),
                "DISCOUNT_PRIOR": ("alpha_max", "weibull_scale", "weibull_shape"), "COMMENSURATE": ("T", "gamma_shape"),
                "TEST_THEN_POOL": ("test", "alpha_test")}
PARAMETER_LABELS = {"a0_mean": "prior mean of a0", "a0_concentration": "concentration of the a0 prior", "robust_weight": "robust weight",
                    "tau_scale": "HalfNormal scale of tau (logit)", "prior_odds": "prior odds of no conflict", "delta_sd": "delta (SD units)",
                    "alpha_max": "alpha_max", "weibull_scale": "Weibull scale", "weibull_shape": "Weibull shape", "T": "T (patients' worth)",
                    "gamma_shape": "Gamma shape of tau", "test": "test", "alpha_test": "test level alpha", "borrowed_patients": "borrowed patients",
                    "threshold": "decision threshold"}
MIN_BORROWED = 0.5          # below this many patients at drift 0 there is nothing to halve
# sequential ramp (one hue, light -> dark) and ink of the reference palette (dataviz skill, references/palette.md)
SEQ_BLUE = ("#cde2fb", "#b7d3f6", "#9ec5f4", "#86b6ef", "#6da7ec", "#5598e7", "#3987e5", "#2a78d6", "#256abf", "#1c5cab",
            "#184f95", "#104281", "#0d366b")
SURFACE, INK, INK_2, INK_MUTED = "#fcfcfb", "#0b0b0b", "#52514e", "#8a8984"


def _joint_method(config: str) -> str | None:
    try:
        return ts.joint_parameters(config)[0]
    except ValueError:
        return None


def borrowed_curve(cells: dict, group: tuple, config: str, reference: str, drifts: list[float]) -> dict[float, tuple]:
    """drift -> (borrowed patients over the reference at that drift, SE), at the null drifts where both are known."""
    out = {}
    for d in drifts:
        a, b = cells.get((group, config, False, d)), cells.get((group, reference, False, d))
        if a is None or b is None:
            continue
        x, y = S._f(a.get("mean_borrowed_patients")), S._f(b.get("mean_borrowed_patients"))
        if x is None or y is None:
            continue
        if config == reference:          # the reference against itself: exactly 0 with SE 0, as summarize.step does
            out[d] = (0.0, 0.0)
            continue
        se_a, se_b = S._f(a.get("borrowed_patients_mc_se")) or 0.0, S._f(b.get("borrowed_patients_mc_se")) or 0.0
        out[d] = (x - y, math.hypot(se_a, se_b))
    return out


def half_borrowing_drift(curve: dict[float, tuple], side: int) -> tuple:
    """(simulated drift, interpolated drift, note) on one side (side -1: negative drifts, +1: positive), as |drift|: the
    first drift going outward from 0 at which the borrowed patients fall below half their drift-0 value."""
    if 0.0 not in curve:
        return None, None, "no borrowed patients at drift 0 in the summary"
    b0 = curve[0.0][0]
    if not b0 >= MIN_BORROWED:
        return None, None, f"under {MIN_BORROWED:g} patients borrowed at drift 0"
    prev_d, prev_b = 0.0, b0
    for d in sorted((d for d in curve if d * side > 0), key=abs):
        b = curve[d][0]
        if b < b0 / 2:
            t = (prev_b - b0 / 2) / (prev_b - b)
            return abs(d), abs(prev_d + t * (d - prev_d)), ""
        prev_d, prev_b = d, b
    return None, None, "not below half within the window"


def dominated(r: dict, others: list[dict], t1: str = "type1_worst") -> bool:
    return any(o is not r and o[t1] <= r[t1] and o["power_drift0"] >= r["power_drift0"]
               and (o[t1] < r[t1] or o["power_drift0"] > r["power_drift0"]) for o in others)


def frontier(rows: list[dict], t1: str = "type1_worst") -> list[dict]:
    """The complete settings no other complete setting dominates, by worst type I error (t1, then power at drift 0); of
    settings at the same point only the first is kept."""
    ok = [r for r in rows if r["status"] == "ok"]
    out, seen = [], set()
    for r in ok:
        key = (r[t1], r["power_drift0"])
        if not dominated(r, ok, t1) and key not in seen:
            seen.add(key); out.append(r)
    return sorted(out, key=lambda r: (r[t1], -r["power_drift0"]))


def spread(points: list[dict], k: int, t1: str = "type1_worst") -> list[dict]:
    """Up to k points of a frontier sorted by worst type I error: both ends, and the points nearest to evenly spaced worst
    type I errors in between. k = 1 keeps the point with the highest power at drift 0 (on a frontier, the one with the
    highest worst type I error under the list's cap)."""
    if k < 1:
        raise ValueError(f"the frontier list needs at least one setting per method, history and n_c (got {k})")
    if len(points) <= k:
        return list(points)
    if k == 1:
        return [max(points, key=lambda p: (p["power_drift0"], -p[t1]))]
    lo, hi = points[0][t1], points[-1][t1]
    chosen: list[int] = []
    for i in range(k):
        target = lo + (hi - lo) * i / (k - 1)
        j = min((j for j in range(len(points)) if j not in chosen), key=lambda j: (abs(points[j][t1] - target), j))
        chosen.append(j)
    return [points[j] for j in sorted(chosen)]


def screening_map_provenance(prov: list[tuple]) -> dict:
    """The MAP priors one history's robust MAP results held in screening: their digest and prefit cache when every result
    records the same one (a run with one MAP_CACHE), else empty, which the certification step refuses for a listed
    robust MAP setting."""
    digests, caches = {d for d, _ in prov}, {c for _, c in prov}
    one = lambda s: next(iter(s)) if len(s) == 1 and "" not in s else ""
    return {"screen_map_priors_digest": one(digests), "screen_map_cache": one(caches)}


def method_settings(configs: set[str], method_of: dict, method: str) -> list[str]:
    """The joint settings of a method present in a group, in the grid's order, plus its zero-borrowing end."""
    order = {c: i for i, c in enumerate(ts.joint_config_ids())}
    out = sorted((c for c in configs if method_of.get(c) == method and _joint_method(c) == method), key=lambda c: (order.get(c, 1e9), c))
    if out and method in ZERO_LIMIT and ZERO_LIMIT[method] in configs:
        out.append(ZERO_LIMIT[method])
    return out


def _numeric_cells(cells: dict, group: tuple, configs, drifts: list[float]) -> bool:
    """Every null cell at these drifts and the power cell at drift 0 of every config hold a rejection rate and its SE (the
    numbers summarize.step subtracts and combines)."""
    for c in configs:
        for effect, d in [(False, d) for d in drifts] + [(True, 0.0)]:
            r = cells.get((group, c, effect, d))
            if r is None or S._f(r.get("rejection_rate")) is None or S._f(r.get("rejection_rate_mc_se")) is None:
                return False
    return True


def sd_own_end_diagnostics(cells: dict, group: tuple, config: str, own: str | None, own_m: dict, window_drifts: list[float]) -> dict:
    """Diagnostic columns (diag_) on an SD-unit grid: the own zero end, its absolute worst type I error and power, and this
    setting measured from it (unpaired: SE from the independent-settings approximation). Not the primary numbers. A value
    whose cells (the setting's or the own end's) are not all there stays empty; the row's primary metrics and status do
    not depend on it."""
    keys = ("diag_own_end", "diag_own_end_type1_worst", "diag_own_end_power_drift0", "diag_type1_increase_max_vs_own_end",
            "diag_type1_increase_max_vs_own_end_se", "diag_type1_increase_vs_own_end_drift", "diag_power_gain_vs_own_end",
            "diag_power_gain_vs_own_end_se", "diag_borrowed_drift0_vs_own_end")
    out = dict.fromkeys(keys)
    if not own:
        return out
    out["diag_own_end"] = own
    if own_m.get("status") == "ok":
        out["diag_own_end_type1_worst"], out["diag_own_end_power_drift0"] = own_m["type1_worst"], own_m["power_drift0"]
    st = S.step(cells, group, config, own, window_drifts) if window_drifts and _numeric_cells(cells, group, (config, own), window_drifts) else None
    if st:
        out.update({"diag_type1_increase_max_vs_own_end": st["type1_increase_max"], "diag_type1_increase_max_vs_own_end_se": st["type1_increase_max_se"],
                    "diag_type1_increase_vs_own_end_drift": st["type1_increase_drift"], "diag_power_gain_vs_own_end": st["power_gain"],
                    "diag_power_gain_vs_own_end_se": st["power_gain_se"]})
    out["diag_borrowed_drift0_vs_own_end"] = borrowed_curve(cells, group, config, own, window_drifts).get(0.0, (None,))[0]
    return out


def summarize_joint(rows: list[dict], grid: str, window: float = 0.5, drifts: list[float] | None = None,
                    frontier_max: int = 8, frontier_max_type1: float = 0.10, ranges: dict | None = None) -> tuple[list[dict], list[dict], list[dict]]:
    """(settings, budgets, frontier list) of one oc_summary of a joint run on an SD-unit grid. With a range table
    (load_ranges) the budgets, the frontier and its list use only the settings in range; every setting keeps its rows."""
    if frontier_max < 1:
        raise ValueError(f"frontier_max must be at least 1 (got {frontier_max})")
    cells = S._cells(rows)
    grid_drifts = sorted(drifts) if drifts else sorted({k[3] for k in cells})
    window_drifts = [d for d in grid_drifts if abs(d) <= window + 1e-9]
    configs_by_group: dict[tuple, set[str]] = {}
    method_of, design_of, experiment_of, map_prov, params_of = {}, {}, {}, {}, {}
    for r in rows:
        configs_by_group.setdefault(tuple(r[k] for k in GROUP_KEYS), set()).add(r["config"])
        method_of[r["config"]] = r.get("method")
        if r.get("params"):
            params_of[r["config"]] = r["params"]
        if r.get("design"):
            design_of[r["history"]] = r["design"]
        if r.get("experiment"):
            experiment_of[r["history"]] = r["experiment"]
        if r.get("method") == "RMAP":   # the MAP priors the robust MAP results held (scripts/collect_oc.py map_priors_digest)
            map_prov.setdefault(r["history"], []).append((r.get("map_priors_digest") or "", r.get("map_cache") or ""))
    settings, budgets, cert = [], [], []
    for group in sorted(configs_by_group):
        configs = configs_by_group[group]
        base = S.setting_metrics(cells, group, "no_borrow", window_drifts) if "no_borrow" in configs else {"status": "missing", "missing": "no_borrow"}
        for method in METHODS:
            members = method_settings(configs, method_of, method)
            if not members:
                continue
            reference, ref_m = PRIMARY_REFERENCE, base
            own = OWN_REFERENCE.get(method) if OWN_REFERENCE.get(method) in configs else None
            own_m = S.setting_metrics(cells, group, own, window_drifts) if own else {}
            mrows = []
            for config in members:
                m = S.setting_metrics(cells, group, config, window_drifts)
                if m["status"] == "ok" and ref_m.get("status") != "ok":
                    m = {"status": "reference incomplete", "missing": f"the reference {reference} is incomplete: {ref_m.get('missing', 'missing')}"}
                params = ts.joint_parameters(config)[1] if _joint_method(config) else {}
                zero = config in (ts.JOINT_ZERO_ENDS.get(method), ZERO_LIMIT.get(method)) or (method == "NO_BORROW" and config == "no_borrow")
                row = {"grid": grid, "design": design_of.get(group[0]), **dict(zip(GROUP_KEYS, group)), "method": method, "config": config,
                       "zero_end": zero, "parameters": json.dumps(params, sort_keys=True), **{f"p_{k}": v for k, v in params.items()},
                       "reference": reference, "drifts": ",".join(f"{d:g}" for d in window_drifts), **m}
                if m["status"] == "ok":   # against no borrowing at the same drift, paired (the simulator's default reference)
                    row.update({"type1_increase_max": m["nb_type1_increase_max"], "type1_increase_max_se": m["nb_type1_increase_max_se"],
                                "type1_increase_drift": m["nb_type1_increase_drift"], "power_gain": m["nb_power_gain"],
                                "power_gain_se": m["nb_power_gain_se"], "reference_type1_worst": ref_m.get("type1_worst"),
                                "reference_power_drift0": ref_m.get("power_drift0")})
                curve = borrowed_curve(cells, group, config, reference, window_drifts)
                row["borrowed_drift0"], row["borrowed_drift0_se"] = curve.get(0.0, (None, None))
                for side, name in ((-1, "neg"), (1, "pos")):
                    g, i, note = half_borrowing_drift(curve, side)
                    row[f"half_borrowing_drift_{name}"], row[f"half_borrowing_drift_{name}_interp"] = g, i
                    row[f"half_borrowing_note_{name}"] = note
                row.update(sd_own_end_diagnostics(cells, group, config, own, own_m, window_drifts))
                row["in_realistic_range"] = in_realistic_range(method, config, range_parameters(method, config, design_of.get(group[0]),
                                                                                                params_of.get(config)), ranges)
                row.update(_grid_columns(cells, group, config, grid_drifts, False))   # the whole declared grid, not the window
                mrows.append(row)
            front = frontier([r for r in mrows if r["in_realistic_range"]])
            for r in mrows:
                r["on_frontier"] = any(r is f for f in front)
            settings += mrows
            ok = [r for r in mrows if r["status"] == "ok"]
            for b in BUDGETS:
                within = [r for r in ok if r["in_realistic_range"] and r["type1_increase_max"] <= b + 1e-12]
                best = max(within, key=lambda r: r["power_gain"]) if within else None
                pick = lambda k: best[k] if best else None
                budgets.append({"grid": grid, "design": design_of.get(group[0]), **dict(zip(GROUP_KEYS, group)), "method": method,
                                "reference": reference, "budget": b, "n_settings": len(mrows), "n_incomplete": len(mrows) - len(ok),
                                "n_within": len(within), "best_config": pick("config"), "best_parameters": pick("parameters"),
                                "type1_increase_max": pick("type1_increase_max"), "type1_worst": pick("type1_worst"),
                                "type1_increase_drift": pick("type1_increase_drift"), "power_gain": pick("power_gain"),
                                "power_gain_se": pick("power_gain_se"), "power_drift0": pick("power_drift0"), "borrowed_drift0": pick("borrowed_drift0")})
            eligible = [r for r in front if r["type1_worst"] <= frontier_max_type1 + 1e-12]
            prov = screening_map_provenance(map_prov.get(group[0], []))
            for rank, r in enumerate(spread(eligible, frontier_max), 1):
                cert.append({"grid": grid, "design": r["design"], "experiment": experiment_of.get(group[0]), **{k: r[k] for k in GROUP_KEYS},
                             **prov, "method": method, "config": r["config"],
                             "parameters": r["parameters"], "frontier_rank": rank, "frontier_size": len(front),
                             "type1_increase_max": r["type1_increase_max"], "type1_worst": r["type1_worst"], "type1_worst_drift": r["type1_worst_drift"],
                             "power_drift0": r["power_drift0"], "power_gain": r["power_gain"], "reference": reference, "borrowed_drift0": r["borrowed_drift0"]})
    return settings, budgets, cert


# ---- percentage-point scale: the two directions reported separately ------------------------------------------------------
PRIMARY_BUDGETS = (0.025, 0.05)      # side by side; +1 point is an extra column (Steve, 2026-11-29)
EXTRA_BUDGETS = (0.01,)
PP_HEATMAP_METRICS_TEMPLATE = (("type1_worst", "worst type I error, both sides", "type1", "%"),
                               ("power_drift0", "power at drift 0", "power", "%"),
                               ("right_power_loss", "largest power loss, history better", "right_loss", "points"))


def pp_cells(rows: list[dict]) -> dict:
    """(group, config, effect > 0, drift in points) -> row, from a summary on the percentage-point scale."""
    cells = {}
    for r in rows:
        eff, d = S._f(r.get("effect_sd")), S._f(r.get("drift_pp"))
        if eff is None or d is None:
            continue
        key = (tuple(r[k] for k in GROUP_KEYS), r["config"], eff > 0, d)
        if key in cells:
            raise ValueError(f"duplicate cell {key}")
        cells[key] = r
    return cells


def pp_diff(cells: dict, group: tuple, config: str, reference: str, effect: bool, d: float):
    """(rejection rate of config - reference at one cell, its SE, paired?), or None if either cell is missing. Paired from
    the simulator where it has the pair: the default reference no_borrow (rejection_diff_vs_reference) or an extra paired
    reference (the paired column, e.g. ttp_a1); otherwise the independent-settings approximation. A setting against
    itself is 0 with SE 0."""
    a, b = cells.get((group, config, effect, d)), cells.get((group, reference, effect, d))
    if a is None or b is None:
        return None
    ra, rb = S._f(a.get("rejection_rate")), S._f(b.get("rejection_rate"))
    if ra is None or rb is None:
        return None
    if config == reference:
        return 0.0, 0.0, True
    if reference == "no_borrow" and a.get("reference_config") == "no_borrow" and S._f(a.get("rejection_diff_vs_reference")) is not None:
        return S._f(a["rejection_diff_vs_reference"]), S._f(a.get("rejection_diff_mc_se")) or 0.0, True
    try:
        pairs = json.loads(a["paired"]) if a.get("paired") else []
    except (TypeError, ValueError):     # an unreadable paired column: no pair, the unpaired approximation below
        pairs = []
    for pr in pairs if isinstance(pairs, list) else []:
        if isinstance(pr, dict) and pr.get("reference") == reference and S._f(pr.get("rejection_diff")) is not None:
            return S._f(pr["rejection_diff"]), S._f(pr.get("rejection_diff_mc_se")) or 0.0, True
    return ra - rb, math.hypot(S._f(a.get("rejection_rate_mc_se")) or 0.0, S._f(b.get("rejection_rate_mc_se")) or 0.0), False


def pp_setting_metrics(cells: dict, group: tuple, config: str, reference: str, drifts: list[float], window: float) -> dict:
    """One setting in one symmetric window of +-window points. Both sides (the primary type I numbers, -window .. +window):
    the worst type I error and its largest same-drift rise over the reference (type1_worst, type1_rise). Left side only
    (history worse, -window .. 0; descriptive): the same two (left_worst_type1, left_type1_rise). Right side (history better,
    0 .. +window): the lowest power and the largest power loss against the reference at the same drift. Power at drift 0
    and its gain. Ties go to the drift nearer 0. Incomplete when a cell of the window (the null on both sides, the effect on
    the right side), or the reference's, is missing."""
    null_ds = [d for d in drifts if abs(d) <= window + 1e-9]
    right = [d for d in drifts if -1e-9 <= d <= window + 1e-9]
    missing = [] if 0.0 in drifts else ["drift 0 not in the grid"]
    sides = {}
    for name, ds, effect in (("null", null_ds, False), ("right", right, True)):
        got = []
        for d in ds:
            r = cells.get((group, config, effect, d))
            x = pp_diff(cells, group, config, reference, effect, d)
            what = "the effect" if effect else "the null"
            if r is None or S._f(r.get("rejection_rate")) is None:
                missing.append(f"{what} at {d:+g} points")
            elif x is None:
                missing.append(f"{reference}'s {what} at {d:+g} points")
            else:
                got.append((d, S._f(r["rejection_rate"]), S._f(r.get("rejection_rate_mc_se")), x, r.get("reps")))
        sides[name] = got
    if missing:
        return {"status": "incomplete", "missing": "; ".join(missing)}
    first = lambda xs, key: max(xs, key=lambda t: (key(t), -abs(t[0])))
    both, rp = sides["null"], sides["right"]
    lt = [t for t in both if t[0] <= 1e-9]
    worst, rise = first(both, lambda t: t[1]), first(both, lambda t: t[3][0])
    lworst, lrise = first(lt, lambda t: t[1]), first(lt, lambda t: t[3][0])
    low, loss = first(rp, lambda t: -t[1]), first(rp, lambda t: -t[3][0])
    n0, z0 = next(t for t in both if abs(t[0]) < 1e-9), next(t for t in rp if abs(t[0]) < 1e-9)
    return {"status": "ok", "missing": "", "type1_drift0": n0[1], "type1_drift0_se": n0[2],
            "type1_rise": rise[3][0], "type1_worst": worst[1], "type1_rise_se": rise[3][1], "type1_rise_drift": rise[0], "type1_rise_paired": rise[3][2],
            "type1_worst_se": worst[2], "type1_worst_drift": worst[0],
            "left_type1_rise": lrise[3][0], "left_worst_type1": lworst[1], "left_type1_rise_se": lrise[3][1], "left_type1_rise_drift": lrise[0],
            "left_rise_paired": lrise[3][2], "left_worst_type1_se": lworst[2], "left_worst_drift": lworst[0],
            "power_drift0": z0[1], "power_drift0_se": z0[2], "power_gain0": z0[3][0], "power_gain0_se": z0[3][1], "power_gain0_paired": z0[3][2],
            "right_lowest_power": low[1], "right_lowest_power_se": low[2], "right_lowest_power_drift": low[0],
            "right_power_loss": 0.0 - loss[3][0], "right_power_loss_se": loss[3][1], "right_power_loss_drift": loss[0], "right_loss_paired": loss[3][2],
            "reps": z0[4]}


def pp_own_end_diagnostics(cells: dict, group: tuple, config: str, own: str | None, drifts: list[float], window: float, own_abs: dict,
                           wdrifts: list[float]) -> dict:
    """Diagnostic columns (diag_): the method's own zero end, its absolute worst type I error and power, and this setting
    measured from it (paired where the bundle paired it). Not the primary numbers: those are against no_borrow. A value
    whose cells (the setting's or the own end's) are not all there stays empty (pp_setting_metrics checks every cell it
    uses); the row's primary metrics and status do not depend on it."""
    keys = ("diag_own_end", "diag_own_end_left_worst_type1", "diag_own_end_power_drift0", "diag_left_type1_rise_vs_own_end",
            "diag_left_type1_rise_vs_own_end_se", "diag_left_type1_rise_vs_own_end_drift", "diag_left_rise_vs_own_end_paired",
            "diag_power_gain0_vs_own_end", "diag_power_gain0_vs_own_end_se", "diag_right_power_loss_vs_own_end",
            "diag_right_power_loss_vs_own_end_se", "diag_right_power_loss_vs_own_end_drift", "diag_right_loss_vs_own_end_paired",
            "diag_borrowed_drift0_vs_own_end")
    out = dict.fromkeys(keys)
    if not own:
        return out
    out["diag_own_end"] = own
    if own_abs.get("status") == "ok":
        out["diag_own_end_left_worst_type1"], out["diag_own_end_power_drift0"] = own_abs["left_worst_type1"], own_abs["power_drift0"]
    d = pp_setting_metrics(cells, group, config, own, drifts, window)
    if d.get("status") == "ok":
        out.update({"diag_left_type1_rise_vs_own_end": d["left_type1_rise"], "diag_left_type1_rise_vs_own_end_se": d["left_type1_rise_se"],
                    "diag_left_type1_rise_vs_own_end_drift": d["left_type1_rise_drift"], "diag_left_rise_vs_own_end_paired": d["left_rise_paired"],
                    "diag_power_gain0_vs_own_end": d["power_gain0"], "diag_power_gain0_vs_own_end_se": d["power_gain0_se"],
                    "diag_right_power_loss_vs_own_end": d["right_power_loss"], "diag_right_power_loss_vs_own_end_se": d["right_power_loss_se"],
                    "diag_right_power_loss_vs_own_end_drift": d["right_power_loss_drift"], "diag_right_loss_vs_own_end_paired": d["right_loss_paired"]})
    out["diag_borrowed_drift0_vs_own_end"] = borrowed_curve(cells, group, config, own, wdrifts).get(0.0, (None,))[0]
    return out


def _pp_budget_pick(rows: list[dict], b: float):
    within = [r for r in rows if r["status"] == "ok" and r["type1_rise"] <= b + 1e-12]
    return (max(within, key=lambda r: r["power_gain0"]) if within else None), len(within)


def summarize_joint_pp(rows: list[dict], grid: str, windows=ts.PP_WINDOWS, drifts=ts.JOINT_PP_DRIFTS, frontier_max: int = 8,
                       frontier_max_type1: float = 0.10, ranges: dict | None = None) -> tuple[list[dict], list[dict], list[dict], list[dict]]:
    """(settings, budgets, budgets_wide, frontier list) of a joint run on the percentage-point scale: one settings row per
    setting and window; the budget read-offs on the two-sided same-drift paired rise over no borrowing at +2.5 and +5
    points (primary) and +1 (extra), each with the chosen setting's right-side power loss; the frontier per window on
    (two-sided worst type I error, power at drift 0). With a range table (load_ranges) the budgets, the frontier and its
    list use only the settings in range; every setting keeps its rows, with in_realistic_range."""
    if frontier_max < 1:
        raise ValueError(f"frontier_max must be at least 1 (got {frontier_max})")
    bad = sorted(w for w in windows if not w > 0)
    if bad:
        raise ValueError(f"windows are symmetric half-widths in points, positive: {bad}")
    cells = pp_cells(rows)
    grid_drifts = sorted(drifts)
    configs_by_group: dict[tuple, set[str]] = {}
    method_of, design_of, experiment_of, map_prov, params_of = {}, {}, {}, {}, {}
    for r in rows:
        configs_by_group.setdefault(tuple(r[k] for k in GROUP_KEYS), set()).add(r["config"])
        method_of[r["config"]] = r.get("method")
        design_of[r["history"]] = r.get("design") or design_of.get(r["history"])
        experiment_of[r["history"]] = r.get("experiment") or experiment_of.get(r["history"])
        if r.get("params"):
            params_of[r["config"]] = r["params"]
        if r.get("method") == "RMAP":
            map_prov.setdefault(r["history"], []).append((r.get("map_priors_digest") or "", r.get("map_cache") or ""))
    settings, budgets, wide, cert = [], [], [], []
    for group in sorted(configs_by_group):
        configs = configs_by_group[group]
        prov = screening_map_provenance(map_prov.get(group[0], []))
        for method in METHODS:
            members = method_settings(configs, method_of, method)
            if not members:
                continue
            reference = PRIMARY_REFERENCE
            own = OWN_REFERENCE.get(method) if OWN_REFERENCE.get(method) in configs else None
            inrange = {c: in_realistic_range(method, c, range_parameters(method, c, design_of.get(group[0]), params_of.get(c)), ranges) for c in members}
            outside = {c: _grid_columns(cells, group, c, grid_drifts, True) for c in members}
            for w in windows:
                wdrifts = [d for d in grid_drifts if abs(d) <= w + 1e-9]
                own_abs = pp_setting_metrics(cells, group, own, reference, grid_drifts, w) if own else {}
                mrows = []
                for config in members:
                    m = pp_setting_metrics(cells, group, config, reference, grid_drifts, w)
                    params = ts.joint_parameters(config)[1] if _joint_method(config) else {}
                    zero = config in (ts.JOINT_ZERO_ENDS.get(method), ZERO_LIMIT.get(method)) or (method == "NO_BORROW" and config == "no_borrow")
                    row = {"grid": grid, "design": design_of.get(group[0]), **dict(zip(GROUP_KEYS, group)), "method": method, "config": config,
                           "zero_end": zero, "parameters": json.dumps(params, sort_keys=True), **{f"p_{k}": v for k, v in params.items()},
                           "reference": reference, "window": w, "drifts": ",".join(f"{d:g}" for d in wdrifts), **m}
                    curve = borrowed_curve(cells, group, config, reference, wdrifts)
                    row["borrowed_drift0"], row["borrowed_drift0_se"] = curve.get(0.0, (None, None))
                    for side, name in ((-1, "neg"), (1, "pos")):
                        g, i, note = half_borrowing_drift(curve, side)
                        row[f"half_borrowing_drift_{name}"], row[f"half_borrowing_drift_{name}_interp"] = g, i
                        row[f"half_borrowing_note_{name}"] = note
                    row.update(pp_own_end_diagnostics(cells, group, config, own, grid_drifts, w, own_abs, wdrifts))
                    row.update({"in_realistic_range": inrange[config], **outside[config]})
                    mrows.append(row)
                front = frontier([r for r in mrows if r["in_realistic_range"]], "type1_worst")
                for r in mrows:
                    r["on_frontier"] = any(r is f for f in front)
                settings += mrows
                head = {"grid": grid, "design": design_of.get(group[0]), **dict(zip(GROUP_KEYS, group)), "method": method,
                        "reference": reference, "window": w}
                ok = [r for r in mrows if r["status"] == "ok"]
                n_in = sum(r["in_realistic_range"] for r in mrows)
                wrow = {**head, "n_settings": len(mrows), "n_in_range": n_in, "n_incomplete": len(mrows) - len(ok)}
                for b in PRIMARY_BUDGETS + EXTRA_BUDGETS:
                    best, n_within = _pp_budget_pick([r for r in mrows if r["in_realistic_range"]], b)
                    pick = lambda k: best[k] if best else None
                    # the two-sided rise over no borrowing with the absolute worst type I error beside it (the budget); the
                    # history-worse side's pair after it, descriptive
                    vals = {"best_config": pick("config"), "best_parameters": pick("parameters"),
                            "type1_rise": pick("type1_rise"), "type1_worst": pick("type1_worst"), "type1_rise_drift": pick("type1_rise_drift"),
                            "left_type1_rise": pick("left_type1_rise"), "left_worst_type1": pick("left_worst_type1"),
                            "left_type1_rise_drift": pick("left_type1_rise_drift"), "power_gain0": pick("power_gain0"),
                            "power_gain0_se": pick("power_gain0_se"), "power_drift0": pick("power_drift0"),
                            "right_power_loss": pick("right_power_loss"), "right_power_loss_se": pick("right_power_loss_se"),
                            "right_power_loss_drift": pick("right_power_loss_drift"), "right_lowest_power": pick("right_lowest_power"),
                            "borrowed_drift0": pick("borrowed_drift0")}
                    budgets.append({**head, "budget": b, "primary": b in PRIMARY_BUDGETS, "n_settings": len(mrows), "n_in_range": n_in,
                                    "n_incomplete": len(mrows) - len(ok), "n_within": n_within, **vals})
                    tag = f"{'' if b in PRIMARY_BUDGETS else 'extra_'}b{100 * b:g}"
                    wrow.update({f"{tag}_{k}": v for k, v in (("n_within", n_within), *vals.items()) if k != "best_parameters"})
                wide.append(wrow)
                eligible = [r for r in front if r["type1_worst"] <= frontier_max_type1 + 1e-12]
                for rank, r in enumerate(spread(eligible, frontier_max, "type1_worst"), 1):
                    cert.append({"grid": grid, "design": r["design"], "experiment": experiment_of.get(group[0]), "drift_scale": "pp",
                                 "window": w, **{k: r[k] for k in GROUP_KEYS}, **prov, "method": method, "config": r["config"],
                                 "parameters": r["parameters"], "frontier_rank": rank, "frontier_size": len(front),
                                 "type1_rise": r["type1_rise"], "type1_worst": r["type1_worst"], "type1_worst_drift": r["type1_worst_drift"],
                                 "left_type1_rise": r["left_type1_rise"], "left_worst_type1": r["left_worst_type1"],
                                 "left_worst_drift": r["left_worst_drift"], "power_drift0": r["power_drift0"], "power_gain0": r["power_gain0"],
                                 "right_power_loss": r["right_power_loss"], "right_power_loss_drift": r["right_power_loss_drift"],
                                 "reference": reference, "borrowed_drift0": r["borrowed_drift0"]})
    return settings, budgets, wide, cert


# ---- realistic ranges ----------------------------------------------------------------------------------------------------
RANGES_FILE = Path(__file__).resolve().with_name("realistic_ranges.yaml")


def load_ranges(path=RANGES_FILE) -> dict:
    import yaml
    return yaml.safe_load(Path(path).read_text()) or {}


def _close(a, b) -> bool:
    return abs(float(a) - float(b)) <= 1e-9 * max(1.0, abs(float(b)))


def range_parameters(method: str, config: str, design: str | None, params_json: str | None = None) -> dict:
    """The values the range table is written in, for one setting: its joint_parameters(), the power prior's a0 (from the
    run's params, from an a0 id, or patients / the design's total), the NPP prior's Beta(a, b), and the commensurate prior's
    mean precision tau_mean = T x v."""
    try:
        rp = dict(ts.joint_parameters(config)[1])
    except ValueError:
        rp = {}
    if method == "PP_FIXED" and "a0" not in rp:
        run = None
        try:
            run = json.loads(params_json).get("a0") if params_json else None
        except (TypeError, ValueError, AttributeError):
            run = None
        rp["a0"] = run if run is not None else (rp["borrowed_patients"] / ts.history_total(design)
                                                if "borrowed_patients" in rp and design in ts.DESIGNS else None)
    if method == "NPP" and "a0_mean" in rp:
        m, c = rp["a0_mean"], rp["a0_concentration"]
        rp["npp_beta_a"], rp["npp_beta_b"] = m * c, (1 - m) * c
    if method == "COMMENSURATE" and "T" in rp and design in ts.DESIGNS:
        rp["tau_mean"] = rp["T"] * ts.variance_unit_of(design)
    return rp


def in_realistic_range(method: str, config: str, rp: dict, ranges: dict | None) -> bool:
    """Inside every bound of the method's entry in the range table (always, without a table); a method's own zero end is
    always in range; a value the setting does not have counts as outside."""
    if not ranges:
        return True
    if config in (ts.JOINT_ZERO_ENDS.get(method), ZERO_LIMIT.get(method), "no_borrow"):
        return True
    for name, rule in (ranges.get(method) or {}).items():
        if name in ("default", "class") or not isinstance(rule, dict):
            continue
        v = rp.get(name)
        if v is None or (name == "npp_beta_b" and not _close(rp.get("npp_beta_a", math.nan), 1.0)):
            return False
        if "values" in rule and not any(_close(v, x) for x in rule["values"]):
            return False
        if ("min" in rule and v < rule["min"] - 1e-12) or ("max" in rule and v > rule["max"] + 1e-12):
            return False
    return True


def default_config(method: str, configs, design: str | None, ranges: dict | None, params_of: dict | None = None,
                   override: dict | None = None) -> str | None:
    """The setting of this group at the method's realistic default (range table), or None if the grid does not hold it.
    override replaces some of the default's values (robust MAP: the default weight at another tau scale)."""
    d = (ranges or {}).get(method, {}).get("default") if ranges else None
    if not d:
        return None
    want = {k: v for k, v in d.items() if k != "mark"} | (override or {})
    for c in sorted(configs):
        if _joint_method(c) != method:
            continue
        rp = range_parameters(method, c, design, (params_of or {}).get(c))
        if "npp_beta_b" in want and not _close(rp.get("npp_beta_a", math.nan), 1.0):
            continue
        if all(k in rp and rp[k] is not None and (rp[k] == v if isinstance(v, str) else not isinstance(rp[k], str) and _close(rp[k], v))
               for k, v in want.items()):
            return c
    return None


STATIC_METHODS = ("PP_FIXED", "FULL_POOL")   # used without a range table; realistic_ranges.yaml's class entries say the same


def method_class(method: str, ranges: dict | None) -> str:
    """'static' (the amount borrowed does not respond to conflict), 'dynamic' (it does), or 'reference' (no borrowing)."""
    if method == "NO_BORROW":
        return "reference"
    c = ((ranges or {}).get(method) or {}).get("class")
    return c["value"] if isinstance(c, dict) else ("static" if method in STATIC_METHODS else "dynamic")


def method_variant(method: str, config: str) -> str:
    """Robust MAP is read separately at each tau scale (the literature's HalfNormal(1) on its own): 'tau_scale 1'; its
    zero end (weight 1) and every other method's settings have no variant ('')."""
    if method != "RMAP" or not _joint_method(config) or config == ts.JOINT_ZERO_ENDS["RMAP"]:
        return ""
    tau = dict(ts.joint_parameters(config)[1]).get("tau_scale")
    return "" if tau is None else f"tau_scale {tau:g}"


def _vec(v) -> tuple:
    return tuple(v) if isinstance(v, list) else (v,)


def load_map_ess(paths) -> dict:
    """The informative component's ESS (RBesT ELIR, in patients) of every prefit MAP prior, from exec/prefit_map.R's
    reports (map_priors.json): {(study x's, study n's, tau scale): ESS}. It depends on the history and the tau scale only
    (the robust weight is added afterwards), so every robust MAP setting of a history and tau scale shares it."""
    out = {}
    for path in paths or []:
        for p in json.loads(Path(path).read_text()).get("priors", []):
            if p.get("endpoint") != "binomial":
                continue
            tau = ((p.get("settings") or {}).get("tau_prior") or {}).get("scale")
            st = p.get("studies") or {}
            if tau is None or "x" not in st:
                continue
            out[(_vec(st["x"]), _vec(st["n"]), round(float(tau), 9))] = (p.get("fit") or {}).get("ess_elir")
    return out


_BANK_COUNTS: dict = {}


def history_counts(design: str | None, history: str) -> tuple | None:
    """(x's, n's) of a bank history, in study order, or None when its design is unknown."""
    if design not in ts.DESIGNS:
        return None
    if design not in _BANK_COUNTS:
        from dynborrow import REPO_ROOT
        _BANK_COUNTS[design] = {h["history_id"]: (tuple(s["x"] for s in h["studies"]), tuple(s["n"] for s in h["studies"]))
                                for h in ts.load_bank(REPO_ROOT, design)["histories"]}
    return _BANK_COUNTS[design].get(history)


def tau_scale_of(method: str, config: str):
    return dict(ts.joint_parameters(config)[1]).get("tau_scale") if method == "RMAP" and method_variant(method, config) else None


def informative_ess(map_ess: dict | None, design: str | None, history: str, tau) -> float | None:
    """Robust MAP's informative-component ESS for this history and tau scale (None without a prefit report holding it)."""
    if not map_ess or tau is None:
        return None
    xn = history_counts(design, history)
    return map_ess.get((xn[0], xn[1], round(float(tau), 9))) if xn else None


def window_role(method_cls: str, include_static: bool = False) -> str:
    return {"reference": "reference: no borrowing",
            "dynamic": "dynamic: its default can set the window",
            "static": "static: included in the window rules (--include-static)" if include_static
            else "static: reported, not used to set the window"}[method_cls]


# ---- tolerable drift and window rules (both scales) ----------------------------------------------------------------------
TOLERABLE_COLUMNS = ("grid", "scale", "engine_commit", "design", "history", "n_control", "method", "method_class", "method_variant",
                     "tau_scale", "informative_ess", "window_role", "config", "label", "parameters", "zero_end", "in_realistic_range", "budget", "primary", "tolerable_w", "first_failing_w", "holds_to_grid_edge", "tolerable_rise", "tolerable_rise_se",
                     "tolerable_rise_drift", "failing_rise", "failing_rise_se", "failing_rise_drift", "check_b_tolerable_w",
                     "check_b_first_failing_w", "check_b_value", "check_b_value_se", "check_b_type1_worst", "check_b_type1_worst_se",
                     "check_b_type1_worst_drift", "check_b_nb_worst", "check_b_nb_worst_se", "check_b_nb_worst_drift", "b_picks_different_w",
                     "power_drift0", "power_gain0", "grid_worst_type1", "grid_worst_type1_drift", "grid_lowest_power_right",
                     "grid_lowest_power_right_drift", "grid_missing", "note")


def window_profile(cells: dict, group: tuple, config: str, drifts: list[float], right_power: bool) -> list[dict]:
    """The setting at every symmetric half-width w of the grid (0 and every |drift|), against no_borrow at the same drifts:
    the two-sided same-drift paired rise max over d in [-w, w] of (type I(d) - no_borrow(d)) with its SE and drift (the
    primary budget check), the worst-vs-worst check max type I - max no_borrow over the window with pointwise SEs, and on
    the percentage-point scale the largest right-side power loss in [0, w]. complete is False from the first w whose
    cells are not all there."""
    out = []
    for w in sorted({abs(d) for d in drifts}):
        e = {"w": w, "complete": True, "missing": ""}
        rows = []
        for d in (d for d in drifts if abs(d) <= w + 1e-9):
            a, b = cells.get((group, config, False, d)), cells.get((group, PRIMARY_REFERENCE, False, d))
            x = pp_diff(cells, group, config, PRIMARY_REFERENCE, False, d)
            ta, tb = (S._f(a.get("rejection_rate")) if a else None), (S._f(b.get("rejection_rate")) if b else None)
            if x is None or ta is None or tb is None:
                e.update(complete=False, missing=f"the null at {d:+g}")
                break
            rows.append((d, ta, S._f(a.get("rejection_rate_mc_se")), tb, S._f(b.get("rejection_rate_mc_se")), x))
        loss = None
        if e["complete"] and right_power:
            got = []
            for d in (d for d in drifts if -1e-9 <= d <= w + 1e-9):
                x = pp_diff(cells, group, config, PRIMARY_REFERENCE, True, d)
                if x is None:
                    e.update(complete=False, missing=f"the effect at {d:+g}")
                    break
                got.append((d, x))
            if e["complete"]:
                loss = max(got, key=lambda t: (-t[1][0], -abs(t[0])))
        if e["complete"]:
            first = lambda key: max(rows, key=lambda t: (key(t), -abs(t[0])))
            r, tm, nm = first(lambda t: t[5][0]), first(lambda t: t[1]), first(lambda t: t[3])
            e.update(rise=r[5][0], rise_se=r[5][1], rise_drift=r[0], rise_paired=r[5][2],
                     type1_worst=tm[1], type1_worst_se=tm[2], type1_worst_drift=tm[0], nb_worst=nm[3], nb_worst_se=nm[4], nb_worst_drift=nm[0],
                     b_value=tm[1] - nm[3], b_se=math.hypot(tm[2], nm[4]) if tm[2] is not None and nm[4] is not None else None)
            if loss is not None:
                e.update(right_power_loss=0.0 - loss[1][0], right_power_loss_se=loss[1][1], right_power_loss_drift=loss[0])
        out.append(e)
    return out


def tolerable(profile: list[dict], budget: float, key: str = "rise") -> tuple:
    """(last passing entry, first failing entry, note): the window widened one grid point at a time from 0, stopping at the
    first w whose check exceeds the budget (no interpolation); a w whose cells are missing ends the scan."""
    last = None
    for e in profile:
        if not e["complete"]:
            return last, None, f"cells missing at w = {e['w']:g} ({e['missing']})"
        if e[key] <= budget + 1e-12:
            last = e
        else:
            return last, e, ""
    return last, None, ""


def _grid_columns(cells: dict, group: tuple, config: str, drifts: list[float], right_power: bool) -> dict:
    """The setting over the whole declared grid, outside any window (not used for ranking): its worst type I error and
    where, and its lowest power on the history-better side and where (on an SD-unit grid, the power at drift 0, the only
    effect cell). Each needs every expected cell with a rate: otherwise it is empty and grid_missing lists what is missing."""
    def rate(effect, d):
        c = cells.get((group, config, effect, d))
        return S._f(c.get("rejection_rate")) if c else None
    nulls = [(d, rate(False, d)) for d in drifts]
    eff = [(d, rate(True, d)) for d in drifts if d >= -1e-9 and (right_power or abs(d) < 1e-9)]
    missing = [f"the null at {d:+g}" for d, v in nulls if v is None] + [f"the effect at {d:+g}" for d, v in eff if v is None]
    w = max(nulls, key=lambda t: (t[1], -abs(t[0]))) if nulls and all(v is not None for _, v in nulls) else None
    lp = min(eff, key=lambda t: (t[1], abs(t[0]))) if eff and all(v is not None for _, v in eff) else None
    return {"grid_worst_type1": w[1] if w else None, "grid_worst_type1_drift": w[0] if w else None,
            "grid_lowest_power_right": lp[1] if lp else None, "grid_lowest_power_right_drift": lp[0] if lp else None,
            "grid_missing": "partial: " + ", ".join(missing) if missing else ""}


def tolerable_table(cells: dict, groups: dict, method_of: dict, design_of: dict, params_of: dict, drifts: list[float], scale: str,
                    grid: str, ranges: dict | None = None, budgets=None, include_static: bool = False,
                    engine_commit: str | None = None, map_ess: dict | None = None) -> tuple[list[dict], dict]:
    """One row per setting and budget: the widest symmetric window whose two-sided same-drift paired rise over no borrowing
    stays within the budget (tolerable_w, first_failing_w), the worst-vs-worst check (check_b_*) and a flag where it would
    pick another window, the whole-grid columns, in_realistic_range, and the method's class (static methods are reported,
    not used to set the window) and variant (robust MAP by tau scale). Returns (rows, profiles)."""
    budgets = budgets or PRIMARY_BUDGETS + EXTRA_BUDGETS
    right_power = scale == "pp"
    rows, profiles = [], {}
    for group in sorted(groups):
        configs = groups[group]
        design = design_of.get(group[0])
        for method in METHODS:
            for config in method_settings(configs, method_of, method):
                prof = window_profile(cells, group, config, drifts, right_power)
                profiles[(group, config)] = prof
                rp = range_parameters(method, config, design, params_of.get(config))
                params = ts.joint_parameters(config)[1] if _joint_method(config) else {}
                p0 = cells.get((group, config, True, 0.0)); g0 = pp_diff(cells, group, config, PRIMARY_REFERENCE, True, 0.0)
                cls = method_class(method, ranges)
                base = {"grid": grid, "scale": scale, "engine_commit": engine_commit, "design": design, "history": group[0],
                        "n_control": group[1], "method": method, "method_class": cls, "method_variant": method_variant(method, config),
                        "tau_scale": tau_scale_of(method, config),
                        "informative_ess": informative_ess(map_ess, design, group[0], tau_scale_of(method, config)),
                        "window_role": window_role(cls, include_static), "config": config, "label": ts.CONFIG_LABELS.get(config, ""), "parameters": json.dumps(params, sort_keys=True),
                        "zero_end": config in (ts.JOINT_ZERO_ENDS.get(method), ZERO_LIMIT.get(method)) or (method == "NO_BORROW" and config == "no_borrow"),
                        "in_realistic_range": in_realistic_range(method, config, rp, ranges),
                        "power_drift0": S._f(p0.get("rejection_rate")) if p0 else None, "power_gain0": g0[0] if g0 else None,
                        **_grid_columns(cells, group, config, drifts, right_power)}
                for b in budgets:
                    a_last, a_fail, note = tolerable(prof, b, "rise")
                    b_last, b_fail, _ = tolerable(prof, b, "b_value")
                    wa, wb = (a_last["w"] if a_last else None), (b_last["w"] if b_last else None)
                    row = {**base, "budget": b, "primary": b in PRIMARY_BUDGETS, "tolerable_w": wa, "first_failing_w": a_fail["w"] if a_fail else None,
                           "holds_to_grid_edge": a_last is not None and a_fail is None and not note,
                           "tolerable_rise": a_last["rise"] if a_last else None, "tolerable_rise_se": a_last["rise_se"] if a_last else None,
                           "tolerable_rise_drift": a_last["rise_drift"] if a_last else None,
                           "failing_rise": a_fail["rise"] if a_fail else None, "failing_rise_se": a_fail["rise_se"] if a_fail else None,
                           "failing_rise_drift": a_fail["rise_drift"] if a_fail else None,
                           "check_b_tolerable_w": wb, "check_b_first_failing_w": b_fail["w"] if b_fail else None,
                           "check_b_value": b_last["b_value"] if b_last else None, "check_b_value_se": b_last["b_se"] if b_last else None,
                           "check_b_type1_worst": b_last["type1_worst"] if b_last else None, "check_b_type1_worst_se": b_last["type1_worst_se"] if b_last else None,
                           "check_b_type1_worst_drift": b_last["type1_worst_drift"] if b_last else None,
                           "check_b_nb_worst": b_last["nb_worst"] if b_last else None, "check_b_nb_worst_se": b_last["nb_worst_se"] if b_last else None,
                           "check_b_nb_worst_drift": b_last["nb_worst_drift"] if b_last else None,
                           "b_picks_different_w": wa != wb,
                           "note": note or ("fails at drift 0" if a_last is None and a_fail is not None else "")}
                    rows.append({k: row.get(k) for k in TOLERABLE_COLUMNS})
    return rows, profiles


WINDOW_RULE_COLUMNS = ("grid", "scale", "engine_commit", "history", "n_control", "budget", "primary", "rule", "rule_window", "grid_window",
                       "method", "method_class", "method_variant", "tau_scale", "informative_ess", "sets_window", "default_config", "default_tolerable_w", "pick_config", "pick_parameters", "pick_power_drift0", "pick_power_gain0",
                       "pick_type1_rise", "pick_type1_worst", "pick_check_b_value", "pick_right_power_loss", "pick_grid_worst_type1",
                       "n_candidates", "note")


def _rule_units(configs: set, method_of: dict, design: str | None, ranges: dict | None, params_of: dict, methods: list[str],
                include_static: bool) -> list[dict]:
    """The methods of the window rules, robust MAP split by tau scale: (method, variant, its settings, its default setting,
    sets_window). Only dynamic methods set the window (static ones too with include_static); of robust MAP's tau scales,
    only the one of its realistic default sets it, the others are read on their own."""
    def unit(m, variant, settings, dc, sets, **kw):
        """A default the grid holds but the realistic range excludes here (e.g. commensurate T 100 at a rare p0: tau_mean
        4.75) does not count as the method's default: it sets no window, and the method's rows say so."""
        name = m + (f" {variant}" if variant else "")
        if dc is None:
            note = f"{name}: its default is not in the grid"
        elif not in_realistic_range(m, dc, range_parameters(m, dc, design, params_of.get(dc)), ranges):
            note, dc = f"{name}: no in-range default (its default {dc} is outside the realistic range here)", None
        else:
            note = ""
        return {"method": m, "variant": variant, "settings": settings, "default": dc, "default_note": note, "sets_window": sets, **kw}

    units = []
    for m in methods:
        settings = method_settings(configs, method_of, m)
        if not settings:
            continue
        sets = method_class(m, ranges) == "dynamic" or (include_static and method_class(m, ranges) == "static")
        if m != "RMAP":
            units.append(unit(m, "", settings, default_config(m, configs, design, ranges, params_of), sets))
            continue
        d_tau = ((ranges or {}).get("RMAP") or {}).get("default", {}).get("tau_scale")
        taus = sorted({dict(ts.joint_parameters(c)[1])["tau_scale"] for c in settings if method_variant(m, c)})
        for tau in taus:
            own = [c for c in settings if method_variant(m, c) in ("", f"tau_scale {tau:g}")]
            units.append(unit(m, f"tau_scale {tau:g}", own, default_config(m, set(own), design, ranges, params_of, {"tau_scale": tau}),
                              sets and d_tau is not None and _close(tau, d_tau), tau=tau))
    return units


def _rule_note(rule: str, own: str, notes: list[str], effect_note: str) -> str:
    """A rule row's note: the method's own default note, then the rule's (why a default rule has no window, or how the
    effect was converted)."""
    parts = [own] + (notes if rule in ("tightest_default", "median_default") else [effect_note])
    return "; ".join(dict.fromkeys(x for x in parts if x))


def drift_scale_of(rows: list[dict]) -> str:
    """'pp' (percentage points), 'logodds' (the rare family: logit shifts in units of ln 4) or 'sd' (SD_REF units)."""
    scales = {r.get("drift_scale") or "sd" for r in rows}
    if len(scales) > 1:
        raise SystemExit(f"one drift scale per summary: {sorted(scales)}")
    s = scales.pop() if scales else "sd"
    return {"log-odds": "logodds"}.get(s, s)


def effect_in_drift_units(scale: str, design: str | None) -> tuple:
    """(the effect of the power scenarios in the units the drifts are in, note), for the effect-fraction window rules.
    pp: 18.33 points; sd: the design's effect in SD_REF units (0.4); logodds (the rare family, drifts = logit shifts of the
    control rate in units of ln 4): the effect's log odds ratio at the design's p0, logit(p0 + rd) - logit(p0), in units of
    ln 4. (None, note) when the design is unknown: no effect-fraction rule then."""
    if scale == "pp":
        return ts.EFFECT_PP, ""
    if design not in ts.DESIGNS:
        return None, f"no effect-fraction window: design {design!r} unknown, so its effect is not known"
    if scale == "logodds":
        if ts.family_of(design) != "rare":
            return None, f"no effect-fraction window: {design} is not a rare-event design, its drifts are not log odds"
        p0 = ts.p0_of(design); rd = ts.effect_sd_of(design) * ts.sd_ref_of(design)
        lor = math.log((p0 + rd) / (1 - p0 - rd)) - math.log(p0 / (1 - p0))
        return lor / ts.RARE_DRIFT_UNIT, (f"effect = log odds ratio {lor:.4g} at p0 {p0:g} (risk difference {rd:.4g}) = "
                                          f"{lor / ts.RARE_DRIFT_UNIT:.4g} in units of ln 4, the drifts' unit")
    if ts.family_of(design) == "rare":
        return None, f"no effect-fraction window: {design} drifts on the log-odds scale, not in SD_REF units"
    return ts.effect_sd_of(design), ""


def window_rules(cells: dict, tol_rows: list[dict], profiles: dict, groups: dict, method_of: dict, design_of: dict, params_of: dict,
                 scale: str, grid: str, ranges: dict | None, methods=None, budgets=None, include_static: bool = False,
                 engine_commit: str | None = None, map_ess: dict | None = None) -> list[dict]:
    """Candidate windows for a set of methods in each scenario (history x n_c), as data, without choosing: the tightest and
    the median of the window-setting methods' tolerable windows at their realistic defaults, and a quarter and a half of the
    effect in the drifts' units (18.33 points; 0.4 SD on an SD-unit grid; on the rare family's log-odds scale the effect's log
    odds ratio in units of ln 4, effect_in_drift_units). Only dynamic methods set the window (include_static adds the static
    ones), robust MAP only at its default tau scale; every method and robust MAP tau scale still gets its rows. Under each
    rule, each one's budget pick: the in-range setting with the largest power gain at drift 0 whose two-sided paired rise
    in the window stays within the budget."""
    budgets = budgets or PRIMARY_BUDGETS + EXTRA_BUDGETS
    tol = {(r["history"], r["n_control"], r["config"], r["budget"]): r for r in tol_rows}
    out = []
    for group in sorted(groups):
        configs, design = groups[group], design_of.get(group[0])
        effect, effect_note = effect_in_drift_units(scale, design)
        chosen = list(methods or [m for m in METHODS if m != "NO_BORROW"])
        units = _rule_units(configs, method_of, design, ranges, params_of, chosen, include_static)
        widths = sorted({e["w"] for (g, _), prof in profiles.items() if g == group for e in prof})
        for b in budgets:
            notes = []
            for u in units:
                t = tol.get((group[0], group[1], u["default"], b)) if u["default"] else None
                u["default_w"] = t["tolerable_w"] if t else None
                name = u["method"] + (f" {u['variant']}" if u["variant"] else "")
                if not u["sets_window"]:
                    continue
                if u["default"] is None:
                    notes.append(u["default_note"])
                elif u["default_w"] is None:
                    notes.append(f"{name}: its default {u['default']} holds no window (fails at drift 0 or cells missing)")
            sim = [u["default_w"] for u in units if u["sets_window"] and u["default"] is not None]
            holds = [w for w in sim if w is not None]
            tight = None if not holds or len(holds) < len(sim) else min(holds)
            median = sorted(holds)[(len(holds) - 1) // 2] if holds else None
            for rule, rw in (("tightest_default", tight), ("median_default", median), ("quarter_effect", None if effect is None else effect / 4),
                             ("half_effect", None if effect is None else effect / 2)):
                gw = max((w for w in widths if w <= rw + 1e-9), default=None) if rw is not None else None
                for u in units:
                    m = u["method"]
                    cands = [c for c in u["settings"] if in_realistic_range(m, c, range_parameters(m, c, design, params_of.get(c)), ranges)]
                    ok = []
                    for c in cands:
                        e = next((e for e in profiles.get((group, c), []) if gw is not None and abs(e["w"] - gw) < 1e-9), None)
                        g0 = pp_diff(cells, group, c, PRIMARY_REFERENCE, True, 0.0)
                        if e and e["complete"] and e["rise"] <= b + 1e-12 and g0 is not None:
                            ok.append((c, e, g0))
                    pick = max(ok, key=lambda t: (t[2][0], -t[1]["rise"])) if ok else None
                    t = tol.get((group[0], group[1], pick[0], b)) if pick else None
                    out.append({"grid": grid, "scale": scale, "engine_commit": engine_commit, "history": group[0], "n_control": group[1],
                                "budget": b, "primary": b in PRIMARY_BUDGETS, "rule": rule, "rule_window": rw, "grid_window": gw, "method": m,
                                "method_class": method_class(m, ranges), "method_variant": u["variant"], "tau_scale": u.get("tau"),
                                "informative_ess": informative_ess(map_ess, design, group[0], u.get("tau")), "sets_window": u["sets_window"],
                                "default_config": u["default"], "default_tolerable_w": u["default_w"],
                                "pick_config": pick[0] if pick else None,
                                "pick_parameters": json.dumps(ts.joint_parameters(pick[0])[1], sort_keys=True) if pick and _joint_method(pick[0]) else None,
                                "pick_power_drift0": t["power_drift0"] if t else None, "pick_power_gain0": pick[2][0] if pick else None,
                                "pick_type1_rise": pick[1]["rise"] if pick else None, "pick_type1_worst": pick[1]["type1_worst"] if pick else None,
                                "pick_check_b_value": pick[1]["b_value"] if pick else None,
                                "pick_right_power_loss": pick[1].get("right_power_loss") if pick else None,
                                "pick_grid_worst_type1": t["grid_worst_type1"] if t else None, "n_candidates": len(cands),
                                "note": _rule_note(rule, u["default_note"], notes, effect_note)})
    return out


def summarize_tolerance(rows: list[dict], grid: str, scale: str, drifts: list[float], ranges: dict | None = None, methods=None,
                        budgets=None, include_static: bool = False, engine_commit: str | None = None,
                        map_ess: dict | None = None) -> tuple[list[dict], list[dict]]:
    """The tolerable-drift table and the window rules of one summary (either scale)."""
    cells = pp_cells(rows) if scale == "pp" else S._cells(rows)
    groups, method_of, design_of, params_of = {}, {}, {}, {}
    for r in rows:
        groups.setdefault(tuple(r[k] for k in GROUP_KEYS), set()).add(r["config"])
        method_of[r["config"]] = r.get("method")
        design_of[r["history"]] = r.get("design") or design_of.get(r["history"])
        if r.get("params"):
            params_of[r["config"]] = r["params"]
    tol, profiles = tolerable_table(cells, groups, method_of, design_of, params_of, sorted(drifts), scale, grid, ranges, budgets,
                                    include_static, engine_commit, map_ess)
    return tol, window_rules(cells, tol, profiles, groups, method_of, design_of, params_of, scale, grid, ranges, methods, budgets,
                             include_static, engine_commit, map_ess)


# ---- heat maps -----------------------------------------------------------------------------------------------------------
def _axis_values(rows: list[dict], key: str) -> list:
    vals = {r.get(f"p_{key}") for r in rows if r.get(f"p_{key}") is not None}
    return sorted(vals, key=lambda v: (isinstance(v, str), v))


def _fmt_value(v) -> str:
    return v if isinstance(v, str) else f"{v:g}"


SD_HEATMAP_METRICS = (("type1_worst", "worst type I error over the window", "type1", "%"), ("power_drift0", "power at drift 0", "power", "%"))


def plot_heatmaps(settings: list[dict], grid: str, group: tuple, out_dir: Path, metrics=SD_HEATMAP_METRICS, tag: str = "",
                  note: str = "") -> list[Path]:
    """One PNG per metric (key, label, file tag, unit) and method with two or more parameters in one group, the values x 100
    (% for rates, percentage points for differences); by default the worst type I error and the power at drift 0."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.colors import LinearSegmentedColormap, Normalize, to_rgb
    cmap = LinearSegmentedColormap.from_list("seq_blue", SEQ_BLUE)
    written = []
    sel = [r for r in settings if tuple(str(r[k]) for k in GROUP_KEYS) == tuple(map(str, group))]
    for method, axes in HEATMAP_AXES.items():
        mrows = [r for r in sel if r["method"] == method and not r["zero_end"] and all(r.get(f"p_{a}") is not None for a in axes)]
        if not mrows:
            continue
        ykey, xkey = axes[0], axes[1]
        facets = _axis_values(mrows, axes[2]) if len(axes) > 2 else [None]
        ys, xs = _axis_values(mrows, ykey), _axis_values(mrows, xkey)
        ref = next((r for r in sel if r["method"] == method and r["config"] == r["reference"] and r["status"] == "ok"), None) or \
            next((r for r in sel if r["config"] == "no_borrow" and r["status"] == "ok"), None)
        for metric, label, ftag, unit in metrics:
            vals = [r[metric] for r in mrows if r["status"] == "ok"]
            norm = Normalize(vmin=100 * min(vals), vmax=100 * max(vals)) if vals else Normalize(0, 1)
            fig, axs = plt.subplots(1, len(facets), figsize=(1.2 + 0.85 * len(xs) * len(facets), 1.7 + 0.42 * len(ys)), dpi=150,
                                    squeeze=False, facecolor=SURFACE)
            mesh = None
            for ax, facet in zip(axs[0], facets):
                grid_v = [[None] * len(xs) for _ in ys]
                for r in mrows:
                    if facet is not None and r[f"p_{axes[2]}"] != facet:
                        continue
                    if r["status"] == "ok":
                        grid_v[ys.index(r[f"p_{ykey}"])][xs.index(r[f"p_{xkey}"])] = 100 * r[metric]
                z = [[math.nan if v is None else v for v in row] for row in grid_v]
                ax.set_facecolor(SURFACE)
                mesh = ax.pcolormesh(range(len(xs) + 1), range(len(ys) + 1), z, cmap=cmap, norm=norm, edgecolors=SURFACE, linewidth=2)
                for i, row in enumerate(grid_v):
                    for j, v in enumerate(row):
                        if v is None:
                            ax.text(j + 0.5, i + 0.5, "—", ha="center", va="center", fontsize=7, color=INK_MUTED)
                            continue
                        rgb = to_rgb(cmap(norm(v)))
                        lum = 0.2126 * rgb[0] + 0.7152 * rgb[1] + 0.0722 * rgb[2]
                        ax.text(j + 0.5, i + 0.5, f"{v:.1f}", ha="center", va="center", fontsize=7, color=INK if lum > 0.45 else SURFACE)
                ax.set_xticks([j + 0.5 for j in range(len(xs))], [_fmt_value(x) for x in xs], fontsize=7, color=INK_2)
                ax.set_yticks([i + 0.5 for i in range(len(ys))], [_fmt_value(y) for y in ys], fontsize=7, color=INK_2)
                ax.tick_params(length=0)
                for s in ax.spines.values():
                    s.set_visible(False)
                ax.set_xlabel(PARAMETER_LABELS.get(xkey, xkey), fontsize=8, color=INK_2)
                if ax is axs[0][0]:
                    ax.set_ylabel(PARAMETER_LABELS.get(ykey, ykey), fontsize=8, color=INK_2)
                if facet is not None:
                    ax.set_title(f"{PARAMETER_LABELS.get(axes[2], axes[2])} {_fmt_value(facet)}", fontsize=8, color=INK_2)
            ref_txt = f"; {ref['config']}: {100 * ref[metric]:.1f}{'%' if unit == '%' else ' points'}" if ref and ref.get(metric) is not None else ""
            fig.suptitle(f"{method}, {group[0]}, n_c = {group[1]}{', ' + note if note else ''}: {label} ({unit}){ref_txt}", fontsize=9, color=INK,
                         x=0.02, ha="left",
                         y=1.0 + (0.06 if facets != [None] else 0.0), va="bottom")
            cb = fig.colorbar(mesh, ax=list(axs[0]), fraction=0.04, pad=0.02)
            cb.outline.set_visible(False)
            cb.ax.tick_params(labelsize=7, colors=INK_2, length=0)
            cb.set_label(unit, fontsize=7, color=INK_2)
            path = out_dir / f"heat_{grid}_{method}_{group[0]}_{group[1]}_{tag + '_' if tag else ''}{ftag}.png"
            path.parent.mkdir(parents=True, exist_ok=True)
            fig.savefig(path, facecolor=SURFACE, bbox_inches="tight")
            plt.close(fig)
            written.append(path)
    return written


def combine_summaries(parts: list[list[dict]]) -> list[dict]:
    """The rows of one or more oc_summary files of the same scenarios, as one summary. A run and its add-on share their
    scenarios, seeds and replicates (make_oc_grid.py --joint --methods addon), so a cell both hold (no_borrow) must agree in
    its rate, its replicates and its paired difference: that checks they are the same replicates. It is kept once."""
    seen, out = {}, []
    for rows in parts:
        for r in rows:
            key = (r.get("history"), str(r.get("n_control")), S._f(r.get("effect_sd")), S._f(r.get("drift_pp")) if r.get("drift_pp") else None,
                   S._f(r.get("hist_shift_sd")), r["config"])
            if key in seen:
                old = seen[key]
                if any(S._f(old.get(k)) != S._f(r.get(k)) for k in ("rejection_rate", "reps", "attempted", "rejection_diff_vs_reference")):
                    raise SystemExit(f"{r['config']} at {key[:5]} differs between the summaries: they are not the same scenarios, seeds and "
                                     "replicates (an add-on must come from make_oc_grid.py --joint --methods addon)")
                continue
            seen[key] = r
            out.append(r)
    return out


def _same_commit(a: str, b: str) -> bool:
    return a.startswith(b) or b.startswith(a)


def engine_commit_of(rows: list[dict], given: str | None = None) -> str | None:
    """The one engine commit of the summary's rows (collect_oc.py's engine_commit column). given (--engine-commit) fills
    rows without one (a run collected before the collector recorded it: the pilot ran on 711db47) and must agree with
    every row that has one. Rows of two engine commits are never summarised together: the engines' decision probabilities
    changed (exact Beta-mixture probabilities from e48a535 on, 20,000 draws before), so their rates are not comparable."""
    have = sorted({str(r["engine_commit"]).strip() for r in rows if r.get("engine_commit") not in (None, "") and
                   not (isinstance(r.get("engine_commit"), float) and math.isnan(r["engine_commit"]))})
    known = ([given] if given else []) + have
    for c in known[1:]:
        if not _same_commit(known[0], c):
            raise SystemExit(f"rows of different engine commits ({', '.join(sorted(set(known)))}): runs on different engines are never "
                             "summarised together")
    missing = sum(1 for r in rows if not r.get("engine_commit") or (isinstance(r.get("engine_commit"), float) and math.isnan(r["engine_commit"])))
    if have and missing and not given:
        raise SystemExit(f"{missing} rows have no engine commit while the others have {have[0]}: pass --engine-commit if they ran on it")
    commit = max(known, key=len) if known else None
    for r in rows:
        r["engine_commit"] = commit
    return commit


def stamp(rows: list[dict], commit: str | None, map_ess: dict | None = None) -> list[dict]:
    """Every output row carries the engine commit (last columns where the table has no place for them); a row of one
    setting also its label, and robust MAP's tau scale and informative-component ESS."""
    for r in rows:
        r["engine_commit"] = commit
        c = r.get("config") or r.get("best_config")
        if "config" in r and c:
            tau = tau_scale_of(r.get("method"), c)
            r.update(label=ts.CONFIG_LABELS.get(c, ""), tau_scale=tau, informative_ess=informative_ess(map_ess, r.get("design"), r.get("history"), tau))
    return rows


def write_tolerance(rows: list[dict], a, out: Path, scale: str, drifts: list[float]) -> None:
    tol, rules = summarize_tolerance(rows, a.grid, scale, drifts, a.range_table, a.rule_methods, None, a.include_static, a.engine,
                                     a.map_ess)
    S.write_csv(tol, out / f"{a.grid}_joint_tolerable.csv")
    S.write_csv(rules, out / f"{a.grid}_joint_window_rules.csv")
    flagged = sum(bool(r["b_picks_different_w"]) for r in tol)
    print(f"{a.grid}: tolerable drift for {len(tol)} setting x budget rows ({flagged} where worst-vs-worst would pick another window), "
          f"{len(rules)} window-rule rows -> {out}")


def main_pp(a, rows: list[dict], out: Path) -> None:
    """The percentage-point scale: settings per window, budgets (long and side by side), frontier points and list, heat maps."""
    windows = [float(x) for x in a.windows.split(",") if x]
    drifts = [float(x) for x in a.drifts.split(",")] if a.drifts else list(ts.JOINT_PP_DRIFTS)
    try:
        settings, budgets, wide, cert = summarize_joint_pp(rows, a.grid, windows, drifts, a.frontier_max, a.frontier_max_type1, a.range_table)
    except ValueError as e:
        raise SystemExit(str(e)) from e
    write_tolerance(rows, a, out, "pp", drifts)
    for x in (settings, budgets, wide, cert):
        stamp(x, a.engine, a.map_ess)
    S.write_csv(settings, out / f"{a.grid}_joint_settings.csv")
    S.write_csv(budgets, out / f"{a.grid}_joint_budgets.csv")
    S.write_csv(wide, out / f"{a.grid}_joint_budgets_wide.csv")
    S.write_csv(cert, out / f"{a.grid}_joint_frontier.csv")
    keep = ("grid", "engine_commit", "design", "history", "n_control", "method", "window", "config", "label", "parameters", "tau_scale", "informative_ess", "in_realistic_range", "type1_rise", "type1_worst",
            "type1_worst_drift", "left_type1_rise", "left_worst_type1", "left_worst_drift", "power_drift0", "power_gain0", "right_lowest_power",
            "right_power_loss", "right_power_loss_drift", "borrowed_drift0", "grid_worst_type1", "grid_worst_type1_drift",
            "grid_lowest_power_right", "grid_lowest_power_right_drift")
    S.write_csv([{k: r.get(k) for k in keep} for r in settings if r.get("on_frontier")], out / f"{a.grid}_joint_frontier_points.csv")
    figs = []
    if not a.no_heatmaps:
        groups = [tuple(g.split(",")) for g in a.heatmap_group] or sorted({tuple(str(r[k]) for k in GROUP_KEYS) for r in settings})
        for w in [float(x) for x in a.heatmap_windows.split(",") if x]:
            sel = [r for r in settings if abs(r["window"] - w) < 1e-9]
            for g in groups:
                figs += plot_heatmaps(sel, a.grid, g, out, PP_HEATMAP_METRICS_TEMPLATE, tag=f"w{w:g}", note=f"window +-{w:g} points")
    n_inc = sum(r["status"] != "ok" for r in settings)
    print(f"{a.grid} (percentage points, windows {', '.join(f'{w:g}' for w in windows)}): {len(settings)} setting x window rows "
          f"({n_inc} incomplete, {sum(r['on_frontier'] for r in settings)} on a frontier), {len(budgets)} budget read-offs "
          f"(+2.5 and +5 primary, +1 extra), {len(cert)} settings in the frontier list, {len(figs)} heat maps -> {out}")


def _at_least_one(text: str) -> int:
    k = int(text)
    if k < 1:
        raise argparse.ArgumentTypeError(f"must be at least 1, not {k}")
    return k


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("oc_summary", nargs="+", help="one or more oc_summary.csv files of the same scenarios (e.g. the pilot and its "
                    "add-on, make_oc_grid.py --joint --methods addon); a cell two files share must agree")
    ap.add_argument("--grid", required=True, help="a name for this grid, used in the file names")
    ap.add_argument("--out", required=True)
    ap.add_argument("--window", type=float, default=0.5, help="drift window in SD units (default 0.5)")
    ap.add_argument("--drifts", default="", help="the declared drift grid, comma-separated (default: the Track-S window drifts, so a "
                    "drift missing everywhere makes every setting incomplete instead of shrinking the window)")
    ap.add_argument("--frontier-max", type=_at_least_one, default=8, help="frontier settings per method, history and n_c in the certification "
                    "list (at least 1; 1 keeps the most powerful)")
    ap.add_argument("--frontier-max-type1", type=float, default=0.10, help="leave frontier settings above this worst type I error out of the list")
    ap.add_argument("--heatmap-group", action="append", default=[], help="history,n_control: heat maps for these groups only (default: every group)")
    ap.add_argument("--no-heatmaps", action="store_true")
    ap.add_argument("--windows", default=",".join(f"{w:g}" for w in ts.PP_WINDOWS),
                    help="percentage-point scale: symmetric windows, half-widths in points (default 7.5,15,20)")
    ap.add_argument("--heatmap-windows", default="15", help="percentage-point scale: the windows to draw heat maps for (default 15)")
    ap.add_argument("--ranges", default=str(RANGES_FILE), help="the realistic-range table (default realistic_ranges.yaml next to this "
                    "script); 'none' treats every setting as in range")
    ap.add_argument("--recommend-methods", default="", help="the methods of the window rules, comma-separated (default: every borrowing "
                    "method in the summary); only the dynamic ones set the window")
    ap.add_argument("--include-static", action="store_true", help="let the static methods (the range table's class: the fixed power prior, "
                    "full pooling) set the window too; by default they are reported, not used to set it")
    ap.add_argument("--map-priors", action="append", default=[], help="exec/prefit_map.R's report(s) (map_priors.json) of the run(s): "
                    "robust MAP rows then carry the informative component's ESS in patients next to the tau scale")
    ap.add_argument("--engine-commit", default="", help="the engine commit of rows that do not record one (the pilot: 711db47); it must "
                    "agree with every row that does")
    a = ap.parse_args()
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    parts = [S.read_rows(Path(f)) for f in a.oc_summary]
    a.map_ess = load_map_ess(a.map_priors)
    a.engine = engine_commit_of([r for part in parts for r in part], a.engine_commit.strip() or None)   # before any row is dropped
    rows = combine_summaries(parts)
    header = {"grid": a.grid, "engine_commit": a.engine, "oc_summary": [Path(f).name for f in a.oc_summary], "rows": len(rows),
              "ranges": None if a.ranges == "none" else Path(a.ranges).name, "include_static": a.include_static,
              "map_priors": [Path(f).name for f in a.map_priors]}
    (out / f"{a.grid}_joint_header.json").write_text(json.dumps(header, indent=1) + "\n")
    print(f"{a.grid}: engines {a.engine or 'unknown (no engine commit recorded; pass --engine-commit)'}")
    scale = drift_scale_of(rows)
    a.range_table = None if a.ranges == "none" else load_ranges(a.ranges)
    a.rule_methods = [m for m in a.recommend_methods.split(",") if m] or None
    if scale == "pp":
        return main_pp(a, rows, out)
    drifts = [float(x) for x in a.drifts.split(",")] if a.drifts else list(ts.WINDOW_DRIFTS)
    settings, budgets, cert = summarize_joint(rows, a.grid, a.window, drifts, a.frontier_max, a.frontier_max_type1, a.range_table)
    write_tolerance(rows, a, out, scale, drifts)   # the tolerable drift scans the whole declared grid, not --window
    for x in (settings, budgets, cert):
        stamp(x, a.engine, a.map_ess)
    S.write_csv(settings, out / f"{a.grid}_joint_settings.csv")
    S.write_csv(budgets, out / f"{a.grid}_joint_budgets.csv")
    S.write_csv(cert, out / f"{a.grid}_joint_frontier.csv")
    figs = []
    if not a.no_heatmaps:
        groups = [tuple(g.split(",")) for g in a.heatmap_group] or sorted({tuple(str(r[k]) for k in GROUP_KEYS) for r in settings})
        for g in groups:
            figs += plot_heatmaps(settings, a.grid, g, out)
    n_inc = sum(r["status"] != "ok" for r in settings)
    print(f"{a.grid}: {len(settings)} settings ({n_inc} incomplete, {sum(r['on_frontier'] for r in settings)} on a frontier), "
          f"{len(budgets)} budget read-offs, {len(cert)} settings in the certification list, {len(figs)} heat maps -> {out}")


if __name__ == "__main__":
    main()
