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
summary says so in drift_scale): the two directions are reported separately in each symmetric window of +-W points (--windows,
default 7.5, 15, 20). Left side (history worse, -W .. 0): the worst type I error and its largest rise over no borrowing at
the same drift. Right side (history better, 0 .. +W): the lowest power and the largest power loss against no borrowing at
the same drift, paired. Power at drift 0 and its gain over no borrowing, the borrowed patients at 0 and the
half-borrowing drift on each side, in points; the own-end comparison in the diag_ columns, paired where the bundle paired
it. Budgets on the left side against no borrowing, +2.5 and +5 points side by side (the primary read-offs) and +1 as an
extra column, each with the rise, the absolute worst type I error beside it and the chosen setting's right-side power
loss (_joint_budgets_wide.csv; the long form in _joint_budgets.csv). The frontier per window on (left worst type I error, power at drift 0), every frontier
point with its right-side loss (_joint_frontier_points.csv); heat maps of the 15-point window (--heatmap-windows).

Usage:
    python benchmark/param_sensitivity/joint_summarize.py <oc_summary.csv> --grid <name> --out <folder>
        [--window 0.5] [--drifts -0.5,...,0.5 (default: the Track-S window)] [--frontier-max 8] [--frontier-max-type1 0.10]
        [--heatmap-group history,n_control]... [--no-heatmaps]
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
    out = sorted((c for c in configs if method_of.get(c) == method and _joint_method(c) == method), key=lambda c: order.get(c, 1e9))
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
                    frontier_max: int = 8, frontier_max_type1: float = 0.10) -> tuple[list[dict], list[dict], list[dict]]:
    """(settings, budgets, frontier list) of one oc_summary of a joint run."""
    if frontier_max < 1:
        raise ValueError(f"frontier_max must be at least 1 (got {frontier_max})")
    cells = S._cells(rows)
    grid_drifts = sorted(drifts) if drifts else sorted({k[3] for k in cells})
    window_drifts = [d for d in grid_drifts if abs(d) <= window + 1e-9]
    configs_by_group: dict[tuple, set[str]] = {}
    method_of, design_of, experiment_of, map_prov = {}, {}, {}, {}
    for r in rows:
        configs_by_group.setdefault(tuple(r[k] for k in GROUP_KEYS), set()).add(r["config"])
        method_of[r["config"]] = r.get("method")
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
                mrows.append(row)
            front = frontier(mrows)
            for r in mrows:
                r["on_frontier"] = any(r is f for f in front)
            settings += mrows
            ok = [r for r in mrows if r["status"] == "ok"]
            for b in BUDGETS:
                within = [r for r in ok if r["type1_increase_max"] <= b + 1e-12]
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
PP_HEATMAP_METRICS_TEMPLATE = (("left_worst_type1", "worst type I error, history worse", "left_type1", "%"),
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
    """One setting in one symmetric window of +-window points. Left side (history worse, drifts -window .. 0): the worst
    type I error and its largest rise over the reference at the same drift. Right side (history better, 0 .. +window): the
    lowest power and the largest power loss against the reference at the same drift. Power at drift 0 and its gain. Ties go
    to the drift nearer 0. Incomplete when a cell of either side, or the reference's, is missing."""
    left = [d for d in drifts if -window - 1e-9 <= d <= 1e-9]
    right = [d for d in drifts if -1e-9 <= d <= window + 1e-9]
    missing = [] if 0.0 in drifts else ["drift 0 not in the grid"]
    sides = {}
    for name, ds, effect in (("left", left, False), ("right", right, True)):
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
    lt, rp = sides["left"], sides["right"]
    worst, rise = first(lt, lambda t: t[1]), first(lt, lambda t: t[3][0])
    low, loss = first(rp, lambda t: -t[1]), first(rp, lambda t: -t[3][0])
    n0, z0 = next(t for t in lt if abs(t[0]) < 1e-9), next(t for t in rp if abs(t[0]) < 1e-9)
    return {"status": "ok", "missing": "", "type1_drift0": n0[1], "type1_drift0_se": n0[2],
            "left_worst_type1": worst[1], "left_worst_type1_se": worst[2], "left_worst_drift": worst[0],
            "left_type1_rise": rise[3][0], "left_type1_rise_se": rise[3][1], "left_type1_rise_drift": rise[0], "left_rise_paired": rise[3][2],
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
    within = [r for r in rows if r["status"] == "ok" and r["left_type1_rise"] <= b + 1e-12]
    return (max(within, key=lambda r: r["power_gain0"]) if within else None), len(within)


def summarize_joint_pp(rows: list[dict], grid: str, windows=ts.PP_WINDOWS, drifts=ts.JOINT_PP_DRIFTS, frontier_max: int = 8,
                       frontier_max_type1: float = 0.10) -> tuple[list[dict], list[dict], list[dict], list[dict]]:
    """(settings, budgets, budgets_wide, frontier list) of a joint run on the percentage-point scale: one settings row per
    setting and window; the budget read-offs on the left side at +2.5 and +5 points (primary) and +1 (extra), each with the
    chosen setting's right-side power loss; the frontier per window on (left worst type I error, power at drift 0)."""
    if frontier_max < 1:
        raise ValueError(f"frontier_max must be at least 1 (got {frontier_max})")
    bad = sorted(w for w in windows if not w > 0)
    if bad:
        raise ValueError(f"windows are symmetric half-widths in points, positive: {bad}")
    cells = pp_cells(rows)
    grid_drifts = sorted(drifts)
    configs_by_group: dict[tuple, set[str]] = {}
    method_of, design_of, experiment_of, map_prov = {}, {}, {}, {}
    for r in rows:
        configs_by_group.setdefault(tuple(r[k] for k in GROUP_KEYS), set()).add(r["config"])
        method_of[r["config"]] = r.get("method")
        design_of[r["history"]] = r.get("design") or design_of.get(r["history"])
        experiment_of[r["history"]] = r.get("experiment") or experiment_of.get(r["history"])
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
                    mrows.append(row)
                front = frontier(mrows, "left_worst_type1")
                for r in mrows:
                    r["on_frontier"] = any(r is f for f in front)
                settings += mrows
                head = {"grid": grid, "design": design_of.get(group[0]), **dict(zip(GROUP_KEYS, group)), "method": method,
                        "reference": reference, "window": w}
                ok = [r for r in mrows if r["status"] == "ok"]
                wrow = {**head, "n_settings": len(mrows), "n_incomplete": len(mrows) - len(ok)}
                for b in PRIMARY_BUDGETS + EXTRA_BUDGETS:
                    best, n_within = _pp_budget_pick(mrows, b)
                    pick = lambda k: best[k] if best else None
                    # the rise over no borrowing with the method's absolute worst type I error beside it
                    vals = {"best_config": pick("config"), "best_parameters": pick("parameters"),
                            "left_type1_rise": pick("left_type1_rise"), "left_worst_type1": pick("left_worst_type1"),
                            "left_type1_rise_drift": pick("left_type1_rise_drift"), "power_gain0": pick("power_gain0"),
                            "power_gain0_se": pick("power_gain0_se"), "power_drift0": pick("power_drift0"),
                            "right_power_loss": pick("right_power_loss"), "right_power_loss_se": pick("right_power_loss_se"),
                            "right_power_loss_drift": pick("right_power_loss_drift"), "right_lowest_power": pick("right_lowest_power"),
                            "borrowed_drift0": pick("borrowed_drift0")}
                    budgets.append({**head, "budget": b, "primary": b in PRIMARY_BUDGETS, "n_settings": len(mrows),
                                    "n_incomplete": len(mrows) - len(ok), "n_within": n_within, **vals})
                    tag = f"{'' if b in PRIMARY_BUDGETS else 'extra_'}b{100 * b:g}"
                    wrow.update({f"{tag}_{k}": v for k, v in (("n_within", n_within), *vals.items()) if k != "best_parameters"})
                wide.append(wrow)
                eligible = [r for r in front if r["left_worst_type1"] <= frontier_max_type1 + 1e-12]
                for rank, r in enumerate(spread(eligible, frontier_max, "left_worst_type1"), 1):
                    cert.append({"grid": grid, "design": r["design"], "experiment": experiment_of.get(group[0]), "drift_scale": "pp",
                                 "window": w, **{k: r[k] for k in GROUP_KEYS}, **prov, "method": method, "config": r["config"],
                                 "parameters": r["parameters"], "frontier_rank": rank, "frontier_size": len(front),
                                 "left_type1_rise": r["left_type1_rise"], "left_worst_type1": r["left_worst_type1"],
                                 "left_worst_drift": r["left_worst_drift"], "power_drift0": r["power_drift0"], "power_gain0": r["power_gain0"],
                                 "right_power_loss": r["right_power_loss"], "right_power_loss_drift": r["right_power_loss_drift"],
                                 "reference": reference, "borrowed_drift0": r["borrowed_drift0"]})
    return settings, budgets, wide, cert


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


def main_pp(a, rows: list[dict], out: Path) -> None:
    """The percentage-point scale: settings per window, budgets (long and side by side), frontier points and list, heat maps."""
    windows = [float(x) for x in a.windows.split(",") if x]
    drifts = [float(x) for x in a.drifts.split(",")] if a.drifts else list(ts.JOINT_PP_DRIFTS)
    try:
        settings, budgets, wide, cert = summarize_joint_pp(rows, a.grid, windows, drifts, a.frontier_max, a.frontier_max_type1)
    except ValueError as e:
        raise SystemExit(str(e)) from e
    S.write_csv(settings, out / f"{a.grid}_joint_settings.csv")
    S.write_csv(budgets, out / f"{a.grid}_joint_budgets.csv")
    S.write_csv(wide, out / f"{a.grid}_joint_budgets_wide.csv")
    S.write_csv(cert, out / f"{a.grid}_joint_frontier.csv")
    keep = ("grid", "design", "history", "n_control", "method", "window", "config", "parameters", "left_worst_type1", "left_worst_drift",
            "left_type1_rise", "power_drift0", "power_gain0", "right_lowest_power", "right_power_loss", "right_power_loss_drift", "borrowed_drift0")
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
    ap.add_argument("oc_summary")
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
    a = ap.parse_args()
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    rows = S.read_rows(Path(a.oc_summary))
    scales = {r.get("drift_scale") or "sd" for r in rows}
    if len(scales) > 1:
        raise SystemExit(f"one drift scale per summary: {sorted(scales)}")
    if scales == {"pp"}:
        return main_pp(a, rows, out)
    drifts = [float(x) for x in a.drifts.split(",")] if a.drifts else list(ts.WINDOW_DRIFTS)
    settings, budgets, cert = summarize_joint(rows, a.grid, a.window, drifts, a.frontier_max, a.frontier_max_type1)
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
