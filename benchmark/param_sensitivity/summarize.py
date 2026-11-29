"""Parameter sensitivity tables from an operating-characteristics summary (an ``oc_summary.csv`` written by the simulators).

For every method and every one of its tuning parameters (a "ladder": the same method with one parameter moved, the
others held), per history and current-control size, one row per parameter value:

- the type I error at drift 0 (the current control's true value equals the historical anchor) and the worst type I
  error over the drift window, i.e. the largest of the rates at the simulated drifts inside the window, with its drift;
- the power at drift 0;
- the changes against the ladder's reference: the largest type I increase at the same drift over the window and the
  power gain at drift 0. The reference is no borrowing (paired differences and SEs from the simulator: same replicates,
  same random numbers), except when the method's own zero-borrowing end is a different analysis and the grid has it
  (test-then-pool alpha = 1, PSCL A = 0, the commensurate prior without the external controls): then that end, because
  the question is what the parameter buys. Those differences are not paired in the summary files; their SE is the
  independent-settings approximation sqrt(se1^2 + se2^2);
- the step from the previous value: the largest type I change at any one drift and the power change at drift 0.

Per ladder it reads off the power gain within a budget of type I increase (+1, +2.5, +5 percentage points), choosing
among that ladder's settings, with the cost actually spent and where. These read-offs are empirical and restricted to
the simulated settings and drifts; the choice and the reported gain use the same replicates, so the gain is slightly
optimistic, and the SE of a maximum is the pointwise SE at the drift where it occurs.

A setting with any cell of the window missing (rate or paired difference) is kept as an incomplete row with no
metrics and never chosen by a budget.

Usage:
    python benchmark/param_sensitivity/summarize.py <oc_summary.csv> --grid <name> --out <folder>
        [--drifts -0.5,...,0.5] [--report-group history,n_control[,title]]...
"""
from __future__ import annotations

import argparse
import csv
import math
import re
from dataclasses import dataclass, field
from pathlib import Path

BUDGETS = (0.01, 0.025, 0.05)
GROUP_KEYS = ("history", "n_control")

TRIM = {"t10": "trim [0.1, 0.9]", "t01": "trim [0.01, 0.99]"}
VAGUE = {"": "vague part: plan default", "_ui": "vague part: unit information"}


@dataclass(frozen=True)
class Ladder:
    method: str
    parameter: str              # label; {name} fields are filled from the pattern's fixed named groups (formatted)
    pattern: str                # full match on the configuration id; group "value" is the ladder value
    order: str                  # "more" (larger value borrows more), "less" (larger borrows less), "none" (not monotone)
    top: str | None = None      # configuration id template of an extra point at `top_value` (e.g. prior odds 1)
    top_value: float | None = None
    zero: str | None = None     # the method's own zero-borrowing end, when it is a different analysis from no borrowing
    primary: bool = False       # the method's main ladder (in the report tables and the plot)
    labels: dict = field(default_factory=dict)   # group name -> {raw: text} for the parameter label


LADDERS = (
    Ladder("PP_FIXED", "a0", r"pp_a0_(?P<value>\d[\d.]*)", "more", primary=True),
    Ladder("NPP", "b in a0 ~ Beta(1, b)", r"npp_b(?P<value>\d[\d.]*)", "less", primary=True),
    Ladder("RMAP", "robust weight w", r"rmap_w(?P<value>\d[\d.]*)", "less", primary=True),
    Ladder("SAM", "delta in SD units (prior odds 1)", r"sam_d(?P<value>\d[\d.]*)sd", "none", primary=True),
    Ladder("SAM", "prior odds of no conflict, delta {delta} SD", r"sam_d(?P<delta>\d[\d.]*)sd_q(?P<value>\d[\d.]*)", "more",
           top="sam_d{delta}sd", top_value=1.0),
    Ladder("TEST_THEN_POOL", "test level alpha", r"ttp_a(?P<value>\d[\d.]*)", "less", zero="ttp_a1", primary=True),
    Ladder("DISCOUNT_PRIOR", "Weibull scale", r"discount_scale(?P<value>\d[\d.]*)", "less", primary=True),
    Ladder("COMMENSURATE", "T (scale of the commensurability prior)", r"commensurate_T(?P<value>\d[\d.]*)", "more",
           zero="commensurate_noext", primary=True),
    Ladder("PSCL", "A, external patients' worth borrowed in total", r"pscl_A(?P<value>\d+)", "more", zero="pscl_A0",
           primary=True),
    Ladder("PS_SAM", "delta in SD units ({trim}, {ui}, prior odds 1)", r"ps_sam_d(?P<value>\d[\d.]*)sd_(?P<trim>t01|t10)(?P<ui>_ui)?",
           "none", labels={"trim": TRIM, "ui": VAGUE}),
    Ladder("PS_SAM", "prior odds of no conflict, delta {delta} SD ({trim}, {ui})",
           r"ps_sam_d(?P<delta>\d[\d.]*)sd_(?P<trim>t01|t10)(?P<ui>_ui)?_o(?P<value>\d[\d.]*)", "more",
           top="ps_sam_d{delta}sd_{trim}{ui}", top_value=1.0, labels={"trim": TRIM, "ui": VAGUE}),
)
# the PS_SAM delta ladder at the default trim and vague part is that method's main ladder
PRIMARY_FIXED = {("PS_SAM", (("trim", "t10"), ("ui", "")))}

GRID_NOTES = {
    "continuous_calib_v1": "Continuous outcome; SD is the outcome SD (sigma = 10, 88 for Crohn). Robust MAP: tau ~ "
                           "HalfNormal(sigma / 2). Commensurate prior: tau ~ Gamma(shape 1, rate sigma^2 / T). NPP: a0 ~ "
                           "Beta(1, b). Discount prior: Weibull shape 3. SAM: pooled-normal informative part.",
    "track_s_binary_pilot": "Binary outcome; the SD unit is fixed at sqrt(0.30 x 0.70) = 0.458 for every history, so +-0.5 SD "
                            "is +-0.23 on the rate scale and the effect 0.4 SD is +0.18. Robust MAP: tau ~ "
                            "HalfNormal(0.5) on the logit scale. Commensurate prior: tau ~ Gamma(shape 1, rate 1 / (0.21 T)). "
                            "NPP: a0 ~ Beta(1, b). Test-then-pool: chi-square test. SAM: pooled Beta informative part. "
                            "Each history is one realised history from the history bank; results are conditional on it.",
    "covariate_calib_v1": "Participant-level data with covariates; compare PSCL and PS_SAM only with each other. Drift is "
                          "measured from an oracle-standardised anchor of the realised history (the outcome model refitted on "
                          "the history, applied to the current patients); SD unit: the marginal SD of the current-control "
                          "outcome (7.11) for continuous, sqrt(p (1 - p)) at the anchor (0.48) for binary. PSCL is frequentist "
                          "(one-sided Wald test); PS_SAM re-weights the external controls by propensity score (default trim "
                          "[0.1, 0.9]). See examples/oc_full/covariate_calib_v1/FINDINGS.md.",
}


def _f(x) -> float | None:
    try:
        v = float(x)
    except (TypeError, ValueError):
        return None
    return None if math.isnan(v) else v


def read_rows(path: Path) -> list[dict]:
    with open(path, newline="") as fh:
        return list(csv.DictReader(fh))


def ladder_members(ladder: Ladder, configs: set[str]) -> dict[tuple, list[tuple[float, str]]]:
    """The configurations of one ladder, keyed by the values of its fixed groups: {fixed: [(value, config), ...]}."""
    out: dict[tuple, list[tuple[float, str]]] = {}
    rx = re.compile(ladder.pattern)
    for c in configs:
        m = rx.fullmatch(c)
        if not m:
            continue
        fixed = tuple(sorted((k, v or "") for k, v in m.groupdict().items() if k != "value"))
        out.setdefault(fixed, []).append((float(m.group("value")), c))
    if ladder.top:
        for fixed, members in out.items():
            top = ladder.top.format(**dict(fixed))
            if top in configs and top not in {c for _, c in members}:
                members.append((ladder.top_value, top))
    for members in out.values():
        members.sort(key=lambda vc: vc[0], reverse=ladder.order == "less")   # less borrowing first when monotone
    return out


def ladder_label(ladder: Ladder, fixed: tuple) -> str:
    vals = {k: ladder.labels.get(k, {}).get(v, v) for k, v in fixed}
    return ladder.parameter.format(**vals)


def is_primary(ladder: Ladder, fixed: tuple) -> bool:
    return (ladder.primary and not fixed) or (ladder.method, fixed) in PRIMARY_FIXED


def _cells(rows: list[dict]) -> dict:
    """(group, config, effect > 0, drift) -> row."""
    cells = {}
    for r in rows:
        eff, drift = _f(r.get("effect_sd")), _f(r.get("hist_shift_sd"))
        if eff is None or drift is None:
            continue
        key = (tuple(r[k] for k in GROUP_KEYS), r["config"], eff > 0, drift)
        if key in cells:
            raise ValueError(f"duplicate cell {key}")
        cells[key] = r
    return cells


def _against_no_borrow(cells: dict, group: tuple, r: dict, effect: bool, drift: float) -> bool:
    """The row's paired difference is against no borrowing: either the file says so (reference_config) or, for files
    without that column, the difference equals this rate minus the no-borrowing rate of the same cell."""
    diff = _f(r.get("rejection_diff_vs_reference"))
    if diff is None:
        return False
    ref = r.get("reference_config")
    if ref:
        return ref == "no_borrow"
    nb = cells.get((group, "no_borrow", effect, drift))
    nb_rate, rate = (_f(nb.get("rejection_rate")) if nb else None), _f(r.get("rejection_rate"))
    return nb_rate is not None and rate is not None and abs(rate - nb_rate - diff) < 1e-6


def setting_metrics(cells: dict, group: tuple, config: str, window_drifts: list[float]) -> dict:
    """The absolute rates and the paired changes against no borrowing of one setting; {"status": "incomplete", ...}
    when any rate or paired difference of the window, or the drift-0 power cell, is missing."""
    missing = []
    null = []
    for d in window_drifts:
        r = cells.get((group, config, False, d))
        if r is None or _f(r.get("rejection_rate")) is None:
            missing.append(f"null at drift {d:g}")
        elif not _against_no_borrow(cells, group, r, False, d):
            missing.append(f"paired difference against no borrowing at drift {d:g}")
        else:
            null.append((d, r))
    alt0 = cells.get((group, config, True, 0.0))
    if alt0 is None or _f(alt0.get("rejection_rate")) is None or not _against_no_borrow(cells, group, alt0, True, 0.0):
        missing.append("power at drift 0 with its paired difference")
    if 0.0 not in window_drifts:
        missing.append("drift 0 not in the window")
    if missing:
        return {"status": "incomplete", "missing": "; ".join(missing)}
    t1 = [(d, _f(r["rejection_rate"]), _f(r["rejection_rate_mc_se"])) for d, r in null]
    worst_d, worst, worst_se = max(t1, key=lambda x: (x[1], -abs(x[0])))
    diffs = [(d, _f(r["rejection_diff_vs_reference"]), _f(r.get("rejection_diff_mc_se"))) for d, r in null]
    inc_d, inc, inc_se = max(diffs, key=lambda x: (x[1], -abs(x[0])))
    at0 = {d: (x, s) for d, x, s in t1}[0.0]
    return {"status": "ok", "missing": "",
            "type1_drift0": at0[0], "type1_drift0_se": at0[1],
            "type1_worst": worst, "type1_worst_se": worst_se, "type1_worst_drift": worst_d,
            "nb_type1_increase_max": inc, "nb_type1_increase_max_se": inc_se, "nb_type1_increase_drift": inc_d,
            "power_drift0": _f(alt0["rejection_rate"]), "power_drift0_se": _f(alt0["rejection_rate_mc_se"]),
            "nb_power_gain": _f(alt0["rejection_diff_vs_reference"]), "nb_power_gain_se": _f(alt0.get("rejection_diff_mc_se")),
            "reps": alt0.get("reps")}


def step(cells: dict, group: tuple, config: str, ref: str, window_drifts: list[float]) -> dict | None:
    """`config` against `ref` at the same drifts: largest type I change over the window (and where) and the power change
    at drift 0, with independent-settings SEs; exactly 0 with SE 0 when the two are the same configuration."""
    if config == ref:
        return {"type1_increase_max": 0.0, "type1_increase_max_se": 0.0, "type1_increase_drift": 0.0,
                "power_gain": 0.0, "power_gain_se": 0.0}
    inc = []
    for d in window_drifts:
        a, b = cells.get((group, config, False, d)), cells.get((group, ref, False, d))
        if a is None or b is None:
            return None
        inc.append((d, _f(a["rejection_rate"]) - _f(b["rejection_rate"]),
                    math.hypot(_f(a["rejection_rate_mc_se"]), _f(b["rejection_rate_mc_se"]))))
    a, b = cells.get((group, config, True, 0.0)), cells.get((group, ref, True, 0.0))
    if not inc or a is None or b is None:
        return None
    d, x, se = max(inc, key=lambda t: (t[1], -abs(t[0])))
    return {"type1_increase_max": x, "type1_increase_max_se": se, "type1_increase_drift": d,
            "power_gain": _f(a["rejection_rate"]) - _f(b["rejection_rate"]),
            "power_gain_se": math.hypot(_f(a["rejection_rate_mc_se"]), _f(b["rejection_rate_mc_se"]))}


def summarize(rows: list[dict], grid: str, window: float = 0.5, drifts: list[float] | None = None) -> tuple[list[dict], list[dict]]:
    """Every ladder row and every budget read-off of one oc_summary."""
    cells = _cells(rows)
    grid_drifts = sorted(drifts) if drifts else sorted({k[3] for k in cells})
    window_drifts = [d for d in grid_drifts if abs(d) <= window + 1e-9]
    configs_by_group: dict[tuple, set[str]] = {}
    for (group, config, _, _) in cells:
        configs_by_group.setdefault(group, set()).add(config)
    out, budgets = [], []
    for group in sorted(configs_by_group):
        configs = configs_by_group[group]
        base = setting_metrics(cells, group, "no_borrow", window_drifts) if "no_borrow" in configs else {"status": "missing"}
        for ladder in LADDERS:
            for fixed, members in sorted(ladder_members(ladder, configs).items()):
                parameter = ladder_label(ladder, fixed)
                primary = is_primary(ladder, fixed)
                reference = ladder.zero if ladder.zero and ladder.zero in configs else "no_borrow"
                ref_m = setting_metrics(cells, group, reference, window_drifts) if reference != "no_borrow" else base
                prev, prev_ok, ladder_rows = None, False, []
                for value, config in members:
                    m = setting_metrics(cells, group, config, window_drifts)
                    if m["status"] == "ok" and ref_m.get("status") != "ok":
                        m = {"status": "reference incomplete",
                             "missing": f"the reference {reference} is incomplete: {ref_m.get('missing', 'missing')}"}
                    row = {"grid": grid, **dict(zip(GROUP_KEYS, group)), "method": ladder.method, "parameter": parameter,
                           "primary": primary, "value": value, "config": config, "order": ladder.order,
                           "reference": reference, "drifts": ",".join(f"{d:g}" for d in window_drifts), **m}
                    if m["status"] == "ok":
                        vs = step(cells, group, config, reference, window_drifts) if reference != "no_borrow" else {
                            "type1_increase_max": m["nb_type1_increase_max"], "type1_increase_max_se": m["nb_type1_increase_max_se"],
                            "type1_increase_drift": m["nb_type1_increase_drift"], "power_gain": m["nb_power_gain"],
                            "power_gain_se": m["nb_power_gain_se"]}
                        st = step(cells, group, config, prev, window_drifts) if prev and prev_ok else None
                        row.update(vs)
                        row.update({"step_type1_change_max": st["type1_increase_max"] if st else None,
                                    "step_type1_change_drift": st["type1_increase_drift"] if st else None,
                                    "step_power_change": st["power_gain"] if st else None,
                                    "reference_type1_worst": ref_m.get("type1_worst") if ref_m.get("status") == "ok" else None,
                                    "reference_power_drift0": ref_m.get("power_drift0") if ref_m.get("status") == "ok" else None})
                    prev, prev_ok = config, m["status"] == "ok"
                    ladder_rows.append(row)
                out += ladder_rows
                ok_rows = [r for r in ladder_rows if r["status"] == "ok"]
                for b in BUDGETS:
                    within = [r for r in ok_rows if r["type1_increase_max"] <= b + 1e-12]
                    best = max(within, key=lambda r: r["power_gain"]) if within else None
                    budgets.append({"grid": grid, **dict(zip(GROUP_KEYS, group)), "method": ladder.method, "parameter": parameter,
                                    "primary": primary, "reference": reference, "budget": b,
                                    "n_settings": len(ladder_rows), "n_incomplete": len(ladder_rows) - len(ok_rows),
                                    "n_within": len(within), "best_value": best["value"] if best else None,
                                    "best_config": best["config"] if best else None,
                                    "power_gain": best["power_gain"] if best else None,
                                    "power_gain_se": best["power_gain_se"] if best else None,
                                    "type1_increase_max": best["type1_increase_max"] if best else None,
                                    "type1_increase_drift": best["type1_increase_drift"] if best else None,
                                    "type1_worst": best["type1_worst"] if best else None,
                                    "nb_type1_increase_max": best["nb_type1_increase_max"] if best else None})
    return out, budgets


def write_csv(rows: list[dict], path: Path) -> None:
    if not rows:
        path.write_text("")
        return
    fields = list(dict.fromkeys(k for r in rows for k in r))
    with open(path, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fields)
        w.writeheader()
        for r in rows:
            w.writerow({k: ("" if r.get(k) is None else (f"{r[k]:.6g}" if isinstance(r[k], float) else r[k])) for k in fields})


def _pct(x, se=None) -> str:
    return "—" if x is None else f"{x * 100:.1f}" + (f" ({se * 100:.1f})" if se is not None else "")


def _pts(x, se=None) -> str:
    return "—" if x is None else f"{x * 100:+.1f}" + (f" ({se * 100:.1f})" if se is not None else "")


ORDER_WORDS = {"more": "a larger value borrows more", "less": "a larger value borrows less",
               "none": "not a monotone borrowing knob: it sets how the weight separates agreement from conflict"}


def report_section(rows: list[dict], budgets: list[dict], grid: str, group: tuple, title: str, fig_dir: Path | None = None) -> str:
    """Markdown for one history and control size."""
    sel = [r for r in rows if tuple(str(r[k]) for k in GROUP_KEYS) == group]
    if not sel:
        raise ValueError(f"no rows for {group}")
    ok = [r for r in sel if r["status"] == "ok"]
    if not ok:
        return f"### {title}\n\nNo complete setting in this group: every ladder row is incomplete (see the CSV for what is missing).\n"
    first = ok[0]
    lines = [f"### {title}", "",
             f"Drifts simulated in the window: {first['drifts']} (SD units). Drift = the historical controls' advantage over "
             f"the current controls' true value, signed in the outcome's good direction: negative drift = the history did "
             f"worse, so borrowing makes the treatment look better and the type I error rises; positive drift = the history "
             f"did better, so borrowing can hide a real effect. Power: effect 0.4 SD at drift 0. Decision threshold 0.975 "
             f"(Bayesian posterior probability; frequentist methods one-sided 0.025). {first['reps']} replicates per cell. "
             f"Rates in %, changes in percentage points, Monte Carlo SE in brackets.",
             "", GRID_NOTES.get(grid, ""), ""]
    nb = [r for r in ok if r["reference"] == "no_borrow"]
    if nb:
        lines += [f"No borrowing: type I error {_pct(nb[0]['reference_type1_worst'])}% at its worst drift, power at drift 0 "
                  f"{_pct(nb[0]['reference_power_drift0'])}%.", ""]
    lines += ["**Power gain at drift 0 within a type I budget.** Budget = the largest type I increase over the ladder's "
              "reference at any simulated drift. Reference: no borrowing (paired SE), or the method's own zero-borrowing end "
              "when that is a different analysis (marked *, SE from the independent-settings approximation). Each cell gives "
              "the gain, the setting, the estimated cost and where it occurs, and the setting's absolute worst type I error. "
              "The costs are estimates; the SE of a maximum is pointwise; the uncertainty of choosing a setting on the same "
              "replicates is not included (so the gains are optimistic); everything is restricted to the simulated settings "
              "and drifts. Gains measured against different references (* rows against the rest) are not a common budget: "
              "compare methods on the absolute worst type I error and power (the curves).", "",
              "| method | parameter | +1 point | +2.5 points | +5 points |", "|---|---|---|---|---|"]
    keyed: dict[tuple, dict] = {}
    for b in budgets:
        if tuple(str(b[k]) for k in GROUP_KEYS) == group and b["primary"]:
            keyed.setdefault((b["method"], b["parameter"]), {})[b["budget"]] = b
    for (method, parameter), bb in keyed.items():
        cells = []
        for budget in BUDGETS:
            x = bb.get(budget)
            cells.append("none" if not x or x["best_config"] is None else
                         f"{_pts(x['power_gain'], x['power_gain_se'])} at {x['best_value']:g} (cost {_pts(x['type1_increase_max'])} "
                         f"at drift {x['type1_increase_drift']:+g}; worst {_pct(x['type1_worst'])}%)")
        star = "*" if next(iter(bb.values()))["reference"] != "no_borrow" else ""
        lines.append(f"| {method}{star} | {parameter} | " + " | ".join(cells) + " |")
    lines += ["", "Every ladder, including the secondary ones (prior odds, trim, vague part), is in the CSV next to this report.", ""]
    by_ladder: dict[tuple, list[dict]] = {}
    for r in sel:
        if r["primary"]:
            by_ladder.setdefault((r["method"], r["parameter"]), []).append(r)
    for (method, parameter), lr in by_ladder.items():
        ref = lr[0]["reference"]
        okr = [r for r in lr if r["status"] == "ok"]
        ref_txt = "no borrowing" if ref == "no_borrow" else \
            (f"the method's own zero-borrowing end ({ref}: worst type I {_pct(okr[0].get('reference_type1_worst'))}%, "
             f"power {_pct(okr[0].get('reference_power_drift0'))}%)" if okr else ref)
        lines += [f"**{method}, {parameter}** ({ORDER_WORDS[lr[0]['order']]}). Changes against {ref_txt}.", "",
                  "| value | type I, drift 0 | worst type I (drift) | power, drift 0 | power gain | largest type I increase (drift) "
                  "| step from previous: largest type I change (drift), power change |", "|---|---|---|---|---|---|---|"]
        for r in lr:
            if r["status"] != "ok":
                lines.append(f"| {r['value']:g} | incomplete: {r['missing']} | | | | | |")
                continue
            stp = "—" if r["step_type1_change_max"] is None else \
                f"{_pts(r['step_type1_change_max'])} ({r['step_type1_change_drift']:+g}), {_pts(r['step_power_change'])}"
            lines.append(f"| {r['value']:g} | {_pct(r['type1_drift0'])} | {_pct(r['type1_worst'])} ({r['type1_worst_drift']:+g}) | "
                         f"{_pct(r['power_drift0'])} | {_pts(r['power_gain'], r['power_gain_se'])} | "
                         f"{_pts(r['type1_increase_max'], r['type1_increase_max_se'])} ({r['type1_increase_drift']:+g}) | {stp} |")
        lines.append("")
    if fig_dir is not None:
        fig = plot_curves(ok, fig_dir / f"curves_{grid}_{'_'.join(group)}.png", title)
        lines += [f"![{title}]({fig.name})", ""]
    return "\n".join(lines)


def plot_curves(rows: list[dict], path: Path, title: str) -> Path:
    """One line per primary ladder: worst type I error (x) against power at drift 0 (y), in ladder order."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(figsize=(7.5, 5.2), dpi=150)
    by: dict[str, list[dict]] = {}
    for r in rows:
        if r["primary"]:
            by.setdefault(r["method"], []).append(r)
    for method, lr in by.items():
        ax.plot([r["type1_worst"] * 100 for r in lr], [r["power_drift0"] * 100 for r in lr], marker="o", ms=3, lw=1.2, label=method)
    nb = [r for r in rows if r["reference"] == "no_borrow"]
    if nb:
        ax.scatter([nb[0]["reference_type1_worst"] * 100], [nb[0]["reference_power_drift0"] * 100], color="black", zorder=5,
                   label="no borrowing")
    ax.set_xlabel("worst type I error over the simulated drifts (%)")
    ax.set_ylabel("power at drift 0 (%)")
    ax.set_title(title, fontsize=10)
    ax.grid(alpha=0.3)
    ax.legend(fontsize=7, ncol=2)
    fig.tight_layout()
    path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(path)
    plt.close(fig)
    return path


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("oc_summary")
    ap.add_argument("--grid", required=True, help="a name for this grid, used in the file names and to pick its notes")
    ap.add_argument("--out", required=True)
    ap.add_argument("--window", type=float, default=0.5, help="drift window in SD units (default 0.5)")
    ap.add_argument("--drifts", default="", help="the declared drift grid, comma-separated (default: the drifts in the file)")
    ap.add_argument("--report-group", action="append", default=[], help="history,n_control[,title] for a Markdown section")
    a = ap.parse_args()
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    drifts = [float(x) for x in a.drifts.split(",")] if a.drifts else None
    rows, budgets = summarize(read_rows(Path(a.oc_summary)), a.grid, a.window, drifts)
    write_csv(rows, out / f"{a.grid}_ladders.csv")
    write_csv(budgets, out / f"{a.grid}_budgets.csv")
    sections = []
    for spec in a.report_group:
        parts = spec.split(",", 2)
        sections.append(report_section(rows, budgets, a.grid, tuple(parts[:2]),
                                       parts[2] if len(parts) > 2 else f"{parts[0]}, n_c = {parts[1]}", fig_dir=out))
    if sections:
        (out / f"{a.grid}_report.md").write_text("\n\n".join(sections) + "\n")
    n_inc = sum(r["status"] != "ok" for r in rows)
    print(f"{a.grid}: {len(rows)} ladder rows ({n_inc} incomplete), {len(budgets)} budget read-offs -> {out}")


if __name__ == "__main__":
    main()
