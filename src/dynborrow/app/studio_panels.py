"""The results page, without a primary analysis (Steve 2026-11-30): every method side by side in three panels with the
same row order, then what to check. Pure functions on the comparison rows, the verdicts, the engine results and the
dataset; the page (studio.py) only draws them.

Panel 1, the test of H0: one-sided p for the frequentist methods and the posterior probability of the null region,
1 - P(event | data), for the Bayesian ones, so both read 'smaller = more evidence' on one axis.
Panel 2, the control estimate after borrowing: the posterior density of the control rate or mean where it can be worked
out exactly from the engine's own prior mixture and the concurrent controls (checked against the engine's posterior mean;
otherwise the interval only), the confidence interval for the frequentist methods.
Panel 3, the treatment effect: one interval per method and its width relative to no borrowing.
"""
from __future__ import annotations

import math
import re
from typing import Any

import numpy as np
from scipy import stats
from scipy.special import betaln

from ..screening import ANCHORS
from . import studio_support as S
from .views import _decimals

MEAN_TOL = 2e-3          # relative to the control scale: an exact density must reproduce the engine's posterior mean


# ---------------------------------------------------------------------------------------------- data strip
def data_tiles(dataset: dict) -> list[dict]:
    """Treatment, concurrent control and external control, as observed (rates with counts; means with n; events / n)."""
    ep = dataset["endpoint"]["type"]
    cur = dataset.get("current") or {}
    hist = dataset.get("historical") or []
    t, c = cur.get("treatment") or {}, cur.get("control") or {}
    out = []
    if ep == "binary":
        X, N = sum(h.get("x") or 0 for h in hist), sum(h.get("n") or 0 for h in hist)
        for label, x, n in (("Treatment", t.get("x"), t.get("n")), ("Concurrent control", c.get("x"), c.get("n")),
                            ("External control", X if hist else None, N if hist else None)):
            if x is None or not n:
                continue
            out.append({"label": label, "value": f"{100 * x / n:.0f}%", "sub": f"{x}/{n}"})
    elif ep == "continuous":
        ns = [h.get("n") or 0 for h in hist]
        ext = (sum((h.get("mean") or 0) * (h.get("n") or 0) for h in hist) / sum(ns)) if hist and sum(ns) else None
        for label, m, n in (("Treatment", t.get("mean"), t.get("n")), ("Concurrent control", c.get("mean"), c.get("n")),
                            ("External control", ext, sum(ns) if hist else None)):
            if m is None:
                continue
            out.append({"label": label, "value": f"{m:.3g}", "sub": f"mean, n {n}"})
    else:
        def ev(arm):
            e = arm.get("events")
            if e is None and isinstance(arm.get("interval_events"), list):
                e = sum(arm["interval_events"])
            return e
        for label, arm in (("Treatment", t), ("Concurrent control", c)):
            if ev(arm) is not None:
                out.append({"label": label, "value": f"{ev(arm)}/{arm.get('n')}", "sub": "events / patients"})
        e_h = [ev(h) for h in hist]
        if hist and all(e is not None for e in e_h):
            n_h = [h.get("n") for h in hist]
            out.append({"label": "External control", "value": f"{sum(e_h)}" + (f"/{sum(n_h)}" if all(n_h) else ""),
                        "sub": "events / patients"})
    return out


# ---------------------------------------------------------------------------------------------- row order
def ordered(rows: list[dict]) -> list[dict]:
    """No borrowing first, full pooling last, the others by their control estimate from the no-borrowing end to the
    full-pooling end (a method without a control estimate just before full pooling)."""
    base = [r for r in rows if not r.get("base_config_id")]
    nb = next((r for r in base if r["method_id"] == "NO_BORROW"), None)
    fp = next((r for r in base if r["method_id"] == "FULL_POOL"), None)

    def ctl(r):
        c = r.get("control") or {}
        return c.get("point") if r.get("status") == "ok" else None
    a, b = (ctl(nb) if nb else None), (ctl(fp) if fp else None)
    sign = 1.0 if a is None or b is None or b >= a else -1.0
    middle = [r for r in base if r is not nb and r is not fp]
    middle.sort(key=lambda r: (ctl(r) is None, sign * ((ctl(r) or 0.0) - (a or 0.0))))
    return ([nb] if nb else []) + middle + ([fp] if fp else [])


# ---------------------------------------------------------------------------------------------- panel 1: the test
def test_rows(rows: list[dict], verdicts: list[dict], cut: float | None, level: float | None,
              hyp: dict[str, str], register=None) -> dict[str, Any]:
    """One entry per method: the value on the 'smaller = more evidence' axis, its label and its own threshold."""
    by = {v["config_id"]: v for v in verdicts}
    out = []
    for r in ordered(rows):
        v = by.get(r["config_id"]) or {}
        name = S.short_name(r["method_id"], register)
        if v.get("kind") == "probability" and v.get("value") is not None and cut is not None:
            val, thr = 1.0 - float(v["value"]), 1.0 - cut
            text = f"P({hyp['complement']}) {_fmt_vs(val, thr, bool(v.get('meets')))}"
        elif v.get("kind") == "p_value" and v.get("value") is not None and v.get("level", level) is not None:
            # a two-sided test (PSKM) is judged at twice the one-sided level and only in the rule's direction
            val, thr = float(v["value"]), float(v.get("level", level))
            text = f"{'two-sided ' if v.get('sides') == 'two-sided' else ''}p {_fmt_vs(val, thr, bool(v.get('meets')))}"
        else:
            val, thr, text = None, None, ("no result" if r.get("status") != "ok" else "not judged")
        out.append({"config_id": r["config_id"], "method_id": r["method_id"], "name": name, "value": val,
                    "threshold": thr, "text": text, "rejects": bool(v.get("meets")) if val is not None else None})
    judged = [x for x in out if x["rejects"] is not None]
    yes = [x["name"] for x in judged if x["rejects"]]
    if not judged:
        sentence = "No method could be judged against the decision rule."
    elif not yes:
        sentence = "No method rejects H₀."
    elif len(yes) == len(judged):
        sentence = f"All {len(judged)} methods reject H₀."
    else:
        sentence = f"{len(yes)} of {len(judged)} methods reject H₀: {_list(yes)}."
    ths = [x["threshold"] for x in out if x["threshold"] is not None]
    shared = ths[0] if ths and all(math.isclose(t, ths[0], rel_tol=1e-9, abs_tol=0.0) for t in ths) else None
    two = any((by.get(x["config_id"]) or {}).get("sides") == "two-sided" for x in out)
    note = (f"Rejects H₀ in the shaded zone, below {shared:g}: "
            + ("p (a two-sided p only in the direction of benefit)" if two else "one-sided p")
            + f", or posterior P({hyp['complement']})."
            if shared is not None else
            f"Each row rejects H₀ below its own mark: one-sided p below {level:g} (frequentist"
            + (f"; two-sided p below {2 * level:g}, in the direction of benefit only" if any(
                (by.get(x["config_id"]) or {}).get("sides") == "two-sided" for x in out) else "")
            + f"), posterior P({hyp['complement']}) below {1 - cut:g} (Bayesian)." if cut is not None and level is not None else "")
    return {"rows": out, "sentence": sentence, "shared_threshold": shared, "note": note}


def _fmt_small(x: float) -> str:
    return f"{x:.3f}" if x >= 0.001 else f"{x:.1e}"


def _fmt_vs(x: float, thr: float, rejects: bool) -> str:
    """x with three decimals, or more when three would show it on the threshold or on the wrong side of it (Codex):
    0.0249 against 0.025 reads 0.0249."""
    if x < 0.001:
        for k in range(1, 8):
            txt = f"{x:.{k}e}"
            r = float(txt)
            if r != thr and (r < thr) == rejects:
                return txt
        return f"{x:.10g}"
    for d in range(3, 9):
        r = round(x, d)
        if r != round(thr, 10) and (r < thr) == rejects:
            return f"{x:.{d}f}"
    return f"{x:.10g}"


def _list(names: list[str]) -> str:
    """'A, B and C'; the benchmarks in lower case inside a sentence ('PSCL and full pooling')."""
    names = [n[0].lower() + n[1:] if n in ("No borrowing", "Full pooling") else n for n in names]
    return names[0] if len(names) == 1 else ", ".join(names[:-1]) + " and " + names[-1]


def _num(x: float, d: int) -> str:
    return f"{x:.{d}f}".replace("-", "−")


def _signed(x: float, d: int) -> str:
    return f"{x:+.{d}f}".replace("-", "−")


# ---------------------------------------------------------------------------------------------- panel 2: control
def _a0_prior(params: dict | None) -> tuple[float, float]:
    m = re.fullmatch(r"\s*Beta\(\s*([\d.]+)\s*,\s*([\d.]+)\s*\)\s*", str((params or {}).get("a0_prior") or "Beta(1, 1)"))
    if isinstance((params or {}).get("a0_prior"), dict):
        p = params["a0_prior"]
        return float(p.get("a", 1)), float(p.get("b", 1))
    return (float(m.group(1)), float(m.group(2))) if m else (1.0, 1.0)


def control_density(row: dict, result: dict, dataset: dict, plan: dict | None, grid: np.ndarray) -> np.ndarray | None:
    """The posterior density of the control rate (binary) or mean (continuous) on `grid`, worked out exactly from the
    engine's prior mixture and the concurrent controls; NPP by integrating over a0 (400-point grid). None when the
    method is frequentist, has no closed form here, or the result does not reproduce the engine's posterior mean."""
    if row.get("status") != "ok" or S.inference_word(row["method_id"]) == "Frequentist":
        return None
    ep = dataset["endpoint"]["type"]
    cur = (dataset.get("current") or {}).get("control") or {}
    mix = ((result or {}).get("borrowing") or {}).get("control_prior_mixture") or []
    params = next((c.get("params") or {} for c in (plan or {}).get("configurations", []) if c["config_id"] == row["config_id"]), {})
    target = (row.get("control") or {}).get("point")
    dens, mean, sd_m = None, None, None
    try:
        if ep == "binary" and cur.get("x") is not None and cur.get("n"):
            x, n = int(cur["x"]), int(cur["n"])
            if row["method_id"] == "NPP":
                # only the platform's own engine pools the external studies under one common a0; BayesPPD's random a0 and
                # the NPP package are different posteriors: interval only (Codex)
                if "npp_quadrature" not in str(((result or {}).get("engine") or {}).get("function") or ""):
                    return None
                hist = dataset.get("historical") or []
                X, N = sum(h["x"] for h in hist), sum(h["n"] for h in hist)
                cp = ((plan or {}).get("estimand") or {}).get("control_vague_prior") or {}
                a, b = float(cp.get("a", 1)), float(cp.get("b", 1))
                pa, pb = _a0_prior(params)
                a0 = (np.arange(400) + 0.5) / 400
                logw = (stats.beta.logpdf(a0, pa, pb) + betaln(a + a0 * X + x, b + a0 * (N - X) + n - x)
                        - betaln(a + a0 * X, b + a0 * (N - X)))
                w = np.exp(logw - logw.max()); w /= w.sum()
                A, B = a + a0 * X + x, b + a0 * (N - X) + n - x
                dens = sum(wi * stats.beta.pdf(grid, Ai, Bi) for wi, Ai, Bi in zip(w, A, B))
                mu = A / (A + B)
                mean = float(np.sum(w * mu))
                sd_m = math.sqrt(max(float(np.sum(w * (mu * (1 - mu) / (A + B + 1) + mu ** 2))) - mean ** 2, 0.0))
            elif mix and all("a" in m and "b" in m for m in mix) and not any("plug_in" in str(m.get("component")) for m in mix):
                mix = [m for m in mix if m.get("weight", 0) > 0]          # a zero-weight component plays no part (Codex)
                lw = np.array([math.log(m["weight"]) + betaln(m["a"] + x, m["b"] + n - x) - betaln(m["a"], m["b"]) for m in mix])
                w = np.exp(lw - lw.max()); w /= w.sum()
                A = np.array([m["a"] + x for m in mix]); B = np.array([m["b"] + n - x for m in mix])
                dens = sum(wi * stats.beta.pdf(grid, Ai, Bi) for wi, Ai, Bi in zip(w, A, B))
                mu = A / (A + B)
                mean = float(np.sum(w * mu))
                sd_m = math.sqrt(max(float(np.sum(w * (mu * (1 - mu) / (A + B + 1) + mu ** 2))) - mean ** 2, 0.0))
            scale = 1.0
        elif ep == "continuous" and cur.get("mean") is not None and cur.get("sd") and cur.get("n"):
            if mix and all("mean" in m and "sd" in m for m in mix) and not any("plug_in" in str(m.get("component")) for m in mix):
                mix = [m for m in mix if m.get("weight", 0) > 0]
                ybar, se2 = float(cur["mean"]), float(cur["sd"]) ** 2 / float(cur["n"])
                lw = np.array([math.log(m["weight"]) + stats.norm.logpdf(ybar, m["mean"], math.sqrt(m["sd"] ** 2 + se2)) for m in mix])
                w = np.exp(lw - lw.max()); w /= w.sum()
                v = np.array([1 / (1 / m["sd"] ** 2 + 1 / se2) for m in mix])
                mu = np.array([vk * (m["mean"] / m["sd"] ** 2 + ybar / se2) for vk, m in zip(v, mix)])
                dens = sum(wi * stats.norm.pdf(grid, mk, math.sqrt(vk)) for wi, mk, vk in zip(w, mu, v))
                mean = float(np.sum(w * mu))
                sd_m = math.sqrt(max(float(np.sum(w * (v + mu ** 2))) - mean ** 2, 0.0))
            scale = max(abs(float(cur.get("sd") or 1.0)), 1e-9)
        else:
            return None
    except (ValueError, ZeroDivisionError, OverflowError, KeyError, TypeError):
        return None
    if dens is None or mean is None or target is None or not np.all(np.isfinite(dens)):
        return None
    if abs(mean - float(target)) > MEAN_TOL * scale:
        return None          # the mixture is not the posterior the engine reported: show its interval only
    sd_engine = (row.get("control") or {}).get("sd")
    if isinstance(sd_engine, (int, float)) and sd_engine > 0 and sd_m is not None:
        if abs(sd_m - sd_engine) > 0.05 * sd_engine + 1e-9:     # the spread too, from the full mixture, not the plotted range
            return None
    return np.asarray(dens, dtype=float)


def control_rows(rows: list[dict], results: list[dict], dataset: dict, plan: dict | None, register=None) -> dict[str, Any]:
    """Panel 2: per method the control estimate with its interval, and a density where one is exact; the sentence."""
    ep = dataset["endpoint"]["type"]
    res = {r["config_id"]: r for r in results}
    base = ordered(rows)
    pts = [(r.get("control") or {}) for r in base if r.get("status") == "ok"]
    lo = min([p.get("lower") for p in pts if p.get("lower") is not None] or [0.0])
    hi = max([p.get("upper") for p in pts if p.get("upper") is not None] or [1.0])
    refs = reference_values(dataset)
    vals = [v for k, v in refs.items() if v is not None and k != "external_raw"]   # sentence only, not drawn (Codex)
    lo, hi = min([lo] + vals), max([hi] + vals)
    pad = 0.08 * ((hi - lo) or 1.0)
    lo, hi = (max(0.0, lo - pad), min(1.0, hi + pad)) if ep == "binary" else (lo - pad, hi + pad)
    grid = np.linspace(lo, hi, 401)
    out, interval_only = [], []
    for r in base:
        c = r.get("control") or {}
        d = control_density(r, res.get(r["config_id"]) or {}, dataset, plan, grid) if r.get("status") == "ok" else None
        name = S.short_name(r["method_id"], register)
        if d is None and r.get("status") == "ok" and S.inference_word(r["method_id"]) != "Frequentist":
            interval_only.append(name)
        out.append({"config_id": r["config_id"], "method_id": r["method_id"], "name": name, "density": d,
                    "point": c.get("point") if r.get("status") == "ok" else None,
                    "lower": c.get("lower") if r.get("status") == "ok" else None,
                    "upper": c.get("upper") if r.get("status") == "ok" else None,
                    "text": _ctl_text(c, ep) if r.get("status") == "ok" else "no result",
                    "frequentist": S.inference_word(r["method_id"]) == "Frequentist"})
    what = {"binary": "control rate", "continuous": "control mean", "survival": "control estimate"}[ep]
    cc, ext = refs.get("concurrent"), refs.get("external")
    nb = next((x["point"] for x in out if x["method_id"] == "NO_BORROW" and x["point"] is not None), None)
    fp = next((x["point"] for x in out if x["method_id"] == "FULL_POOL" and x["point"] is not None), None)
    same_way = nb is None or fp is None or (fp - nb) * (ext - cc if cc is not None and ext is not None else 0) > 0
    if cc is not None and ext is not None and same_way:
        f = (lambda v: f"{100 * v:.0f}%") if ep == "binary" else (lambda v: f"{v:.3g}")
        sentence = f"Methods that borrow more move the {what} from the concurrent {f(cc)} towards the external {f(ext)}."
    else:
        sentence = f"The {what} of each method after borrowing."
    raw = refs.get("external_raw", ext)         # the re-weighted rates are per-patient: compare with the per-patient pool
    if cc is not None and raw is not None:      # also when the raw rates agree: re-weighting can still separate them (Codex)
        f = (lambda v: f"{100 * v:.0f}%") if ep == "binary" else (lambda v: f"{v:.3g}")
        sentence += _reweighted_clause(out, res, cc, raw, f, "rate" if ep == "binary" else "mean")
    freq = [x["name"] for x in out if x["frequentist"]]
    note = "Curves are posterior densities."
    if freq:
        note += f" {_list(freq)} {'is' if len(freq) == 1 else 'are'} frequentist and show{'s' if len(freq) == 1 else ''} a confidence interval only."
    if interval_only:
        note += f" {_list(interval_only)}: interval only (no exact density from the engine's output)."
    return {"rows": out, "grid": grid, "range": (lo, hi), "sentence": sentence, "note": note, "refs": refs, "what": what}


def reweighted_external(method_id: str, result: dict | None) -> float | None:
    """The external control rate (or mean) a covariate-adjusted method borrows: PS-SAM's PS-weighted prior mean; for PSCL the
    stratum means of the retained external controls, each weighted by its share of the control estimate,
    n_s N_borrow,s / (n_s + N_borrow,s), so the rate is the one its estimate is pulled towards. None when not carried."""
    b = (result or {}).get("borrowing") or {}
    if method_id == "PS_SAM":
        v = (b.get("conflict_diagnostics") or {}).get("theta_h")
        return float(v) if isinstance(v, (int, float)) and math.isfinite(v) else None
    if method_id == "PSCL":
        num = den = 0.0
        for st in (b.get("ps_diagnostics") or {}).get("strata") or []:
            e = (st.get("external") or {}).get("estimate")
            n, nb = st.get("n_current_control"), st.get("n_borrow")
            if isinstance(e, (int, float)) and math.isfinite(e) and isinstance(n, (int, float)) and isinstance(nb, (int, float)) and nb > 0:
                c = n * nb / (n + nb)       # stratum s enters as (n c + nb e) / (n + nb) with weight n: e's share (Codex)
                num += c * e; den += c
        return num / den if den > 0 else None
    return None


def _reweighted_clause(out: list[dict], res: dict, cc: float, ext: float, f, word: str) -> str:
    """Steve 2026-11-30: say the rate the covariate-adjusted methods actually borrow, next to the raw external rate."""
    adjusted = [x for x in out if S.covariate_chip(x["method_id"]) and x["point"] is not None]
    known, unknown = [], []
    for x in adjusted:
        v = reweighted_external(x["method_id"], res.get(x["config_id"]))
        if v is not None:
            known.append((x["name"], v))
        elif not (x["method_id"] == "PSCL" and _pscl_borrows_nothing(res.get(x["config_id"]))):
            unknown.append(x["name"])
    text = ""
    if known:
        names, vals = _list([n for n, _ in known]), [v for _, v in known]
        one = len(known) == 1
        shown = f(vals[0]) if one else (", ".join(f(v) for v in vals[:-1]) + " and " + f(vals[-1]))
        lead = f" {names} borrow{'s' if one else ''} external controls re-weighted on the covariates, whose {word}{'' if one else 's'}"
        if all(abs(v - cc) < abs(ext - cc) for v in vals):
            text += f"{lead} ({shown}) {'is' if one else 'are'} closer to the concurrent {word} than the raw external {word} ({f(ext)})."
        else:
            text += f"{lead} {'is' if one else 'are'} {shown}, against the raw external {f(ext)} and the concurrent {f(cc)}."
    ps = {"PSCL", "PS_SAM", "PS_PP", "PS_COMMENSURATE", "PSKM"}      # propensity-score methods re-weight or stratify
    by_name = {x["name"]: x["method_id"] for x in adjusted}
    for group, how in (([n for n in unknown if by_name.get(n) in ps], "borrow{s} external controls re-weighted on the covariates"),
                       ([n for n in unknown if by_name.get(n) not in ps], "adjust{s} for the covariates in {its} outcome model")):
        if group:
            one = len(group) == 1
            text += (f" {_list(group)} " + how.format(s="s" if one else "", its="its" if one else "their") + ", so how much "
                     f"{'it moves' if one else 'they move'} it need not follow how much {'it borrows' if one else 'they borrow'}.")
    return text


def _pscl_borrows_nothing(result: dict | None) -> bool:
    strata = (((result or {}).get("borrowing") or {}).get("ps_diagnostics") or {}).get("strata") or []
    return bool(strata) and all((st.get("n_borrow") or 0) <= 0 for st in strata)


def _ctl_text(c: dict, ep: str) -> str:
    p, lo, hi = c.get("point"), c.get("lower"), c.get("upper")
    if p is None:
        return "—"
    if ep == "binary":
        return f"{100 * p:.1f}%" + (f" ({100 * lo:.1f}–{100 * hi:.1f})" if lo is not None and hi is not None else "")
    d = _decimals((hi - lo) if lo is not None and hi is not None else abs(p))
    return f"{p:.{d}f}" + (f" ({lo:.{d}f}, {hi:.{d}f})" if lo is not None and hi is not None else "")


def reference_values(dataset: dict) -> dict[str, float | None]:
    """Observed concurrent control, external control (pooled) and treatment, on the control scale (binary, continuous)."""
    ep = dataset["endpoint"]["type"]
    cur = dataset.get("current") or {}
    hist = dataset.get("historical") or []
    t, c = cur.get("treatment") or {}, cur.get("control") or {}
    if ep == "binary":
        X, N = sum(h.get("x") or 0 for h in hist), sum(h.get("n") or 0 for h in hist)
        return {"concurrent": c["x"] / c["n"] if c.get("n") and c.get("x") is not None else None,
                "external": X / N if N else None,
                "treatment": t["x"] / t["n"] if t.get("n") and t.get("x") is not None else None}
    if ep == "continuous":
        w = [(h.get("n") or 0) / (h["sd"] ** 2) if h.get("sd") else 0.0 for h in hist]     # precision weights, as pooling uses
        n = [h.get("n") or 0 for h in hist]
        return {"concurrent": c.get("mean"),
                "external": sum(wi * (h.get("mean") or 0) for wi, h in zip(w, hist)) / sum(w) if sum(w) else None,
                "external_raw": sum(ni * (h.get("mean") or 0) for ni, h in zip(n, hist)) / sum(n)    # every external patient alike,
                if sum(n) and all(h.get("mean") is not None for h in hist) else None,                   # as the data tile (Codex)
                "treatment": t.get("mean")}
    return {"concurrent": None, "external": None, "treatment": None}


# ---------------------------------------------------------------------------------------------- panel 3: effect
def effect_rows(rows: list[dict], dataset: dict, register=None) -> dict[str, Any]:
    """Panel 3: per method the effect estimate and interval, and the interval width relative to no borrowing."""
    ep = dataset["endpoint"]["type"]
    base = ordered(rows)
    nb = next((r for r in base if r["method_id"] == "NO_BORROW" and r.get("status") == "ok"), None)
    e_nb = (nb or {}).get("effect") or {}
    w_nb = (e_nb["upper"] - e_nb["lower"]) if e_nb.get("upper") is not None and e_nb.get("lower") is not None else None
    width = [(e["upper"] - e["lower"]) for e in ((r.get("effect") or {}) for r in base if r.get("status") == "ok")
             if e.get("upper") is not None and e.get("lower") is not None]
    d = _decimals(max(width)) if ep != "binary" and width else 3
    out = []
    for r in base:
        e = r.get("effect") or {}
        ok = r.get("status") == "ok" and e.get("point") is not None
        rel = None
        if ok and w_nb and e.get("upper") is not None and e.get("lower") is not None:
            rel = (e["upper"] - e["lower"]) / w_nb - 1.0
        out.append({"config_id": r["config_id"], "method_id": r["method_id"], "name": S.short_name(r["method_id"], register),
                    "point": e.get("point") if ok else None, "lower": e.get("lower") if ok else None,
                    "upper": e.get("upper") if ok else None,
                    "text": (f"{_signed(e['point'], d)} ({_num(e['lower'], d)}, {_num(e['upper'], d)})"
                             if ok and e.get("lower") is not None else (_signed(e["point"], d) if ok else "no result")),
                    "width": "ref." if r is nb else (f"{100 * rel:+.0f}%".replace("-", "−") if rel is not None else "—"),
                    "rel": rel, "control": (r.get("control") or {}).get("point") if ok else None})
    # sentences by rule
    parts = []
    pairs = [(x["control"], x["point"]) for x in out if x["control"] is not None and x["point"] is not None]
    if len(pairs) >= 3:
        rho = stats.spearmanr([p[0] for p in pairs], [p[1] for p in pairs]).statistic
        what = "control rate" if ep == "binary" else "control mean" if ep == "continuous" else "control estimate"
        if rho is not None and math.isfinite(rho) and rho <= -0.8:
            parts.append(f"The higher the {what}, the smaller the effect.")
        elif rho is not None and math.isfinite(rho) and rho >= 0.8:
            parts.append(f"The higher the {what}, the larger the effect.")
    narrow = [x["name"] for x in out if x["rel"] is not None and x["method_id"] != "NO_BORROW" and x["rel"] <= -0.05]
    others = [x for x in out if x["rel"] is not None and x["method_id"] != "NO_BORROW"]
    if others:
        if not narrow:
            parts.append("No method narrows the interval by 5% or more.")
        elif len(narrow) * 2 <= len(others):
            parts.append(f"Only {_list(narrow)} narrow{'s' if len(narrow) == 1 else ''} the interval by 5% or more.")
        else:
            parts.append(f"{len(narrow)} of {len(others)} methods narrow the interval by 5% or more: {_list(narrow)}.")
    return {"rows": out, "sentence": " ".join(parts), "decimals": d}


# ---------------------------------------------------------------------------------------------- panel 4: to check
def to_check(chk: dict, rows: list[dict], register=None) -> dict[str, Any]:
    """Only what failed or asks for a look, each tagged with the methods it concerns (or 'Data'). A check where some methods
    failed and others only ask for a look gives two items, so a look is never reported as a failure (Codex)."""
    mid_of = {r["config_id"]: r["method_id"] for r in rows}
    items = []
    for c in chk.get("checks") or []:
        if c["status"] not in ("Fail", "Attention"):
            continue
        if c.get("link") == "data":
            items.append({"key": c["key"], "name": c["name"], "status": c["status"], "tags": ["Data"], "line": c["line"]})
            continue
        for status, mapping in (("Fail", chk.get("failed") or {}), ("Attention", chk.get("attention") or {})):
            cfgs = [cfg for cfg, ks in mapping.items() if c["key"] in ks]
            if not cfgs:
                continue
            tags = list(dict.fromkeys(S.short_name(mid_of.get(cfg, cfg), register) for cfg in cfgs))
            items.append({"key": c["key"], "name": c["name"], "status": status, "tags": tags, "line": c["line"]})
        if not any(i["key"] == c["key"] for i in items):
            items.append({"key": c["key"], "name": c["name"], "status": c["status"], "tags": ["All methods"], "line": c["line"]})
    items.sort(key=lambda i: 0 if i["status"] == "Fail" else 1)
    quiet = [c for c in chk.get("checks") or [] if c["status"] not in ("Fail", "Attention")]
    return {"items": items, "quiet": quiet}


def overall_sentence(test: dict) -> str:
    """The one sentence for the assistant, the report and the decision record: the test result over all methods."""
    return test["sentence"]


def rejecting(test: dict) -> list[str]:
    return [x["name"] for x in test["rows"] if x["rejects"]]


__all__ = ["data_tiles", "ordered", "test_rows", "control_density", "control_rows", "reference_values", "effect_rows",
           "to_check", "overall_sentence", "rejecting", "ANCHORS"]
