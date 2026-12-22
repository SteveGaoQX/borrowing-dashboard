"""Survival endpoint helpers (docs/design/SURVIVAL_ENDPOINT.md): per-interval events and exposure from participant-level
records, the arm summaries a survival dataset carries, their check against the records, the default horizon t* and the
Kaplan-Meier curves of the Data page. The R engines read only the per-interval summaries (engines/R/25_survival.R)."""
from __future__ import annotations

import itertools
import math
from typing import Iterable

import numpy as np


def interval_summary(time: Iterable[float], event: Iterable[int], breaks: list[float]) -> tuple[list[int], list[float]]:
    """Events and person-time at risk in each interval (b_{k-1}, b_k]; follow-up beyond the last break is censored there."""
    t = np.asarray(list(time), dtype=float); e = np.asarray(list(event), dtype=int)
    b = np.asarray(breaks, dtype=float)
    exposure = [float(np.sum(np.clip(np.minimum(t, b[k + 1]) - b[k], 0, None))) for k in range(len(b) - 1)]
    events = [int(np.sum((e == 1) & (t > b[k]) & (t <= b[k + 1]))) for k in range(len(b) - 1)]
    return events, exposure


def arm_summary(time: Iterable[float], event: Iterable[int], breaks: list[float]) -> dict:
    """The survival_arm object of the dataset schema for one current arm."""
    t = list(time); e = list(event)
    r, E = interval_summary(t, e, breaks)
    return {"n": len(t), "events": int(sum(r)), "max_followup": float(max(t)), "interval_events": r,
            "interval_exposure": [round(x, 10) for x in E]}


def default_t_star(ds: dict) -> tuple[float, str]:
    """The smaller of the two current arms' maximum follow-up, capped at the last time break;
    the same rule as survival_t_star() in engines/R/25_survival.R."""
    last = float(ds["endpoint"]["time_breaks"][-1])
    mf = min(float(ds["current"]["treatment"]["max_followup"]), float(ds["current"]["control"]["max_followup"]))
    return (mf, "default: the smaller of the two current arms' maximum follow-up") if mf < last else \
        (last, "default: the last time break (both current arms are followed beyond it)")


def pskm_tau_limit(ds: dict) -> float | None:
    """The largest tau PSKM can be compared at: within both current arms' follow-up (its Kaplan-Meier curves) and at most
    the last time break (the furthest time point the piecewise survival methods estimate, so every row can share t*)."""
    try:
        mf = min(float(ds["current"][a]["max_followup"]) for a in ("treatment", "control"))
        return min(mf, float(ds["endpoint"]["time_breaks"][-1]))
    except (KeyError, TypeError, ValueError, IndexError):
        return None


def pskm_t_star_issues(plan: dict, ds: dict) -> list[str]:
    """PSKM compares at its tau; every other survival method reports RMST and survival at the plan's t* (set, or the
    default). A plan whose PSKM tau (a configuration's or a grid value) differs from that t* would set rows at different
    time points side by side, so the gates refuse it; drafting sets t* = tau (align_pskm_t_star)."""
    try:
        ts = t_star_of(ds, plan.get("estimand"))
    except (KeyError, TypeError, ValueError, IndexError):
        return []
    try:
        lim = pskm_tau_limit(ds)
    except (KeyError, TypeError, ValueError, IndexError):
        lim = None
    lim = math.inf if lim is None else lim
    every = _pskm_taus(plan)
    # beyond the last time break or the follow-up, no other method has a row at tau: refused here, grid values included
    far = [f"{cid}: PSKM tau = {_num(t)} is beyond {_num(lim)}, the earlier of the last time break and the current trial's "
           f"follow-up; every method of the plan is compared at tau, so it must be at most {_num(lim)}"
           for cid, t in every if float(t) > lim]
    taus = [(cid, t) for cid, t in every if 0 < float(t) <= lim]   # tau <= 0: the parameter check says so
    if far or not taus:
        return far
    src = "estimand.t_star" if (plan.get("estimand") or {}).get("t_star") is not None else "default"
    distinct = list(dict.fromkeys(float(t) for _, t in taus))
    if len(distinct) > 1:      # one plan, one time point: no single t* can match them all
        return [f"PSKM time points differ ({', '.join(_num(t) for t in distinct)}): every method of a plan is compared at one "
                "time point, so remove the grid on tau, or run each time point as its own plan"]
    # exactly equal: a Kaplan-Meier curve jumps at event times, so two nearly equal time points can differ by an event
    t = distinct[0]
    if t == ts:
        return []
    return [f"{', '.join(cid for cid, _ in taus)}: PSKM tau = {_num(t)} differs from the plan's t* = {_num(ts)} ({src}); "
            f"set estimand.t_star = {_num(t)} so that every method is compared at the same time point"]


def _num(x: float) -> str:
    """A time point written to full precision (shortest round-trip), so two values that differ never print the same."""
    r = repr(float(x))
    return r[:-2] if r.endswith(".0") else r


def _pskm_taus(plan: dict) -> list[tuple[str, float]]:
    """(where, tau) for every numeric PSKM tau of a plan, grid values included; malformed entries are left to the
    schema and parameter validators."""
    num = lambda v: isinstance(v, (int, float)) and not isinstance(v, bool)
    confs = plan.get("configurations") if isinstance(plan.get("configurations"), list) else []
    sens = plan.get("sensitivity") if isinstance(plan.get("sensitivity"), list) else []
    out = []
    for c in confs:
        if not (isinstance(c, dict) and c.get("method_id") == "PSKM" and isinstance(c.get("params"), dict)):
            continue
        if num(c["params"].get("tau")):
            out.append((str(c.get("config_id")), c["params"]["tau"]))
        for g in sens:
            if isinstance(g, dict) and g.get("base_config_id") == c.get("config_id") and g.get("param") == "tau" \
                    and isinstance(g.get("values"), list):
                out += [(f"{c.get('config_id')} (grid)", v) for v in g["values"] if num(v)]
            if isinstance(g, dict) and g.get("base_config_id") == c.get("config_id") and isinstance(g.get("sets"), list):
                out += [(f"{c.get('config_id')} (grid)", x["tau"]) for x in g["sets"] if isinstance(x, dict) and num(x.get("tau"))]
    return out


def align_pskm_t_star(plan: dict) -> dict:
    """Draft step: when the plan sets no t* and its PSKM configurations share one tau, t* becomes that tau."""
    est = plan.get("estimand")
    if not isinstance(est, dict):
        return plan                    # left to the schema validator
    taus = {float(t) for cid, t in _pskm_taus(plan) if not cid.endswith("(grid)")}
    if est.get("t_star") is None and len(taus) == 1:
        est["t_star"] = next(iter(taus))
    return plan


def t_star_of(ds: dict, estimand: dict | None) -> float:
    ts = (estimand or {}).get("t_star")
    return float(ts) if ts is not None else default_t_star(ds)[0]


# srEC survival (engines/R/34_engine_srec.R): the follow-up times and the time grid are given to srEC_Surv in units of t*;
# a time within this distance of a grid point (in those units) is put on the grid point, so that a time equal to a grid
# point in the data's unit stays equal to it after both are divided by t*.
SREC_TIME_TOL = 1e-9


def srec_grid_refuses(earliest_unit: float, n_grid: int) -> bool:
    """engine_srec()'s check, step by step: the grid (1..n_grid)/n_grid with its last point exactly 1, a time within
    SREC_TIME_TOL of a grid point put on it, then refused when the first grid point is before the earliest time."""
    grid = [k / n_grid for k in range(1, n_grid + 1)]
    grid[-1] = 1.0
    y = earliest_unit
    for g in grid:
        if abs(y - g) <= SREC_TIME_TOL:
            y = g
    return grid[0] < y


def srec_survival_issues(ds: dict, estimand: dict | None, params: dict, dataset_dir=None, cache: dict | None = None) -> list[str]:
    """What engine_srec() refuses on a survival endpoint, checked before anything runs (the run gate, the planning tools'
    validate_plan and its sensitivity values, compare-all screening): t* within the current trial's follow-up and the last
    time break (as PSKM's tau), and the first grid point t*/n_grid not before the earliest follow-up time in the records
    (srEC_Surv's cumulative-hazard lookup fails there). `cache` keeps the earliest time read from the records."""
    ts, lim = t_star_of(ds, estimand), pskm_tau_limit(ds)
    if lim is not None and ts > lim:
        return [f"srEC: t* = {ts:g} is beyond {lim:g}, the earlier of the last time break and the current "
                "trial's follow-up (the shorter of the two arms' longest follow-up)"]
    cache = {} if cache is None else cache
    if "time" not in cache:
        from .schemas import participant_level_path, read_participant_level
        path = participant_level_path(ds, dataset_dir) if ds.get("participant_level") else None
        df = read_participant_level(path, ds) if path is not None and path.exists() else None
        col = ds["participant_level"]["columns"]["time"] if df is not None else None
        cache["time"] = float(df[col].min()) if df is not None and len(df) else None
    ng, t0 = int(params.get("n_grid") or 10), cache["time"]
    if t0 is not None and ts > 0 and srec_grid_refuses(t0 / ts, ng):
        return [f"srEC: the first time-grid point t*/n_grid = {ts / ng:.4g} is before the earliest follow-up time in the "
                f"data ({t0:.4g}); use a larger t* or a smaller n_grid"]
    return []


def external_control_issues(method_id: str, ds: dict, estimand: dict | None, dataset_dir=None,
                            cache: dict | None = None, data: bool = True, params: dict | None = None) -> list[str]:
    """What engine_tan() (TAN_TWO_STEP) and engine_cwpp() (CWPP) refuse before any fit, checked by the run gate and the
    planning tools: the data (register.tan_data_issues / cwpp_data_issues), t* within the current trial's follow-up,
    and from the records what the fit cannot run without (CWPP: an event among the trial controls and at least 5
    external censorings; the cut points, the analyst's from `params` or the default median external censoring time,
    strictly between 0 and the longest follow-up and with external censoring in every interval external follow-up
    reaches). Other groups without events run, with a warning from the engine that the log HR is not
    estimable (Steve 2026-12-20). `cache` keeps the counts read;
    data=False leaves out the data rules (the planning tools report them through the register's compatibility)."""
    from .register import cwpp_data_issues, tan_data_issues
    name = "Tan two-step" if method_id == "TAN_TWO_STEP" else "CWPP"
    issues = tan_data_issues(ds) if method_id == "TAN_TWO_STEP" else cwpp_data_issues(ds)
    if issues:
        return issues if data else []
    ts = t_star_of(ds, estimand)
    mf = min(float(ds["current"][a]["max_followup"]) for a in ("treatment", "control"))
    if ts > mf:
        issues.append(f"{name}: t* = {ts:g} is beyond the follow-up of the current trial (the shorter of the two arms' "
                      f"longest follow-up is {mf:.4g})")
    cache = {} if cache is None else cache
    if "counts" not in cache:
        cache["counts"] = _record_counts(ds, dataset_dir)
    n = cache["counts"]
    if n is None:
        return issues
    need = {"TAN_TWO_STEP": [],
            "CWPP": [("control_events", 1, "the trial controls have no event: fit_adaptive_ph() cannot fit the trial's event model"),
                     ("external_censored", 5, "fewer than 5 external controls are censored: the censoring model is not "
                                              "estimable (freq_ppp_repaired.R needs 5)")]}[method_id]
    issues += [f"{name}: {why}" for key, k, why in need if n[key] < k]
    if method_id == "CWPP" and not issues:
        issues += _cwpp_cut_issues(n, (params or {}).get("cut_points"))
    return issues


def _cwpp_cut_issues(n: dict, cut_points) -> list[str]:
    """engine_cwpp()'s cut-point bounds and fit_adaptive_ph()'s stop for an interval without external censoring
    (freq_ppp_repaired.R): survSplit puts a time equal to a cut in the earlier interval, so interval k is (lo, hi]."""
    ext = n["external_records"]
    cens = sorted(t for t, e in ext if e == 0)
    if cut_points:
        cuts = sorted({float(c) for c in cut_points})
    else:
        m = len(cens)
        cuts = [cens[m // 2] if m % 2 else (cens[m // 2 - 1] + cens[m // 2]) / 2]
    if any(not math.isfinite(c) or c <= 0 or c >= n["max_time"] for c in cuts):
        return [f"CWPP: cut points must lie strictly between 0 and the longest follow-up ({n['max_time']:.4g})"]
    # fit_adaptive_ph() fits the trial's event model on the trial rows alone: an interval the trial does not reach has
    # no rows there (one level only: glm cannot fit it)
    if any(c >= n["max_current_time"] for c in cuts):
        return [f"CWPP: cut points must lie before the end of the current trial's follow-up ({n['max_current_time']:.4g}): "
                "the trial's event model is fitted on the trial's records alone"]
    bounds = [0.0] + cuts + [math.inf]
    empty = []
    for lo, hi in zip(bounds[:-1], bounds[1:]):
        reached = [t for t, _ in ext if t > lo]
        if reached and not any(lo < t <= hi for t in cens):
            empty.append(f"{lo:g} to {min(max(reached), hi):g}")
    if empty:
        return [f"CWPP: the external controls have no censoring from time {', '.join(empty)}, an interval of the censoring "
                f"model (cut points {', '.join(f'{c:g}' for c in cuts)}); the censoring rate cannot be estimated there. "
                "Use fewer cut points."]
    return []


def _record_counts(ds: dict, dataset_dir=None) -> dict | None:
    """Events and censorings by group, read from the participant-level records (None without records)."""
    from .schemas import participant_level_path, read_participant_level
    path = participant_level_path(ds, dataset_dir) if ds.get("participant_level") else None
    df = read_participant_level(path, ds) if path is not None and path.exists() else None
    if df is None:
        return None
    cols = ds["participant_level"]["columns"]
    src, arm, ev = df[cols["source"]].astype(str), df[cols["arm"]].astype(str), df[cols["event"]].astype(int)
    cur, ext = src == "current", src == "historical"
    tm = df[cols["time"]].astype(float)
    return {"external_records": list(zip(tm[ext].tolist(), ev[ext].tolist())), "max_time": float(tm.max()),
            "max_current_time": float(tm[cur].max()),
            "treated_events": int(ev[cur & (arm == "treatment")].sum()), "control_events": int(ev[cur & (arm == "control")].sum()),
            "external_events": int(ev[ext].sum()), "external_censored": int((ev[ext] == 0).sum())}


def breaks_issues(ds: dict) -> list[str]:
    b = ds["endpoint"].get("time_breaks") or []
    if len(b) < 2 or b[0] != 0 or any(not (b[i + 1] > b[i]) for i in range(len(b) - 1)) or not all(math.isfinite(x) for x in b):
        return ["endpoint.time_breaks must start at 0 and increase strictly (at least one interval)"]
    return []


def summary_issues(ds: dict) -> list[str]:
    """Rules on the per-interval summaries that the JSON Schema cannot express. Mirrors chk_surv() in engines/R/02_validate.R."""
    errors = breaks_issues(ds)
    if errors:
        return errors
    K = len(ds["endpoint"]["time_breaks"]) - 1

    def chk(obj: dict, label: str, current: bool) -> None:
        r, E = obj["interval_events"], obj["interval_exposure"]
        if len(r) != K or len(E) != K:
            errors.append(f"{label}: interval_events and interval_exposure need one value per interval ({K})")
            return
        if any(ri > 0 and Ei == 0 for ri, Ei in zip(r, E)):
            errors.append(f"{label}: an interval with events needs exposure > 0")
        if current:
            if obj["events"] != sum(r):
                errors.append(f"{label}: events must equal the sum of interval_events")
            elif obj["events"] > obj["n"]:
                errors.append(f"{label}: more events than patients")

    chk(ds["current"]["treatment"], "current.treatment", True)
    chk(ds["current"]["control"], "current.control", True)
    for i, h in enumerate(ds.get("historical", [])):
        chk(h, f"historical[{i}] ({h['study_id']})", False)
    return errors


def records_issues(ds: dict, df) -> list[str]:
    """The current arms (and every historical study with format participant_level) must agree with the records: n, events,
    max_followup and the per-interval events exactly, the per-interval exposure to 1e-6 relative."""
    import pandas as pd
    cols = ds["participant_level"]["columns"]
    src, arm, t, e = df[cols["source"]], df[cols["arm"]], df[cols["time"]], df[cols["event"]]
    errors: list[str] = []
    if t.isna().any() or not pd.api.types.is_numeric_dtype(t) or (t < 0).any():
        errors.append("participant_level: time must be numeric, >= 0, with no missing values (survival endpoint)")
    if e.isna().any() or not e.isin([0, 1]).all():
        errors.append("participant_level: event must be 0 (censored) or 1 (event) with no missing values")
    if errors:
        return errors
    if ((e == 1) & (t == 0)).any():
        errors.append("participant_level: an event at time 0 has no time at risk")
    b = ds["endpoint"]["time_breaks"]
    close = lambda a, c: a == c or abs(a - c) <= 1e-6 * max(abs(a), abs(c))   # relative, at any scale of the time unit

    def agree(mask, agg: dict, label: str, current: bool) -> None:
        if not mask.any():
            errors.append(f"participant_level: no records for {label}")
            return
        r, E = interval_summary(t[mask], e[mask], b)
        bad = r != list(agg["interval_events"]) or not all(close(x, y) for x, y in zip(E, agg["interval_exposure"]))
        if not current and agg.get("n") is not None:
            bad = bad or int(mask.sum()) != agg["n"]
        if current:
            bad = bad or int(mask.sum()) != agg["n"] or sum(r) != agg["events"] or not close(float(t[mask].max()), float(agg["max_followup"]))
        if bad:
            errors.append(f"participant_level: {label} disagrees with the aggregate view (records give n={int(mask.sum())}, events per interval {r}, "
                          f"exposure {[round(x, 6) for x in E]}, max follow-up {float(t[mask].max()):.6g})")

    agree((src == "current") & (arm == "treatment"), ds["current"]["treatment"], "current treatment", True)
    agree((src == "current") & (arm == "control"), ds["current"]["control"], "current control", True)
    pl_hist = [h for h in ds.get("historical", []) if h["format"] == "participant_level"]
    n_hist_rows = int((src == "historical").sum())
    if pl_hist and not cols.get("study") and len(pl_hist) > 1:
        errors.append("participant_level: several historical studies in the records need a study column")
        return errors
    if cols.get("study"):
        st = df[cols["study"]].astype(str)
        known = {h["study_id"] for h in pl_hist}
        extra = set(st[src == "historical"]) - known
        if extra:
            errors.append(f"participant_level: historical rows of study id(s) without format participant_level: {', '.join(sorted(extra))}")
        for h in pl_hist:
            agree((src == "historical") & (st == h["study_id"]), h, f"historical study {h['study_id']}", False)
    elif pl_hist:
        agree(src == "historical", pl_hist[0], f"historical study {pl_hist[0]['study_id']}", False)
    elif n_hist_rows:
        errors.append("participant_level: historical rows but no historical study has format participant_level")
    return errors


def read_records(path, ds: dict) -> "pd.DataFrame":
    """The participant-level CSV with the id, study, source and arm columns kept literally as text (a study "01" stays "01",
    "NA" stays "NA"); every other column numeric, an empty or non-numeric entry becoming missing (and refused by the checks)."""
    import pandas as pd
    cols = ds["participant_level"]["columns"]
    text = {cols[k] for k in ("id", "study", "source", "arm") if cols.get(k)}
    df = pd.read_csv(path, dtype=str, keep_default_na=False)
    for c in df.columns:
        if c not in text:
            df[c] = pd.to_numeric(df[c].str.strip(), errors="coerce")
    return df


def _interval_numbers(v, K: int) -> list[float] | None:
    """K finite, non-negative numbers, or None (not a list, wrong length, a null, a word, a bool, inf or a number too large
    for a float)."""
    if not isinstance(v, list) or len(v) != K:
        return None
    out = []
    for x in v:
        if x is None or isinstance(x, bool):
            return None
        try:
            f = float(x)
        except (TypeError, ValueError, OverflowError):
            return None
        if not math.isfinite(f) or f < 0:
            return None
        out.append(f)
    return out


def commensurate_surv_data_issues(ds: dict) -> list[str]:
    """What COMMENSURATE_SURV needs from the intervals beyond their number (the register's compatibility uses it too, so
    list_methods does not offer the method for data it then refuses): every arm's interval summaries (the engine fits
    them, not the records), and follow-up in the last interval. A malformed upload gives a reason, never an exception
    (the table must still render)."""
    K = len((ds.get("endpoint") or {}).get("time_breaks") or []) - 1
    if K < 2:
        return []
    cur = ds.get("current") or {}
    hist = ds.get("historical") or []
    arms = [("current treatment arm", cur.get("treatment")), ("current control arm", cur.get("control"))]
    arms += [(f"historical study {h.get('study_id', i + 1) if isinstance(h, dict) else i + 1}", h) for i, h in enumerate(hist)]
    last = []
    for name, arm in arms:
        arm = arm if isinstance(arm, dict) else {}
        for field in ("interval_events", "interval_exposure"):
            if _interval_numbers(arm.get(field), K) is None:
                return [f"COMMENSURATE_SURV: the {name}'s {field} is missing or does not have one number per interval ({K}), "
                        "each finite and not negative; check the survival summary"]
        last.append(_interval_numbers(arm["interval_exposure"], K)[K - 1])
    if not any(x > 0 for x in last):
        return ["COMMENSURATE_SURV: no arm has follow-up in the last interval; psborrow2 drops a cut point at or beyond "
                "the longest follow-up, so leave the empty interval out of time_breaks"]
    return []


def survival_param_issues(method_id: str, params: dict, ds: dict, n_draws: int | None = None) -> list[str]:
    """Dataset-dependent parameter rules the register's JSON Schema cannot express, checked by the gate and the planning
    tools before anything runs (mirrors the checks in engines/R/25_survival.R and 27_engine_surv_exnex.R)."""
    K = len(ds["endpoint"]["time_breaks"]) - 1
    H = len(ds.get("historical", []))
    out: list[str] = []
    a0 = params.get("a0")
    if method_id == "COMMENSURATE_SURV":
        if H < 1:
            out.append("COMMENSURATE_SURV needs at least one historical study")
        if K < 2:
            out.append("COMMENSURATE_SURV needs at least two intervals: psborrow2's piecewise exponential model needs one cut "
                       "point between 0 and the last time break")
        else:
            out += commensurate_surv_data_issues(ds)
        mc = params.get("mcmc") or {}
        chains, warmup = mc.get("chains", 4), mc.get("warmup", 1000)
        iterations = mc.get("iter", warmup + math.ceil((n_draws or 20000) / chains))
        if iterations <= warmup or chains * (iterations - warmup) < 1000:
            out.append("COMMENSURATE_SURV needs at least 1000 retained draws and iter greater than warmup")
    if method_id == "PSKM":
        out += pskm_data_issues(ds)
        tau = params.get("tau")
        if isinstance(tau, (int, float)) and not isinstance(tau, bool):
            mf = min(float(ds["current"][a]["max_followup"]) for a in ("treatment", "control"))
            if tau > mf:
                out.append(f"PSKM: tau = {tau:g} is beyond the follow-up of the current trial (the shorter of the two arms' "
                           f"longest follow-up is {mf:.4g}); choose a time point within it")
    if method_id == "PS_COMMENSURATE":
        out += pskm_data_issues(ds, "PS commensurate prior")
        if params.get("model", "pem") == "pem" and K < 2:
            out.append("PS commensurate prior: the piecewise exponential model needs at least two intervals (psborrow2 needs one "
                       "cut point between 0 and the last time break); choose model exponential or add a time break")
        elif params.get("model", "pem") == "pem" and not any(
                float((arm.get("interval_exposure") or [0] * K)[K - 1] or 0) > 0
                for arm in [ds["current"]["treatment"], ds["current"]["control"], *ds.get("historical", [])]):
            out.append("PS commensurate prior: no arm has follow-up in the last interval; psborrow2's piecewise exponential "
                       "model drops a cut point at or beyond the longest follow-up, so leave the empty interval out of "
                       "time_breaks or choose model exponential")
        mc = params.get("mcmc") or {}
        chains, warmup = mc.get("chains", 4), mc.get("warmup", 1000)
        iterations = mc.get("iter", warmup + math.ceil((n_draws or 20000) / chains))
        if iterations <= warmup or chains * (iterations - warmup) < 1000:
            out.append("PS commensurate prior needs at least 1000 retained draws and iter greater than warmup")
    if method_id == "SAM":
        def _exposure(arms):
            try:
                return sum(sum(float(x) for x in a.get("interval_exposure") or []) for a in arms)
            except (TypeError, ValueError):
                return None
        if H < 1:
            out.append("SAM needs at least one historical study")
        elif _exposure(ds.get("historical", [])) == 0:
            out.append("SAM needs historical follow-up: the historical studies' total exposure is 0")
        if _exposure([ds.get("current", {}).get("control", {})]) == 0:
            out.append("SAM needs current control follow-up: the control arm's total exposure is 0")
    if method_id == "DISCOUNT_PRIOR" and H < 1:
        out.append("DISCOUNT_PRIOR needs at least one historical study")
    if method_id == "ELASTIC_PRIOR":
        out += elastic_surv_data_issues(ds)
    if method_id == "EB_PP" and H < 1:
        out.append("EB_PP needs at least one historical study")
    if method_id == "PP_FIXED" and isinstance(a0, list) and H and len(a0) not in (1, H):
        out.append(f"PP_FIXED: a0 has {len(a0)} values; give one or one per historical study ({H})")
    if method_id in ("PP_FIXED", "NPP", "NO_BORROW", "FULL_POOL"):   # the anchors run PP_FIXED's engines (2.0)
        engine = params.get("engine", "hdbayes")
        stray = (["grid_size"] if engine == "hdbayes" else ["baseline_prior", "mcmc", "a0_grid"])
        stray = [k for k in stray if k in params]
        if stray:
            out.append(f"{method_id} on survival: {', '.join(stray)} {'apply' if len(stray) > 1 else 'applies'} only for engine "
                       f"{'quadrature' if engine == 'hdbayes' else 'hdbayes'}")
    if method_id in ("PP_FIXED", "NPP", "NO_BORROW", "FULL_POOL") and params.get("engine", "hdbayes") == "hdbayes":
        # hdbayes' pwe.pp / pwe.npp (engines/R/35_engine_power_prior_survival.R): one a0 for the stacked external studies
        if method_id == "PP_FIXED" and isinstance(a0, list) and len(set(a0)) > 1:
            out.append("PP_FIXED on survival (hdbayes) takes one a0 for all historical studies; per-study a0 needs engine analytic")
        if method_id == "NPP" and H < 1:
            out.append("NPP needs at least one historical study")
        grid = params.get("a0_grid")
        if method_id == "NPP" and isinstance(grid, list) and (len(grid) < 3 or grid[0] != 0 or grid[-1] != 1
                                                              or any(b <= a for a, b in itertools.pairwise(grid))):
            out.append("NPP: a0_grid must increase strictly from 0 to 1 with at least 3 values")
        mc = params.get("mcmc") or {}
        chains, warmup = mc.get("chains", 4), mc.get("warmup", 1000)
        iterations = mc.get("iter", warmup + math.ceil((n_draws or 20000) / chains))
        if iterations <= warmup or chains * (iterations - warmup) < 1000:
            out.append(f"{method_id} on survival (hdbayes) needs at least 1000 retained draws and iter greater than warmup")
    if method_id != "SURV_EXNEX":
        return out
    if K < 2:
        out.append(f"SURV_EXNEX needs at least 2 time intervals; the dataset has {K}")
    if H < 1:
        out.append("SURV_EXNEX needs at least one historical study")
    for key in ("ex_probability", "nex_mean", "nex_sd"):
        v = params.get(key)
        if isinstance(v, list) and len(v) != K:
            out.append(f"SURV_EXNEX: {key} has {len(v)} values; give one or one per time interval ({K})")
    hp = params.get("hyperpriors") or {}
    hist_events = sum(sum(h.get("interval_events") or [h.get("events", 0)]) for h in ds.get("historical", []))
    if H >= 2 and hp.get("initial_mean", "historical_pooled") == "historical_pooled" and hist_events == 0:
        out.append("SURV_EXNEX: the historical studies have no events, so the default centre of eta (the log of the pooled "
                   "historical hazard) cannot be computed; give hyperpriors.initial_mean as a number")
    if H == 1 and params.get("nex_mean") is None:   # mirrors 27_engine_surv_exnex.R: the study is also the default NEX centre
        exp1 = ds["historical"][0].get("interval_exposure") or []
        gaps = [k + 1 for k, e in enumerate(exp1) if float(e) <= 0]
        if gaps:
            out.append(f"SURV_EXNEX: the historical study has no exposure in interval{'s' if len(gaps) > 1 else ''} "
                       f"{', '.join(map(str, gaps))}, so there is no default NEX centre there; give nex_mean")
    disc = hp.get("discount")
    if disc is not None and not disc[0] < disc[1]:
        out.append("SURV_EXNEX: hyperpriors.discount must be [lower, upper] with lower < upper")
    mc = params.get("mcmc") or {}
    chains = mc.get("chains", 4)
    it = mc.get("iter", math.ceil((n_draws or 20000) / chains))
    thin = mc.get("thin", 1)
    if thin > it:
        out.append(f"SURV_EXNEX: mcmc.thin ({thin}) exceeds the draws kept per chain ({it})")
    elif chains * (it // thin) < 1000:
        out.append(f"SURV_EXNEX: mcmc keeps {chains * (it // thin)} draws (chains x iter / thin); the survival summaries need at least 1000")
    return out


def elastic_surv_data_issues(ds: dict) -> list[str]:
    """What the elastic prior needs on a survival endpoint: exactly one external study, given as participant records (the
    log-rank statistic T needs each patient's time and event). The same rules as engines/R/42_engine_elastic_survival.R."""
    hist = ds.get("historical") or []
    if len(hist) != 1:
        return []   # the one-study rule is reported by the register for every endpoint
    nums = _interval_numbers(hist[0].get("interval_exposure"), len(ds["endpoint"].get("time_breaks") or []) - 1)
    if nums is None:
        return [f"ELASTIC_PRIOR: external study {hist[0].get('study_id')} has interval exposure that is not a list of finite, "
                "non-negative numbers, one per interval"]
    if not sum(nums) > 0:
        return [f"ELASTIC_PRIOR: external study {hist[0].get('study_id')} has no follow-up (total exposure 0), so there is nothing to borrow"]
    if hist[0].get("format") != "participant_level":
        return [f"ELASTIC_PRIOR on a survival endpoint needs the external study as participant records (its log-rank statistic "
                f"needs each patient's time and event); study {hist[0].get('study_id')} has interval summaries only"]
    return []


def pskm_data_issues(ds: dict, who: str = "PSKM") -> list[str]:
    """What PSKM (and PS commensurate on survival, who = its name) needs from a survival dataset beyond the endpoint:
    covariates in the participant records, and every external study as participant records (its propensity score needs
    each patient's covariates). The same rules as pskm_frame() in engines/R/33_engine_pskm.R."""
    out = []
    pl = ds.get("participant_level") or {}
    cols = pl.get("columns") or {}
    if not cols.get("covariates"):
        out.append(f"{who} needs covariates in the participant-level records (the propensity score is fitted on them)")
    mapped = {cols.get(k) for k in ("id", "source", "arm", "study", "time", "event")} - {None}
    clash = [c for c in cols.get("covariates") or [] if c in mapped]
    if clash:
        out.append(f"{who}: covariate " + ", ".join(clash) + " is also a record column (time, event, arm, source, study or id); "
                   "the propensity score must not be fitted on the outcome or the design columns")
    hist = ds.get("historical") or []
    if not hist:
        out.append(f"{who} needs at least one external control study")
    agg = [h["study_id"] for h in hist if h.get("format") != "participant_level"]
    if agg:
        out.append(f"{who} needs every external study as participant-level records with covariates; interval summaries only: " + ", ".join(agg))
    no_n = [h["study_id"] for h in hist if h.get("format") == "participant_level" and not h.get("n")]
    if no_n:
        why = "for the starting amount of borrowing" if who == "PSKM" else "to check the records against the study"
        out.append(f"{who} needs the number of patients (n) of every external study, {why}: " + ", ".join(no_n))
    return out


def kaplan_meier(time: Iterable[float], event: Iterable[int]) -> tuple[list[float], list[float]]:
    """Product-limit estimate as a step function: (times, survival) starting at (0, 1)."""
    t = np.asarray(list(time), dtype=float); e = np.asarray(list(event), dtype=int)
    order = np.argsort(t, kind="stable"); t, e = t[order], e[order]
    xs, ys, s, at_risk = [0.0], [1.0], 1.0, len(t)
    for u in np.unique(t):
        d = int(np.sum((t == u) & (e == 1)))
        if d:
            s *= 1 - d / at_risk
            xs.append(float(u)); ys.append(s)
        at_risk -= int(np.sum(t == u))
    if len(t) and xs[-1] < t.max():
        xs.append(float(t.max())); ys.append(s)
    return xs, ys


def crude_hazards(obj: dict) -> list[float | None]:
    """Events / exposure per interval (descriptive)."""
    return [r / E if E > 0 else None for r, E in zip(obj["interval_events"], obj["interval_exposure"])]


# ---- piecewise-exponential truth and simulation (example datasets, tests) ----------------------------------------------
def pwe_survival(t: float, hazards: list[float], breaks: list[float]) -> float:
    b = np.asarray(breaks, dtype=float)
    d = np.clip(np.minimum(t, b[1:]) - b[:-1], 0, None)
    return float(math.exp(-float(np.dot(hazards, d))))


def pwe_rmst(t: float, hazards: list[float], breaks: list[float]) -> float:
    """int_0^t S(u) du for piecewise-constant hazards, in closed form."""
    b = np.asarray(breaks, dtype=float); total, H = 0.0, 0.0
    for k, lam in enumerate(hazards):
        d = max(0.0, min(t, b[k + 1]) - b[k])
        total += math.exp(-H) * (d if lam * d < 1e-12 else -math.expm1(-lam * d) / lam)
        H += lam * d
    return total


def pwe_sample(rng: np.random.Generator, n: int, hazards: list[float], breaks: list[float]) -> np.ndarray:
    """Event times by inversion of the cumulative hazard; the last hazard continues beyond the last break."""
    b = np.asarray(breaks, dtype=float); lam = np.asarray(hazards, dtype=float)
    Hb = np.concatenate([[0.0], np.cumsum(lam * np.diff(b))])
    target = rng.exponential(size=n)
    k = np.clip(np.searchsorted(Hb, target, side="right") - 1, 0, len(lam) - 1)
    return b[k] + (target - Hb[k]) / lam[k]
