"""Which calculation runs for the methods that are fitted to patient rows: the regression engines (hdbayes for the power
priors and their anchors, psborrow2 for the commensurate prior) need usable participant-level records; with summary
data only, or records these engines cannot use, the method is computed directly from the summaries. Patient rows are
never rebuilt from summaries.

This is the one place that decides it. register.pin_configuration names the engine in every configuration of a plan
when the plan is drafted, so the plan the analyst approves names the calculation that runs; the gate
(engine.runner.gate_plan) and the planning tools refuse a configuration whose engine cannot run on the data, and a
setting the named engine does not read. engines/R/05_wrapper_helpers.R (route_engine, route_records_reason) applies
the same rule for R callers that name no engine; tests/test_data_route.py checks that the two agree.
"""
from __future__ import annotations

ROUTED_METHODS = ("NO_BORROW", "FULL_POOL", "PP_FIXED", "NPP", "COMMENSURATE", "COMMENSURATE_SURV")
POWER_PRIORS = ("NO_BORROW", "FULL_POOL", "PP_FIXED", "NPP")

# The engine fitted to the records, by method
RECORDS_ENGINE = {"NO_BORROW": "hdbayes", "FULL_POOL": "hdbayes", "PP_FIXED": "hdbayes", "NPP": "hdbayes",
                  "COMMENSURATE": "psborrow2", "COMMENSURATE_SURV": "psborrow2"}

# The calculation from the summaries, by method and endpoint
DIRECT_ENGINE = {
    ("NO_BORROW", "binary"): "analytic", ("NO_BORROW", "continuous"): "analytic", ("NO_BORROW", "survival"): "analytic",
    ("FULL_POOL", "binary"): "analytic", ("FULL_POOL", "continuous"): "analytic", ("FULL_POOL", "survival"): "analytic",
    ("PP_FIXED", "binary"): "analytic", ("PP_FIXED", "continuous"): "analytic", ("PP_FIXED", "survival"): "analytic",
    ("NPP", "binary"): "quadrature", ("NPP", "continuous"): "quadrature", ("NPP", "survival"): "quadrature",
    ("COMMENSURATE", "binary"): "rstan", ("COMMENSURATE", "continuous"): "quadrature",
    ("COMMENSURATE_SURV", "survival"): "rstan",
}

# The settings each engine reads, besides `engine` (engines/R). A setting of another engine would be ignored, so the
# gate refuses it (engine_data_issues).
_PP_MCMC = {"adjust", "mcmc"}
ENGINE_SETTINGS: dict[tuple[str, str], dict[str, set[str]]] = {
    **{(m, e): {"hdbayes": set(_PP_MCMC) | ({"baseline_prior"} if e == "survival" else set()), "analytic": set()}
       for m in ("NO_BORROW", "FULL_POOL") for e in ("binary", "continuous", "survival")},
    ("PP_FIXED", "binary"): {"hdbayes": {"a0", "adjust", "mcmc"}, "analytic": {"a0"}, "BayesPPD": {"a0"}},
    ("PP_FIXED", "continuous"): {"hdbayes": {"a0", "adjust", "mcmc"}, "analytic": {"a0"}},
    ("PP_FIXED", "survival"): {"hdbayes": {"a0", "baseline_prior", "adjust", "mcmc"}, "analytic": {"a0"}},
    ("NPP", "binary"): {"hdbayes": {"a0_prior", "adjust", "a0_grid", "mcmc"}, "quadrature": {"a0_prior", "grid_size"},
                        "BayesPPD": {"a0_prior", "mcmc"}, "NPP": {"a0_prior", "mcmc"}},
    ("NPP", "continuous"): {"hdbayes": {"a0_prior", "adjust", "mcmc"}, "quadrature": {"a0_prior", "grid_size"}},
    ("NPP", "survival"): {"hdbayes": {"a0_prior", "a0_grid", "baseline_prior", "adjust", "mcmc"},
                          "quadrature": {"a0_prior", "grid_size"}},
    ("COMMENSURATE", "binary"): {
        "psborrow2": {"tau_prior", "baseline_prior", "trt_prior", "covariate_prior_scale", "adjust", "tau_fixed", "drop_external", "mcmc"},
        "rstan": {"tau_prior", "baseline_prior", "trt_prior", "tau_fixed", "drop_external", "mcmc"}},
    ("COMMENSURATE", "continuous"): {
        "psborrow2": {"tau_prior", "baseline_prior", "trt_prior", "sd_prior", "covariate_prior_scale", "adjust", "tau_fixed", "mcmc"},
        "quadrature": {"tau_prior", "baseline_prior", "trt_prior", "tau_fixed"},
        "rstan": {"tau_prior", "baseline_prior", "trt_prior", "tau_fixed", "mcmc"}},
    ("COMMENSURATE_SURV", "survival"): {"psborrow2": {"baseline_prior", "tau_prior", "mcmc"},
                                       "rstan": {"baseline_prior", "tau_prior", "mcmc"}},
}

# What the calculation from the summaries does differently from the fit to the records, said once on the results page
_SURV_OWN = "the treatment arm has its own hazard in every interval, no proportional hazards"
_ONE_A0 = "one a0 common to all external studies"
_SD = "each group's SD taken as known"
# What the calculation from the summaries does differently from the records engine, per (method, endpoint): the
# results page's sentence (calculation_text)
DIRECT_DIFFERENCE = {
    ("NO_BORROW", "binary"): "closed form", ("FULL_POOL", "binary"): "closed form", ("PP_FIXED", "binary"): "closed form",
    ("NO_BORROW", "continuous"): f"closed form; {_SD}", ("FULL_POOL", "continuous"): f"closed form; {_SD}",
    ("PP_FIXED", "continuous"): f"closed form; {_SD}",
    ("NO_BORROW", "survival"): f"closed form; {_SURV_OWN}", ("FULL_POOL", "survival"): f"closed form; {_SURV_OWN}",
    ("PP_FIXED", "survival"): f"closed form; {_SURV_OWN}",
    ("NPP", "binary"): f"numerical integration over {_ONE_A0}",
    ("NPP", "continuous"): f"numerical integration over {_ONE_A0}; {_SD}",
    ("NPP", "survival"): f"numerical integration over {_ONE_A0}; {_SURV_OWN}; no log HR",
    ("COMMENSURATE", "binary"): "the same commensurate model with the external studies pooled, fitted to the counts with our own Stan program",
    ("COMMENSURATE", "continuous"): f"numerical integration over tau with the external studies pooled; {_SD}",
    ("COMMENSURATE_SURV", "survival"): "the same commensurate model, fitted to the events and exposure with our own Stan program",
}


def _endpoint(dataset: dict | None) -> str | None:
    return ((dataset or {}).get("endpoint") or {}).get("type")


def direct_engine(method_id: str, endpoint: str | None) -> str | None:
    return DIRECT_ENGINE.get((method_id, endpoint))


def records_reason(method_id: str, dataset: dict, params: dict | None = None) -> str | None:
    """Why the records engine cannot fit this method on this dataset, or None when it can. The dataset's own checks
    (schemas.check_dataset: records that disagree with the summaries are refused) are not repeated here."""
    hist = dataset.get("historical") or []
    pl = dataset.get("participant_level")
    if not pl:
        return "the dataset has summary data only"
    if _endpoint(dataset) == "survival":
        if method_id == "NO_BORROW":
            return None                                     # the current trial's records are all it needs
        agg = [str(h.get("study_id")) for h in hist if h.get("format") != "participant_level"]
        if agg:
            return (f"external stud{'y' if len(agg) == 1 else 'ies'} {', '.join(agg)} {'has' if len(agg) == 1 else 'have'} "
                    "interval summaries only")
        return None
    if method_id in ("PP_FIXED", "NPP") and len(hist) > 1 and not (pl.get("columns") or {}).get("study"):
        a0 = (params or {}).get("a0")
        differ = method_id == "NPP" or (isinstance(a0, list) and len(set(a0)) > 1)
        if differ:
            return (f"the records have no study column, so their {len(hist)} historical studies cannot each get their own "
                    "discount")
    return None


def routed_engine(method_id: str, dataset: dict, params: dict | None = None) -> str | None:
    """The engine a configuration of a routed method runs when it names none: the records engine when the records can
    be used, otherwise the calculation from the summaries. None for a method whose engine does not follow the data."""
    if method_id not in ROUTED_METHODS:
        return None
    if records_reason(method_id, dataset, params) is None:
        return RECORDS_ENGINE[method_id]
    return direct_engine(method_id, _endpoint(dataset)) or RECORDS_ENGINE[method_id]


def _checked_elsewhere(method_id: str, endpoint: str | None, engine: str) -> set[str]:
    """Settings whose use by another engine is already refused with its own message: binary NPP
    (register.endpoint_param_issues) and the survival power priors (survival.survival_param_issues)."""
    if method_id == "NPP" and endpoint == "binary":
        return {"a0_grid", "grid_size", "mcmc"}             # the settings register.endpoint_param_issues checks
    if endpoint == "survival" and method_id in POWER_PRIORS:
        return {"grid_size"} if engine == "hdbayes" else {"baseline_prior", "mcmc", "a0_grid"}
    return set()


def with_engine(method_id: str, params: dict | None, dataset: dict) -> dict:
    """`params` with the engine a configuration that names none runs on this dataset (routed_engine): what pin_plan
    records, so drafting, the gate and the run check the same engine's settings. Other methods: `params` unchanged."""
    p = dict(params or {})
    if "engine" not in p:
        engine = routed_engine(method_id, dataset, p)
        if engine:
            p["engine"] = engine
    return p


def engine_data_issues(method_id: str, params: dict | None, dataset: dict) -> list[str]:
    """For a routed method: the named engine must be able to run on this dataset, and every setting given must be one
    that engine reads. `params` as written in the plan (defaults not filled in), its engine pinned."""
    if method_id not in ROUTED_METHODS:
        return []
    endpoint = _endpoint(dataset)
    p = dict(params or {})
    engine = p.get("engine") or routed_engine(method_id, dataset, p)
    out: list[str] = []
    why = records_reason(method_id, dataset, p)
    direct = direct_engine(method_id, endpoint)
    if engine == RECORDS_ENGINE[method_id] and why is not None and direct:
        out.append(f"{method_id}: engine {engine} is fitted to participant-level records, and {why}; on these data the "
                   f"method is computed from the summaries (engine {direct}): draft the configuration again")
    reads = (ENGINE_SETTINGS.get((method_id, endpoint)) or {}).get(engine)
    if reads is not None:
        covered = _checked_elsewhere(method_id, endpoint, engine)
        stray = sorted(k for k in p if k != "engine" and k not in reads and k not in covered
                       and not (k == "adjust" and p[k] is False))
        for k in stray:
            users = [e for e, s in ENGINE_SETTINGS[(method_id, endpoint)].items() if k in s]
            where = f"only for engine {' or '.join(users)}" if users else "for no engine on this endpoint"
            out.append(f"{method_id} on {endpoint}: {k} applies {where}, not for engine {engine}"
                       + (" (the calculation from the summaries)" if engine == direct else ""))
    if method_id == "COMMENSURATE" and endpoint == "binary" and engine == "rstan":
        tp = p.get("trt_prior") or {}
        if isinstance(tp, dict) and tp.get("mean", 0) not in (0, 0.0):
            out.append("COMMENSURATE on binary: engine rstan (the calculation from the summary counts) centres the "
                       "treatment prior at 0; trt_prior mean must be 0")
    return out


def offered_settings(method_id: str, endpoint: str | None, engine: str | None) -> set[str] | None:
    """The settings a configuration of a routed method can set with this engine (None: not a routed method, or an
    engine this table does not list)."""
    reads = (ENGINE_SETTINGS.get((method_id, endpoint)) or {}).get(engine or "")
    return None if reads is None else set(reads) | {"engine"}


def calculation_text(route: str, method_id: str, endpoint: str | None, engine: str | None) -> str:
    """One short sentence for the results page: what the calculation was fitted to and, for the calculation from the
    summaries, what it does differently."""
    if route == "records":
        return "Fitted to the participant-level records."
    what = {"binary": "the summary counts", "continuous": "the summary means and SDs",
            "survival": "the events and exposure per interval"}.get(endpoint or "", "the summary data")
    diff = DIRECT_DIFFERENCE.get((method_id, endpoint or "")) if engine == direct_engine(method_id, endpoint) else None
    return f"Computed directly from {what}" + (f" ({diff}; no covariates)." if diff else " (no covariates).")
