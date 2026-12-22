"""Versioned method register: stable identifiers, status labels, parameter schemas, compatibility rules."""
from __future__ import annotations

import copy
import re
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any

import yaml
from jsonschema import Draft202012Validator

REGISTER_PATH = Path(__file__).resolve().parent / "methods.yaml"


PS_PP_MIN_EXTERNAL_PER_STRATUM = 10   # psrwe's distance allocation gives a smaller stratum a share of 0, which its sampler rejects


def ps_pp_data_issues(dataset: dict) -> list[str]:
    """What the PS power prior (PS_PP) needs beyond the endpoint; the same rules as engine_ps_pp_psrwe() in
    engines/R/35_engine_ps_pp.R. Checked by the register's compatibility, so Studio and compare-all never offer it on
    data it cannot run on."""
    pl = dataset.get("participant_level") or {}
    cols = pl.get("columns") or {}
    covs = list(cols.get("covariates") or [])
    out: list[str] = []
    if not covs:
        out.append("PS power prior needs at least one covariate in the participant-level records (the propensity score is fitted on them)")
    mapped = {cols.get(k) for k in ("id", "source", "arm", "study", "outcome")} - {None}
    clash = [c for c in covs if c in mapped]
    if clash:
        out.append("PS power prior: covariate " + ", ".join(clash) + " is also a record column (outcome, arm, source, study or id); "
                   "the propensity score must not be fitted on the outcome or the design columns")
    n_ext = sum(int(h.get("n") or 0) for h in dataset.get("historical") or [])
    if n_ext < PS_PP_MIN_EXTERNAL_PER_STRATUM:
        out.append(f"PS power prior needs at least {PS_PP_MIN_EXTERNAL_PER_STRATUM} external controls (every propensity-score "
                   f"stratum needs {PS_PP_MIN_EXTERNAL_PER_STRATUM} for psrwe's sampler to start); the dataset has {n_ext}")
    return out


def ps_commensurate_data_issues(dataset: dict) -> list[str]:
    """What the PS commensurate prior (PS_COMMENSURATE) needs beyond the endpoint; the same rules as
    engine_ps_commensurate() in engines/R/36_engine_ps_commensurate.R (the matching route's own limits are checked there)."""
    cols = ((dataset.get("participant_level") or {}).get("columns")) or {}
    covs = list(cols.get("covariates") or [])
    out: list[str] = []
    if not covs:
        out.append("PS commensurate prior needs at least one covariate in the participant-level records (the propensity score is fitted on them)")
    mapped = {cols.get(k) for k in ("id", "source", "arm", "study", "outcome")} - {None}
    clash = [c for c in covs if c in mapped]
    if clash:
        out.append("PS commensurate prior: covariate " + ", ".join(clash) + " is also a record column (outcome, arm, source, study "
                   "or id); the propensity score must not be fitted on the outcome or the design columns")
    return out


def leap_data_issues(dataset: dict, dataset_dir: Path | None = None) -> list[str]:
    """Binary LEAP needs a covariate with more than two values among the historical patients, since only they enter the
    mixture (leap_frame() in engines/R/40_engine_leap.R). Read from the participant-level records when they can be
    found (dataset_dir, or an absolute path); otherwise nothing is checked here and the engine refuses at run time."""
    if dataset["endpoint"]["type"] != "binary":
        return []
    cols = (dataset.get("participant_level") or {}).get("columns") or {}
    covs = list(cols.get("covariates") or [])
    if not covs or not cols.get("source"):
        return []
    from ..schemas import participant_level_path, read_participant_level
    path = participant_level_path(dataset, dataset_dir)
    if path is None or not Path(path).exists():
        return []
    try:
        df = read_participant_level(path, dataset)
    except Exception:   # unreadable records are the dataset check's to report
        return []
    if cols["source"] not in df.columns:   # a missing source column is the dataset check's to report
        return []
    hist = df[df[cols["source"]].astype(str) != "current"]
    if any(c in hist.columns and hist[c].dropna().nunique() > 2 for c in covs):
        return []
    return ["LEAP on a binary outcome needs at least one covariate with more than two values among the historical "
            "patients, such as age (only they enter the mixture; with binary covariates only the exchangeability "
            "probability is barely identified)"]


def srec_data_issues(dataset: dict) -> list[str]:
    """What srEC (SREC) needs from a dataset beyond the endpoint; the same rules as srec_records() in
    engines/R/34_engine_srec.R. Checked by the register's compatibility, the example plans and the run gate."""
    ep = dataset["endpoint"]["type"]
    pl = dataset.get("participant_level") or {}
    cols = pl.get("columns") or {}
    covs = list(cols.get("covariates") or [])
    hist = dataset.get("historical") or []
    out: list[str] = []
    if not pl:
        return ["srEC needs participant-level records with covariates"]
    if not covs:
        out.append("srEC needs at least one covariate in the participant-level records")
    elif ep == "survival" and len(covs) < 2:
        out.append("srEC on a survival endpoint needs at least two covariates: with one, the package's srEC_Surv drops the "
                   "covariate from its prediction data and the Cox prediction fails")
    keys = ("id", "source", "arm", "study") + (("time", "event") if ep == "survival" else ("outcome",))
    mapped = {cols.get(k) for k in keys} - {None}
    clash = [c for c in covs if c in mapped]
    if clash:
        out.append("srEC: covariate " + ", ".join(clash) + " is also a record column (outcome, time, event, arm, source, study "
                   "or id); the outcome and the design columns must not enter the treatment, membership and outcome models")
    if not hist:
        out.append("srEC needs at least one external control study")
    elif ep == "continuous" and len(hist) != 1:
        out.append(f"srEC on a continuous endpoint takes exactly one external study (the dataset has {len(hist)}): the package "
                   "calibrates each external source separately, and our Eq. (4) SE and bootstrap are written for one source")
    if ep == "survival":
        agg = [str(h.get("study_id")) for h in hist if h.get("format") != "participant_level"]
        if agg:
            out.append("srEC needs every external study as participant-level records with covariates; interval summaries "
                       "only: " + ", ".join(agg))
    return out
def tan_data_issues(dataset: dict) -> list[str]:
    """What the Tan two-step (TAN_TWO_STEP) needs from a survival dataset beyond the endpoint; the same rules as
    tan_records() in engines/R/37_engine_tan.R."""
    hist = dataset.get("historical") or []
    if not hist:
        return ["Tan two-step needs at least one external control study"]
    agg = [str(h.get("study_id")) for h in hist if h.get("format") != "participant_level"]
    if agg:
        return ["Tan two-step needs every external study as participant-level records (its Cox fits use each patient's "
                "time); interval summaries only: " + ", ".join(agg)]
    return []


def cwpp_data_issues(dataset: dict) -> list[str]:
    """What the case-weighted power prior (CWPP) needs from a survival or continuous dataset beyond the endpoint; the same
    rules as cwpp_records() in engines/R/38_engine_cwpp.R and cwpp_cont_records() in 38_engine_cwpp_continuous.R."""
    if (dataset.get("endpoint") or {}).get("type") == "continuous":
        pl = dataset.get("participant_level") or {}
        out = [] if pl else ["CWPP needs participant-level records with covariates"]
        covs = list((pl.get("columns") or {}).get("covariates") or [])
        if pl and not covs:
            out.append("CWPP needs at least one covariate in the participant-level records")
        n_c = ((dataset.get("current") or {}).get("control") or {}).get("n")
        if covs and n_c is not None and int(n_c) <= len(covs) + 1:
            out.append(f"CWPP: the linear regression of the trial controls on the intercept and {len(covs)} covariate(s) "
                       f"needs more trial controls than coefficients (the trial has {int(n_c)})")
        if not dataset.get("historical"):
            out.append("CWPP needs at least one external control study")
        return out
    pl = dataset.get("participant_level") or {}
    cols = pl.get("columns") or {}
    covs = list(cols.get("covariates") or [])
    hist = dataset.get("historical") or []
    out: list[str] = []
    if not covs:
        out.append("CWPP needs at least one covariate in the participant-level records")
    mapped = {cols.get(k) for k in ("id", "source", "arm", "study", "time", "event")} - {None}
    clash = [c for c in covs if c in mapped]
    if clash:
        out.append("CWPP: covariate " + ", ".join(clash) + " is also a record column (time, event, arm, source, study or id)")
    if not hist:
        out.append("CWPP needs at least one external control study")
    agg = [str(h.get("study_id")) for h in hist if h.get("format") != "participant_level"]
    if agg:
        out.append("CWPP needs every external study as participant-level records with covariates; interval summaries only: "
                   + ", ".join(agg))
    elif hist and all(h.get("n") is not None and h.get("interval_events") is not None for h in hist):
        cen = sum(int(h["n"]) - int(sum(h["interval_events"])) for h in hist)    # the summaries agree with the records
        if cen < 5:
            out.append(f"CWPP needs at least 5 censored external controls for its censoring model; the external studies have {cen}")
    return out


STATUSES = ("ready", "validation_pending", "implementation_needed", "research_extension", "deferred")
# audience: "analyst" (default) = shown by the dashboard, the agent tools and the gates; "benchmark" = a reference estimator
# of the fair-start benchmark (docs/design/BENCHMARK_TRACK_P.md), run by the benchmark drivers through the R dispatcher and
# loaded only with MethodRegister(include_benchmark=True), so no analyst-facing view or agent tool response changes.
AUDIENCES = ("analyst", "benchmark")


class UnknownMethod(KeyError):
    pass


class ParamError(ValueError):
    pass


@dataclass
class Method:
    method_id: str
    name: str
    family: str
    status: str
    version: str
    endpoints: list[str]
    params_schema: dict | None
    data_requirements: dict
    engines: list[dict]
    raw: dict = field(repr=False)

    @property
    def executable(self) -> bool:
        return self.status == "ready"

    def params_schema_for(self, endpoint: str | None = None) -> dict | None:
        """The parameter schema for one endpoint: params_schema_by_endpoint[endpoint] when the method's parameters differ by
        endpoint (params_schema_by_endpoint, e.g. RMAP, SAM), else the common params_schema (docs/design/CONTINUOUS_ENDPOINT.md)."""
        by = self.raw.get("params_schema_by_endpoint") or {}
        return by.get(endpoint, self.params_schema) if endpoint else self.params_schema

    @property
    def param_guide(self) -> dict[str, str]:
        """What each main parameter does, in a sentence or two (methods.yaml param_guide). For the dashboard's parameter
        guide; not part of doc(), so the planning agent's get_method_doc is unchanged."""
        return dict(self.raw.get("param_guide") or {})

    @property
    def weight_definition(self) -> str:
        return self.raw.get("weight_definition", "")

    @property
    def ess_definition(self) -> str:
        return self.raw.get("ess_definition", "")

    def participant_level(self, endpoint: str | None = None) -> bool | str:
        """data_requirements.participant_level on this endpoint: True (needs participant-level covariates), False (summary
        data only) or 'optional' (fits the covariates of participant-level records when the data have them and `adjust`
        is not false). It may be given per endpoint ({binary: false, survival: optional}; PP_FIXED and NPP since 2.0, whose
        survival engine fits covariates); an endpoint it does not list, or None, gives False."""
        req = self.data_requirements.get("participant_level", False)
        if isinstance(req, dict):
            return req.get(endpoint, False) if endpoint else False
        return req

    def site_for(self, engine_name: str | None) -> str:
        """Execution site of an engine ('local' default, or 'rockfish' for CmdStan-dependent engines; local_if_stan /
        local_if_jags = local where DYNBORROW_LOCAL_STAN / DYNBORROW_LOCAL_JAGS is 1, otherwise Rockfish)."""
        import os
        default = os.environ.get("DYNBORROW_DEFAULT_SITE", "local")
        for e in self.engines:
            if engine_name is None or e.get("name") == engine_name:
                site = e.get("site", default)
                if site in ("local_if_stan", "local_if_jags"):
                    var = "DYNBORROW_LOCAL_STAN" if site == "local_if_stan" else "DYNBORROW_LOCAL_JAGS"
                    return "local" if (os.environ.get(var) == "1" and default == "local") else "rockfish"
                return site
        return default

    def doc(self) -> dict:
        """Everything the agent is allowed to read about the method (no benchmark answers live here)."""
        keys = ("method_id", "name", "family", "status", "version", "review_row", "endpoints", "model",
                "weight_definition", "ess_definition", "data_requirements", "params_schema", "params_schema_by_endpoint", "engines",
                "assumptions", "validation_evidence", "support_boundaries", "references", "reason", "diagnostics_required")
        return {k: self.raw[k] for k in keys if k in self.raw}


def _apply_defaults(schema: dict, params: dict) -> dict:
    out = copy.deepcopy(params)
    for key, prop in (schema.get("properties") or {}).items():
        if key not in out and isinstance(prop, dict) and "default" in prop:
            out[key] = copy.deepcopy(prop["default"])
    return out


def _min_required(spec: Any) -> int:
    """Parse data_requirements.historical_studies like 0, '>=1', '>=1 (...)'."""
    if spec is None:
        return 0
    if isinstance(spec, (int, float)):
        return int(spec)
    m = re.search(r">=\s*(\d+)", str(spec))
    return int(m.group(1)) if m else 0


# Binary NPP: the settings each engine reads (engines/R: 35_engine_power_prior_hdbayes.R, 11_engine_npp.R,
# 12_engine_bayesppd.R, 13_engine_npp_pkg.R); a setting of another engine would be silently ignored.
NPP_BINARY_ENGINE_SETTINGS = {"hdbayes": {"a0_grid", "mcmc"}, "quadrature": {"grid_size"}, "BayesPPD": {"mcmc"}, "NPP": {"mcmc"}}


def endpoint_param_issues(method_id: str, params: dict, endpoint: str | None) -> list[str]:
    """Parameter rules the JSON Schema cannot express on binary and continuous endpoints, checked by the gate and the
    planning tools before anything runs (survival: survival.survival_param_issues). `params` as validated (engine filled)."""
    out: list[str] = []
    if method_id == "NPP" and endpoint == "binary":
        engine = params.get("engine", "hdbayes")
        own = NPP_BINARY_ENGINE_SETTINGS.get(engine, set())
        for k in sorted(set().union(*NPP_BINARY_ENGINE_SETTINGS.values()) - own):
            if k in params:
                users = [e for e, s in NPP_BINARY_ENGINE_SETTINGS.items() if k in s]
                out.append(f"NPP on binary: {k} applies only for engine {' or '.join(users)}")
        grid = params.get("a0_grid")
        if engine == "hdbayes" and isinstance(grid, list) and (len(grid) < 3 or grid[0] != 0 or grid[-1] != 1
                                                                or any(b <= a for a, b in zip(grid, grid[1:]))):
            out.append("NPP: a0_grid must increase strictly from 0 to 1 with at least 3 values")
    mc = params.get("mcmc")
    if method_id in ("SAM", "RMAP") and endpoint in ("binary", "continuous") and isinstance(mc, dict):
        # RBesT::gMAP's sampler (engines/R/14_engine_rmap.R, 22_engines_continuous.R): iter 6000 and warmup 2000 when omitted
        it, wu = mc.get("iter", 6000), mc.get("warmup", 2000)
        num = lambda x: isinstance(x, (int, float)) and not isinstance(x, bool)   # 500.0 passes the schema as an integer
        if num(it) and num(wu) and int(wu) >= int(it):
            out.append(f"{method_id}: the MAP prior's mcmc warmup ({wu}{'' if 'warmup' in mc else ', the default'}) must be "
                       f"below iter ({it}{'' if 'iter' in mc else ', the default'}), which includes the warmup")
    return out


class MethodRegister:
    def __init__(self, path: Path | None = None, include_benchmark: bool = False):
        self.path = Path(path) if path else REGISTER_PATH
        data = yaml.safe_load(self.path.read_text())
        self.version: str = str(data.get("register_version", "0"))
        self.updated: str = str(data.get("updated", ""))
        self.status_definitions: dict = data.get("status_definitions", {})
        self.methods: dict[str, Method] = {}
        for m in data["methods"]:
            if m["status"] not in STATUSES:
                raise ValueError(f"{m['method_id']}: unknown status {m['status']!r}")
            if m.get("audience", "analyst") not in AUDIENCES:
                raise ValueError(f"{m['method_id']}: unknown audience {m['audience']!r}")
            if m.get("audience", "analyst") == "benchmark" and not include_benchmark:
                continue
            self.methods[m["method_id"]] = Method(
                method_id=m["method_id"], name=m["name"], family=m.get("family", ""), status=m["status"],
                version=str(m.get("version", "0")), endpoints=list(m.get("endpoints", [])),
                params_schema=m.get("params_schema"), data_requirements=m.get("data_requirements", {}) or {},
                engines=m.get("engines", []) or [], raw=m)

    def get(self, method_id: str) -> Method:
        try:
            return self.methods[method_id]
        except KeyError as e:
            raise UnknownMethod(method_id) from e

    def ids(self) -> list[str]:
        return list(self.methods)

    def executable(self, allow_pending: bool = False) -> list[Method]:
        ok = {"ready", "validation_pending"} if allow_pending else {"ready"}
        return [m for m in self.methods.values() if m.status in ok]

    def validate_params(self, method_id: str, params: dict | None, endpoint: str | None = None) -> dict:
        """Fill defaults and validate against the method's parameter schema for `endpoint` (None = the common schema, which
        is the binary one for methods whose parameters differ by endpoint)."""
        m = self.get(method_id)
        params = params or {}
        if endpoint and m.endpoints and endpoint not in m.endpoints:
            raise ParamError(f"{method_id} has no {endpoint} engine (endpoints: {', '.join(m.endpoints)})")
        schema = m.params_schema_for(endpoint)
        if schema is None:
            if params:
                raise ParamError(f"{method_id} is not executable and takes no parameters")
            return {}
        full = _apply_defaults(schema, params)
        errs = sorted(Draft202012Validator(schema).iter_errors(full), key=lambda e: list(e.absolute_path))
        if errs:
            raise ParamError(f"{method_id} params: " + "; ".join(f"{'/'.join(map(str, e.absolute_path)) or '<root>'}: {e.message}" for e in errs))
        return full

    # ---- what an approved plan runs ------------------------------------------------------------------------------------
    def pin_configuration(self, cfg: dict, endpoint: str | None, dataset: dict | None = None) -> dict:
        """The configuration as the analyst approves it: the method's current version (method_version) and, when the
        method's parameter schema for this endpoint has an engine, the engine it will run (unless one is named: the
        default, or for the methods fitted to patient rows the engine the data allow, data_route.routed_engine: the
        records engine with usable participant-level records, otherwise the calculation from the summaries). Both are
        inside the plan hash, so a later change of default engine or a new major version cannot change what an
        approved plan runs: the gate (engine.runner.approval_issues) refuses such a plan instead."""
        from ..data_route import ROUTED_METHODS, routed_engine
        m = self.get(cfg["method_id"])
        params = dict(cfg.get("params") or {})
        eng = (((m.params_schema_for(endpoint) or {}).get("properties") or {}).get("engine") or {})
        if "engine" not in params and eng:
            if m.method_id in ROUTED_METHODS and dataset is not None:
                params["engine"] = routed_engine(m.method_id, dataset, params)
            elif "default" in eng:
                params["engine"] = eng["default"]
        return {**cfg, "params": params, "method_version": m.version}

    def pin_plan(self, plan: dict, endpoint: str | None, dataset: dict | None = None) -> dict:
        """pin_configuration for every configuration of a plan being drafted (a copy; unknown methods left as they
        are, for validation to report). Call it where a plan is drafted for review, never on an approved plan. Pass
        the dataset: the engine of a method fitted to patient rows depends on it."""
        out = dict(plan)
        out["configurations"] = [self.pin_configuration(c, endpoint, dataset) if c.get("method_id") in self.methods else dict(c)
                                 for c in plan.get("configurations", [])]
        return out

    def default_changes(self, method_id: str, endpoint: str | None) -> list[dict]:
        """The register's record of parameters whose default changed with a major version on this endpoint
        (methods.yaml default_changes: version, endpoints, params, note). A configuration approved before pinning
        (no method_version) that leaves one of these parameters to its default is ambiguous."""
        return [d for d in (self.get(method_id).raw.get("default_changes") or [])
                if endpoint is None or endpoint in (d.get("endpoints") or [endpoint])]

    def compatibility(self, dataset: dict, allow_pending: bool = False, dataset_dir: Path | None = None) -> list[dict]:
        """For each method: can it run on this dataset, and if not, why (catalogue evidence for exclusions)."""
        n_hist = len(dataset.get("historical", []))
        has_pl = dataset.get("participant_level") is not None
        endpoint = dataset["endpoint"]["type"]
        rows = []
        for m in self.methods.values():
            reasons: list[str] = []
            if endpoint not in m.endpoints:
                reasons.append(f"endpoint {endpoint!r} not supported")
            if m.method_id == "ELASTIC_PRIOR" and n_hist > 1:
                reasons.append("ELASTIC_PRIOR uses exactly one historical study (the paper's elastic MAP for several is not implemented)")
            need = _min_required(m.data_requirements.get("historical_studies"))
            if n_hist < need:
                reasons.append(f"needs >= {need} historical stud{'y' if need == 1 else 'ies'}, dataset has {n_hist}")
            if m.participant_level(endpoint) is True and not has_pl:
                reasons.append("needs participant-level covariates; dataset has aggregate counts only")
            if m.method_id == "COMMENSURATE_SURV" and endpoint == "survival":
                from ..survival import commensurate_surv_data_issues
                reasons += commensurate_surv_data_issues(dataset)
            if m.method_id == "ELASTIC_PRIOR" and endpoint == "survival":
                from ..survival import elastic_surv_data_issues
                reasons += elastic_surv_data_issues(dataset)
            if m.method_id == "PSKM" and endpoint == "survival":
                from ..survival import pskm_data_issues
                reasons += pskm_data_issues(dataset)
            if m.method_id == "LEAP" and has_pl and endpoint in m.endpoints:
                reasons += leap_data_issues(dataset, dataset_dir)   # record-aware: only where the records can be read
            if m.method_id == "SREC" and has_pl and endpoint in m.endpoints:
                reasons += srec_data_issues(dataset)
            if m.method_id == "TAN_TWO_STEP" and endpoint in m.endpoints:
                reasons += tan_data_issues(dataset)
            if m.method_id == "CWPP" and has_pl and endpoint in m.endpoints:
                reasons += cwpp_data_issues(dataset)
            if m.method_id == "PS_PP" and has_pl and endpoint in m.endpoints:
                reasons += ps_pp_data_issues(dataset)
            if m.method_id == "PS_COMMENSURATE" and endpoint == "survival":
                from ..survival import pskm_data_issues
                reasons += pskm_data_issues(dataset, "PS commensurate prior")
            elif m.method_id == "PS_COMMENSURATE" and has_pl and endpoint in m.endpoints:
                reasons += ps_commensurate_data_issues(dataset)
            need_k = _min_required(m.data_requirements.get("time_intervals"))
            n_k = len(dataset["endpoint"].get("time_breaks") or []) - 1
            if endpoint == "survival" and n_k < need_k:
                reasons.append(f"needs >= {need_k} time intervals, dataset has {n_k}")
            status_ok = m.status == "ready" or (allow_pending and m.status == "validation_pending")
            if not status_ok:
                reasons.append(f"status {m.status}: not in the executable set" + (f" ({m.raw['reason']})" if m.raw.get("reason") else ""))
            rows.append({"method_id": m.method_id, "name": m.name, "family": m.family, "status": m.status,
                         "version": m.version, "compatible": not reasons, "reasons": reasons,
                         "weight_definition": m.weight_definition, "ess_definition": m.ess_definition})
        return rows

    def table(self) -> list[dict]:
        return [{"method_id": m.method_id, "name": m.name, "family": m.family, "status": m.status,
                 "version": m.version, "review_row": m.raw.get("review_row"),
                 "engines": ", ".join(e.get("package", "") for e in m.engines) or "-"} for m in self.methods.values()]
