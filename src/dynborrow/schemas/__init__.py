"""JSON Schemas (dataset, plan, result) and semantic checks that schemas cannot express."""
from __future__ import annotations

import json
from functools import lru_cache
from pathlib import Path
from typing import Any

from jsonschema import Draft202012Validator

SCHEMA_DIR = Path(__file__).resolve().parent
SCHEMA_NAMES = ("dataset", "plan", "result")


class SchemaError(ValueError):
    """Raised when an object does not satisfy a schema or a semantic rule."""


@lru_cache(maxsize=None)
def load_schema(name: str) -> dict:
    if name not in SCHEMA_NAMES:
        raise KeyError(f"unknown schema {name!r}; expected one of {SCHEMA_NAMES}")
    return json.loads((SCHEMA_DIR / f"{name}.schema.json").read_text())


@lru_cache(maxsize=None)
def _validator(name: str) -> Draft202012Validator:
    return Draft202012Validator(load_schema(name))


def schema_errors(obj: Any, name: str) -> list[str]:
    errs = sorted(_validator(name).iter_errors(obj), key=lambda e: list(e.absolute_path))
    out = []
    for e in errs:
        path = "/".join(str(p) for p in e.absolute_path) or "<root>"
        out.append(f"{path}: {e.message}")
    return out


def validate(obj: Any, name: str) -> None:
    errs = schema_errors(obj, name)
    if errs:
        raise SchemaError(f"{name} schema violations: " + "; ".join(errs))


# estimand quantities and prior families per endpoint (docs/design/CONTINUOUS_ENDPOINT.md, SURVIVAL_ENDPOINT.md)
ENDPOINT_QUANTITIES = {"binary": ("p_control", "p_treatment", "risk_difference"),
                       "continuous": ("mean_control", "mean_treatment", "mean_difference"),
                       "survival": ("rmst_control", "rmst_treatment", "rmst_difference", "survival_control", "survival_treatment", "log_hr")}
ENDPOINT_PRIOR = {"binary": "beta", "continuous": "normal", "survival": "gamma"}


def endpoint_type(ds: dict) -> str:
    return ds["endpoint"]["type"]


def dataset_semantic_issues(ds: dict) -> tuple[list[str], list[str]]:
    """Return (errors, warnings) for rules the JSON Schema cannot express. Mirrors engines/R/02_validate.R."""
    errors: list[str] = []
    warnings: list[str] = []
    binary = endpoint_type(ds) == "binary"

    def chk(obj: dict, label: str) -> None:
        if binary and obj["x"] > obj["n"]:
            errors.append(f"{label}: x={obj['x']} exceeds n={obj['n']}")

    chk(ds["current"]["treatment"], "current.treatment")
    chk(ds["current"]["control"], "current.control")
    ids = [h["study_id"] for h in ds["historical"]]
    if len(set(ids)) != len(ids):
        errors.append("historical study_id values must be unique")
    if endpoint_type(ds) == "survival":
        from ..survival import summary_issues
        errors += summary_issues(ds)
    for i, h in enumerate(ds["historical"]):
        chk(h, f"historical[{i}]")
        if h.get("endpoint_definition_matches") is False:
            errors.append(f"historical[{i}] ({h['study_id']}): endpoint definition flagged as not matching")
        if h.get("endpoint_definition_matches") is None:
            warnings.append(f"historical[{i}] ({h['study_id']}): endpoint definition match not checked")
    if not ds["historical"]:
        warnings.append("no historical studies: only NO_BORROW is applicable")
    if ds.get("participant_level") is None and endpoint_type(ds) != "survival":   # survival: required by the schema
        warnings.append("no participant-level data: covariate-aware routes (PSCL, PS_SAM) unavailable")
    return errors, warnings


def participant_level_path(ds: dict, base_dir: Path | None = None) -> Path | None:
    pl = ds.get("participant_level")
    if not pl:
        return None
    p = Path(pl["path"])
    return base_dir / p if (base_dir and not p.is_absolute()) else p


# the record columns that hold labels, never numbers (keys of participant_level.columns)
LABEL_COLUMNS = ("id", "study", "source", "arm")


def read_participant_level(path, ds: dict):
    """The participant-level CSV with the id, study, source and arm columns read as text and never converted: a study
    "02" stays "02" and matches the study_id "02", ids "1" and "01" stay two patients, "NA" stays "NA". Binary and
    continuous records: every other column as pandas reads it (numbers, with NA and empty entries missing; a column with
    words stays text), so the checks tell a missing covariate from a non-numeric one. Survival records:
    survival.read_records (the same columns as text, every other column made numeric). Mirrors read_participant_level()
    in engines/R/03_participant_level.R."""
    import pandas as pd
    if endpoint_type(ds) == "survival":
        from ..survival import read_records
        return read_records(path, ds)
    cols = ds["participant_level"]["columns"]
    df = pd.read_csv(path)
    text = pd.read_csv(path, dtype=str, keep_default_na=False)       # the same rows and columns, nothing converted
    for c in {cols[k] for k in LABEL_COLUMNS if cols.get(k)} & set(df.columns):
        df[c] = text[c].to_numpy()
    return df


def participant_level_issues(ds: dict, base_dir: Path | None = None) -> list[str]:
    """Errors in the participant-level records. Mirrors pl_issues() in engines/R/03_participant_level.R.

    Rejects: missing file or columns, a covariate that is also the outcome or a design column, labels outside
    current/historical and treatment/control, outcomes that are not 0/1
    (binary) or not numeric (continuous), missing or non-numeric covariates, historical treatment rows, and records that
    disagree with the aggregate view (counts for binary; n, mean and sd to 1e-6 relative for continuous).
    """
    import pandas as pd  # local import: the rest of the module stays dependency-light

    pl = ds.get("participant_level")
    if not pl:
        return []
    path = participant_level_path(ds, base_dir)
    if not path.exists():
        return [f"participant_level: file not found: {path}"]
    cols = pl["columns"]
    survival = endpoint_type(ds) == "survival"
    df = read_participant_level(path, ds)          # ids and study labels as text: a study "01" must not become 1
    outcome_cols = [cols["time"], cols["event"]] if survival else [cols["outcome"]]
    need = [cols["id"], cols["source"], cols["arm"], *outcome_cols, *cols.get("covariates", [])] + ([cols["study"]] if cols.get("study") else [])
    miss = [c for c in need if c not in df.columns]
    if miss:
        return [f"participant_level: missing column(s): {', '.join(miss)}"]
    errors: list[str] = []
    design = [cols["id"], cols["source"], cols["arm"], *outcome_cols] + ([cols["study"]] if cols.get("study") else [])
    clash = [c for c in cols.get("covariates", []) if c in design]
    if clash:   # the outcome (or a label) as a predictor would fit the outcome on itself
        errors.append(f"participant_level: covariate {', '.join(clash)} is also a record column (the outcome, arm, source, study or id); "
                      "list only baseline covariates")
    src, arm = df[cols["source"]], df[cols["arm"]]
    if df[cols["id"]].duplicated().any():
        errors.append("participant_level: duplicated participant ids")
    if not src.isin(["current", "historical"]).all():
        errors.append("participant_level: source must be 'current' or 'historical'")
    if not arm.isin(["treatment", "control"]).all():
        errors.append("participant_level: arm must be 'treatment' or 'control'")
    binary = endpoint_type(ds) == "binary"
    y = None if survival else df[cols["outcome"]]
    if binary and not y.isin([0, 1]).all():
        errors.append("participant_level: outcome must be 0/1 with no missing values")
    if endpoint_type(ds) == "continuous" and (y.isna().any() or not pd.api.types.is_numeric_dtype(y)):
        errors.append("participant_level: outcome must be numeric with no missing values (continuous endpoint)")
    for c in cols.get("covariates", []):
        if df[c].isna().any():
            errors.append(f"participant_level: covariate {c!r} has {int(df[c].isna().sum())} missing value(s)")
        elif not pd.api.types.is_numeric_dtype(df[c]):
            errors.append(f"participant_level: covariate {c!r} must be numeric (code categories as 0/1 indicators)")
    if ((src == "historical") & (arm != "control")).any():
        errors.append("participant_level: historical rows must be control arm (only control borrowing is supported)")
    if errors:
        return errors
    if survival:
        from ..survival import records_issues
        return records_issues(ds, df)

    def agree(mask, agg: dict, label: str) -> None:
        if binary:
            n, x = int(mask.sum()), int(y[mask].sum())
            if (n, x) != (agg["n"], agg["x"]):
                errors.append(f"participant_level: {label} has n={n}, x={x} but the aggregate view says n={agg['n']}, x={agg['x']}")
            return
        v = y[mask].astype(float)
        n, m, s = int(mask.sum()), float(v.mean()) if mask.any() else float("nan"), float(v.std(ddof=1)) if mask.sum() > 1 else float("nan")
        close = lambda a, b: abs(a - b) <= 1e-6 * max(1.0, abs(b))
        if n != agg["n"] or not close(m, agg["mean"]) or not close(s, agg["sd"]):
            errors.append(f"participant_level: {label} has n={n}, mean={m:.6g}, sd={s:.6g} but the aggregate view says "
                          f"n={agg['n']}, mean={agg['mean']}, sd={agg['sd']}")

    agree((src == "current") & (arm == "treatment"), ds["current"]["treatment"], "current treatment")
    agree((src == "current") & (arm == "control"), ds["current"]["control"], "current control")
    hist = ds["historical"]
    if cols.get("study"):
        ids = {h["study_id"] for h in hist}
        extra = set(df.loc[src == "historical", cols["study"]].astype(str)) - ids
        if extra:
            errors.append(f"participant_level: historical study id(s) not in the aggregate view: {', '.join(sorted(extra))}")
        for h in hist:
            agree((src == "historical") & (df[cols["study"]].astype(str) == h["study_id"]), h, f"historical study {h['study_id']}")
    elif binary:
        agree(src == "historical", {"n": sum(h["n"] for h in hist), "x": sum(h["x"] for h in hist)}, "historical (all studies)")
    elif len(hist) == 1:
        agree(src == "historical", hist[0], f"historical study {hist[0]['study_id']}")
    else:
        errors.append("participant_level: with a continuous endpoint and several historical studies the records need a study column")
    return errors


def check_dataset(ds: dict, base_dir: Path | None = None) -> list[str]:
    """Full dataset check: schema + semantics (+ participant-level records when present).

    Returns warnings; raises SchemaError on any error.
    """
    validate(ds, "dataset")
    errors, warnings = dataset_semantic_issues(ds)
    errors += participant_level_issues(ds, base_dir)
    if errors:
        raise SchemaError("dataset errors: " + "; ".join(errors))
    return warnings


def estimand_endpoint_issues(plan: dict, endpoint: str, dataset: dict | None = None) -> list[str]:
    """Quantities, decision rules and prior families must belong to the dataset's endpoint (binary: rates and the risk
    difference with Beta priors; continuous: means and the mean difference with normal priors; survival: RMST, survival at
    t* and the log hazard ratio with Gamma priors on the interval hazards). t_star and log_hr_prior are survival settings;
    with the dataset given, t_star must lie within the last time break."""
    allowed = ENDPOINT_QUANTITIES.get(endpoint, ())
    est = plan.get("estimand", {})
    npp_log_hr_error = []
    # NPP's survival engine on the records (hdbayes) gives the log HR; its calculation from the interval summaries
    # (quadrature) does not: named, chosen by the data (data_route.routed_engine), or as a value of a sensitivity grid
    # on `engine` of an NPP configuration
    npp_ids = {c.get("config_id") for c in plan.get("configurations", []) if c.get("method_id") == "NPP"}

    def _npp_engine(c: dict) -> str | None:
        p = c.get("params") or {}
        if p.get("engine") or dataset is None:
            return p.get("engine")
        from ..data_route import routed_engine
        return routed_engine("NPP", dataset, p)
    quad = any(c.get("method_id") == "NPP" and _npp_engine(c) == "quadrature" for c in plan.get("configurations", []))
    quad = quad or any(sv.get("base_config_id") in npp_ids and sv.get("param") == "engine" and "quadrature" in (sv.get("values") or [])
                       for sv in plan.get("sensitivity", []))
    if endpoint == "survival" and quad:
        requested = set(est.get("quantities", [])) | {r.get("quantity") for r in plan.get("decision_rules", [])}
        if "log_hr" in requested:
            npp_log_hr_error.append("survival NPP with engine quadrature (the calculation from the interval summaries, used "
                                    "when the external studies have no usable records) does not give log_hr; request survival "
                                    "and RMST quantities only, or give every external study as participant-level records")
    errors = [f"estimand quantity {q!r} does not belong to a {endpoint} endpoint (use {', '.join(allowed)})"
              for q in est.get("quantities", []) if q not in allowed]
    errors += npp_log_hr_error
    errors += [f"decision rule {r.get('name')!r} uses {r['quantity']!r}, not a {endpoint} quantity"
               for r in plan.get("decision_rules", []) if r.get("quantity") not in allowed]
    for key in ("treatment_prior", "control_vague_prior"):
        dist = (est.get(key) or {}).get("dist")
        if dist and dist != ENDPOINT_PRIOR.get(endpoint):
            errors.append(f"estimand.{key} is a {dist} prior; a {endpoint} endpoint needs a {ENDPOINT_PRIOR.get(endpoint)} prior")
    if endpoint != "survival":
        errors += [f"estimand.{k} is a survival setting; this is a {endpoint} endpoint" for k in ("t_star", "log_hr_prior") if est.get(k) is not None]
    elif dataset is not None and est.get("t_star") is not None:
        last = float(dataset["endpoint"]["time_breaks"][-1])
        if not 0 < float(est["t_star"]) <= last:
            errors.append(f"estimand.t_star = {est['t_star']} must lie in (0, {last:g}], the last time break of the dataset")
    if endpoint == "survival" and dataset is not None:
        from ..survival import pskm_t_star_issues     # local: survival imports this module
        errors += pskm_t_star_issues(plan, dataset)
    return errors


def plan_semantic_issues(plan: dict) -> list[str]:
    errors: list[str] = []
    ids = [c["config_id"] for c in plan["configurations"]]
    if len(set(ids)) != len(ids):
        errors.append("configuration config_id values must be unique")
    for s in plan.get("sensitivity", []):
        if s["base_config_id"] not in ids:
            errors.append(f"sensitivity base_config_id {s['base_config_id']!r} is not a configuration")
    return errors


def check_plan(plan: dict) -> None:
    validate(plan, "plan")
    errors = plan_semantic_issues(plan)
    if errors:
        raise SchemaError("plan errors: " + "; ".join(errors))
