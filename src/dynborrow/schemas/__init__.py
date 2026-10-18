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


def dataset_semantic_issues(ds: dict) -> tuple[list[str], list[str]]:
    """Return (errors, warnings) for rules the JSON Schema cannot express. Mirrors engines/R/02_validate.R."""
    errors: list[str] = []
    warnings: list[str] = []

    def chk(obj: dict, label: str) -> None:
        if obj["x"] > obj["n"]:
            errors.append(f"{label}: x={obj['x']} exceeds n={obj['n']}")

    chk(ds["current"]["treatment"], "current.treatment")
    chk(ds["current"]["control"], "current.control")
    ids = [h["study_id"] for h in ds["historical"]]
    if len(set(ids)) != len(ids):
        errors.append("historical study_id values must be unique")
    for i, h in enumerate(ds["historical"]):
        chk(h, f"historical[{i}]")
        if h.get("endpoint_definition_matches") is False:
            errors.append(f"historical[{i}] ({h['study_id']}): endpoint definition flagged as not matching")
        if h.get("endpoint_definition_matches") is None:
            warnings.append(f"historical[{i}] ({h['study_id']}): endpoint definition match not checked")
    if not ds["historical"]:
        warnings.append("no historical studies: only NO_BORROW is applicable")
    if ds.get("participant_level") is None:
        warnings.append("no participant-level data: covariate-aware routes (PSCL) unavailable")
    return errors, warnings


def participant_level_path(ds: dict, base_dir: Path | None = None) -> Path | None:
    pl = ds.get("participant_level")
    if not pl:
        return None
    p = Path(pl["path"])
    return base_dir / p if (base_dir and not p.is_absolute()) else p


def participant_level_issues(ds: dict, base_dir: Path | None = None) -> list[str]:
    """Errors in the participant-level records. Mirrors pl_issues() in engines/R/02_validate.R.

    Rejects: missing file or columns, labels outside current/historical and treatment/control, non-0/1 outcomes,
    missing or non-numeric covariates, historical treatment rows, and counts that disagree with the aggregate view.
    """
    import pandas as pd  # local import: the rest of the module stays dependency-light

    pl = ds.get("participant_level")
    if not pl:
        return []
    path = participant_level_path(ds, base_dir)
    if not path.exists():
        return [f"participant_level: file not found: {path}"]
    df = pd.read_csv(path)
    cols = pl["columns"]
    need = [cols["id"], cols["source"], cols["arm"], cols["outcome"], *cols["covariates"]] + ([cols["study"]] if cols.get("study") else [])
    miss = [c for c in need if c not in df.columns]
    if miss:
        return [f"participant_level: missing column(s): {', '.join(miss)}"]
    errors: list[str] = []
    src, arm, y = df[cols["source"]], df[cols["arm"]], df[cols["outcome"]]
    if df[cols["id"]].duplicated().any():
        errors.append("participant_level: duplicated participant ids")
    if not src.isin(["current", "historical"]).all():
        errors.append("participant_level: source must be 'current' or 'historical'")
    if not arm.isin(["treatment", "control"]).all():
        errors.append("participant_level: arm must be 'treatment' or 'control'")
    if not y.isin([0, 1]).all():
        errors.append("participant_level: outcome must be 0/1 with no missing values")
    for c in cols["covariates"]:
        if df[c].isna().any():
            errors.append(f"participant_level: covariate {c!r} has {int(df[c].isna().sum())} missing value(s)")
        elif not pd.api.types.is_numeric_dtype(df[c]):
            errors.append(f"participant_level: covariate {c!r} must be numeric (code categories as 0/1 indicators)")
    if ((src == "historical") & (arm != "control")).any():
        errors.append("participant_level: historical rows must be control arm (only control borrowing is supported)")
    if errors:
        return errors

    def agree(mask, agg: dict, label: str) -> None:
        n, x = int(mask.sum()), int(y[mask].sum())
        if (n, x) != (agg["n"], agg["x"]):
            errors.append(f"participant_level: {label} has n={n}, x={x} but the aggregate view says n={agg['n']}, x={agg['x']}")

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
    else:
        agree(src == "historical", {"n": sum(h["n"] for h in hist), "x": sum(h["x"] for h in hist)}, "historical (all studies)")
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
