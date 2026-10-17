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


def check_dataset(ds: dict) -> list[str]:
    """Full dataset check: schema + semantics. Returns warnings; raises SchemaError on any error."""
    validate(ds, "dataset")
    errors, warnings = dataset_semantic_issues(ds)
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
