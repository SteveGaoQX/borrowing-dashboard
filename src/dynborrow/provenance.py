"""Canonical hashing of datasets, configurations and plans. Hashes are computed in Python only and echoed by R."""
from __future__ import annotations

import hashlib
import json
from pathlib import Path
from typing import Any

ANALYSIS_KEYS = ("endpoint", "design", "current", "historical", "participant_level")


def canonical_json(obj: Any) -> str:
    return json.dumps(obj, sort_keys=True, separators=(",", ":"), ensure_ascii=False, allow_nan=False)


def sha256_of(obj: Any) -> str:
    return "sha256:" + hashlib.sha256(canonical_json(obj).encode("utf-8")).hexdigest()


def file_sha256(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return "sha256:" + h.hexdigest()


def dataset_hash(ds: dict, base_dir: Path | None = None) -> str:
    """Hash of the analysis-relevant content only (not titles, notes or the hidden truth)."""
    core = {k: ds.get(k) for k in ANALYSIS_KEYS}
    pl = ds.get("participant_level")
    if pl and pl.get("path"):
        p = Path(pl["path"])
        if base_dir and not p.is_absolute():
            p = base_dir / p
        core["participant_level_file"] = file_sha256(p) if p.exists() else "missing"
    return sha256_of(core)


def config_hash(cfg: dict, estimand: dict, execution: dict, decision_rules: list | None) -> str:
    return sha256_of({"config": cfg, "estimand": estimand, "execution": execution, "decision_rules": decision_rules or []})


def plan_hash(plan: dict) -> str:
    """Hash of the plan content that the analyst confirms (status and confirmation block excluded)."""
    core = {k: v for k, v in plan.items() if k not in ("status", "confirmation")}
    return sha256_of(core)
