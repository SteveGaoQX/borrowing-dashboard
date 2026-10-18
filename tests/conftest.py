import json
import os
from pathlib import Path

os.environ["DYNBORROW_FORCE_SITE"] = "local"   # the test-suite exercises the local R engines; cluster execution is tested separately

import pytest

from dynborrow import EXAMPLES_DIR
from dynborrow.provenance import dataset_hash


@pytest.fixture(scope="session")
def dataset():
    p = EXAMPLES_DIR / "datasets" / "synthetic_concordant_v1.json"
    return json.loads(p.read_text())


def base_plan(ds: dict, configurations: list[dict], status: str = "confirmed", **extra) -> dict:
    plan = {
        "schema_version": "0.1", "plan_id": "test-plan",
        "request": {"text": "compare borrowing methods on the example dataset", "received_at": "2026-10-17T00:00:00"},
        "dataset_ref": {"dataset_id": ds["dataset_id"], "data_hash": dataset_hash(ds)},
        "estimand": {"quantities": ["p_control", "p_treatment", "risk_difference"],
                     "treatment_prior": {"dist": "beta", "a": 1, "b": 1},
                     "control_vague_prior": {"dist": "beta", "a": 1, "b": 1}, "clinical_margin": 0.15},
        "configurations": configurations,
        "decision_rules": [{"name": "superiority", "quantity": "risk_difference", "direction": "greater", "threshold": 0.0, "probability": 0.975}],
        "execution": {"seed": 20261017, "n_draws": 20000, "credible_level": 0.95},
        "status": status, "missing_specifications": [], "unsupported_requests": [],
        "agent": {"backend": "test", "model": "none", "prompt_version": "0"},
    }
    plan.update(extra)
    return plan


@pytest.fixture
def plan_factory():
    return base_plan
