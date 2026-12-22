import json
import os
from pathlib import Path

os.environ["DYNBORROW_FORCE_SITE"] = "local"   # the test-suite exercises the local R engines; cluster execution is tested separately

import pytest

from dynborrow.register import MethodRegister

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
    # as a drafted plan: each configuration records its method version and engine (register.pin_configuration)
    return MethodRegister().pin_plan(plan, ds["endpoint"]["type"], ds)


@pytest.fixture
def plan_factory():
    return base_plan


def cmdstan_available() -> bool:
    """Whether cmdstanr will find CmdStan here: the CMDSTAN environment variable, else ~/.cmdstan/cmdstan-*."""
    p = os.environ.get("CMDSTAN")
    cands = [Path(p)] if p else sorted((Path.home() / ".cmdstan").glob("cmdstan-*"))
    return any((c / "makefile").is_file() for c in cands)


def reference_power_prior_engines(plan: dict, always: bool = False) -> dict:
    """PP_FIXED, NPP and the anchors with their reference engines (analytic, quadrature) instead of the hdbayes default
    (PP_FIXED 2.0, NPP 2.0 on continuous and 3.0 on binary, NO_BORROW / FULL_POOL 2.0): `always` for tests that check the closed forms; otherwise only where CmdStan is missing (GitHub
    CI), for tests about something else, and with CmdStan the default engines run. The hdbayes path has its own tests."""
    if always or not cmdstan_available():
        for c in plan["configurations"]:
            if c["method_id"] in ("PP_FIXED", "NPP", "NO_BORROW", "FULL_POOL"):
                c["params"] = {**c.get("params", {}), "engine": "quadrature" if c["method_id"] == "NPP" else "analytic"}
                c["params"].pop("adjust", None)
    return plan
