"""Binary LEAP needs a covariate with more than two values among the historical patients (only they enter the
mixture; leap_frame() in engines/R/40_engine_leap.R). The register, the compare-all plan and the run gate read the
records and leave LEAP out, with the reason, when that fails, instead of failing in R."""
import json

import pandas as pd
import pytest

from dynborrow import EXAMPLES_DIR
from dynborrow.engine.runner import ExecutionRefused, gate_plan
from dynborrow.register import MethodRegister, leap_data_issues
from dynborrow.screening import comparison_plan

DATASETS = EXAMPLES_DIR / "datasets"
NAME = "synthetic_pscl_balanced_v1"


def _copy(tmp_path, edit=None):
    ds = json.loads((DATASETS / f"{NAME}.json").read_text())
    df = pd.read_csv(DATASETS / ds["participant_level"]["path"], dtype={"id": str, "study": str})
    if edit:
        edit(df)
    df.to_csv(tmp_path / ds["participant_level"]["path"], index=False)
    return ds


def test_varied_covariates_only_in_the_current_trial_exclude_binary_leap(tmp_path):
    ok = _copy(tmp_path)
    assert leap_data_issues(ok, tmp_path) == []
    assert {r["method_id"]: r for r in MethodRegister().compatibility(ok, dataset_dir=tmp_path)}["LEAP"]["compatible"]

    def flatten(df):   # x1 and x2 take two values among the historical patients; the current trial keeps its spread
        h = df["source"] == "historical"
        df.loc[h, "x1"] = (df.loc[h, "x1"] > df.loc[h, "x1"].median()).astype(int)
        df.loc[h, "x2"] = 0
    (tmp_path / "bad").mkdir()
    bad = _copy(tmp_path / "bad", flatten)
    msg = "more than two values among the historical patients"
    assert any(msg in m for m in leap_data_issues(bad, tmp_path / "bad"))
    row = {r["method_id"]: r for r in MethodRegister().compatibility(bad, dataset_dir=tmp_path / "bad")}["LEAP"]
    assert not row["compatible"] and any(msg in m for m in row["reasons"])
    assert leap_data_issues(bad, None) == []            # records not found: nothing checked here, the engine refuses
    plan = comparison_plan(bad, MethodRegister(), tmp_path / "bad")
    assert "LEAP" not in {c["method_id"] for c in plan["configurations"]}
    good = comparison_plan(ok, MethodRegister(), tmp_path)
    leap = next(c for c in good["configurations"] if c["method_id"] == "LEAP")
    plan["configurations"].append(dict(leap))
    with pytest.raises(ExecutionRefused, match=msg):
        gate_plan(dict(plan, status="confirmed"), bad, MethodRegister(), dataset_dir=tmp_path / "bad")
