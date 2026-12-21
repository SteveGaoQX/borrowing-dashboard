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


def _flat(tmp_path):
    def flatten(df):
        h = df["source"] == "historical"
        df.loc[h, "x1"] = (df.loc[h, "x1"] > df.loc[h, "x1"].median()).astype(int)
        df.loc[h, "x2"] = 0
    return _copy(tmp_path, flatten)


def test_validate_dataset_command_reads_the_records_next_to_the_dataset_file(tmp_path, monkeypatch):
    from typer.testing import CliRunner
    from dynborrow.cli import app
    (tmp_path / "bad").mkdir()
    bad = _flat(tmp_path / "bad")
    (tmp_path / "bad" / "ds.json").write_text(json.dumps(bad))
    monkeypatch.chdir(tmp_path)                          # a relative path, as typed at the prompt
    out = CliRunner().invoke(app, ["validate-dataset", "bad/ds.json"]).output
    line = next(x for x in out.splitlines() if " LEAP " in x)
    assert line.strip().startswith("[no ]") and "more than two values among the historical patients" in line


def test_planning_tools_scan_compatibility_once_per_dataset(tmp_path, monkeypatch):
    from dynborrow.agent.tools import PlanningToolbox
    reg = MethodRegister()
    (tmp_path / "ok").mkdir()
    good = comparison_plan(_copy(tmp_path / "ok"), reg, tmp_path / "ok")   # varied covariates: LEAP included
    bad = _flat(tmp_path)
    calls = []
    real = MethodRegister.compatibility
    monkeypatch.setattr(MethodRegister, "compatibility", lambda self, *a, **k: calls.append(1) or real(self, *a, **k))
    tb = PlanningToolbox(bad, reg, dataset_dir=tmp_path)
    plan = comparison_plan(bad, reg, tmp_path)
    plan["configurations"] += [c for c in good["configurations"] if c["method_id"] == "LEAP"]
    calls.clear()
    tb.list_methods()
    tb.list_methods()["executable_and_compatible"].clear()     # a caller changing its copy does not change the cache
    problems = tb.validate_plan(plan)["problems"]
    assert len(calls) == 1, len(calls)
    assert any("LEAP is not compatible" in p and "more than two values" in p for p in problems)
    assert "LEAP" not in {r["method_id"] for r in tb.list_methods()["executable_and_compatible"]}


def test_a_missing_source_column_leaves_the_catalogue_to_the_dataset_check(tmp_path):
    ds = _copy(tmp_path)
    ds["participant_level"]["columns"]["source"] = "no_such_column"
    assert leap_data_issues(ds, tmp_path) == []
    assert len(MethodRegister().compatibility(ds, dataset_dir=tmp_path)) == len(MethodRegister().methods)
