"""Participant records whose ids and study labels look like numbers (studies 01, 02 and 03; ids 001, 002, ... next to 1
and 01, the same number as 001): every reader keeps the id, study, source and arm columns as text, so such an upload
goes through check_dataset, the covariate assessment and the engines (anchors, PSCL, PS-SAM) with exactly the results of
the same table labelled with letters. Readers that guessed column types read the study 02 back as 2, which no longer
matched its study in the dataset, and made the ids 1, 01 and 001 one id."""
import copy
import io
import json

import pandas as pd
import pytest

from dynborrow import EXAMPLES_DIR, ingest
from dynborrow.engine.runner import run_plan
from dynborrow.plans import example_plan
from dynborrow.register import MethodRegister
from dynborrow.schemas import LABEL_COLUMNS, check_dataset, participant_level_issues, read_participant_level
from dynborrow.screening import assess_covariates

DATASETS = EXAMPLES_DIR / "datasets"
METHODS = ("NO_BORROW", "FULL_POOL", "PSCL", "PS_SAM")


def _load(name: str) -> dict:
    return json.loads((DATASETS / f"{name}.json").read_text())


def _labelled(endpoint: str, letters: bool) -> pd.DataFrame:
    """The patient template with the current trial as study 01, its external controls split into studies 02 and 03, and
    ids 001, 002, ... except the second and third patients, 1 and 01. letters: the same table as S01, S02, S03 and P001,
    P1, P01, P004, ..."""
    df = ingest.template_table(endpoint, "patient").astype(str)
    ext = df.index[df["source"] == "historical"]
    df["study"] = "01"
    df.loc[ext[: len(ext) // 2], "study"] = "02"
    df.loc[ext[len(ext) // 2:], "study"] = "03"
    df["id"] = [f"{i + 1:03d}" for i in range(len(df))]
    df.loc[[1, 2], "id"] = ["1", "01"]
    if letters:
        df["study"] = "S" + df["study"]
        df["id"] = "P" + df["id"]
    return df


def _upload(endpoint: str, letters: bool, directory) -> dict:
    """What the Data page does: the table as CSV text, read, converted, written and checked (check_dataset)."""
    table = ingest.read_table(io.StringIO(_labelled(endpoint, letters).to_csv(index=False)))
    path, _ = ingest.write_dataset(ingest.dataset_from_table(table, endpoint=endpoint, name="outcome", dataset_id="labels"), directory)
    return json.loads(path.read_text())


@pytest.mark.parametrize("endpoint", ["binary", "continuous"])
def test_numeric_looking_labels_run_end_to_end_like_letter_labels(endpoint, tmp_path):
    seen = {}
    for letters in (False, True):
        d = tmp_path / ("letters" if letters else "numbers")
        ds = _upload(endpoint, letters, d)
        if not letters:
            assert [h["study_id"] for h in ds["historical"]] == ["02", "03"]
            records = read_participant_level(d / ds["participant_level"]["path"], ds)
            assert list(records["id"][:3]) == ["001", "1", "01"] and sorted(set(records["study"])) == ["01", "02", "03"]
            assert check_dataset(ds, d) is not None and participant_level_issues(ds, d) == []
        plan = example_plan(ds, status="confirmed", dataset_dir=d, include_sensitivity=False)
        plan["configurations"] = [c for c in plan["configurations"] if c["method_id"] in METHODS]
        assert {c["method_id"] for c in plan["configurations"]} == set(METHODS)
        rec = run_plan(plan, ds, MethodRegister(), out_root=d / "runs", dataset_dir=d)
        assert [r["status"] for r in rec.results] == ["ok"] * len(METHODS), [r.get("error") for r in rec.results]
        seen[letters] = {"aggregates": (ds["current"], [{k: v for k, v in h.items() if k != "study_id"} for h in ds["historical"]]),
                         "covariates": assess_covariates(ds, d),
                         "results": {r["config_id"]: (r["estimates"], r["decision_probabilities"], (r.get("borrowing") or {}).get("weight"))
                                     for r in rec.results}}
    assert seen[False]["covariates"]["verdict"] != "no_covariates"
    assert seen[False] == seen[True]


def test_reader_changes_only_the_label_columns_of_the_bundled_examples():
    """Every other column is read as before (pandas' own types), and the examples' labels, already text, read the same."""
    checked = 0
    for path in sorted(DATASETS.glob("*.json")):
        ds = json.loads(path.read_text())
        if not ds.get("participant_level") or ds["endpoint"]["type"] == "survival":
            continue
        cols = ds["participant_level"]["columns"]
        labels = [cols[k] for k in LABEL_COLUMNS if cols.get(k)]
        csv = DATASETS / ds["participant_level"]["path"]
        new, old = read_participant_level(csv, ds), pd.read_csv(csv)
        pd.testing.assert_frame_equal(new.drop(columns=labels), old.drop(columns=labels))
        for c in labels:
            assert list(new[c]) == list(old[c].astype(str)), (path.name, c)
        checked += 1
    assert checked >= 6


def test_a_label_na_stays_text_while_missing_and_non_numeric_covariates_are_still_refused(tmp_path):
    ds = _load("synthetic_pscl_imbalanced_v1")
    df = pd.read_csv(DATASETS / ds["participant_level"]["path"], dtype=str, keep_default_na=False)
    out = tmp_path / ds["participant_level"]["path"]
    named_na = copy.deepcopy(ds)
    named_na["historical"][0]["study_id"] = "NA"                 # a study called NA (pandas would read it as missing)
    df.assign(study=df["study"].where(df["source"] != "historical", "NA")).to_csv(out, index=False)
    assert participant_level_issues(named_na, tmp_path) == []
    for value, message in (("", "covariate 'x2' has 1 missing value(s)"), ("NA", "covariate 'x2' has 1 missing value(s)"),
                           ("high", "covariate 'x2' must be numeric")):
        bad = df.copy()
        bad.loc[4, "x2"] = value
        bad.to_csv(out, index=False)
        assert any(message in e for e in participant_level_issues(ds, tmp_path)), value


def test_an_outcome_listed_as_a_covariate_is_refused():
    """The outcome (or a design column) among the covariates would be regressed on itself; mirrors pl_issues() in R."""
    import json
    from dynborrow import EXAMPLES_DIR
    from dynborrow.schemas import participant_level_issues
    d = EXAMPLES_DIR / "datasets"
    ds = json.loads((d / "synthetic_pscl_imbalanced_v1.json").read_text())
    assert participant_level_issues(ds, d) == []
    ds["participant_level"]["columns"]["covariates"] = ["outcome", "x1"]
    assert any("covariate outcome is also a record column" in e for e in participant_level_issues(ds, d))
    ds["participant_level"]["columns"]["covariates"] = ["x1", "arm"]
    assert any("covariate arm is also a record column" in e for e in participant_level_issues(ds, d))
