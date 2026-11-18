"""Upload template: the bundled examples survive the round trip table -> dataset, and bad tables are refused with the
row and column of every problem. No R and no model: these are pure checks and conversions."""
import io
import json
from itertools import pairwise

import pandas as pd
import pytest

from dynborrow import EXAMPLES_DIR, ingest
from dynborrow.schemas import check_dataset, read_participant_level


def _example(name):
    return json.loads((EXAMPLES_DIR / "datasets" / f"{name}.json").read_text())


def _csv(df: pd.DataFrame) -> pd.DataFrame:
    """What the dashboard does with an upload: write it as CSV text and read it back."""
    return ingest.read_table(io.StringIO(df.to_csv(index=False)))


def _convert(df, tmp_path, **kw):
    kw.setdefault("name", "response")
    conv = ingest.dataset_from_table(df, dataset_id="upload", **kw)
    path, warnings = ingest.write_dataset(conv, tmp_path)
    ds = json.loads(path.read_text())
    assert check_dataset(ds, tmp_path) is not None
    return ds, warnings


def _arms(ds):
    strip = lambda a: {k: a[k] for k in ("n", "x", "mean", "sd", "events", "max_followup", "interval_events", "interval_exposure") if k in a}
    return {"current": {a: strip(ds["current"][a]) for a in ("treatment", "control")},
            "historical": {h["study_id"]: strip(h) for h in ds["historical"]}}


def test_binary_summary_round_trip(tmp_path):
    ds, _ = _convert(_csv(ingest.template_table("binary", "arm")), tmp_path, endpoint="binary")
    assert _arms(ds) == _arms(_example("synthetic_concordant_v1"))
    assert ds["participant_level"] is None and ds["provenance"]["source"] == "user_upload"


def test_continuous_summary_round_trip(tmp_path):
    ds, _ = _convert(_csv(ingest.template_table("continuous", "arm")), tmp_path, endpoint="continuous",
                     name="CDAI change", direction="lower_is_better")
    assert _arms(ds) == _arms(_example("rbest_crohn"))
    assert ds["endpoint"]["direction"] == "lower_is_better"


def test_binary_patients_round_trip(tmp_path):
    ds, _ = _convert(_csv(ingest.template_table("binary", "patient")), tmp_path, endpoint="binary")
    assert _arms(ds) == _arms(_example("synthetic_pscl_balanced_v1"))
    assert ds["participant_level"]["columns"]["covariates"] == ["x1", "x2", "x3", "x4"]


def test_continuous_patients_round_trip(tmp_path):
    ds, _ = _convert(_csv(ingest.template_table("continuous", "patient")), tmp_path, endpoint="continuous", name="outcome")
    want = _arms(_example("synthetic_pscl_continuous_imbalanced_v1"))
    got = _arms(ds)
    for part in ("current", "historical"):
        for k, arm in want[part].items():
            assert got[part][k]["n"] == arm["n"]
            assert got[part][k]["mean"] == pytest.approx(arm["mean"], rel=1e-9)
            assert got[part][k]["sd"] == pytest.approx(arm["sd"], rel=1e-9)


def test_survival_patients_round_trip(tmp_path):
    example = _example("synthetic_survival_v1")
    ds, _ = _convert(_csv(ingest.template_table("survival", "patient")), tmp_path, endpoint="survival",
                     name="overall survival", time_unit="months", time_breaks=example["endpoint"]["time_breaks"])
    got, want = _arms(ds), _arms(example)
    assert got["current"].keys() == want["current"].keys()
    for a in ("treatment", "control"):
        assert got["current"][a]["interval_events"] == want["current"][a]["interval_events"]
        assert got["current"][a]["interval_exposure"] == pytest.approx(want["current"][a]["interval_exposure"], abs=1e-3)
    # the records file holds the participant-level historical study H1; H2 and H3 exist only as interval summaries
    assert list(got["historical"]) == ["H1"]
    assert got["historical"]["H1"]["interval_events"] == want["historical"]["H1"]["interval_events"]


def test_survival_cut_points_from_the_data_when_none_are_given(tmp_path):
    ds, warnings = _convert(_csv(ingest.template_table("survival", "patient")), tmp_path, endpoint="survival",
                            name="overall survival", time_unit="months")
    b = ds["endpoint"]["time_breaks"]
    assert b[0] == 0 and all(y > x for x, y in pairwise(b)) and len(b) >= 3
    assert any("chosen from the data" in w for w in warnings)


def test_headers_ignore_case_spaces_and_order(tmp_path):
    df = ingest.template_table("binary", "arm")
    df = df[["n", "events", "arm", "source", "study"]].rename(columns={"n": " N ", "study": "Study"})
    ds, _ = _convert(_csv(df), tmp_path, endpoint="binary")
    assert ds["current"]["control"] == _example("synthetic_concordant_v1")["current"]["control"]


def test_patients_without_covariates_are_kept_as_counts(tmp_path):
    df = ingest.template_table("binary", "patient")[["id", "study", "source", "arm", "outcome"]]
    ds, warnings = _convert(_csv(df), tmp_path, endpoint="binary")
    assert ds["participant_level"] is None
    assert any("No covariate columns" in w for w in warnings)


def _problems(df, **kw):
    kw.setdefault("name", "response")
    with pytest.raises(ingest.TableError) as err:
        ingest.dataset_from_table(_csv(df), **kw)
    return " | ".join(err.value.problems)


def test_problems_carry_row_and_column():
    df = ingest.template_table("binary", "arm")
    df.loc[2, "events"] = 500                     # spreadsheet row 4
    df.loc[3, "source"] = "external"              # spreadsheet row 5
    msg = _problems(df, endpoint="binary")
    assert "row 4, column events: 500 events but only 100 patients" in msg
    assert "row 5, column source: 'external' is not one of current, historical" in msg
    assert msg.index("row 4,") < msg.index("row 5,")                   # listed in spreadsheet order


def test_structure_problems():
    df = ingest.template_table("binary", "arm")
    two_current = df.copy(); two_current.loc[1, "study"] = "OTHER"
    assert "more than one study" in _problems(two_current, endpoint="binary")
    hist_treat = df.copy(); hist_treat.loc[2, "arm"] = "treatment"
    assert "historical rows must be control arms" in _problems(hist_treat, endpoint="binary")
    no_hist = df[df["source"] == "current"]
    assert "at least one historical control study" in _problems(no_hist, endpoint="binary")
    dup_hist = pd.concat([df, df.iloc[[2]]], ignore_index=True)
    assert "more than one row" in _problems(dup_hist, endpoint="binary")


def test_columns_are_named_not_guessed():
    df = ingest.template_table("binary", "arm").rename(columns={"events": "event"})
    msg = _problems(df, endpoint="binary")
    assert "Missing column(s)" in msg and "'event' looks like 'events'" in msg
    assert "either an id column" in _problems(pd.DataFrame({"study": ["A"], "source": ["current"]}), endpoint="binary")


def test_endpoint_and_values_must_agree():
    cont = ingest.template_table("continuous", "patient")
    assert "values other than 0 and 1" in _problems(cont, endpoint="binary")
    surv = ingest.template_table("survival", "patient")
    surv.loc[0, "time"] = "-1"
    surv.loc[1, "event"] = "2"
    msg = _problems(surv, endpoint="survival", time_unit="months")
    assert "row 2, column time" in msg and "row 3, column event" in msg
    assert "one row per patient" in _problems(ingest.template_table("binary", "arm"), endpoint="survival", time_unit="months")
    sd0 = ingest.template_table("continuous", "arm"); sd0.loc[0, "sd"] = 0
    msg = _problems(sd0, endpoint="continuous")
    assert "row 2, column sd:" in msg and "must be greater than 0" in msg


def test_duplicate_ids_and_settings():
    df = ingest.template_table("binary", "patient")
    df.loc[1, "id"] = df.loc[0, "id"]
    assert "appears more than once" in _problems(df, endpoint="binary")
    assert "Enter the outcome's name" in _problems(ingest.template_table("binary", "arm"), endpoint="binary", name=" ")
    assert "time unit" in _problems(ingest.template_table("survival", "patient"), endpoint="survival")


def test_long_columns_of_bad_values_are_summarised():
    df = ingest.template_table("binary", "patient")
    df["outcome"] = "yes"
    msg = _problems(df, endpoint="binary")
    assert msg.count("column outcome:") == ingest.PER_COLUMN + 1      # five rows, then one summary line
    assert "more row(s) with the same kind of problem" in msg


def test_repeated_header_names_are_refused_before_pandas_renames_them():
    df = ingest.template_table("binary", "patient")
    text = df.to_csv(index=False).replace("x4", "x3", 1)          # header: ...,x3,x3,outcome
    with pytest.raises(ingest.TableError) as err:
        ingest.read_table(io.StringIO(text))
    assert "appear more than once in the header row: x3" in err.value.problems[0]


def test_infinite_values_are_reported_not_raised():
    df = ingest.template_table("binary", "arm").astype(str)
    df.loc[0, "events"] = "inf"
    df.loc[1, "n"] = "-inf"
    msg = _problems(df, endpoint="binary")
    assert "row 2, column events: 'inf' is not" in msg and "row 3, column n: '-inf' is not" in msg


def test_empty_trailing_columns_are_dropped_and_unnamed_values_refused(tmp_path):
    text = ingest.template_table("binary", "arm").to_csv(index=False)
    trailing = "\n".join(line + ",," for line in text.strip().split("\n")) + "\n"
    ds, _ = _convert(ingest.read_table(io.StringIO(trailing)), tmp_path, endpoint="binary")
    assert ds["current"]["control"]["n"] == 30
    lines = text.strip().split("\n")
    stray = "\n".join([lines[0] + ","] + [lines[1] + ",oops"] + [x + "," for x in lines[2:]]) + "\n"
    with pytest.raises(ingest.TableError) as err:
        ingest.read_table(io.StringIO(stray))
    assert "has no name in the header row" in err.value.problems[0]


def test_repeated_names_are_found_with_spaces_and_quotes():
    text = 'study, source, arm, n, events, "events"\nTRIAL,current,treatment,60,23,23\n'
    with pytest.raises(ingest.TableError) as err:
        ingest.read_table(io.StringIO(text))
    assert "appear more than once in the header row: events" in err.value.problems[0]


def test_blank_first_lines_and_cr_line_endings_read_as_pandas_reads_them(tmp_path):
    text = ingest.template_table("binary", "arm").to_csv(index=False)
    for variant in ("   \n" + text, "\n" + text, text.replace("\n", "\r"), text.replace("\n", "\r\n")):
        ds, _ = _convert(ingest.read_table(io.StringIO(variant)), tmp_path, endpoint="binary")
        assert ds["current"]["control"]["n"] == 30
    with pytest.raises(ingest.TableError) as err:          # a blank first line does not hide a repeated name
        ingest.read_table(io.StringIO("\nstudy,study\nA,current\n"))
    assert "appear more than once" in err.value.problems[0]


def test_more_values_than_column_names_are_refused_not_shifted():
    text = ingest.template_table("binary", "arm").to_csv(index=False)
    lines = text.strip().split("\n")
    shifted = "\n".join([lines[0]] + [x + ",x" for x in lines[1:]]) + "\n"     # every data row one value longer
    with pytest.raises(ingest.TableError) as err:
        ingest.read_table(io.StringIO(shifted))
    assert "Line 2 of the file has 6 values but the header row names only 5 columns" in err.value.problems[0]
    short = text.replace("TRIAL,current,control,30,10", "TRIAL,current,control,30")          # a missing last value
    with pytest.raises(ingest.TableError) as err:
        ingest.dataset_from_table(ingest.read_table(io.StringIO(short)), endpoint="binary", name="response")
    assert any("row 3, column events" in x for x in err.value.problems)


def test_rows_keep_their_spreadsheet_numbers_across_blank_lines():
    text = ingest.template_table("binary", "arm").to_csv(index=False)       # header row 1, data rows 2 to 6
    lines = text.strip().split("\n")
    gapped = "\n".join(["", lines[0], lines[1], lines[2], "", " ", lines[3], lines[4].replace(",23", ",500"), lines[5]]) + "\n"
    df = ingest.read_table(io.StringIO(gapped))       # header row 2; H1 on row 7, H2 (500 events) on row 8
    assert df.attrs["rows"] == [3, 4, 7, 8, 9]
    with pytest.raises(ingest.TableError) as err:
        ingest.dataset_from_table(df, endpoint="binary", name="response")
    assert "row 8, column events: 500 events but only 80 patients" in err.value.problems[0]
    with pytest.raises(ingest.TableError) as err:
        ingest.read_table(io.StringIO("\n" + lines[0] + ",\n" + lines[1] + ",oops\n"))
    assert "has no name in the header row (row 2)" in err.value.problems[0]


def test_labels_that_look_like_numbers_are_kept_as_written(tmp_path):
    """Study labels 01 / 02 and ids 001, 1 and 01 (three patients with the same number): every reader of the records file
    keeps the id, study, source and arm columns as text (schemas.read_participant_level, engines/R/03_participant_level.R),
    so they pass the full dataset check as written, on every endpoint. tests/test_participant_labels.py runs them
    through the engines."""
    breaks = _example("synthetic_survival_v1")["endpoint"]["time_breaks"]
    for endpoint, kw in (("binary", {}), ("continuous", {}), ("survival", {"time_unit": "months", "time_breaks": breaks})):
        df = ingest.template_table(endpoint, "patient").astype(str)
        df["study"] = df["source"].map({"current": "01", "historical": "02"})
        df["id"] = [f"{i + 1:03d}" for i in range(len(df))]
        df.loc[[1, 2], "id"] = ["1", "01"]
        ds, _ = _convert(_csv(df), tmp_path / endpoint, endpoint=endpoint, **kw)
        assert [h["study_id"] for h in ds["historical"]] == ["02"]
        records = read_participant_level(tmp_path / endpoint / ds["participant_level"]["path"], ds)
        assert list(records["id"][:3]) == ["001", "1", "01"] and set(records["study"]) == {"01", "02"}
