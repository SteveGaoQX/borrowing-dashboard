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
    df.loc[3, "source"] = "elsewhere"             # spreadsheet row 5 (not a recognised word)
    msg = _problems(df, endpoint="binary")
    assert "row 4, column events: 500 events but only 100 patients" in msg
    assert "row 5, column source: 'elsewhere' is not one of current, historical" in msg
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



# ---- other names, separators and number formats (Steve 2026-12-01: test the usual ways a table is written) ----------
def _text(text: str, **kw):
    """Read CSV text as the dashboard does and convert it; returns (dataset, warnings) or raises TableError."""
    df = ingest.read_table(io.BytesIO(text.encode("utf-8")))
    kw.setdefault("name", "response")
    kw.setdefault("endpoint", "binary")
    conv = ingest.dataset_from_table(df, dataset_id="t", **kw)
    return conv.dataset, conv.warnings


def _msg(text: str, **kw) -> str:
    with pytest.raises(ingest.TableError) as e:
        _text(text, **kw)
    return " | ".join(e.value.problems)


ARM_CSV = "study,source,arm,n,events\nTRIAL,current,treatment,60,23\nTRIAL,current,control,30,10\nH1,historical,control,100,30\nH2,historical,control,80,23\n"
WANT = {"current": {"treatment": {"n": 60, "x": 23}, "control": {"n": 30, "x": 10}},
        "historical": {"H1": {"n": 100, "x": 30}, "H2": {"n": 80, "x": 23}}}


def _counts(ds):
    return {"current": {a: {k: ds["current"][a][k] for k in ("n", "x")} for a in ("treatment", "control")},
            "historical": {h["study_id"]: {"n": h["n"], "x": h["x"]} for h in ds["historical"]}}


@pytest.mark.parametrize("header", ["Study ID,Data Source,Group,Total,Responders", "trial,origin,treatment-arm,n_patients,n_events",
                                    "STUDY,SOURCE,ARM,N,EVENTS", " study , source , arm , sample.size , successes "])
def test_other_column_names_are_read(header):
    ds, notes = _text(header + "\n" + ARM_CSV.split("\n", 1)[1])
    assert _counts(ds) == WANT
    renamed = [n for n in notes if n.startswith("Column ")]
    assert len(renamed) == sum(1 for h in header.split(",") if h.strip().lower() not in ("study", "source", "arm", "n", "events"))
    assert all(" read as " in n for n in renamed) and "read as:" in ds["provenance"]["notes"] if renamed else True


@pytest.mark.parametrize("cur,hist,trt,ctl", [("current", "external", "trt", "ctrl"), ("Trial", "Historical", "Active", "Placebo"),
                                               ("concurrent", "RWD", "experimental", "standard of care"),
                                               ("CURRENT", "ext", "Treated", "SoC"), ("rct", "external control", "drug", "pbo")])
def test_other_label_words_are_read(cur, hist, trt, ctl):
    text = (f"study,source,arm,n,events\nTRIAL,{cur},{trt},60,23\nTRIAL,{cur},{ctl},30,10\n"
            f"H1,{hist},{ctl},100,30\nH2,{hist},{ctl},80,23\n")
    ds, notes = _text(text)
    assert _counts(ds) == WANT
    for word in [w for w in (cur, hist, trt, ctl) if w.lower() not in ("current", "historical", "treatment", "control")]:
        assert any(f"{word!r} read as" in n for n in notes), (word, notes)


def test_label_notes_count_rows_and_template_words_give_no_note():
    ds, notes = _text(ARM_CSV.replace("historical", "external"))
    assert notes == ["In column source, 'external' read as historical (2 rows)."]
    ds, notes = _text(ARM_CSV)
    assert notes == []
    ds, notes = _text(ARM_CSV.replace("historical", "Historical"))     # the template's word in capitals: no note
    assert notes == []


def test_unknown_label_is_still_refused_with_its_row():
    msg = _msg(ARM_CSV.replace("H2,historical", "H2,maybe"))
    assert "row 5, column source: 'maybe' is not one of current, historical" in msg


def test_semicolon_file_with_decimal_commas():
    text = ("study;source;arm;n;mean;sd\nTRIAL;current;treatment;60;-2,5;1,25\nTRIAL;current;control;30;-1;1,5\n"
            "H1;historical;control;100;-0,75;1,4\n")
    ds, notes = _text(text, endpoint="continuous", name="score")
    assert ds["current"]["treatment"]["mean"] == -2.5 and ds["current"]["treatment"]["sd"] == 1.25
    assert ds["historical"][0]["mean"] == -0.75
    assert notes[0].startswith("Columns separated by semicolons")


def test_semicolon_thousands_dot_is_refused_not_guessed():
    text = ARM_CSV.replace(",", ";").replace("H1;historical;control;100;30", "H1;historical;control;1.000;30")
    msg = _msg(text)
    assert "row 4, column n: '1.000' could be a decimal or a number with a thousands dot" in msg


def test_tab_file_and_thousands_commas():
    ds, notes = _text(ARM_CSV.replace(",", "\t"))
    assert _counts(ds) == WANT and notes == ["Columns separated by tabs."]
    ds, notes = _text(ARM_CSV.replace("H1,historical,control,100,30", 'H1,historical,control,"1,200",30'))
    assert ds["historical"][0]["n"] == 1200 and any("thousands separators removed" in n for n in notes)


def test_comma_decimal_in_a_comma_file_is_not_read_as_thousands():
    msg = _msg(ARM_CSV.replace("H1,historical,control,100,30", 'H1,historical,control,"10,5",30'))
    assert "row 4, column n: '10.5' must be a whole number" in msg


def test_two_columns_that_could_be_the_same_are_not_guessed():
    msg = _msg("study,source,arm,total,patients,events\nTRIAL,current,treatment,60,60,23\n")
    assert "'total' and 'patients' could each be the n column" in msg


def test_a_covariate_is_never_renamed():
    df = ingest.template_table("binary", "patient").rename(columns={"x1": "total", "x2": "group_size"})
    ds, notes = _text(df.to_csv(index=False))
    assert ds["participant_level"]["columns"]["covariates"] == ["total", "group_size", "x3", "x4"]
    assert not any("read as" in n for n in notes)


def test_patient_table_with_other_names():
    df = ingest.template_table("binary", "patient").rename(
        columns={"id": "USUBJID", "study": "Trial", "arm": "Group", "outcome": "Response"})
    df["source"] = df["source"].replace({"historical": "external"})
    df["Group"] = df["Group"].replace({"treatment": "Active", "control": "Placebo"})
    ds, notes = _text(df.to_csv(index=False))
    assert _arms(ds) == _arms(_example("synthetic_pscl_balanced_v1"))
    assert {"Column 'usubjid' read as id.", "Column 'response' read as outcome."} <= set(notes)


def test_survival_status_read_as_event_and_censor_column_refused():
    df = ingest.template_table("survival", "patient").rename(columns={"event": "status", "time": "OS time"})
    ds, notes = _text(df.to_csv(index=False), endpoint="survival", name="death", time_unit="months",
                      direction="lower_is_better")
    assert "Column 'status' read as event." in notes and "Column 'os time' read as time." in notes
    cens = ingest.template_table("survival", "patient").rename(columns={"event": "censored"})
    msg = _msg(cens.to_csv(index=False), endpoint="survival", name="death", time_unit="months")
    assert "'censored' looks like a censoring indicator (1 = censored)" in msg and "the other way round" in msg


def test_percent_column_gets_the_right_hint():
    msg = _msg(ARM_CSV.replace(",events", ",percent"))
    assert "'percent' looks like a percentage or a rate" in msg and "rename it to 'events'" not in msg
    msg = _msg(ARM_CSV.replace(",events", ",response rate"))
    assert "'response rate' looks like a percentage or a rate" in msg


def test_wide_table_is_named_as_such():
    msg = _msg("study,source,n_treatment,events_treatment,n_control,events_control\nTRIAL,current,60,23,30,10\n")
    assert "treatment and control arms side by side" in msg
    msg = _msg("trial,trt_n,trt_resp,pbo_n,pbo_resp\nA,60,23,30,10\n")
    assert "side by side" in msg


def test_x_and_events_synonyms_stay_out_of_patient_tables():
    """'responders' is the number of events only in a table with one row per arm; in a patient table it stays a column."""
    df = ingest.template_table("binary", "patient")
    df["responders"] = 1
    ds, notes = _text(df.to_csv(index=False))
    assert "responders" in ds["participant_level"]["columns"]["covariates"]


# ---- files as statisticians export them (GPT review 2026-12-01: cases the tests did not cover) -----------------------
PAT = "id,study,source,arm,outcome,age\n1,T,current,treatment,1,50\n2,T,current,control,0,61\n3,H,historical,control,1,55\n"


@pytest.mark.parametrize("prefix,ending", [("﻿", "\n"), ("﻿", "\r\n"), ("", "\r\n")])
def test_excel_byte_order_mark_and_windows_line_endings(prefix, ending):
    text = prefix + ARM_CSV.replace("\n", ending)
    ds, _ = _text(text)
    assert _counts(ds) == WANT
    df = ingest.read_table(io.StringIO(text))                    # text, not bytes: the same
    assert list(df.columns) == ["study", "source", "arm", "n", "events"]


def test_quoted_fields_with_commas_and_quotes_inside():
    text = ('study,source,arm,n,events\n"Smith, 2019 ""A""",current,treatment,60,23\n"Smith, 2019 ""A""",current,control,30,10\n'
            '"Jones, 2015",historical,control,100,30\n')
    ds, _ = _text(text)
    assert ds["current"]["treatment"]["n"] == 60 and ds["historical"][0]["n"] == 100
    df = ingest.read_table(io.StringIO(text))
    assert df["study"].tolist() == ['Smith, 2019 "A"', 'Smith, 2019 "A"', "Jones, 2015"]
    assert [h["study_id"] for h in ds["historical"]] == ["Jones, 2015"] or ds["historical"][0].get("label") == "Jones, 2015"


def test_trailing_blank_whitespace_and_comma_only_rows_are_ignored_but_a_half_row_is_reported():
    ds, _ = _text(ARM_CSV + "\n   \n,,,,\n ,  , ,,\n")
    assert _counts(ds) == WANT
    msg = _msg(ARM_CSV + "H3,historical,control,,\n")
    assert "row 6, column n: empty" in msg


def test_padded_and_mixed_case_labels_in_one_column():
    text = ('study,source,arm,n,events\nT," Current ",Treatment ,60,23\nT,current,CONTROL,30,10\n'
            'H1,Historical,control,100,30\nH2,HISTORICAL , Control,80,23\n')
    ds, notes = _text(text)
    assert _counts(ds) == WANT and not [n for n in notes if "read as" in n and "'" in n]   # template words: no note


@pytest.mark.parametrize("endpoint,text", [
    ("binary", PAT.replace("treatment,1,", "treatment,Yes,").replace("control,0,", "control,No,")),
    ("survival", "id,study,source,arm,time,event\n1,T,current,treatment,5,yes\n2,T,current,control,6,no\n3,H,historical,control,7,yes\n")])
def test_yes_no_outcomes_are_refused_not_guessed(endpoint, text):
    msg = _msg(text, endpoint=endpoint, time_unit="months")
    assert "'Yes' is not 0 or 1" in msg or "'yes'" in msg


@pytest.mark.parametrize("n,events,ok", [("60", "0", True), ("60", "60", True), ("0", "0", False), ("-5", "0", False),
                                         ("60.5", "3", False), ("60", "61", False), ("60", "-1", False), ("60", "2.5", False)])
def test_count_boundaries(n, events, ok):
    text = ARM_CSV.replace("TRIAL,current,treatment,60,23", f"TRIAL,current,treatment,{n},{events}")
    if ok:
        ds, _ = _text(text)
        assert ds["current"]["treatment"]["x"] == int(events)
    else:
        assert "row 2" in _msg(text)


@pytest.mark.parametrize("extra", ["TRIAL,current,control,30,10", "TRIAL,current,Placebo,30,10", "TRIAL,trial,treatment,60,23"])
def test_duplicate_current_arms_are_refused_not_chosen(extra):
    msg = _msg(ARM_CSV + extra + "\n")
    assert "one row per arm" in msg or "rows" in msg


@pytest.mark.parametrize("missing", ["NA", "N/A", ".", "NaN", "null", "-"])
def test_missing_value_codes_are_reported_in_counts_and_covariates(missing):
    msg = _msg(ARM_CSV.replace("H1,historical,control,100,30", f"H1,historical,control,{missing},30"))
    assert "row 4, column n" in msg
    msg = _msg(PAT.replace("treatment,1,50", f"treatment,1,{missing}"))
    assert "row 2, column age" in msg


@pytest.mark.parametrize("first,start", [("", 0), ("", 1), ("Unnamed: 0", 0), ('""', 1)])
def test_a_nameless_row_number_column_is_left_out_with_a_note(first, start):
    lines = ARM_CSV.strip().split("\n")
    text = "\n".join([f"{first},{lines[0]}"] + [f"{start + i},{ln}" for i, ln in enumerate(lines[1:])]) + "\n"
    ds, notes = _text(text)
    assert _counts(ds) == WANT and any("row numbers" in n for n in notes)
    lines = PAT.strip().split("\n")                                  # a patient table: never a covariate
    text = "\n".join([f"{first},{lines[0]}"] + [f"{start + i},{ln}" for i, ln in enumerate(lines[1:])]) + "\n"
    ds, notes = _text(text)
    assert any("row numbers" in n for n in notes)
    pl = pd.read_csv(io.StringIO(ingest.read_table(io.StringIO(text)).to_csv(index=False)), dtype=str)
    assert list(pl.columns) == ["id", "study", "source", "arm", "outcome", "age"]     # age kept, nothing shifted


@pytest.mark.parametrize("first,values", [("", ("01", "02", "03")), ("unnamed1", ("1", "2", "3")), ("", ("2", "3", "4")),
                                          ("x", ("1", "2", "3"))])
def test_codes_and_named_columns_are_not_taken_for_row_numbers(first, values):
    lines = PAT.strip().split("\n")
    text = "\n".join([f"{first},{lines[0]}"] + [f"{v},{ln}" for v, ln in zip(values, lines[1:])]) + "\n"
    if first:                                            # a named column stays: a covariate of the patient table
        df = ingest.read_table(io.StringIO(text))
        assert first in df.columns and df[first].tolist() == list(values)
    else:
        assert "has no name" in _msg(text)


def test_a_nameless_column_that_is_not_row_numbers_is_refused():
    lines = ARM_CSV.strip().split("\n")
    text = "\n".join([f",{lines[0]}"] + [f"{v},{ln}" for v, ln in zip((5, 3, 9, 1), lines[1:])]) + "\n"
    assert "has no name" in _msg(text)
    text = "\n".join([f"Unnamed: 0,{lines[0]}"] + [f"{v},{ln}" for v, ln in zip((5, 3, 9, 1), lines[1:])]) + "\n"
    assert "has no name" in _msg(text)


CONT = "study\tsource\tarm\tn\tmean\tsd\nT\tcurrent\ttreatment\t20\t{a}\t{b}\nT\tcurrent\tcontrol\t20\t0,100\t0,200\nH\thistorical\tcontrol\t{n}\t0,150\t0,300\n"


def test_tab_file_with_decimal_commas_reads_every_comma_as_a_decimal():
    ds, notes = _text(CONT.format(a="0,125", b="1,250", n="1200"), endpoint="continuous")
    t = ds["current"]["treatment"]
    assert (t["mean"], t["sd"]) == (0.125, 1.25) and any("decimal commas read as decimal points" in n for n in notes)
    assert "row 4, column n: '1,200' could be one (decimal comma) or a thousand" in _msg(
        CONT.format(a="0,125", b="1,250", n="1,200"), endpoint="continuous")


def test_a_comma_file_does_not_settle_an_undecided_measurement():
    text = 'study,source,arm,n,mean,sd\nT,current,treatment,20,"1,250",2\nT,current,control,20,8,2\nH,historical,control,20,7,2\n'
    assert "'1,250' could be 1250 (thousands comma) or 1.250 (decimal comma)" in _msg(text, endpoint="continuous")
    ds, _ = _text(text.replace("T,current,control,20,8,2", "T,current,control,20,8.5,2"), endpoint="continuous")
    assert ds["current"]["treatment"]["mean"] == 1250                     # a decimal point elsewhere settles it


def test_counts_with_a_comma_in_a_file_of_decimal_commas_are_refused():
    text = ("study\tsource\tarm\tn\tmean\tsd\nT\tcurrent\ttreatment\t1,000\t0,125\t2\nT\tcurrent\tcontrol\t2,000\t0,100\t2\n"
            "H\thistorical\tcontrol\t3,000\t0,150\t2\n")
    msg = _msg(text, endpoint="continuous")
    for r, v in ((2, "1,000"), (3, "2,000"), (4, "3,000")):
        assert f"row {r}, column n: '{v}' could be one (decimal comma) or a thousand" in msg


def test_a_covariate_called_n_in_a_patient_table_is_a_measurement():
    text = "id\tstudy\tsource\tarm\toutcome\tn\n1\tT\tcurrent\ttreatment\t1\t1,250\n2\tT\tcurrent\tcontrol\t0\t2\n3\tH\thistorical\tcontrol\t1\t3\n"
    assert "'1,250' could be 1250 (thousands comma) or 1.250 (decimal comma)" in _msg(text)


def test_tab_file_decides_commas_from_its_cells():
    base = "study\tsource\tarm\tn\tmean\tsd\nT\tcurrent\ttreatment\t20\t{a}\t2\nT\tcurrent\tcontrol\t20\t{b}\t2\nH\thistorical\tcontrol\t{n}\t7\t2\n"
    # nothing settles '1,250': refused in a measurement, read as a thousand in a count
    msg = _msg(base.format(a="1,250", b="8", n="30"), endpoint="continuous")
    assert "'1,250' could be 1250 (thousands comma) or 1.250 (decimal comma)" in msg
    ds, _ = _text(base.format(a="12", b="8", n="1,250"), endpoint="continuous")
    assert ds["historical"][0]["n"] == 1250
    # a decimal point elsewhere settles it: commas are thousands
    ds, _ = _text(base.format(a="1,250", b="8.5", n="30"), endpoint="continuous")
    assert ds["current"]["treatment"]["mean"] == 1250
    # a decimal comma and a thousands comma in one file: refused
    msg = _msg(base.format(a="0,5", b="12,345.5", n="30"), endpoint="continuous")
    assert "'0,5' has a decimal comma but the file also uses" in msg


def test_leading_zero_comma_is_never_a_thousands_separator():
    ds, _ = _text('study,source,arm,n,mean,sd\nT,current,treatment,20,"0,125",2\nT,current,control,20,"0,5",2\n'
                  'H,historical,control,20,7,2\n', endpoint="continuous")
    assert ds["current"]["treatment"]["mean"] == 0.125


def test_semicolon_file_counts_and_decimal_points():
    text = ARM_CSV.replace(",", ";").replace("H1;historical;control;100;30", "H1;historical;control;1,000;30")
    assert "row 4, column n: '1,000' could be one (decimal comma) or a thousand" in _msg(text)
    text = "study;source;arm;n;mean;sd\nT;current;treatment;20;0.125;2\nT;current;control;20;0,5;2\nH;historical;control;20;7;2\n"
    ds, _ = _text(text, endpoint="continuous")
    assert ds["current"]["treatment"]["mean"] == 0.125 and ds["current"]["control"]["mean"] == 0.5


@pytest.mark.parametrize("cols", [("status", "censored"), ("event", "censor"), ("dead", "cens")])
def test_an_event_column_and_a_censoring_column_together_are_refused(cols):
    ev, ce = cols
    text = (f"id,study,source,arm,time,{ev},{ce}\n1,T,current,treatment,5,1,1\n2,T,current,control,6,0,0\n"
            "3,H,historical,control,7,1,1\n")
    msg = _msg(text, endpoint="survival", time_unit="months")
    assert f"Columns {ev!r} and {ce!r} both say whether the event happened" in msg


def test_separators_inside_quoted_names_do_not_decide_the_separator():
    text = 'id,study,source,arm,outcome,"score;a;b;c;d;e;f"\n1,T,current,treatment,1,2\n2,T,current,control,0,3\n3,H,historical,control,1,4\n'
    df = ingest.read_table(io.StringIO(text))
    assert list(df.columns)[-1] == "score;a;b;c;d;e;f" and df.attrs["sep"] == ","


def test_a_quoted_header_name_with_a_line_break_and_semicolons():
    text = 'study,"score;x;y\nz",source,arm,n,events\nT,1,current,treatment,60,23\n'
    df = ingest.read_table(io.StringIO(text))
    assert df.attrs["sep"] == "," and list(df.columns)[:3] == ["study", "score;x;y\nz", "source"]


def test_a_quote_inside_an_unquoted_header_name_is_part_of_the_name():
    text = 'id;study;source;arm;outcome;height (in")\n1;T;current;treatment;1;60\n2;T;current;control;0;61\n3;H;historical;control;1;62\n'
    df = ingest.read_table(io.StringIO(text))
    assert df.attrs["sep"] == ";" and len(df.columns) == 6


def test_a_quoted_header_name_after_a_space():
    text = 'id,study,source,arm,outcome, "score;a;b;c;d;e;f"\n1,T,current,treatment,1,2\n2,T,current,control,0,3\n3,H,historical,control,1,4\n'
    df = ingest.read_table(io.StringIO(text))
    assert df.attrs["sep"] == "," and list(df.columns)[-1] == "score;a;b;c;d;e;f"


def test_an_inch_mark_after_a_comma_in_a_semicolon_header():
    text = 'height, ";id;study;source;arm;outcome\n60;1;T;current;treatment;1\n61;2;T;current;control;0\n62;3;H;historical;control;1\n'
    df = ingest.read_table(io.StringIO(text))
    assert df.attrs["sep"] == ";" and len(df.columns) == 6


@pytest.mark.parametrize("sep", [";", "\t"])
def test_old_mac_line_endings_in_semicolon_and_tab_files(sep):
    text = ARM_CSV.replace(",", sep).replace("\n", "\r")
    ds, _ = _text(text)
    assert _counts(ds) == WANT


def test_rows_that_leave_off_a_trailing_nameless_column_still_fit():
    text = "id,study,source,arm,outcome,age;years,\n1,T;A,current,treatment,1,50\n2,T;A,current,control,0,61\n3,H,historical,control,1,55\n"
    df = ingest.read_table(io.StringIO(text))
    assert df.attrs["sep"] == "," and "age;years" in df.columns
