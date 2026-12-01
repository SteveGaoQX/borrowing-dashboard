"""The assistant's tidy plans: every step applied and checked by the program, the plan refused when it does not fit, a
percentage turned into a count only within its own rounding, one repair round, and the template reader's checks after.
No model is called: a fake adapter returns the plans."""
import io

import pandas as pd
import pytest
from jsonschema import Draft202012Validator

from dynborrow import ingest, tidy


def _read(text: str) -> pd.DataFrame:
    return ingest.read_table(io.StringIO(text))


def step(op, **kw):
    s = {"op": op, "column": "", "to": "", "value": "", "columns": [], "values": [], "mapping": [], "n_column": "",
         "scale": 0, "arms": []}
    s.update(kw)
    return s


def arm(name, n="", events="", mean="", sd=""):
    return {"arm": name, "n": n, "events": events, "mean": mean, "sd": sd}


def _load(table, endpoint="binary", **kw):
    return ingest.dataset_from_table(tidy.reread(table), endpoint=endpoint, name="x", dataset_id="t", **kw)


WIDE = ("Trial,Type,N (active),Responders (active),N (placebo),Responders (placebo)\n"
        "ABC-301,This trial,60,23,30,10\nHist A,External,,,100,30\nHist B,External,,,80,23\n")
WIDE_PLAN = [step("rename", column="trial", to="study"), step("rename", column="type", to="source"),
             step("map_values", column="source", mapping=[{"from": "This trial", "to": "current"},
                                                          {"from": "external", "to": "historical"}]),
             step("wide_to_long", columns=["study", "source"],
                  arms=[arm("treatment", "n (active)", "responders (active)"), arm("control", "n (placebo)", "responders (placebo)")])]


def test_schema_is_strict_and_valid():
    Draft202012Validator.check_schema(tidy.TIDY_SCHEMA)
    for obj in (tidy.TIDY_SCHEMA, tidy.TIDY_SCHEMA["properties"]["steps"]["items"]):
        assert obj["additionalProperties"] is False and set(obj["required"]) == set(obj["properties"])


def test_wide_table_becomes_one_row_per_arm_and_loads():
    df = _read(WIDE)
    out, changes = tidy.apply_plan(df, WIDE_PLAN)
    assert list(out["arm"]) == ["treatment", "control", "control", "control"]
    conv = _load(out)
    assert conv.dataset["current"] == {"treatment": {"n": 60, "x": 23}, "control": {"n": 30, "x": 10}}
    assert [h["n"] for h in conv.dataset["historical"]] == [100, 80]
    assert len(changes) == 4 and "3 rows → 4" in changes[-1]
    assert list(df.columns)[0] == "trial"           # the input table is not changed


def test_wide_continuous_with_mean_and_sd():
    text = "study,source,n_t,mean_t,sd_t,n_c,mean_c,sd_c\nT,current,50,-2.1,1.2,50,-1.0,1.1\nH,historical,,,,80,-0.9,1.3\n"
    out, _ = tidy.apply_plan(_read(text), [step("wide_to_long", columns=["study", "source"],
                                                arms=[arm("treatment", "n_t", mean="mean_t", sd="sd_t"),
                                                      arm("control", "n_c", mean="mean_c", sd="sd_c")])])
    conv = _load(out, endpoint="continuous")
    assert conv.dataset["current"]["treatment"]["mean"] == -2.1 and conv.dataset["historical"][0]["sd"] == 1.3


@pytest.mark.parametrize("bad, msg", [
    (step("wide_to_long", columns=["study"], arms=[arm("treatment", "n_t"), arm("treatment", "n_c")]), "at most once"),
    (step("wide_to_long", columns=["study"], arms=[arm("treatment", "", "e_t")]), "no n column"),
    (step("wide_to_long", columns=["study"], arms=[arm("treatment", "nope")]), "no column 'nope'"),
    (step("wide_to_long", columns=["study", "n_t"], arms=[arm("treatment", "n_t")]), "both copied"),
])
def test_wide_to_long_refuses_plans_that_do_not_fit(bad, msg):
    df = _read("study,n_t,e_t,n_c,e_c\nT,10,2,10,3\n")
    with pytest.raises(tidy.TidyError, match=msg):
        tidy.apply_plan(df, [bad])


@pytest.mark.parametrize("pct, n, want", [("38.3", "60", "23"), ("33.3", "30", "10"), ("30.0", "100", "30"),
                                          ("28.8", "80", "23"), ("38.33%", "60", "23"), ("0", "50", "0")])
def test_percentage_to_count_within_its_rounding(pct, n, want):
    df = _read(f"study,n,pct\nT,{n},{pct}\n")
    out, changes = tidy.apply_plan(df, [step("share_to_count", column="pct", n_column="n", to="events", scale=100)])
    assert out["events"][0] == want and "within the percentage's rounding" in changes[0]


@pytest.mark.parametrize("pct, n, msg", [("40.5", "60", "not a whole number"),    # 24.3 patients; 38 of 60 is fine (38.3% rounds to 38)
                                         ("33", "300", "could be 98 to 100"),    # 99 ± 1.5: three counts possible
                                         ("120", "50", "not a share"), ("abc", "50", "not a number"),
                                         ("40", "12.5", "not a whole number of patients")])
def test_percentage_that_gives_no_single_count_is_refused(pct, n, msg):
    df = _read(f"study,n,pct\nT,{n},{pct}\n")
    with pytest.raises(tidy.TidyError, match=msg):
        tidy.apply_plan(df, [step("share_to_count", column="pct", n_column="n", to="events", scale=100)])


def test_proportion_scale_one_and_bad_scale():
    df = _read("study,n,p\nT,60,0.383\n")
    out, _ = tidy.apply_plan(df, [step("share_to_count", column="p", n_column="n", to="events", scale=1)])
    assert out["events"][0] == "23"
    with pytest.raises(tidy.TidyError, match="scale must be 100"):
        tidy.apply_plan(df, [step("share_to_count", column="p", n_column="n", to="events", scale=10)])
    with pytest.raises(tidy.TidyError, match="not a usable column name"):
        tidy.apply_plan(df, [step("share_to_count", column="p", n_column="n", to="", scale=1)])


def test_censoring_flag_flipped_and_renamed_then_loads():
    df = ingest.template_table("survival", "patient")
    df["event"] = df["event"].map({"1": "0", "0": "1"})
    df = _read(df.rename(columns={"event": "censored"}).to_csv(index=False))
    out, changes = tidy.apply_plan(df, [step("flip_01", column="censored"), step("rename", column="censored", to="event")])
    conv = _load(out, endpoint="survival", time_unit="months")
    want = ingest.dataset_from_table(_read(ingest.template_table("survival", "patient").to_csv(index=False)),
                                     endpoint="survival", name="x", dataset_id="t", time_unit="months")
    assert conv.dataset["current"] == want.dataset["current"]
    with pytest.raises(tidy.TidyError, match="values other than 0 and 1"):
        tidy.apply_plan(_read("id,status\n1,2\n2,1\n"), [step("flip_01", column="status")])


def test_simple_steps_and_their_failures():
    df = _read("Study,Kind,n,events\nT,a,1,0\nTotal,a,2,1\n")
    out, ch = tidy.apply_plan(df, [step("drop_rows", column="study", values=["TOTAL"]),
                                   step("add_column", to="extra", value="x"), step("drop_columns", columns=["kind"])])
    assert list(out.columns) == ["study", "n", "events", "extra"] and len(out) == 1
    for bad, msg in [(step("rename", column="study", to="n"), "already there"),
                     (step("rename", column="study", to="Bad Name!"), "not a usable column name"),
                     (step("map_values", column="kind", mapping=[{"from": "zzz", "to": "y"}]), "none of"),
                     (step("map_values", column="kind", mapping=[{"from": "a", "to": "x"}, {"from": "A", "to": "y"}]), "two different"),
                     (step("map_values", column="kind", mapping=[{"from": "a", "to": ""}]), "become empty"),
                     (step("drop_rows", column="study", values=[]), "no values"),
                     (step("drop_rows", column="kind", values=["a"]), "every row"),
                     (step("drop_columns", columns=[]), "no columns"),
                     (step("add_column", to="new", value=""), "no value"),
                     (step("unknown"), "not an allowed step")]:
        with pytest.raises(tidy.TidyError, match=msg):
            tidy.apply_plan(df, [bad])


def test_plan_limits():
    df = _read("a,b\n1,2\n")
    with pytest.raises(tidy.TidyError, match="no steps"):
        tidy.apply_plan(df, [])
    with pytest.raises(tidy.TidyError, match="at most"):
        tidy.apply_plan(df, [step("add_column", to=f"c{i}", value="1") for i in range(tidy.MAX_STEPS + 1)])
    with pytest.raises(tidy.TidyError, match="Step 2"):          # a failing step names its number; nothing half applied
        tidy.apply_plan(df, [step("add_column", to="c", value="1"), step("rename", column="zz", to="y")])


def test_context_sends_only_names_first_rows_and_words():
    rows = "\n".join(f"{i},S{i % 3},{i * 1.5}" for i in range(40))
    df = _read("id,site,score\n" + rows + "\n")
    ctx = tidy.tidy_context(df, endpoint="continuous", problems=["p"] * 50)
    assert len(ctx["first_rows"]) == tidy.SAMPLE_ROWS and ctx["rows_in_the_table"] == 40
    assert set(ctx["distinct_words_of_text_columns"]) == {"site"}        # numeric columns: no values listed
    assert len(ctx["problems_found_by_the_reader"]) == 30


def test_check_reply_shapes():
    assert tidy.check_reply(None)["can_tidy"] is False
    assert tidy.check_reply({"can_tidy": True, "steps": []})["can_tidy"] is False          # no steps: nothing to do
    r = tidy.check_reply({"can_tidy": True, "explanation": "x " * 500, "question": "", "steps": [{}] * 30})
    assert len(r["explanation"]) <= 600 and len(r["steps"]) == tidy.MAX_STEPS


class FakeAdapter:
    def __init__(self, *replies):
        self.replies, self.contexts = list(replies), []

    def generate(self, instructions, context, schema):
        self.contexts.append(context)
        data = self.replies.pop(0)
        if isinstance(data, Exception):
            return type("R", (), {"status": "error", "error_code": "x", "error": str(data), "data": None})()
        Draft202012Validator(schema).validate(data)
        return type("R", (), {"status": "ok", "data": data})()


def reply(steps, can=True, q=""):
    return {"can_tidy": can, "explanation": "e", "question": q, "steps": steps}


def _check(t):
    ingest.dataset_from_table(t, endpoint="binary", name="x", dataset_id="t")


def test_propose_applies_and_checks():
    res = tidy.propose(FakeAdapter(reply(WIDE_PLAN)), _read(WIDE), endpoint="binary", problems=["p"], check=_check)
    assert res["status"] == "ok" and res["problems"] == [] and res["attempts"] == 1 and len(res["changes"]) == 4


def test_propose_repairs_once_with_the_error():
    bad = [step("drop_rows", column="trial", values=[])]
    fake = FakeAdapter(reply(bad), reply(WIDE_PLAN))
    res = tidy.propose(fake, _read(WIDE), endpoint="binary", problems=["p"], check=_check)
    assert res["status"] == "ok" and res["attempts"] == 2
    assert "no values" in fake.contexts[1]["previous_attempt"]["error"]
    res = tidy.propose(FakeAdapter(reply(bad), reply(bad)), _read(WIDE), endpoint="binary", problems=["p"], check=_check)
    assert res["status"] == "failed" and "no values" in res["error"] and res["table"] is None


def test_propose_question_error_and_remaining_problems():
    res = tidy.propose(FakeAdapter(reply([], can=False, q="Which study is the current trial?")), _read(WIDE),
                       endpoint="binary", problems=["p"])
    assert res["status"] == "question" and "current trial" in res["question"]
    res = tidy.propose(FakeAdapter(RuntimeError("login expired")), _read(WIDE), endpoint="binary", problems=["p"])
    assert res["status"] == "error" and "login expired" in res["error"]
    half = WIDE_PLAN[:2] + [WIDE_PLAN[3]]                        # source labels left as 'This trial' / 'External'
    res = tidy.propose(FakeAdapter(reply(half)), _read(WIDE), endpoint="binary", problems=["p"], check=_check)
    assert res["status"] == "ok" and any("'this trial' is not one of current, historical" in p.lower() for p in res["problems"])


def test_tidied_table_keeps_every_reader_check():
    """A plan cannot slip a wrong table past the reader: a historical treatment arm is still refused."""
    plan = WIDE_PLAN[:3] + [step("wide_to_long", columns=["study", "source"],
                                 arms=[arm("treatment", "n (placebo)", "responders (placebo)"),
                                       arm("control", "n (active)", "responders (active)")])]
    res = tidy.propose(FakeAdapter(reply(plan)), _read(WIDE), endpoint="binary", problems=["p"], check=_check)
    assert any("historical rows must be control arms" in p for p in res["problems"])


# ---- GPT and Codex reviews 2026-12-01 -----------------------------------------------------------------------------------
def test_a_semicolon_file_keeps_its_decimal_commas_through_tidying():
    text = ("study;source;arm;n;mean;sd;comment\nT;current;treatment;20;0,125;1,250;ok\nT;current;control;20;0,100;0,200;ok\n"
            "H;historical;control;20;0,150;0,300;ok\n")
    table, _ = tidy.apply_plan(_read(text), [step("drop_columns", columns=["comment"])])
    assert tidy.to_csv_text(table).splitlines()[0] == "study;source;arm;n;mean;sd"
    t = _load(table, endpoint="continuous").dataset["current"]["treatment"]
    assert (t["mean"], t["sd"]) == (0.125, 1.25)


def test_a_tab_file_stays_a_tab_file_so_an_undecided_comma_stays_refused():
    text = "study\tsource\tarm\tn\tmean\tsd\tx\nT\tcurrent\ttreatment\t20\t1,250\t2\t\nT\tcurrent\tcontrol\t20\t8\t2\t\nH\thistorical\tcontrol\t20\t7\t2\t\n"
    df = _read(text)
    table, _ = tidy.apply_plan(df, [step("rename", column="x", to="note"), step("drop_columns", columns=["note"])])
    with pytest.raises(ingest.TableError, match="could be 1250"):
        _load(table, endpoint="continuous")


def test_percent_signs_need_scale_100():
    df = _read("study,source,arm,n,pct\nT,current,treatment,100,1.000%\nT,current,control,100,0.000%\nH,historical,control,100,1.000%\n")
    with pytest.raises(tidy.TidyError, match="scale must be 100"):
        tidy.apply_plan(df, [step("share_to_count", column="pct", n_column="n", to="events", scale=1)])
    table, _ = tidy.apply_plan(df, [step("share_to_count", column="pct", n_column="n", to="events", scale=100)])
    assert table["events"].tolist() == ["1", "0", "1"]


@pytest.mark.parametrize("pct,n,want", [("50", "100", "50"), ("30%", "100", "30"), ("0", "100", "0"), ("100", "100", "100"),
                                        ("1.0e1", "100", "10"), ("33.3", "30", "10"), ("50", "2", "1")])
def test_whole_percentages_with_one_possible_count(pct, n, want):
    df = _read(f"study,n,pct\nT,{n},{pct}\n")
    table, _ = tidy.apply_plan(df, [step("share_to_count", column="pct", n_column="n", to="events", scale=100)])
    assert table["events"].tolist() == [want]


def test_a_count_on_the_rounding_edge_with_two_possibilities_is_refused():
    df = _read("study,n,pct\nT,300,33.5\n")          # 100.5 ± 0.15: no whole count
    with pytest.raises(tidy.TidyError, match="not a whole number"):
        tidy.apply_plan(df, [step("share_to_count", column="pct", n_column="n", to="events", scale=100)])
    df = _read("study,n,pct\nT,99,50\n")              # 49.5 ± 0.495: 49 or 50? neither is within; 49.005..49.995 → none
    with pytest.raises(tidy.TidyError):
        tidy.apply_plan(df, [step("share_to_count", column="pct", n_column="n", to="events", scale=100)])
    df = _read("study,n,pct\nT,200,25\n")             # 50 ± 1: 49, 50, 51
    with pytest.raises(tidy.TidyError, match="could be 49 to 51"):
        tidy.apply_plan(df, [step("share_to_count", column="pct", n_column="n", to="events", scale=100)])


def test_wide_to_long_lists_where_every_value_comes_from():
    df = _read("study,source,n_t,mean_t,sd_t,n_c,mean_c,sd_c\nT,current,20,10,2,20,8,1\nH,historical,,,,20,7,1\n")
    swapped = step("wide_to_long", columns=["study", "source"],
                   arms=[arm("treatment", "n_t", mean="sd_t", sd="mean_t"), arm("control", "n_c", mean="mean_c", sd="sd_c")])
    _, changes = tidy.apply_plan(df, [swapped])
    assert "treatment: n from 'n_t', mean from 'sd_t', sd from 'mean_t'" in changes[0]
    assert "control: n from 'n_c', mean from 'mean_c', sd from 'sd_c'" in changes[0]
    assert "Copied to every row: 'study', 'source'" in changes[0]


def test_propose_reports_how_the_tidied_table_will_be_read():
    text = "Study,Source,Arm,Total,Events,junk\nT,current,treatment,60,23,x\nT,current,control,30,10,x\nH,historical,control,100,30,x\n"
    check = lambda t: ingest.dataset_from_table(t, endpoint="binary", name="x", dataset_id="t")
    res = tidy.propose(FakeAdapter(reply([step("drop_columns", columns=["junk"])])), _read(text), endpoint="binary",
                       problems=["p"], check=check)
    assert res["status"] == "ok" and any("'total' read as n" in r for r in res["reading"])


def test_an_approved_survival_flip_keeps_the_event_direction():
    df = _read("id,study,source,arm,time,censored\n1,T,current,treatment,5,1\n2,T,current,control,6,0\n3,H,historical,control,7,0\n")
    table, _ = tidy.apply_plan(df, [step("flip_01", column="censored"), step("rename", column="censored", to="event")])
    ds = _load(table, endpoint="survival", time_unit="months").dataset
    assert ds["current"]["treatment"]["events"] == 0 and ds["current"]["control"]["events"] == 1


def test_yes_no_mapped_by_an_approved_step_is_listed():
    df = _read("id,study,source,arm,outcome\n1,T,current,treatment,Yes\n2,T,current,control,No\n3,H,historical,control,yes\n")
    table, changes = tidy.apply_plan(df, [step("map_values", column="outcome",
                                               mapping=[{"from": "yes", "to": "1"}, {"from": "no", "to": "0"}])])
    assert "'yes' → 1, 'no' → 0 (3 cells)" in changes[0]
    assert _load(table).dataset["current"]["treatment"]["x"] == 1


def test_a_share_in_scientific_notation_keeps_its_written_precision():
    df = _read("study,n,pct\nT,100,1e1\n")              # one significant digit: 5% to 15%
    with pytest.raises(tidy.TidyError, match="could be 5 to 15"):
        tidy.apply_plan(df, [step("share_to_count", column="pct", n_column="n", to="events", scale=100)])


@pytest.mark.parametrize("sep", [";", "\t"])
def test_wide_to_long_round_trip_keeps_the_separator(sep):
    text = ("study,source,n_t,mean_t,sd_t,n_c,mean_c,sd_c\nT,current,20,{a},2,20,8,1\nH,historical,,,,20,7,1\n"
            .replace(",", sep).format(a="0,5" if sep == ";" else "10.5"))
    plan = [step("wide_to_long", columns=["study", "source"],
                 arms=[arm("treatment", "n_t", mean="mean_t", sd="sd_t"), arm("control", "n_c", mean="mean_c", sd="sd_c")])]
    table, _ = tidy.apply_plan(_read(text), plan)
    assert sep in tidy.to_csv_text(table).splitlines()[0]
    t = _load(table, endpoint="continuous").dataset["current"]["treatment"]
    assert t["mean"] == (0.5 if sep == ";" else 10.5)


def test_huge_counts_are_judged_from_the_bounds_not_by_listing_them():
    df = _read("study,n,pct\nT,1000000000000,50\n")
    with pytest.raises(tidy.TidyError, match="could be 495000000000 to 505000000000"):
        tidy.apply_plan(df, [step("share_to_count", column="pct", n_column="n", to="events", scale=100)])


def test_a_count_with_a_thousands_comma_gives_its_share():
    df = _read('study\tn\tpct\nT\t"1,200"\t25.00\n')
    table, _ = tidy.apply_plan(df, [step("share_to_count", column="pct", n_column="n", to="events", scale=100)])
    assert table["events"].tolist() == ["300"]
    df = _read("study;n;pct\nT;1,200;25\n")                  # a semicolon file: one or a thousand, not read
    with pytest.raises(tidy.TidyError, match="could be one"):
        tidy.apply_plan(df, [step("share_to_count", column="pct", n_column="n", to="events", scale=100)])


def test_flip_accepts_decimal_zeros_and_ones():
    df = _read("id,study,source,arm,time,censored\n1,T,current,treatment,5,1.0\n2,T,current,control,6,0.0\n3,H,historical,control,7,0\n")
    table, _ = tidy.apply_plan(df, [step("flip_01", column="censored"), step("rename", column="censored", to="event")])
    assert table["event"].tolist() == ["0", "1", "1"]
    with pytest.raises(tidy.TidyError, match="other than 0 and 1"):
        tidy.apply_plan(_read("id,c\n1,0.5\n2,1\n"), [step("flip_01", column="c")])


def test_a_count_with_a_comma_beside_decimal_commas_is_not_guessed():
    df = _read('study\tn\tpct\nT\t1,000\t50,00\n')
    with pytest.raises(tidy.TidyError, match="could be one"):
        tidy.apply_plan(df, [step("share_to_count", column="pct", n_column="n", to="events", scale=100)])


def test_flip_never_reads_a_thousands_comma_as_one():
    df = _read('id,time,censored\n1,5.0,"1,000"\n2,6.0,0\n')
    with pytest.raises(tidy.TidyError, match="other than 0 and 1"):
        tidy.apply_plan(df, [step("flip_01", column="censored")])
    df = _read("id;time;censored\n1;5,0;1,0\n2;6,0;0\n")        # a semicolon file: 1,0 is one
    table, _ = tidy.apply_plan(df, [step("flip_01", column="censored")])
    assert table["censored"].tolist() == ["0", "1"]


def test_labels_do_not_decide_the_number_format():
    df = _read('study,n,pct\n"1,01","1,000",50.00\n')               # the study label is a label, not a number
    table, _ = tidy.apply_plan(df, [step("share_to_count", column="pct", n_column="n", to="events", scale=100)])
    assert table["events"].tolist() == ["500"]


def test_a_spaced_percentage_with_a_decimal_comma_still_marks_the_table():
    df = _read("study\tn\tpct\nT\t2,000\t50,00\nU\t2,000\t50,00 %\n")
    with pytest.raises(tidy.TidyError, match="could be one"):
        tidy.apply_plan(df, [step("share_to_count", column="pct", n_column="n", to="events", scale=100)])


def test_labels_under_another_name_do_not_decide_the_number_format():
    df = _read('trial,n,pct\n"1,01","1,000",50.00\nH,"1,000",50.00\n')
    table, _ = tidy.apply_plan(df, [step("share_to_count", column="pct", n_column="n", to="events", scale=100)])
    assert table["events"].tolist() == ["500", "500"]


def test_the_share_column_counts_whatever_its_name():
    df = _read("study\tn\tgroup\nT\t1,000\t100,00\n")
    with pytest.raises(tidy.TidyError, match="could be one"):
        tidy.apply_plan(df, [step("share_to_count", column="group", n_column="n", to="events", scale=100)])


@pytest.mark.parametrize("n,pct,want", [("12.000", "25,00", "thousands dot"), ("60,0", "50,0", "30"), ("60.0", "50", "30"),
                                        ("1 200", "25", "written plainly"), ("1.2e3", "25", "written plainly")])
def test_the_count_of_a_share_is_read_only_when_written_plainly(n, pct, want):
    df = _read(f"study\tn\tpct\nT\t{n}\t{pct}\n")
    plan = [step("share_to_count", column="pct", n_column="n", to="events", scale=100)]
    if want.isdigit():
        table, _ = tidy.apply_plan(df, plan)
        assert table["events"].tolist() == [want]
    else:
        with pytest.raises(tidy.TidyError, match=want):
            tidy.apply_plan(df, plan)
