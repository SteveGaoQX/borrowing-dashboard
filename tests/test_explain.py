"""Result-explanation step: references filled in by the program, derived numbers, the submission gate, and a scripted
end-to-end run (no LLM)."""
import json
import re
from pathlib import Path

import pytest

from dynborrow.agent.adapters import AdapterResult
from dynborrow.agent.explain import (DERIVED_NOTE, ESS_LABELS, WEIGHT_LABELS, ExplanationToolbox, format_number, quotables,
                                     render_explanation, results_facts)
from dynborrow.agent.orchestrator import WorkflowSession
from dynborrow.engine.runner import run_plan
from dynborrow.register import MethodRegister

ENGINES_R = Path(__file__).resolve().parents[1] / "engines" / "R"


def _cfg(cid, method, params, role="comparator"):
    return {"config_id": cid, "method_id": method, "role": role, "params": params, "label": cid}


@pytest.fixture(scope="module")
def run3(dataset, tmp_path_factory):
    from conftest import base_plan
    plan = base_plan(dataset, [_cfg("nb", "NO_BORROW", {"engine": "analytic"}, "anchor_no_borrowing"), _cfg("pool", "FULL_POOL", {"engine": "analytic"}, "anchor_full_pooling"),
                               _cfg("pp_0.5", "PP_FIXED", {"a0": 0.5, "engine": "analytic"}, "primary")])   # exact numbers below
    rec = run_plan(plan, dataset, MethodRegister(), out_root=tmp_path_factory.mktemp("explain"))
    return plan, rec


def test_format_number_has_one_rounding_per_kind():
    assert [format_number(x, "fix3") for x in (0.30769, -0.0616, -0.0001)] == ["0.308", "-0.062", "0.000"]
    assert [format_number(x, "p") for x in (0.0002, 0.25, 0.99991, 0, 1)] == ["<0.001", "0.250", ">0.999", "0.000", "1.000"]
    assert [format_number(x, "ess") for x in (174.17, 5.63, 9.96, 0, 0.0001, -0.02)] == ["174", "5.6", "10", "0", "<0.1", "0.0"]
    assert [format_number(x, "count") for x in (30, 30.0)] == ["30", "30"]
    assert format_number(0.95, "level") == "95%"
    assert [format_number(x, "outcome") for x in (-63.1, 3.1461e-06, 1234.56, 21.76)] == ["-63.10", "3.146e-06", "1235", "21.76"]
    assert [format_number(x, "plain") for x in (0.5, 0.975, 12.4797, 1.0, 20000)] == ["0.5", "0.975", "12.48", "1", "20000"]
    assert [format_number(x, "weight") for x in (0.6886, 3.25)] == ["0.689", "3.25"]
    assert [format_number(x, "fix2") for x in (-63.1, 4.128)] == ["-63.10", "4.13"]


def test_every_engine_definition_has_a_printed_label():
    """A weight or ESS definition an engine emits must have the wording that is printed next to the number."""
    found = set()
    for f in ENGINES_R.glob("*.R"):
        found |= set(re.findall(r'definition\s*=\s*"([a-z0-9_]+)"', f.read_text()))
    assert {"sam_data_dependent_weight", "a0_fixed", "beta_a_plus_b"} <= found
    assert found - {"none"} <= set(WEIGHT_LABELS) | set(ESS_LABELS), sorted(found - {"none"} - set(WEIGHT_LABELS) - set(ESS_LABELS))
    assert {"elir", "moment", "morita"} <= set(ESS_LABELS)   # built from a vector of names, not from a literal


def test_references_carry_definitions_intervals_and_widths(run3, dataset):
    plan, rec = run3
    facts = results_facts(plan, rec.results, dataset)
    q = quotables(facts)
    pp = next(c for c in facts["configurations"] if c["config_id"] == "pp_0.5")
    pc = pp["estimates"]["p_control"]
    assert q["configurations/pp_0.5/estimates/p_control/point"].text == f"{pc['point']:.3f}"
    assert q["configurations/pp_0.5/borrowing/weight/value"].text == "0.500 (fixed power-prior weight a0)"
    ess = q["configurations/pp_0.5/borrowing/prior_ess/beta_a_plus_b/value"]
    assert ess.text == "152 (Beta a + b definition)" and ess.family == "ess:beta_a_plus_b" and ess.configs == {"pp_0.5"}
    assert q["configurations/pp_0.5/params/a0"].text == "0.5"
    assert q["configurations/pp_0.5/estimates/p_control/interval"].text == f"95% equal-tailed credible interval {pc['lower']:.3f} to {pc['upper']:.3f}"
    w = q["configurations/pp_0.5/estimates/p_control/interval_width"]
    assert w.value == pytest.approx(pc["upper"] - pc["lower"]) and w.formula == f"{pc['upper']:.10g} − {pc['lower']:.10g}"
    assert w.text == f"{pc['upper'] - pc['lower']:.3f} ({DERIVED_NOTE}: {w.formula})"
    assert q["configurations/nb/borrowing/weight/value"].text == "0.000"          # definition "none": nothing to print
    assert q["dataset/historical/H1/n"].text == "100" and q["dataset/pooled_historical/rate"].text == "0.300"
    assert q["estimand/credible_level"].text == "95%" and q["decision_rules/superiority/probability"].text == "0.975"
    assert "(on the ELIR ESS scale)" in q["configurations/pp_0.5/borrowing/comparison/borrowed_fraction"].text
    # every number of the facts has a reference, and no reference points at a boolean or a string
    assert all(isinstance(v.value, float) or v.kind == "interval" for v in q.values())


def test_render_fills_references_and_rejects_typed_numbers_and_unknown_references(run3, dataset):
    plan, rec = run3
    q = quotables(results_facts(plan, rec.results, dataset))
    configs = [("nb", "NO_BORROW"), ("pool", "FULL_POOL"), ("pp_0.5", "PP_FIXED")]
    ok = render_explanation("PP_FIXED gives {{configurations/pp_0.5/estimates/p_control/point}} "
                            "({{ configurations/pp_0.5/estimates/p_control/interval }}); see Ibrahim (2015).", q, configs)
    assert ok["verified"] and ok["numbers_checked"] == 2 and "{{" not in ok["text"] and "equal-tailed credible interval" in ok["text"]
    bad = render_explanation("PP_FIXED with a0 = 0.5 gives {{configurations/pp_0.5/estimates/p_control/pointt}}, about 31%.", q, configs)
    assert not bad["verified"] and [p["kind"] for p in bad["problems"]] == ["unknown_reference", "typed_number", "typed_number"]
    assert bad["unverified"] == ["{{configurations/pp_0.5/estimates/p_control/pointt}}", "0.5", "31%"]
    assert "configurations/pp_0.5/estimates/p_control/point" in bad["problems"][0]["detail"]   # the closest reference is offered
    assert "{{configurations/pp_0.5/estimates/p_control/pointt}}" in bad["text"]                # left as written, visibly unfilled
    assert render_explanation("Study H1 and prior a0 are named, not numbers.", q, configs)["verified"]
    # Codex review 2026-11-14: an id with digits after a hyphen or a space is a name too, once it is written out in full
    ids = configs + [("pp-0.25", "PP_FIXED")]
    assert render_explanation("PP_FIXED (pp-0.25) and study Trial 7 are named.", q, ids, ("Trial 7", "2019"))["verified"]
    assert not render_explanation("PP_FIXED (pp-0.3) is not a configuration.", q, ids)["verified"]
    assert not render_explanation("The study of 2019 has an all-digit id, which stays a number.", q, ids, ("2019",))["verified"]
    single = render_explanation("The trial has {dataset/current/control/n} controls and {{dataset/current/treatment/n} treated.", q, configs)
    assert not single["verified"] and {p["kind"] for p in single["problems"]} == {"malformed_reference"}   # would otherwise print the braces


def test_a_number_must_sit_in_a_sentence_about_its_own_configuration(run3, dataset):
    plan, rec = run3
    q = quotables(results_facts(plan, rec.results, dataset))
    configs = [("nb", "NO_BORROW"), ("pool", "FULL_POOL"), ("pp_0.5", "PP_FIXED")]
    ess = "{{configurations/pp_0.5/borrowing/prior_ess/beta_a_plus_b/value}}"
    wrong = render_explanation(f"The prior ESS of FULL_POOL is {ess}.", q, configs)
    assert not wrong["verified"] and wrong["problems"][0]["kind"] == "other_configuration" and "PP_FIXED" in wrong["problems"][0]["detail"]
    assert render_explanation(f"The prior ESS of PP_FIXED is {ess}.", q, configs)["verified"]
    assert render_explanation(f"FULL_POOL borrows everything; PP_FIXED has a prior ESS of {ess}.", q, configs)["verified"]
    # a clause after ';' still belongs to its sentence: "its" refers to the method named before the semicolon
    assert render_explanation(f"PP_FIXED borrows half; its prior ESS of {ess} is far below that of FULL_POOL.", q, configs)["verified"]
    assert not render_explanation(f"PP_FIXED borrows half. The prior ESS of {ess} is far below that of FULL_POOL.", q, configs)["verified"]
    assert render_explanation(f"Its prior ESS is {ess}.", q, configs)["verified"]                 # no method named: nothing to contradict
    assert render_explanation(f"For pp_0.5 the prior ESS is {ess}.", q, configs)["verified"]      # a config_id names it too
    assert render_explanation(f"We pool nothing here, and the prior ESS is {ess}.", q, configs)["verified"]   # 'pool' is a word, not the config
    assert render_explanation("Among the trial's {{dataset/current/control/n}} controls, FULL_POOL adds the history.", q, configs)["verified"]


def test_calculate_derives_numbers_with_a_reproducible_formula(run3, dataset):
    plan, rec = run3
    tb = ExplanationToolbox(plan, rec.results, dataset, MethodRegister())
    f = tb.dispatch("get_results", {})
    assert "how_to_quote" in f and all(r in tb.quotable() for r in f["how_to_quote"]["examples"])
    assert any("/borrowing/anchor_position/" in r for r in f["how_to_quote"]["examples"])
    assert any("fixed power-prior weight a0" in t for t in f["how_to_quote"]["examples"].values())   # the examples show a tagged number
    est = {c["config_id"]: c["estimates"]["p_control"] for c in f["configurations"]}
    wn, wp = "configurations/nb/estimates/p_control/interval_width", "configurations/pp_0.5/estimates/p_control/interval_width"
    r = tb.dispatch("calculate", {"op": "difference", "a": wn, "b": wp})
    a, b = est["nb"]["upper"] - est["nb"]["lower"], est["pp_0.5"]["upper"] - est["pp_0.5"]["lower"]
    assert r["ref"] == "calc/1" and r["write"] == "{{calc/1}}"
    assert r["prints_as"] == f"{a - b:.3f} ({DERIVED_NOTE}: {a:.10g} − {b:.10g})"
    shown = [float(x) for x in re.findall(r"\d+\.\d+", r["prints_as"])]
    assert abs(shown[0] - (shown[1] - shown[2])) <= 0.0005 + 1e-12   # the printed operands reproduce the printed result
    pct = tb.dispatch("calculate", {"op": "percent_change", "a": wp, "b": wn})
    assert pct["prints_as"].startswith(f"{100 * (b - a) / a:.1f}% ({DERIVED_NOTE}: 100 × (")
    ratio = tb.dispatch("calculate", {"op": "ratio", "a": "configurations/pp_0.5/borrowing/prior_ess/beta_a_plus_b/value", "b": "dataset/pooled_historical/n"})
    assert ratio["prints_as"].startswith("0.5067 (") and "152 / 300" in ratio["prints_as"]
    nested = tb.dispatch("calculate", {"op": "ratio", "a": "calc/1", "b": wn})   # a derived number can feed another one
    assert nested["ref"] == "calc/4"
    again = tb.dispatch("calculate", {"op": "difference", "a": "calc/1", "b": wp})   # a derived difference keeps its rounding when reused
    assert re.match(r"-?\d\.\d{3} \(", again["prints_as"]), again
    text = f"NO_BORROW has the wider interval: PP_FIXED narrows it by {{{{calc/1}}}}, that is {{{{calc/2}}}}."
    out = tb.dispatch("submit_explanation", {"text": text})
    assert out["accepted"] and out["numbers_filled_in"] == 2 and DERIVED_NOTE in out["printed_text"]
    assert [d["ref"] for d in tb.explanation["check"]["derived"]] == ["calc/1", "calc/2"] and tb.explanation["template"] == text
    # a derived number of two configurations may sit in a sentence that names either of them, not in one about a third
    assert not render_explanation("FULL_POOL narrows it by {{calc/1}}.", tb.quotable(), tb._configs())["verified"]
    assert render_explanation("PP_FIXED narrows it by {{calc/1}}.", tb.quotable(), tb._configs())["verified"]


def test_calculate_refuses_what_cannot_be_computed_or_compared(run3, dataset):
    plan, rec = run3
    tb = ExplanationToolbox(plan, rec.results, dataset, MethodRegister())
    ess = "configurations/pp_0.5/borrowing/prior_ess/beta_a_plus_b/value"
    r = tb.dispatch("calculate", {"op": "difference", "a": ess, "b": "configurations/pp_0.5/borrowing/comparison/prior_ess_elir"})
    assert "not comparable" in r["error"]                                    # two ESS definitions
    r = tb.dispatch("calculate", {"op": "difference", "a": "configurations/pp_0.5/borrowing/weight/value", "b": ess})
    assert "not comparable" in r["error"]                                    # a weight against an ESS
    same = tb.dispatch("calculate", {"op": "difference", "a": "configurations/pool/borrowing/comparison/borrowed_ess",
                                     "b": "configurations/pp_0.5/borrowing/comparison/borrowed_ess"})
    assert same.get("ref") == "calc/1", same                                 # the common-currency block is comparable across methods
    assert "no such reference" in tb.dispatch("calculate", {"op": "difference", "a": "configurations/pp_0.5/nope", "b": ess})["error"]
    assert "whole interval" in tb.dispatch("calculate", {"op": "difference", "a": "configurations/pp_0.5/estimates/p_control/interval", "b": ess})["error"]
    assert "zero" in tb.dispatch("calculate", {"op": "ratio", "a": ess, "b": "configurations/nb/borrowing/weight/value"})["error"]
    assert "unknown op" in tb.dispatch("calculate", {"op": "average", "a": ess, "b": ess})["error"]
    assert len(tb._calcs) == 1


def test_submission_gate_rejects_then_keeps_the_last_attempt_flagged(dataset, plan_factory, tmp_path):
    plan = plan_factory(dataset, [_cfg("nb", "NO_BORROW", {"engine": "analytic"}, "anchor_no_borrowing")])
    rec = run_plan(plan, dataset, MethodRegister(), out_root=tmp_path)
    tb = ExplanationToolbox(plan, rec.results, dataset, MethodRegister(), max_attempts=2)
    tb.dispatch("get_results", {})
    good = "NO_BORROW gives a control response rate of {{configurations/nb/estimates/p_control/point}} ({{configurations/nb/estimates/p_control/interval}})."
    r1 = tb.dispatch("submit_explanation", {"text": good + " The posterior probability was 0.123456."})
    assert r1["accepted"] is False and [p["token"] for p in r1["problems"]] == ["0.123456"] and r1["attempts_left"] == 1
    r2 = tb.dispatch("submit_explanation", {"text": good + " The posterior probability was 0.123456."})
    assert r2["accepted"] is False and tb.explanation is not None and tb.explanation["check"]["verified"] is False  # kept, flagged
    assert tb.explanation["check"]["unverified"] == ["0.123456"]
    tb2 = ExplanationToolbox(plan, rec.results, dataset, MethodRegister())
    f = tb2.dispatch("get_results", {})
    pc = f["configurations"][0]["estimates"]["p_control"]
    r3 = tb2.dispatch("submit_explanation", {"text": good})
    assert r3["accepted"] and r3["verified"] and tb2.explanation["template"] == good
    assert tb2.explanation["text"] == (f"NO_BORROW gives a control response rate of {pc['point']:.3f} "
                                       f"(95% equal-tailed credible interval {pc['lower']:.3f} to {pc['upper']:.3f}).")
    assert [c.name for c in tb2.calls] == ["get_results", "submit_explanation"]
    assert tb2.dispatch("submit_explanation", {"text": "  "})["error"] == "empty explanation"


class _ScriptedExplainer:
    """Reads the results and writes an explanation with references, like a careful analyst would; one typed number first."""
    provider = "scripted"
    model = "none"

    def generate(self, instructions, context, output_schema):
        text = ("Without borrowing (NO_BORROW) the control response rate is {{configurations/nb/estimates/p_control/point}} "
                "({{configurations/nb/estimates/p_control/interval}}); with FULL_POOL it is {{configurations/pool/estimates/p_control/point}}. "
                "The {{dataset/pooled_historical/studies}} historical studies contribute {{dataset/pooled_historical/n}} patients "
                "at a pooled rate of {{dataset/pooled_historical/rate}}.")
        if context["messages"][-1]["role"] != "tool":
            text += " Roughly 97.531% of the information is borrowed."
        return AdapterResult(self.provider, status="ok", data={"content": "", "tool_calls": [
            {"name": "submit_explanation", "arguments_json": json.dumps({"text": text})}]})


def test_session_explain_end_to_end_with_scripted_backend(dataset, plan_factory, tmp_path):
    s = WorkflowSession(dataset, _ScriptedExplainer(), out_root=tmp_path)
    s.load_plan(plan_factory(dataset, [_cfg("nb", "NO_BORROW", {"engine": "analytic"}, "anchor_no_borrowing"), _cfg("pool", "FULL_POOL", {"engine": "analytic"}, "anchor_full_pooling")]))
    s.confirm_and_run("test analyst")
    with pytest.raises(RuntimeError):
        WorkflowSession(dataset, _ScriptedExplainer()).explain()
    res = s.explanation
    assert res.verified and res.attempts == 2 and res.text.startswith("Without borrowing") and "{{" not in res.text
    assert "{{dataset/pooled_historical/n}}" in res.template and "300 patients" in res.text
    assert res.check["unverified"] == [] and res.check["numbers_checked"] == 6 and res.run_id == s.record.run_id
    assert s.explanation is res


def test_an_outcome_scale_prints_a_quantity_with_one_number_of_decimals():
    """Trial run 2026-11-14: four significant digits per number printed an interval as "-0.4843 to 4.128"."""
    est = lambda p, lo, hi: {"point": p, "sd": 0.5, "lower": lo, "upper": hi, "interval_type": "equal_tailed_credible", "level": 0.95}
    cfg = lambda cid, mid, e: {"config_id": cid, "method_id": mid, "status": "ok", "params": {}, "estimates": {"rmst_difference": e}, "borrowing": {}}
    facts = {"dataset": {"endpoint": "survival"}, "configurations": [cfg("nb", "NO_BORROW", est(1.81767, -0.484263, 4.12807)),
                                                                     cfg("pp_0.5", "PP_FIXED", est(0.884691, -0.794703, 2.53119))]}
    q = quotables(facts)
    assert q["configurations/nb/estimates/rmst_difference/interval"].text == "95% equal-tailed credible interval -0.484 to 4.128"
    assert q["configurations/pp_0.5/estimates/rmst_difference/point"].text == "0.885"
    assert q["configurations/pp_0.5/estimates/rmst_difference/interval_width"].text.startswith("3.326 (")


def test_a_large_mean_with_a_narrow_interval_keeps_its_uncertainty():
    """Codex review 2026-11-14: decimals taken from the largest value alone printed mean 1000.1, sd 0.02 as "1000", "0"."""
    est = {"point": 1000.1, "sd": 0.02, "lower": 1000.06, "upper": 1000.14, "interval_type": "equal_tailed_credible", "level": 0.95}
    facts = {"dataset": {"endpoint": "continuous", "current": {"control": {"n": 20, "mean": 1000.1, "sd": 0.09},
                                                               "treatment": {"n": 20, "mean": 1000.3, "sd": 0.09}},
                         "historical": [{"study_id": "H1", "n": 50, "mean": 1000.2, "sd": 0.08}], "pooled_historical": {"studies": 1, "n": 50, "mean": 1000.2}},
             "configurations": [{"config_id": "nb", "method_id": "NO_BORROW", "status": "ok", "params": {}, "estimates": {"mean_control": est}, "borrowing": {}}]}
    q = quotables(facts)
    base = "configurations/nb/estimates/mean_control"
    assert q[f"{base}/point"].text == "1000.100" and q[f"{base}/sd"].text == "0.020"
    assert q[f"{base}/interval"].text == "95% equal-tailed credible interval 1000.060 to 1000.140"
    assert q[f"{base}/interval_width"].text.startswith("0.080 (")
    assert q["dataset/current/control/mean"].text == "1000.100" and q["dataset/current/control/sd"].text == "0.09000"
    assert q["dataset/historical/H1/mean"].text == "1000.200" and q["dataset/pooled_historical/mean"].text == "1000.200"   # no sd of its own: the smallest arm sd
