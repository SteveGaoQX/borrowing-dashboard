"""Studio dashboard rules (src/dynborrow/app/studio_support.py) and the analyst's decision cut-off in compare-all plans."""
import copy
import json
import math
from pathlib import Path

import pytest

from dynborrow import EXAMPLES_DIR
from dynborrow.agent.explain import Quotable
from dynborrow.app import studio_results as SR
from dynborrow.app import studio_support as S
from dynborrow.register import MethodRegister
from dynborrow.screening import assess_covariates, comparison_plan, comparison_table

R = MethodRegister()


def _ds(name):
    p = EXAMPLES_DIR / "datasets" / f"{name}.json"
    return json.loads(p.read_text()), p.parent


def test_starting_set_follows_the_design_not_the_outcomes():
    ds, _ = _ds("synthetic_pscl_balanced_v1")          # one historical study, patient-level covariates
    avail = ["PP_FIXED", "NPP", "RMAP", "SAM", "PSCL", "PS_SAM", "COMMENSURATE", "DISCOUNT_PRIOR", "TEST_THEN_POOL"]
    both = S.starting_set(avail, ds, "both")
    assert set(both) == {"PS_SAM", "PSCL", "SAM", "NPP", "TEST_THEN_POOL"}      # one study: test-then-pool, not RMAP
    assert set(S.starting_set(avail, ds, "adjust")) == {"PS_SAM", "PSCL"}
    assert "PS_SAM" not in S.starting_set(avail, ds, "ignore")
    conflict, _ = _ds("synthetic_conflict_v1")          # three historical studies: RMAP uses their spread
    sug = S.starting_set(avail, conflict, None)
    assert "RMAP" in sug and "TEST_THEN_POOL" not in sug and "PS_SAM" not in sug
    surv, _ = _ds("synthetic_survival_v1")
    assert set(S.starting_set(["PP_FIXED", "SURV_EXNEX"], surv, None)) == {"SURV_EXNEX"}
    # the outcomes do not enter: the same design with other counts gives the same set
    other = json.loads(json.dumps(conflict)); other["current"]["treatment"]["x"] = 1
    assert S.starting_set(avail, other, None) == sug


def test_covariate_question_and_mode_filter():
    ds, d = _ds("synthetic_pscl_balanced_v1")
    q = S.covariate_question(assess_covariates(ds, d))
    assert q["default"] == "both" and "x3" in q["why"] and set(q["choices"]) == {"adjust", "ignore", "both"}
    agg, d2 = _ds("synthetic_conflict_v1")
    assert S.covariate_question(assess_covariates(agg, d2)) is None
    assert S.keep_for_mode("PS_SAM", "ignore", R) is False and S.keep_for_mode("SAM", "ignore", R) is True
    assert S.keep_for_mode("SAM", "adjust", R) is False and S.keep_for_mode("PSCL", "adjust", R) is True
    assert S.keep_for_mode("NO_BORROW", "adjust", R) is True


def test_unadjusted_answer_reaches_a_method_with_optional_covariates():
    # COMMENSURATE fits participant-level covariates when the data have them (participant_level: optional, adjust
    # default true). The analyst's "Outcome-based" answer must reach the engine as adjust = false; it used to run the
    # adjusted model under that answer.
    ds, d = _ds("synthetic_pscl_balanced_v1")
    assert S.keep_for_mode("COMMENSURATE", "ignore", R) and S.keep_for_mode("COMMENSURATE", "adjust", R)
    sel = ["SAM", "COMMENSURATE"]
    ign = S.run_options(sel, sel, {"COMMENSURATE": {"tau_prior": None}}, 0.975, mode="ignore", register=R)
    assert ign["overrides"] == {"COMMENSURATE": {"adjust": False}}
    assert S.run_options(sel, sel, {}, 0.975, mode="adjust", register=R)["overrides"] == {"COMMENSURATE": {"adjust": True}}
    assert S.run_options(sel, sel, {}, 0.975, mode="both", register=R)["overrides"] == {"COMMENSURATE": {"adjust": True}}
    assert S.run_options(sel, sel, {}, 0.975)["overrides"] == {}                 # no answer passed: the method's default
    plan = comparison_plan(ds, R, d, overrides=ign["overrides"])
    com = next(c for c in plan["configurations"] if c["method_id"] == "COMMENSURATE")
    assert com["params"]["adjust"] is False
    for mode in ("adjust", "both"):                                            # adjusted or the default answer: covariates fitted
        o = S.run_options(sel, sel, {}, 0.975, mode=mode, register=R)["overrides"]
        c = next(c for c in comparison_plan(ds, R, d, overrides=o)["configurations"] if c["method_id"] == "COMMENSURATE")
        assert c["params"]["adjust"] is True
    # Studio passes the answer: the run call in studio.py hands mode() to run_options
    import inspect
    from dynborrow.app import studio
    assert "S.run_options(available(), chosen, values(), cutoff(), mode(), REGISTER, ds())" in inspect.getsource(studio)
    from dynborrow.screening import uses_covariates
    assert uses_covariates(R, "COMMENSURATE", com["params"], ds) is False
    assert uses_covariates(R, "COMMENSURATE", {}, ds) is True
    agg, _ = _ds("synthetic_conflict_v1")                                      # summary data only: nothing to adjust for
    assert uses_covariates(R, "COMMENSURATE", {}, agg) is False and uses_covariates(R, "PSCL") is True


def test_typical_runtime_uses_the_endpoints_engine(monkeypatch):
    monkeypatch.setenv("DYNBORROW_DEFAULT_SITE", "local")
    monkeypatch.delenv("DYNBORROW_LOCAL_STAN", raising=False)
    monkeypatch.delenv("DYNBORROW_LOCAL_JAGS", raising=False)
    # a machine that does not compile Stan or run JAGS: those fits go to the cluster
    assert S.typical_runtime("COMMENSURATE", R, "binary")["remote"] is True          # psborrow2 (CmdStan)
    assert S.typical_runtime("COMMENSURATE", R, "continuous")["remote"] is True      # psborrow2 on this endpoint too (COMMENSURATE 2.0)
    assert S.typical_runtime("SURV_EXNEX", R, "survival")["label"].endswith("cluster")
    # the default engine comes from the register schema of the endpoint, also for a method with a required parameter
    # (PP_FIXED's a0): hdbayes (CmdStan) on binary and continuous for both (binary NPP since NPP 3.0)
    for mid in ("PP_FIXED", "NPP"):
        for e in ("binary", "continuous", "survival"):
            assert S._default_engine(mid, R, e) == R.get(mid).params_schema_for(e)["properties"]["engine"]["default"]
    assert [S._default_engine("PP_FIXED", R, e) for e in ("binary", "continuous")] == ["hdbayes", "hdbayes"]
    assert [S._default_engine("NPP", R, e) for e in ("binary", "continuous")] == ["hdbayes", "hdbayes"]
    assert S.typical_runtime("PP_FIXED", R, "binary")["remote"] is True and S.typical_runtime("NPP", R, "continuous")["remote"] is True
    assert S.typical_runtime("NPP", R, "binary")["remote"] is True and S.typical_runtime("NPP", R, "binary")["seconds"] == 40
    # a machine with local Stan and JAGS: nothing goes to the cluster
    monkeypatch.setenv("DYNBORROW_LOCAL_STAN", "1")
    monkeypatch.setenv("DYNBORROW_LOCAL_JAGS", "1")
    assert S.typical_runtime("COMMENSURATE", R, "binary")["remote"] is False
    # measured with the compiled program cached; the first fit compiles it
    assert S.typical_runtime("COMMENSURATE", R, "binary")["seconds"] == 15
    assert S.typical_runtime("COMMENSURATE", R, "continuous")["seconds"] == 7
    assert S.typical_runtime("COMMENSURATE", R, "continuous")["label"] == "≈7 s (+3 s first run)"
    assert not S.typical_runtime("SURV_EXNEX", R, "survival")["label"].endswith("cluster")
    assert S.batch_seconds(["NO_BORROW", "FULL_POOL", "SAM"], R, endpoint="binary") == 2


def test_run_options_exclude_unselected_and_override_only_selected():
    opts = S.run_options(["NPP", "SAM", "PSCL"], ["SAM"], {"SAM": {"delta": 0.1}, "PSCL": {"total_borrow": 50}}, 0.99)
    assert opts == {"exclude": ["NPP", "PSCL"], "overrides": {"SAM": {"delta": 0.1}}, "decision_probability": 0.99}
    a = S.run_signature(["SAM", "NPP"], {"SAM": {"delta": 0.1}}, 0.975, "both")
    assert a == S.run_signature(["NPP", "SAM"], {"SAM": {"delta": 0.1}}, 0.975, "both")
    assert a != S.run_signature(["NPP", "SAM"], {"SAM": {"delta": 0.15}}, 0.975, "both")


def test_comparison_plan_takes_the_analysts_cutoff():
    ds, d = _ds("synthetic_conflict_v1")
    plan = comparison_plan(ds, R, d, decision_probability=0.99)
    assert all(r["probability"] == 0.99 for r in plan["decision_rules"] if r.get("probability") is not None)
    assert not any(q.startswith("Decision rule") for q in plan["review_questions"])
    default = comparison_plan(ds, R, d)
    assert any(q.startswith("Decision rule") for q in default["review_questions"])
    with pytest.raises(ValueError):
        comparison_plan(ds, R, d, decision_probability=1.0)


def test_verdicts_bayesian_and_frequentist():
    plan = {"decision_rules": [{"name": "superiority", "quantity": "risk_difference", "direction": "greater", "threshold": 0.0,
                                "probability": 0.975}]}
    rows = [{"config_id": "sam", "method_id": "SAM", "status": "ok", "decision_probability": 0.98},
            {"config_id": "ttp", "method_id": "TEST_THEN_POOL", "status": "ok", "decision_probability": None},
            {"config_id": "pscl", "method_id": "PSCL", "status": "ok", "decision_probability": None},
            {"config_id": "no_borrow", "method_id": "NO_BORROW", "status": "ok", "decision_probability": 0.96}]
    results = [{"config_id": "ttp", "frequentist_decisions": [{"p_value": 0.038, "test": "one-sided Wald z-test"}]},
               {"config_id": "pscl", "estimates": {"risk_difference": {"estimate": 0.12, "se": 0.05}}}]
    v = {x["config_id"]: x for x in S.verdicts(rows, results, plan)}
    assert v["sam"]["meets"] is True and v["sam"]["kind"] == "probability"
    assert v["ttp"]["meets"] is False and v["ttp"]["value"] == 0.038                 # 0.038 > 0.025
    assert v["pscl"]["kind"] == "p_value" and v["pscl"]["value"] == pytest.approx(0.0082, abs=1e-4) and v["pscl"]["meets"]
    ro = S.readout(rows, list(v.values()), plan, R)
    assert ro["n_meeting"] == 2 and ro["n_judged"] == 4
    assert ro["headline"].startswith("2 of 4 methods meet") and "Self-adapting mixture (SAM) prior" in ro["headline"]
    assert ro["anchor_line"] == "Without borrowing the trial does not meet the rule."


def test_rule_text_follows_direction():
    ds, _ = _ds("rbest_crohn")
    plan = comparison_plan(ds, R, EXAMPLES_DIR / "datasets")
    assert S.rule_text(plan, ds) == "P(treatment mean lower than control) > 0.975"


def test_check_actions_keeps_only_what_the_page_can_apply():
    avail = ["NO_BORROW", "FULL_POOL", "SAM", "NPP"]
    acts = [{"type": "select_methods", "method_ids": ["SAM", "MADE_UP", "NO_BORROW"], "label": ""},
            {"type": "set_value", "method_id": "SAM", "param": "delta", "value": 0.1, "label": ""},
            {"type": "set_value", "method_id": "SAM", "param": "robust_weight", "value": 0.1, "label": ""},
            {"type": "open_method", "method_id": "RMAP", "label": ""},
            {"type": "run", "label": "Run"}]
    ok = S.check_actions(acts, avail, {"SAM": {"param": "delta"}})
    assert [a["type"] for a in ok] == ["select_methods", "set_value"]
    assert ok[0]["method_ids"] == ["SAM"]


class _Box:
    """The two things render_reply needs from an ExplanationToolbox."""
    dataset = {"historical": [{"study_id": "H1"}]}

    def quotable(self):
        return {"configurations/sam/borrowing/comparison/prior_ess_elir":
                Quotable("configurations/sam/borrowing/comparison/prior_ess_elir", "130 (ELIR definition)", 130.0, "ess",
                         "elir", frozenset({"sam"}))}

    def _configs(self):
        return [("sam", "SAM")]


def test_render_reply_fills_references_and_flags_other_typed_numbers():
    ok = S.render_reply("SAM borrowed {{configurations/sam/borrowing/comparison/prior_ess_elir}} at delta 0.15.", _Box(), {0.15})
    assert ok["verified"] and "130 (ELIR definition)" in ok["text"]
    bad = S.render_reply("SAM borrowed about 131 patients.", _Box(), {0.15})
    assert bad["verified"] is False and "131" in bad["unverified"]
    assert S.render_reply("No results yet: delta 0.15.", None)["verified"] is None


def test_analyst_values_and_hints():
    ds, d = _ds("synthetic_pscl_balanced_v1")
    vals = S.analyst_values(comparison_plan(ds, R, d), ds)
    assert vals["SAM"]["param"] == "delta" and vals["PSCL"]["param"] == "total_borrow" and vals["PP_FIXED"]["param"] == "a0"
    assert "(0.10 = 10 points)" in vals["SAM"]["hint"] and "50" in vals["PSCL"]["hint"]
    assert S.value_meaning("PP_FIXED", "a0", 0.17, ds) == "counts about 51 of the 300 external controls"
    assert S.check_value("SAM", "delta", 0.1, R, "binary") is None
    assert S.check_value("SAM", "delta", 2.0, R, "binary") is not None


def test_commensurate_groups_and_labels_follow_the_covariate_answer():
    # the ready view groups the chosen methods by covariate_chip(m, mode()): "Adjust for covariates first" when it is set,
    # "Borrow as is" otherwise; COMMENSURATE (covariates optional) follows the analyst's answer, as the run does
    chosen = ["NO_BORROW", "PSCL", "COMMENSURATE", "SAM"]
    group = lambda mode: ([m for m in chosen if not S.covariate_chip(m, mode)], [m for m in chosen if S.covariate_chip(m, mode)])
    plain, adjusted = group("adjust")
    assert "COMMENSURATE" in adjusted and "COMMENSURATE" not in plain
    plain, adjusted = group("both")
    assert "COMMENSURATE" in adjusted
    plain, adjusted = group("ignore")
    assert "COMMENSURATE" in plain and "COMMENSURATE" not in adjusted
    assert group(None)[0] == ["NO_BORROW", "COMMENSURATE", "SAM"]           # no answer (no covariates): as before
    assert "PSCL" in group("ignore")[1] and "SAM" in group("adjust")[0]     # the other methods do not move
    assert S.adjustment_label("COMMENSURATE", mode="adjust") == "regression-adjusted"
    assert S.adjustment_label("COMMENSURATE", mode="ignore") == "unadjusted"
    assert S.adjustment_label("COMMENSURATE", False, "adjust") == "unadjusted"   # a result that fitted none wins
    # Studio passes the answer at every pre-run label and at the grouping
    import inspect
    from dynborrow.app import studio
    src = inspect.getsource(studio)
    assert "plain = [m for m in chosen if not S.covariate_chip(m, mode(), ds())]" in src
    assert "adjusted = [m for m in chosen if S.covariate_chip(m, mode(), ds())]" in src
    assert 'S.adjustment_label(mid, row.get("uses_covariates") if row and row.get("status") == "ok" else None, mode(), ds())' in src   # method page: the fit wins
    assert "S.adjustment_label(mid)" not in src and "S.adjustment_label(m)" not in src and "S.covariate_chip(mid)" not in src


def test_commensurate_with_covariates_is_read_as_adjusted():
    # COMMENSURATE (participant_level: optional) is adjusted only in a result that fitted covariates
    assert S.adjustment_label("COMMENSURATE") == "unadjusted"
    assert S.adjustment_label("COMMENSURATE", False) == "unadjusted"
    assert S.adjustment_label("COMMENSURATE", True) == "regression-adjusted"
    # the anchors (engine hdbayes, NO_BORROW / FULL_POOL 2.0) follow their result row like the power priors
    assert S.adjustment_label("NO_BORROW", True) == "regression-adjusted" and S.adjustment_label("NO_BORROW", False) == "unadjusted"
    assert S.adjustment_label("PSCL") == "PS-stratified"
    plan = {"decision_rules": [{"name": "superiority", "quantity": "risk_difference", "direction": "greater", "threshold": 0.0,
                                "probability": 0.975}]}
    eff = lambda p, lo, hi: {"point": p, "lower": lo, "upper": hi, "interval_type": "equal_tailed_credible"}
    row = lambda cid, mid, p, cov: {"config_id": cid, "method_id": mid, "status": "ok", "effect": eff(p, p - 0.15, p + 0.15),
                                    "control_quantity": "p_control", "decision_probability": 0.9, "prior_predictive_p": 0.5,
                                    "uses_covariates": cov}
    results = [{"config_id": c, "status": "ok", "borrowing": {}, "warnings": []} for c in ("no_borrow", "comm")]
    for cov, words in ((True, "1 unadjusted analyses: +0.150 (No borrowing). 1 covariate-adjusted: +0.120"),
                       (False, "Treatment effect across 2 analyses")):
        rows = [row("no_borrow", "NO_BORROW", 0.15, False), row("comm", "COMMENSURATE", 0.12, cov)]
        sm = S.summary_lines(rows, S.verdicts(rows, results, plan), plan, results, R)
        assert words in sm["effect"], sm["effect"]


def test_cautions_and_summary_lines_lead_with_effects():
    plan = {"decision_rules": [{"name": "superiority", "quantity": "risk_difference", "direction": "greater", "threshold": 0.0,
                                "probability": 0.975}]}
    eff = lambda p, lo, hi: {"point": p, "lower": lo, "upper": hi, "interval_type": "equal_tailed_credible"}
    rows = [{"config_id": "no_borrow", "method_id": "NO_BORROW", "status": "ok", "effect": eff(0.153, -0.010, 0.309),
             "control_quantity": "p_control", "decision_probability": 0.967, "prior_predictive_p": 0.58},
            {"config_id": "full_pool", "method_id": "FULL_POOL", "status": "ok", "effect": eff(0.099, -0.010, 0.208),
             "control_quantity": "p_control", "decision_probability": 0.964, "prior_predictive_p": 0.04},
            {"config_id": "ps_sam", "method_id": "PS_SAM", "status": "ok", "effect": eff(0.157, 0.039, 0.274),
             "control_quantity": "p_control", "decision_probability": 0.996, "prior_predictive_p": 0.9}]
    ps = {"thresholds": {"trimmed_fraction": 0.2, "abs_smd": 0.1}, "trimming": {"n_external": 300, "n_trimmed": 143},
          "smd": {"rows": [{"covariate": "x3", "after_weighting": 0.514}, {"covariate": "x1", "after_weighting": 0.05}]}}
    results = [{"config_id": "ps_sam", "status": "ok", "borrowing": {"ps_diagnostics": ps}, "warnings": []},
               {"config_id": "no_borrow", "status": "ok", "borrowing": {}}, {"config_id": "full_pool", "status": "ok", "borrowing": {}}]
    cs = S.cautions(results[0], rows[2])
    assert cs[0].startswith("143 of 300 external controls (48%)") and "x3 is still imbalanced" in cs[1]
    assert S.cautions(results[2], rows[1]) == []                     # the references are not flagged for prior-data conflict
    v = S.verdicts(rows, results, plan)
    sm = S.summary_lines(rows, v, plan, results, R)
    # the range does not mix borrowing and covariate adjustment
    assert sm["effect"].startswith("Treatment effect, 2 unadjusted analyses: from +0.099 (Full pooling) to +0.153 (No borrowing). "
                                   "1 covariate-adjusted: +0.157 (PS-SAM prior).")
    assert "Without borrowing: +0.153, 95% credible interval -0.010 to +0.309." in sm["effect"]
    assert sm["met"] == ("Decision rule met by PS-SAM prior (P(benefit) 0.996; diagnostic concerns unresolved); "
                         "without borrowing it is not met.")
    assert [c["method_id"] for c in sm["cautions"]] == ["PS_SAM"]
    # the header above the table: one sentence, three tiles, cautions by short name
    hd = S.results_header(rows, v, results, R)
    assert hd["headline"] == "1 of 1 borrowing method meets the decision rule; without borrowing it is not met."
    assert [(t["label"], t["value"], t["sub"]) for t in hd["tiles"]] == [
        ("No borrowing", "+0.153", "95% CrI -0.010 to +0.309 · P(benefit) 0.967, not met"),
        ("1 borrowing method", "+0.157", "1 of 1 meets the rule: PS-SAM"),
        ("Full pooling", "+0.099", "P(benefit) 0.964, not met")]
    assert [c["name"] for c in hd["cautions"]] == ["PS-SAM"]
    yes = [dict(x, meets=True) if x["method_id"] == "NO_BORROW" else x for x in v]
    assert S.results_header(rows, yes, results, R)["headline"] == \
        "The decision rule is met without borrowing; the borrowing method meets it too."
    none = [dict(x, meets=False) for x in v]
    assert S.results_header(rows, none, results, R)["headline"] == "No analysis meets the decision rule, with or without borrowing."
    only_fp = [dict(x, meets=x["method_id"] == "FULL_POOL") for x in v]
    assert S.results_header(rows, only_fp, results, R)["headline"] == \
        "Only full pooling meets the decision rule; no borrowing method does; without borrowing it is not met."
    # an unjudged no-borrowing analysis is never reported as "not met"; full pooling alone can be judged
    failed_nb = [dict(r, status="failed") if r["method_id"] == "NO_BORROW" else r for r in rows]
    v_nb = [dict(x, meets=None) if x["method_id"] == "NO_BORROW" else x for x in v]
    assert S.results_header(failed_nb, v_nb, results, R)["headline"] == \
        "1 of 1 borrowing method meets the decision rule; the no-borrowing analysis could not be judged."
    v_fp = [dict(x, meets=None) if x["method_id"] == "NO_BORROW" else dict(x, meets=x["method_id"] == "FULL_POOL") for x in v]
    assert S.results_header(failed_nb, v_fp, results, R)["headline"] == \
        "Only full pooling meets the decision rule; no borrowing method does; the no-borrowing analysis could not be judged."
    only_fp_rows = [r for r in rows if r["method_id"] == "FULL_POOL"]
    only_fp_v = [dict(x, meets=True) for x in v if x["method_id"] == "FULL_POOL"]
    assert S.results_header(only_fp_rows, only_fp_v, results, R)["headline"] == \
        "Only full pooling meets the decision rule; the no-borrowing analysis could not be judged."
    assert S.results_header([], [], [], R) == {"headline": "No analysis could be judged against the decision rule.",
                                                "tiles": [], "cautions": []}


def test_display_text_names_methods_once_and_keeps_first_definition():
    t = "NO_BORROW 0 (ELIR definition, effective control prior); PS_SAM 133 (ELIR definition, effective control prior); SAM."
    assert S.display_text(t) == "No borrowing 0 (ELIR definition, effective control prior); PS-SAM prior 133; Self-adapting mixture (SAM) prior."
    assert S.adjustment_label("PSCL") == "PS-stratified" and S.adjustment_label("SAM") == "unadjusted"
    assert S.favours({"direction": "less"}) == ("favours treatment", "favours control")


def test_frequentist_level_is_independent_of_the_bayesian_cutoff():
    plan = {"decision_rules": [{"name": "superiority", "quantity": "risk_difference", "direction": "greater", "threshold": 0.0,
                                "probability": 0.975}]}
    rows = [{"config_id": "ttp", "method_id": "TEST_THEN_POOL", "status": "ok", "decision_probability": None}]
    results = [{"config_id": "ttp", "frequentist_decisions": [{"p_value": 0.038}]}]
    assert S.verdicts(rows, results, plan)[0]["meets"] is False                # default level 1 - 0.975
    assert S.verdicts(rows, results, plan, alpha=0.05)[0]["meets"] is True     # the analyst's own level
    assert S.run_signature(["SAM"], {}, 0.975, None, 0.025) != S.run_signature(["SAM"], {}, 0.975, None, 0.05)
    # the level the method page states is the one the verdict used
    assert S.frequentist_level(0.05, 0.975) == 0.05
    assert S.frequentist_level(None, 0.975) == pytest.approx(0.025)
    assert S.frequentist_level(None, None) is None


def test_analyst_values_start_from_the_example_and_the_analysts_value_wins():
    ds, d = _ds("synthetic_pscl_continuous_imbalanced_v1")    # continuous PS-SAM 1.2: delta required, the plan's margin
    plan = comparison_plan(ds, R, d)
    vals, src = S.initial_values(plan, ds)
    assert vals["PS_SAM"] == {"delta": pytest.approx(3.295)} and src["PS_SAM"] == "example"
    assert src["SAM"] == "example" and vals["SAM"]["delta"] == pytest.approx(3.295)
    assert S.value_source_note("unset", "PS_SAM", "continuous").startswith("not set")
    assert S.value_source_note("yours", "PS_SAM", "continuous") == "your value"
    assert S.value_source_note("example", "SAM", "continuous").startswith("prefilled example")
    # example values run as they are; a value the analyst enters replaces one, and the plan takes it
    opts = S.run_options(["SAM", "PS_SAM"], ["SAM", "PS_SAM"], vals, 0.975)
    assert opts["overrides"]["SAM"] == vals["SAM"]
    mine = S.run_options(["SAM", "PS_SAM"], ["PS_SAM"], {**vals, "PS_SAM": {"delta": 2.5}}, 0.975)
    assert mine["overrides"] == {"PS_SAM": {"delta": 2.5}} and mine["exclude"] == ["SAM"]
    ran = comparison_plan(ds, R, d, overrides=mine["overrides"], exclude=mine["exclude"], decision_probability=0.975)
    assert next(c for c in ran["configurations"] if c["method_id"] == "PS_SAM")["params"]["delta"] == 2.5
    # the assistant may propose it too: every analyst value is offered, set or not
    act = {"type": "set_value", "method_id": "PS_SAM", "param": "delta", "value": 2.5, "label": ""}
    assert S.check_actions([act], ["PS_SAM"], {m: {"param": next(iter(v))} for m, v in vals.items()})[0]["value"] == 2.5
    binary, d2 = _ds("synthetic_pscl_balanced_v1")             # binary: every analyst value has an example, except elastic q0
    vals2, src2 = S.initial_values(comparison_plan(binary, R, d2), binary)
    assert src2.pop("ELASTIC_PRIOR") == "required" and vals2["ELASTIC_PRIOR"] == {"q0": None}
    assert set(src2.values()) == {"example"}


def test_render_markdown_escapes_html_and_drops_unsafe_links():
    out = S.render_markdown("hello <img src=x onerror=alert(1)> **b** <script>alert(2)</script>")
    assert "<script" not in out and "<img" not in out and "<strong>b</strong>" in out
    links = S.render_markdown("[bad](javascript:alert(1)) [data](data:text/html;base64,AAAA) [ok](https://example.org)")
    assert links.count("<a ") == 1 and 'href="https://example.org"' in links
    assert "<table>" in S.render_markdown("| a | b |\n|---|---|\n| 1 | 2 |")
    assert S.render_markdown(None) == ""


def test_direction_context_holds_what_the_outcome_is_never_results():
    """The model that decides which way is better reads the outcome's description only, so the decision rule's side
    cannot depend on which arm looks better."""
    ctx = S.direction_context(endpoint="binary", outcome_name="  serious adverse event ", disease="rheumatoid arthritis",
                              file_name="sae.csv", other_columns=["age", "sex"], time_unit="months")
    assert set(ctx) == {"endpoint_type", "the_analysis_compares", "outcome", "disease_or_condition", "file_name",
                        "other_columns_in_the_table"}          # no time unit for a binary outcome, no counts or rates
    assert ctx["outcome"] == "serious adverse event" and "recorded as 1" in ctx["the_analysis_compares"]
    surv = S.direction_context(endpoint="survival", outcome_name="death", time_unit="months")
    assert surv["time_unit"] == "months" and surv["disease_or_condition"] == "(not given)"
    assert "time until the event" in surv["the_analysis_compares"]


def test_direction_reply_is_checked_and_unclear_answers_ask_the_analyst():
    from jsonschema import Draft202012Validator
    Draft202012Validator.check_schema(S.DIRECTION_SCHEMA)
    ok = S.check_direction_reply({"direction": "lower_is_better", "compared": " the proportion\nwith a  SAE ",
                                  "reason": "Harm.", "question": "leftover"})
    assert ok == {"direction": "lower_is_better", "compared": "the proportion with a SAE", "reason": "Harm.", "question": ""}
    unsure = S.check_direction_reply({"direction": "unsure", "compared": "", "reason": "", "question": ""})
    assert unsure["direction"] == "unsure" and unsure["question"]           # a question is always there to ask
    for bad in (None, "higher", {"direction": "up"}, {"direction": None}):
        assert S.check_direction_reply(bad)["direction"] == "unsure"
    assert S.direction_words("lower_is_better") == "lower is better" and S.direction_words("higher_is_better") == "higher is better"


def test_rule_text_names_a_binary_outcome_and_its_side():
    ds, d = _ds("synthetic_concordant_v1")
    ds["endpoint"].update(name="serious adverse event", direction="lower_is_better")
    plan = comparison_plan(ds, R, d)
    assert S.rule_text(plan, ds) == "P(treatment rate of serious adverse event lower than control) > 0.975"


def test_method_names_are_the_fields_names_without_package_or_status_words():
    """What the page shows for every registered method: no package or function names, no internal status words, and
    short labels that tell the methods apart (2026-11-29 name check: three reviewers and Codex)."""
    shown = {m: S.method_name(m, R) for m in R.ids()}
    for m, name in shown.items():
        low = name.lower()
        assert not any(w in low for w in ("psrwe", "psborrow2", "psbayesborrow", "provisional", "_")), (m, name)
    shorts = [S.METHOD_INFO[m]["short"] for m in S.METHOD_INFO]
    assert len(shorts) == len(set(shorts)), shorts
    assert S.METHOD_INFO["PP_FIXED"]["short"] == "Fixed power prior" and S.METHOD_INFO["SURV_EXNEX"]["short"] == "EXNEX (survival)"
    assert "probability that the two sets of controls agree" not in S.METHOD_INFO["DISCOUNT_PRIOR"]["how"]
    assert "test of whether" not in S.METHOD_INFO["SAM"]["how"]


# ---------------------------------------------------------------------------------------------- the plan in plain words
def test_sam_weight_reading_matches_samprior_lrt_and_ignores_the_sample_size():
    """The range where the SAM weight is above 1/2 is theta_h +- about delta/2 and the same for any number of current
    controls; the weight at an exact match equals SAMprior's LRT weight computed directly."""
    import numpy as np
    from scipy.stats import binom
    ds, _ = _ds("synthetic_pscl_imbalanced_v1")       # 132 / 300 historical, 50 current controls
    lo, hi, th, w0 = S.sam_weight_reading(ds, 0.10)
    assert th == pytest.approx(133 / 302)
    assert lo == pytest.approx(th - 0.05, abs=0.002) and hi == pytest.approx(th + 0.05, abs=0.002)

    def w(x, n, d):                                    # SAMprior::SAM_weight (LRT), binary
        r = max(binom.pmf(x, n, min(th + d, .99)), binom.pmf(x, n, max(th - d, .01))) / binom.pmf(x, n, th)
        return 1 / (1 + r)
    for n in (50, 200, 1000):                          # just inside / just outside the range, any n
        assert w(int(np.floor(hi * n)) - 1, n, 0.10) > 0.5 > w(int(np.ceil(hi * n)) + 1, n, 0.10)
    assert w0 == pytest.approx(1 / (1 + np.exp(-0.10 ** 2 / (2 * th * (1 - th) / 50))), abs=0.01)
    big = json.loads(json.dumps(ds)); big["current"]["control"]["n"] = 500
    assert S.sam_weight_reading(big, 0.10)[:3] == pytest.approx((lo, hi, th))     # the range does not move with n
    cont, _ = _ds("synthetic_pscl_continuous_imbalanced_v1")
    lo, hi, th, w0 = S.sam_weight_reading(cont, 2.0)
    assert hi - lo == pytest.approx(2.0) and (lo + hi) / 2 == pytest.approx(th)


def test_test_then_pool_range_is_where_the_engine_test_does_not_reject():
    from scipy.stats import fisher_exact
    ds, _ = _ds("synthetic_pscl_imbalanced_v1")
    X, N = ds["historical"][0]["x"], ds["historical"][0]["n"]
    for n in (50, 300):                                # the page gives counts: exact where a rounded rate is not
        big = json.loads(json.dumps(ds)); big["current"]["control"]["n"] = n
        lo, hi, ph = S.ttp_pooling_range(big)
        assert ph == pytest.approx(X / N)
        for x in range(n + 1):                         # the engine's two-sided Fisher exact test (TEST_THEN_POOL 2.0)
            pools = fisher_exact([[x, n - x], [X, N - X]]).pvalue > 0.05
            assert pools == (lo <= x <= hi)
    # Viele et al. (2014) Section 2.1: 65 of 100 historical responders, 200 current controls, alpha 0.10 -> 109 to 149
    viele = json.loads(json.dumps(ds))
    viele["historical"] = [{**ds["historical"][0], "x": 65, "n": 100}]; viele["current"]["control"]["n"] = 200
    assert S.ttp_pooling_range(viele, 0.10)[:2] == (109, 149)


def test_plan_guide_numbers_and_words():
    ds, _ = _ds("synthetic_pscl_imbalanced_v1")
    assert S.npp_share_when_rates_match(ds) == (162, 300)          # a0 about 0.54 even when the rates match
    assert S.plan_guide("TEST_THEN_POOL", ds) == {
        "does": "All or nothing: pools all external controls unless a test finds a difference.", "set": "test at 5%",
        "note": "Pools all of them if 15–29 of the 50 concurrent controls have the outcome."}
    assert S.plan_guide("NPP", ds)["note"] == "Never borrows all, even when the rates match; each external study gets its own discount."
    assert S.plan_guide("PSCL", ds, 40)["set"] == "up to 40 patients"
    assert S.plan_guide("SAM", ds, 0.15)["set"] == "δ = 0.15" and S.plan_guide("PS_SAM", ds, None)["set"] == "δ: method default"
    for mid in ("NPP", "SAM", "PS_SAM", "TEST_THEN_POOL", "PSCL", "RMAP", "SURV_EXNEX", "PP_FIXED", "COMMENSURATE",
                "DISCOUNT_PRIOR", "ADJ_REG"):
        g = S.plan_guide(mid, ds)
        assert g["does"] and len(g["does"].split()) <= 16                       # one short line each
        assert g["note"] is None or len(g["note"].split()) <= 16
    assert S.value_meaning("SAM", "delta", 0.10, ds) == "10 points: borrows mostly if 20–24 of the 50 concurrent controls have the outcome."
    assert S.value_meaning("PS_SAM", "delta", 0.10, ds) == "10 points; works like SAM around the informative prior's mean (re-weighted external controls plus Beta(1, 1))."
    assert S.field_label("SAM", "delta", "binary") == "δ, clinically significant difference in the control rate"
    assert [m for m, _ in S.benchmark_lines(ds)] == ["NO_BORROW", "FULL_POOL"]
    assert S.inference_word("PSCL") == "Frequentist" and S.inference_word("SAM") == "Bayesian" and S.inference_word("NO_BORROW") is None
    assert S.covariate_chip("PS_SAM") == "adjusts for covariates" and S.covariate_chip("SAM") is None


def test_delta_explainer_escapes_the_endpoint_name():
    from dynborrow.app import studio as St
    html = str(St.delta_details("SAM", "continuous", S.value_hint("SAM", "delta", {
        "endpoint": {"type": "continuous", "name": "<img src=x onerror=alert(1)>"}, "historical": [], "current": {}})))
    assert "<img" not in html and "&lt;img" in html


def test_sam_delta_line_with_several_studies_waits_for_the_map_mean():
    """SAM 2.0: two or more historical studies take the MAP prior, whose mean is known only after the fit, so the delta
    line gives the band around it in words, not counts from the pooled data."""
    ds, _ = _ds("synthetic_concordant_v1")             # 3 historical studies
    line = S.delta_reading("SAM", 0.1, ds)
    assert "MAP prior's mean" in line and "concurrent controls have the outcome" not in line
    one, _ = _ds("synthetic_pscl_imbalanced_v1")       # one study: the counts from that study, as before
    assert "concurrent controls have the outcome" in S.delta_reading("SAM", 0.1, one)


def test_delta_reading_survives_extreme_values_and_missing_counts():
    """Valid but extreme values must not break the page: large arms, delta near 1 or near 0, clipped alternatives, and
    historical summaries without a patient count."""
    cont, _ = _ds("synthetic_pscl_continuous_imbalanced_v1")
    big = json.loads(json.dumps(cont)); big["current"]["control"].update(n=6000, sd=1)
    assert S.sam_weight_reading(big, 0.5)[3] == pytest.approx(1.0)
    assert S.value_meaning("SAM", "delta", 6.0, cont)
    ds, _ = _ds("synthetic_pscl_imbalanced_v1")
    b = json.loads(json.dumps(ds)); b["current"]["control"]["n"] = 1000
    for d in (0.49, 1.0, 1e-20, 1e-7):
        S.value_meaning("SAM", "delta", d, b)          # no exception
    low = json.loads(json.dumps(ds)); low["historical"][0].update(x=9, n=98); low["current"]["control"].update(n=10, x=1)
    lo, hi, th, w0 = S.sam_weight_reading(low, 0.4)    # theta_h = 0.1: the lower alternative is clipped at 0.01
    assert th == pytest.approx(0.1) and 0 <= lo < th < hi <= 1 and 0.5 < w0 < 0.9
    surv, _ = _ds("synthetic_survival_v1")
    s2 = json.loads(json.dumps(surv))
    for h in s2["historical"][1:]:
        h.pop("n", None)
    assert "all the external data" in dict(S.benchmark_lines(s2))["FULL_POOL"]


def test_ranges_shown_are_exact_counts_or_precise_enough():
    """The counts in the SAM reading are exactly those with weight above 1/2; a continuous pooling range keeps enough
    decimals that a mean shown outside it is not pooled."""
    from scipy.stats import binom, norm
    ds, _ = _ds("synthetic_pscl_imbalanced_v1")
    tiny = json.loads(json.dumps(ds)); tiny["historical"][0].update(x=1, n=98); tiny["current"]["control"].update(n=3000, x=43)
    lo, hi, th, _ = S.sam_weight_reading(tiny, 0.10)
    a, b = S._count_range(lo, hi, 3000)

    def w(x):
        r = max(binom.pmf(x, 3000, min(th + .1, .99)), binom.pmf(x, 3000, max(th - .1, .01))) / binom.pmf(x, 3000, th)
        return 1 / (1 + r)
    assert w(a - 1) < 0.5 < w(a) and w(b) > 0.5 > w(b + 1)
    assert f"if {a}–{b} of the 3000 concurrent controls" in S.value_meaning("SAM", "delta", 0.10, tiny)
    cont, _ = _ds("synthetic_pscl_continuous_imbalanced_v1")
    c2 = json.loads(json.dumps(cont))
    c2["current"]["control"].update(n=50, sd=1.0); c2["historical"] = [{"study_id": "H", "n": 300, "mean": 100.4, "sd": 1.0}]
    note = S.plan_guide("TEST_THEN_POOL", c2)["note"]
    assert "between about 100.101 and 100.699" in note
    se = (1 / 50 + 1 / 300) ** 0.5
    assert 2 * norm.sf(abs(100.9 - 100.4) / se) < 0.05      # 100.9 is outside the range shown and is not pooled


def test_count_range_leaves_out_ties_and_huge_delta_does_not_break():
    ds, _ = _ds("synthetic_pscl_imbalanced_v1")
    sym = json.loads(json.dumps(ds)); sym["historical"][0].update(x=44, n=98)      # theta_h = 0.45: symmetric at 25/50
    lo, hi, th, _ = S.sam_weight_reading(sym, 0.10)
    assert th == pytest.approx(0.45) and S._count_range(lo, hi, 50) == (20, 24)
    tie = json.loads(json.dumps(ds)); tie["historical"][0].update(x=48, n=98); tie["current"]["control"]["n"] = 10
    lo, hi, _, _ = S.sam_weight_reading(tie, 0.02)
    assert S._count_range(lo, hi, 10) is None                                   # 5/10 has weight exactly 1/2
    assert "between about" in S.value_meaning("SAM", "delta", 0.02, tie)
    cont, _ = _ds("synthetic_pscl_continuous_imbalanced_v1")
    assert S.sam_weight_reading(cont, 1e155)[3] == 1.0
    assert S.value_meaning("SAM", "delta", 1e155, cont)


def test_extreme_continuous_sds_do_not_break_the_page():
    crohn, _ = _ds("rbest_crohn")
    for sd in (1e-162, 1e155):
        d = json.loads(json.dumps(crohn)); d["historical"] = d["historical"][:1]; d["current"]["control"]["sd"] = sd
        S.value_meaning("SAM", "delta", 2.0, d)
        S.plan_guide("TEST_THEN_POOL", d)
        S.plan_guide("SAM", d, 2.0)


# ---------------------------------------------------------------------------------------------- data check before borrowing
def test_wilson_matches_the_data_plots():
    from dynborrow.app.views import wilson as plot_wilson
    for x, n in [(0, 10), (1, 6), (22, 50), (132, 300), (10, 10)]:
        assert S.wilson(x, n) == pytest.approx(plot_wilson(x, n), abs=1e-7)


@pytest.mark.parametrize("x1,n1,x2,n2,lo,hi", [        # Newcombe (1998) Stat Med 17:873, Table II, method 10
    (56, 70, 48, 80, 0.0524, 0.3339), (9, 10, 3, 10, 0.1705, 0.8090), (6, 7, 2, 7, 0.0582, 0.8062),
    (5, 56, 0, 29, -0.0381, 0.1926), (0, 10, 0, 20, -0.1611, 0.2775), (0, 10, 0, 10, -0.2775, 0.2775),
    (10, 10, 0, 20, 0.6791, 1.0000), (10, 10, 0, 10, 0.6075, 1.0000)])
def test_newcombe_difference_matches_the_published_table(x1, n1, x2, n2, lo, hi):
    d, l, u = S.newcombe_difference(x1, n1, x2, n2)
    assert d == pytest.approx(x1 / n1 - x2 / n2)
    assert (round(l, 4), round(u, 4)) == (lo, hi)


def _pwe_mle_by_optimizer(eh, th, ec, tc):
    """The full Poisson likelihood (free hazard per interval, one log hazard ratio), maximized numerically."""
    import numpy as np
    from scipy.optimize import minimize
    keep = [k for k in range(len(eh)) if th[k] > 0 and tc[k] > 0]
    eh, th, ec, tc = (np.array([v[k] for k in keep], float) for v in (eh, th, ec, tc))

    def nll(par):
        b, loglam = par[0], par[1:]
        lam = np.exp(loglam)
        return -(np.sum(eh * (loglam + b) - lam * np.exp(b) * th) + np.sum(ec * loglam - lam * tc))
    start = np.concatenate([[0.0], np.log((eh + ec + 0.5) / (th + tc))])
    r = minimize(nll, start, method="BFGS", options={"gtol": 1e-10})
    return r.x[0]


def test_pwe_hazard_ratio_is_the_poisson_maximum_likelihood():
    import math
    ds, _ = _ds("synthetic_survival_v1")
    cc, hs, pooled = S._survival_groups(ds)
    hr, lo, hi = S.pwe_hazard_ratio(pooled["interval_events"], pooled["interval_exposure"],
                                    cc["interval_events"], cc["interval_exposure"])
    b = _pwe_mle_by_optimizer(pooled["interval_events"], pooled["interval_exposure"], cc["interval_events"], cc["interval_exposure"])
    assert math.log(hr) == pytest.approx(b, abs=1e-6)
    # Wald interval from the profile information: the curvature of the profile log-likelihood at the maximum
    def prof(beta):
        psi = math.exp(beta)
        return sum(dh * beta - (dh + dc) * math.log(psi * th + tc)
                   for dh, th, dc, tc in zip(pooled["interval_events"], pooled["interval_exposure"], cc["interval_events"], cc["interval_exposure"]))
    h = 1e-4
    info = -(prof(b + h) - 2 * prof(b) + prof(b - h)) / h ** 2
    se = 1 / math.sqrt(info)
    assert (math.log(lo), math.log(hi)) == pytest.approx((b - S.Z95 * se, b + S.Z95 * se), abs=1e-5)
    # identical groups: ratio 1; no events in one group: no estimate
    assert S.pwe_hazard_ratio([3, 4], [10, 12], [3, 4], [10, 12])[0] == pytest.approx(1.0)
    assert S.pwe_hazard_ratio([0, 0], [10, 12], [3, 4], [10, 12]) is None
    assert S.pwe_hazard_ratio([3, 4], [10, 0], [3, 0], [0, 12]) is None      # no interval both groups were followed in


def test_outcome_check_binary_by_hand():
    ds, _ = _ds("synthetic_conflict_v1")          # your controls 8 / 30; history 47 + 41 + 55 = 143 / 300
    oc = S.outcome_check(ds)
    d, lo, hi = S.newcombe_difference(143, 300, 8, 30)
    assert (oc["rate_control"], oc["rate_history"]) == (8 / 30, 143 / 300)
    assert (oc["difference"], oc["lower"], oc["upper"]) == (d, lo, hi)
    assert oc["better"] == "historical"
    assert oc["headline"] == "The external controls did better than the concurrent controls by 21.0 percentage points."
    assert [t["value"] for t in oc["tiles"]] == ["26.7%", "47.7%", "+21.0 points"]
    assert oc["tiles"][2]["sub"] == f"95% CI +{100 * lo:.1f} to +{100 * hi:.1f} (Newcombe)"
    assert oc["notes"] == ["Full pooling would pull the concurrent control rate toward the external 47.7%, so the treatment would look worse."]
    # the same counts with a lower rate being better: the history did worse, and borrowing flatters the treatment
    low = json.loads(json.dumps(ds)); low["endpoint"]["direction"] = "lower_is_better"
    ol = S.outcome_check(low)
    assert ol["better"] == "yours" and "did worse than the concurrent controls" in ol["headline"] and ol["notes"][0].endswith("would look better.")


def test_outcome_check_equal_rates_and_small_arms():
    ds, _ = _ds("synthetic_pscl_imbalanced_v1")    # 22 / 50 and 132 / 300: both 44%
    oc = S.outcome_check(ds)
    assert oc["better"] is None and oc["headline"] == "The external controls had the same rate as the concurrent controls (44.0%)."
    assert oc["tiles"][2]["value"] == "0.0 points"
    assert oc["notes"] == ["The interval includes 0, but with 50 controls that does not show the two groups are alike."]
    tiny, _ = _ds("rbest_as_placebo")              # 1 of 6 controls
    ot = S.outcome_check(tiny)
    assert ot["lower"] < 0 < ot["upper"] and any("with 6 controls" in n for n in ot["notes"])


def test_outcome_check_continuous_by_hand():
    import math
    ds, _ = _ds("rbest_crohn")                     # lower is better
    hs = ds["historical"]; cc = ds["current"]["control"]
    w = [h["n"] / h["sd"] ** 2 for h in hs]
    m_h = sum(wi * h["mean"] for wi, h in zip(w, hs)) / sum(w)
    se = math.sqrt(1 / sum(w) + cc["sd"] ** 2 / cc["n"])
    oc = S.outcome_check(ds)
    assert oc["mean_history"] == pytest.approx(m_h) and oc["difference"] == pytest.approx(m_h - cc["mean"])
    assert (oc["lower"], oc["upper"]) == pytest.approx((m_h - cc["mean"] - S.Z95 * se, m_h - cc["mean"] + S.Z95 * se))
    assert oc["in_sd"] == pytest.approx((m_h - cc["mean"]) / cc["sd"])
    assert oc["better"] == "yours"                 # the history's mean is higher and lower is better
    assert oc["headline"].startswith("The external controls did worse than the concurrent controls by 18.3 (0.29 of the concurrent controls' SD)")
    assert oc["notes"][0] == "Full pooling would pull the concurrent control mean toward the external -44.8, so the treatment would look better."
    same = json.loads(json.dumps(ds))                   # identical means: precision weighting must not invent a difference
    same["current"]["control"] = {"n": 10, "mean": 10.3, "sd": 10}
    same["historical"] = [{"study_id": "H", "arm": "control", "n": 10, "mean": 10.3, "sd": 10}]
    os_ = S.outcome_check(same)
    assert os_["better"] is None and os_["headline"].startswith("The external controls had about the same mean as the concurrent controls")
    assert not any(n.startswith("Full pooling") for n in os_["notes"])


def test_outcome_check_survival():
    import math

    from dynborrow.survival import default_t_star, pwe_rmst
    ds, _ = _ds("synthetic_survival_v1")
    oc = S.outcome_check(ds)
    cc = ds["current"]["control"]; hs = ds["historical"]
    t = default_t_star(ds)[0]
    br = ds["endpoint"]["time_breaks"]
    k = len(br) - 1
    rh = [sum(h["interval_events"][j] for h in hs) for j in range(k)]; eh = [sum(h["interval_exposure"][j] for h in hs) for j in range(k)]
    rm_c = pwe_rmst(t, [r / e for r, e in zip(cc["interval_events"], cc["interval_exposure"])], br)
    rm_h = pwe_rmst(t, [r / e for r, e in zip(rh, eh)], br)
    rm_p = pwe_rmst(t, [(r + a) / (e + b) for r, e, a, b in zip(cc["interval_events"], cc["interval_exposure"], rh, eh)], br)
    assert (oc["t_star"], oc["rmst_control"], oc["rmst_history"], oc["rmst_full_pooling"]) == pytest.approx((t, rm_c, rm_h, rm_p))
    assert oc["events_control"] == 34 and oc["events_history"] == sum(rh)
    assert oc["better"] == "historical" and rm_h > rm_c                 # longer RMST, and longer is better here
    assert oc["headline"] == f"The external controls did better than the concurrent controls: RMST {rm_h - rm_c:.1f} months longer."
    assert oc["tiles"][1]["sub"] == f"RMST up to {t:.3g} months · {sum(rh)} events in 470 · 3 studies pooled"
    assert oc["notes"][0] == f"Full pooling would move the concurrent control RMST to {rm_p:.1f} months, so the treatment would look worse."
    assert any("34 events in the concurrent controls" in n for n in oc["notes"]) and not any("cross" in n for n in oc["notes"])
    assert math.log(oc["hazard_ratio"]) < 0
    none = json.loads(json.dumps(ds))
    for h in none["historical"]:
        h["interval_events"] = [0] * len(h["interval_events"])
    on = S.outcome_check(none)
    assert on["hazard_ratio"] is None and on["tiles"][2]["value"] == "—" and on["better"] == "historical"   # no events at all
    no_n = json.loads(json.dumps(ds)); no_n["historical"][1].pop("n")    # a study given without its size
    assert S.outcome_check(no_n)["tiles"][1]["sub"] == f"RMST up to {t:.3g} months · {sum(rh)} events · 3 studies pooled"


def _crossing(ds, cur, hist, breaks=(0, 1, 10), followup=10):
    x = json.loads(json.dumps(ds))
    x["endpoint"]["time_breaks"] = list(breaks)
    for arm in ("treatment", "control"):
        x["current"][arm].update(interval_events=list(cur[0]), interval_exposure=list(cur[1]), max_followup=followup, n=100,
                                 events=sum(cur[0]))
    x["historical"] = [{"study_id": "H", "arm": "control", "format": "interval_summary", "n": 100,
                        "interval_events": list(hist[0]), "interval_exposure": list(hist[1])}]
    return x


def test_survival_direction_follows_rmst_when_hazards_cross():
    ds, _ = _ds("synthetic_survival_v1")
    # Codex's example: a common hazard ratio below 1, yet full pooling lowers the control RMST, so the treatment looks better
    x = _crossing(ds, ([10, 40], [95, 610]), ([30, 10], [85, 580]))
    oc = S.outcome_check(x)
    assert oc["hazard_ratio"] < 1 and oc["rmst_history"] < oc["rmst_control"] and oc["rmst_full_pooling"] < oc["rmst_control"]
    assert oc["better"] == "yours" and oc["headline"].startswith("The external controls did worse than the concurrent controls: RMST")
    assert oc["notes"][0].endswith("so the treatment would look better.")
    assert "The hazards cross: the hazard ratio and the RMST point different ways." in oc["notes"]
    # the other crossing: a hazard ratio above 1 (no early events in the history) while full pooling raises the control RMST
    oy = S.outcome_check(_crossing(ds, ([10, 40], [95, 610]), ([0, 45], [99, 500])))
    assert oy["hazard_ratio"] > 1 and oy["rmst_full_pooling"] > oy["rmst_control"] and oy["rmst_history"] > oy["rmst_control"]
    assert oy["better"] == "historical" and oy["notes"][0].endswith("so the treatment would look worse.")
    assert "The hazards cross: the hazard ratio and the RMST point different ways." in oy["notes"]


def test_survival_check_does_not_depend_on_the_time_unit():
    ds, _ = _ds("synthetic_survival_v1")

    def one_interval(scale):
        x = json.loads(json.dumps(ds))
        x["endpoint"].update(time_breaks=[0, 10 * scale], time_unit="days" if scale == 1 else "years")
        for arm in ("treatment", "control"):
            x["current"][arm].update(n=100, events=50, interval_events=[50], interval_exposure=[550 * scale], max_followup=10 * scale)
        x["historical"] = [{"study_id": "H", "arm": "control", "format": "interval_summary", "n": 100, "interval_events": [10],
                            "interval_exposure": [950 * scale]}]
        return S.outcome_check(x)
    days, years = one_interval(1), one_interval(1 / 365.25)
    assert days["better"] == years["better"] == "historical"
    assert "hardly" not in years["notes"][0] and years["notes"][0].endswith("would look worse.")
    assert years["headline"].startswith("The external controls did better than the concurrent controls: RMST 0.00") and "0.0 years" not in years["headline"]

    def close(scale):                                   # RMSTs 9.063 and 9.105 days apart by 0.4% of t*: about the same
        x = json.loads(json.dumps(ds))
        x["endpoint"].update(time_breaks=[0, 10 * scale])
        for arm in ("treatment", "control"):
            x["current"][arm].update(n=100, events=10, interval_events=[10], interval_exposure=[500 * scale], max_followup=10 * scale)
        x["historical"] = [{"study_id": "H", "arm": "control", "format": "interval_summary", "n": 100, "interval_events": [10],
                            "interval_exposure": [525 * scale]}]
        return S.outcome_check(x)
    for scale in (1, 24, 1 / 365.25):
        o = close(scale)
        assert o["better"] is None and "about the same" in o["headline"] and o["notes"][0].startswith("Full pooling would hardly change")


def test_outcome_check_huge_sd_and_tiny_exposure():
    ds, _ = _ds("rbest_crohn")
    big = json.loads(json.dumps(ds)); big["current"]["control"]["sd"] = 1e155
    ob = S.outcome_check(big)
    assert ob is not None and math.isfinite(ob["se"]) and ob["lower"] < 0 < ob["upper"]
    hist = json.loads(json.dumps(ds))                   # a huge historical sd: the comparison stays, with a huge interval
    hist["current"] = {"treatment": {"n": 10, "mean": 0, "sd": 1}, "control": {"n": 10, "mean": 0, "sd": 1}}
    hist["historical"] = [{"study_id": "H", "arm": "control", "n": 10, "mean": 1, "sd": 1e155}]
    oh = S.outcome_check(hist)
    assert oh["difference"] == pytest.approx(1) and oh["se"] == pytest.approx(1e155 / math.sqrt(10), rel=1e-9)
    for args in (([1], [1], [1], [1e-310]), ([1], [1e-310], [1], [1])):      # either group with a tiny exposure
        assert S.pwe_hazard_ratio(*args) is not None
    sv, _ = _ds("synthetic_survival_v1")
    tiny = json.loads(json.dumps(sv))
    tiny["endpoint"]["time_breaks"] = [0, 1]
    for arm in ("treatment", "control"):
        tiny["current"][arm].update(n=1, events=1, interval_events=[1], interval_exposure=[1], max_followup=1)
    tiny["historical"] = [{"study_id": "H", "arm": "control", "format": "interval_summary", "n": 1, "interval_events": [1],
                           "interval_exposure": [1e-310]}]
    assert S.outcome_check(tiny)["tiles"][2]["value"] == "∞"


def test_survival_without_historical_follow_up_to_t_star():
    ds, _ = _ds("synthetic_survival_v1")
    x = json.loads(json.dumps(ds))
    x["endpoint"]["time_breaks"] = [0, 5, 10, 15]
    for arm in ("treatment", "control"):
        x["current"][arm].update(n=100, events=40, interval_events=[10, 20, 10], interval_exposure=[475, 400, 325], max_followup=15)
    x["historical"] = [{"study_id": "H", "arm": "control", "format": "interval_summary", "n": 100, "interval_events": [20, 9, 0],
                        "interval_exposure": [475, 400, 0]}]
    oc = S.outcome_check(x)
    assert oc["rmst_history"] is None and oc["better"] is None
    assert oc["headline"] == f"Hazard ratio {oc['hazard_ratio']:.2f}, external / concurrent; the external controls were not followed up to 15 months."
    assert oc["rmst_full_pooling"] < oc["rmst_control"] and oc["notes"][0].endswith("so the treatment would look better.")
    assert oc["tiles"][1]["sub"].endswith("not followed up to 15 months")


def test_pwe_hazard_ratio_wide_interval_does_not_overflow():
    import math
    hr, lo, hi = S.pwe_hazard_ratio([1, 0], [1, 1e6], [0, 1], [1e6, 1])
    assert hr == pytest.approx(1.0) and lo == 0.0 and math.isinf(hi)


def test_survival_curve_follows_the_interval_hazards():
    import math
    x, y = S.survival_curve({"interval_events": [2, 3], "interval_exposure": [10, 30]}, [0, 5, 10], steps=5)
    assert x[0] == 0 and y[0] == 1
    assert y[5] == pytest.approx(math.exp(-0.2 * 5)) and y[-1] == pytest.approx(math.exp(-0.2 * 5 - 0.1 * 5))
    xu, _ = S.survival_curve({"interval_events": [2, 3], "interval_exposure": [10, 30]}, [0, 5, 10], until=7.5)
    assert max(xu) == pytest.approx(7.5)
    xz, _ = S.survival_curve({"interval_events": [2, 0], "interval_exposure": [10, 0]}, [0, 5, 10])
    assert max(xz) == pytest.approx(5)


@pytest.mark.parametrize("name", ["synthetic_pscl_balanced_v1", "synthetic_pscl_imbalanced_v1", "synthetic_pscl_poor_overlap_v1",
                                  "synthetic_pscl_continuous_imbalanced_v1", "synthetic_pscl_imbalanced_drift_v1"])
def test_covariate_check_matches_the_screening_and_the_raw_rows(name):
    import pandas as pd
    ds, d = _ds(name)
    cov = S.covariate_check(ds, d)
    a = assess_covariates(ds, d)
    assert [round(r["smd"], 4) for r in cov["rows"]] == [b["smd"] for b in a["balance"]]
    assert round(cov["c_statistic"], 4) == a["propensity"]["c_statistic"]
    assert round(cov["outside_current_range"], 4) == a["propensity"]["external_outside_current_range"]
    raw = pd.read_csv(d / ds["participant_level"]["path"])
    trt = raw[(raw.source == "current") & (raw.arm == "treatment")]
    ctl = raw[(raw.source == "current") & (raw.arm == "control")]
    ext = raw[(raw.source == "historical") & (raw.arm == "control")]
    assert cov["n"] == {"treatment": len(trt), "control": len(ctl), "historical": len(ext)}
    assert sum(cov["ps_histogram"]["current"]) == len(trt) + len(ctl) and sum(cov["ps_histogram"]["historical"]) == len(ext)
    for r in cov["rows"]:
        c = r["covariate"]
        assert r["treatment"]["mean"] == pytest.approx(trt[c].mean()) and r["historical"]["mean"] == pytest.approx(ext[c].mean())
        if r["type"] == "continuous":
            assert r["control"]["sd"] == pytest.approx(ctl[c].std(ddof=1))
            cur = pd.concat([trt[c], ctl[c]])
            assert r["variance_ratio"] == pytest.approx(ext[c].var(ddof=1) / cur.var(ddof=1))
        else:
            assert r["control"]["sd"] is None and r["variance_ratio"] is None
    flagged = [b["covariate"] for b in a["balance"] if abs(b["smd"]) >= 0.1]
    assert sorted(cov["flagged"]) == sorted(flagged)
    assert cov["tiles"][1]["value"] == f"{len(flagged)} of {len(cov['rows'])}"
    assert len(cov["headline"].split()) <= 16


def test_covariate_check_needs_patient_level_covariates():
    for name in ("synthetic_survival_v1", "synthetic_conflict_v1", "rbest_crohn"):
        ds, d = _ds(name)
        assert S.covariate_check(ds, d) is None


def test_covariate_headlines():
    ds, d = _ds("synthetic_pscl_poor_overlap_v1")
    cov = S.covariate_check(ds, d)
    assert cov["headline"] == "The external controls differ on all 4 covariates, most on x2."
    assert cov["tiles"][2]["tone"] == "warn" and any(n.startswith("Overlap is limited") for n in cov["notes"])
    bal, d2 = _ds("synthetic_pscl_balanced_v1")
    assert S.covariate_check(bal, d2)["headline"] == "The external controls differ on x3, x1 and x2."


def test_covariate_check_negligible_undefined_and_spread(tmp_path):
    import pandas as pd
    bal, d = _ds("synthetic_pscl_balanced_v1")
    one = json.loads(json.dumps(bal)); one["participant_level"]["columns"]["covariates"] = ["x4"]       # |SMD| 0.02
    cov = S.covariate_check(one, d)
    assert cov["headline"] == "The external controls match the current trial in the mean of the covariate." and cov["tiles"][0]["tone"] == "good"
    assert cov["tiles"][2]["sub"].startswith("0.5 = not separated, 1 = completely")
    # one historical control and constant covariates: no standard deviation, so no SMD (not an infinite one)
    rows = pd.read_csv(d / bal["participant_level"]["path"])
    tiny = pd.concat([rows[(rows.source == "current") & (rows.arm == "treatment")].head(2),
                      rows[(rows.source == "current") & (rows.arm == "control")].head(2),
                      rows[(rows.source == "historical") & (rows.arm == "control")].head(1)])
    for c in ("x1", "x2"):
        tiny[c] = 50.0
    for c in ("x3", "x4"):
        tiny[c] = 1
    tiny.to_csv(tmp_path / bal["participant_level"]["path"], index=False)
    ct = S.covariate_check(bal, tmp_path)
    assert all(math.isnan(r["smd"]) for r in ct["rows"]) and ct["flagged"] == []
    assert ct["headline"] == "The covariate differences cannot be worked out: too few patients in a group."
    assert ct["tiles"][0]["value"] == "—" and ct["tiles"][1]["value"] == "0 of 4"
    # spreads: the poor-overlap example shrinks the external spread (x0.6)
    po, d2 = _ds("synthetic_pscl_poor_overlap_v1")
    cp = S.covariate_check(po, d2)
    outside = [r["covariate"] for r in cp["rows"] if r["variance_ratio"] is not None and not 0.5 <= r["variance_ratio"] <= 2]
    assert outside and any("differ" in n and "spread" in n for n in cp["notes"])


def test_variance_ratio_when_only_the_history_varies():
    assert S._variance_ratio(0.0, 4.0, False) == math.inf and S._variance_ratio(0.0, 0.0, False) is None
    assert S._variance_ratio(float("nan"), 1.0, False) is None and S._variance_ratio(2.0, 1.0, True) is None
    assert S._variance_ratio(2.0, 1.0, False) == 0.5


def test_love_plot_shows_infinite_differences():
    from dynborrow.app import studio
    cov = {"rows": [{"covariate": "a", "smd": 0.3}, {"covariate": "b", "smd": math.inf}, {"covariate": "c", "smd": math.nan}]}
    tr = studio.love_fig(cov).data[0]
    assert list(tr.y) == ["a", "b"] and tr.x[1] > tr.x[0] and list(tr.marker.symbol) == ["circle", "triangle-right"]


def test_love_plot_keeps_names_apart():
    from dynborrow.app import studio
    cov = {"rows": [{"covariate": "age<65", "smd": 0.3}, {"covariate": "age>65", "smd": -0.2}, {"covariate": "x&y", "smd": 0.05}]}
    ys = list(studio.love_fig(cov).data[0].y)
    assert len(set(ys)) == 3 and "age&lt;65" in ys and "x&amp;y" in ys


def test_data_check_figures_build_for_every_example():
    from dynborrow.app import studio
    for p in sorted((EXAMPLES_DIR / "datasets").glob("*.json")):
        ds = json.loads(p.read_text())
        fig, cap = studio.control_fig(ds)
        assert fig is not None and cap
        cov = S.covariate_check(ds, p.parent)
        if cov:
            assert len(studio.love_fig(cov).data[0].x) == len(cov["rows"])
            assert len(studio.overlap_fig(cov).data) == 2
        oc = S.outcome_check(ds)
        assert oc and len(oc["tiles"]) == 3 and len(oc["headline"].split()) <= 20


# ---------------------------------------------------------------------------------------------- results by the plan's rule

FIX = Path(__file__).parent / "fixtures" / "studio_run_pscl_balanced"     # a Studio run of synthetic_pscl_balanced_v1, 2026-11-29


def _fixture_run():
    plan = json.loads((FIX / "plan.json").read_text())
    results = [json.loads((FIX / f"{c['config_id']}.result.json").read_text()) for c in plan["configurations"]]
    ds, d = _ds("synthetic_pscl_balanced_v1")
    rows = comparison_table(results, plan, ds, R)
    v = S.verdicts(rows, results, plan, alpha=0.025)
    chk = SR.run_checks(S.covariate_check(ds, d), S.outcome_check(ds), rows, results, R)
    return plan, results, rows, v, chk


def test_acceptance_numbers_of_the_checklist():
    """implementation_checklist.md (2026-11-29), synthetic_pscl_balanced_v1 with NPP, SAM (δ 0.15), test-then-pool, PSCL,
    PS-SAM and the two benchmarks."""
    plan, results, rows, v, chk = _fixture_run()
    st = {c["key"]: c for c in chk["checks"]}
    assert st["covariates"]["status"] == "Attention" and "x3" in st["covariates"]["line"] and "0.49" in st["covariates"]["line"]
    assert st["balance"]["status"] == "Fail" and "0.51" in st["balance"]["line"] and "0.11" in st["balance"]["line"]
    assert st["overlap"]["status"] == "Attention" and "143 of 300" in st["overlap"]["line"] and "48%" in st["overlap"]["line"]
    assert st["convergence"]["status"] == "Not applicable" and st["type1"]["status"] == "Not run"
    assert st["control_outcome"]["status"] == "Info"
    assert chk["failed"] == {"pscl_a40": ["balance"], "ps_sam": ["balance"]}
    sam = SR.rule_outcome("sam", v, chk["failed"])
    assert sam["key"] == "not_met" and round(sam["verdict"]["value"], 3) == 0.964
    assert SR.headline(sam, "SAM (δ 0.15)") == "Primary analysis SAM (δ 0.15) does not meet the decision rule: no claim of benefit."
    line = SR.sensitivity_line("sam", rows, v, chk["failed"], R)
    assert line == ("Sensitivity analyses: 2 of 4 meet the rule (PSCL, PS-SAM, each with a failed check). "
                    "No borrowing does not meet it (0.967).")
    for prim in ("ps_sam", "pscl_a40"):          # met, but a failed check on the primary's own row: discuss
        assert SR.rule_outcome(prim, v, chk["failed"])["key"] == "discuss"
    for prim in ("npp", "test_then_pool"):
        assert SR.rule_outcome(prim, v, chk["failed"])["key"] == "not_met"
    cards = SR.scorecard(rows, v, "sam", chk["failed"], plan, R)
    assert [c["role"] for c in cards] == ["Primary"] + ["Sensitivity"] * 4 + ["Benchmark"] * 2
    assert [c["config_id"] for c in cards][1:5] == ["npp", "pscl_a40", "ps_sam", "test_then_pool"]      # plan order
    by = {c["config_id"]: c for c in cards}
    assert by["ps_sam"]["tag"] == "met · check failed" and by["pscl_a40"]["warn"] == ["balance"]
    assert by["pscl_a40"]["ess"] is None and by["test_then_pool"]["ess"] is None       # frequentist: no prior ESS
    assert by["sam"]["name"] == "SAM (δ 0.15)" and by["pscl_a40"]["name"] == "PSCL (up to 40 patients)"


def test_rule_table_branches_and_frequentist_primary():
    rows = [{"config_id": "a", "status": "ok", "kind": "probability", "value": 0.99, "meets": True},
            {"config_id": "b", "status": "ok", "kind": "p_value", "value": 0.01, "meets": True},
            {"config_id": "c", "status": "ok", "kind": "probability", "value": 0.5, "meets": False},
            {"config_id": "d", "status": "failed", "kind": None, "value": None, "meets": None},
            {"config_id": "e", "status": "ok", "kind": None, "value": None, "meets": None}]
    assert SR.rule_outcome("a", rows, {})["key"] == "holds"
    assert SR.rule_outcome("b", rows, {})["key"] == "holds"                       # a frequentist primary analysis
    assert SR.rule_outcome("a", rows, {"a": ["convergence"]})["key"] == "discuss"
    assert SR.rule_outcome("a", rows, {"z": ["balance"]})["key"] == "holds"       # a failed check elsewhere changes nothing
    assert SR.rule_outcome("c", rows, {"c": ["balance"]})["key"] == "not_met"
    assert SR.rule_outcome("d", rows, {})["key"] == "no_result" and SR.rule_outcome("e", rows, {})["key"] == "no_result"
    assert "failed: no conclusion" in SR.headline(SR.rule_outcome("d", rows, {}), "X")
    assert "could not be judged" in SR.headline(SR.rule_outcome("e", rows, {}), "X")
    assert SR.rule_outcome(None, rows, {})["key"] == "no_result"


def _mcmc_result(cid, rhat=None, div=0, warnings=()):
    b = {"conflict_diagnostics": {}}
    if rhat is not None:
        b["conflict_diagnostics"].update(max_rhat=rhat, divergent_transitions=div)
    return {"config_id": cid, "method_id": "COMMENSURATE", "status": "ok", "warnings": list(warnings), "borrowing": b,
            "estimates": {"p_control": {"basis": "mcmc"}}}


def test_check_thresholds():
    rows = [{"config_id": c, "method_id": "COMMENSURATE", "status": "ok"} for c in ("a", "b", "c", "d")]
    ok = SR.run_checks(None, None, rows[:1], [_mcmc_result("a", rhat=1.005)])
    st = {c["key"]: c["status"] for c in ok["checks"]}
    assert st["convergence"] == "Pass" and st["covariates"] == "Not applicable" and st["type1"] == "Not run"
    assert st["balance"] == st["overlap"] == "Not applicable"
    bad = SR.run_checks(None, None, rows, [_mcmc_result("a", rhat=1.06), _mcmc_result("b", rhat=1.0, div=3),
                                          _mcmc_result("c", rhat=1.0, warnings=["max Rhat 1.080 > 1.05"]), _mcmc_result("d")])
    assert {c["key"]: c["status"] for c in bad["checks"]}["convergence"] == "Fail"
    assert set(bad["failed"]) == {"a", "b", "c"} and bad["attention"] == {"d": ["convergence"]}    # no R-hat reported: a look
    assert bad["checks"][0]["key"] == "convergence"                                                  # problems first
    # PS methods: balance limit, trimmed share, PSCL strata
    ps = {"thresholds": {"abs_smd": 0.1, "trimmed_fraction": 0.2, "stratum_overlap": 0.5, "min_external_per_stratum": 10},
          "smd": {"rows": [{"covariate": "x", "after_weighting": 0.1}]}, "trimming": {"n_external": 100, "n_trimmed": 20},
          "strata": [{"stratum": 1, "n_external": 30, "overlap": 0.6}, {"stratum": 2, "n_external": 9, "overlap": 0.9}]}
    res = [{"config_id": "p", "method_id": "PSCL", "status": "ok", "borrowing": {"ps_diagnostics": ps}, "estimates": {}}]
    out = SR.run_checks(None, None, [{"config_id": "p", "method_id": "PSCL", "status": "ok"}], res)
    st = {c["key"]: c for c in out["checks"]}
    assert st["balance"]["status"] == "Pass"                        # exactly at the limit
    assert st["overlap"]["status"] == "Attention" and "fewer than 10" in st["overlap"]["line"]   # 20/100 is not above 20%
    ps["smd"]["rows"][0]["after_weighting"] = -0.12; ps["strata"][1]["n_external"] = 12; ps["strata"][0]["overlap"] = 0.4
    out = SR.run_checks(None, None, [{"config_id": "p", "method_id": "PSCL", "status": "ok"}], res)
    st = {c["key"]: c for c in out["checks"]}
    assert st["balance"]["status"] == "Fail" and out["failed"] == {"p": ["balance"]}
    assert st["overlap"]["status"] == "Attention" and "low overlap in stratum 1" in st["overlap"]["line"]


def test_an_unresolved_npp_a0_grid_fails_convergence_and_is_a_caution():
    """NPP on hdbayes returns its numbers with a warning when log C(a0)'s grid is still too coarse after the last
    refinement (warned, not refused); healthy MCMC must not make that a Pass or an unqualified "holds"."""
    w = ("results not reliable: log C(a0): after 4 refinements the a0 grid (40 values) still does not resolve where the "
         "a0 posteriors sit (estimated interpolation error of log C up to 0.3); the a0 posterior may be inaccurate")
    res = _mcmc_result("n", rhat=1.001, warnings=[w])
    res["method_id"] = "NPP"
    res["borrowing"]["conflict_diagnostics"]["a0_grid_resolved"] = False
    rows = [{"config_id": "n", "method_id": "NPP", "status": "ok"}]
    out = SR.run_checks(None, None, rows, [res])
    cv = next(c for c in out["checks"] if c["key"] == "convergence")
    assert cv["status"] == "Fail" and "a0 grid" in cv["line"] and out["failed"] == {"n": ["convergence"]}
    assert SR.rule_outcome("n", [{"config_id": "n", "status": "ok", "kind": "probability", "value": 0.99, "meets": True}],
                           out["failed"])["key"] == "discuss"
    assert S.cautions(res)[0].startswith("results not reliable: log C(a0)") and len(S.cautions(res)) == 1
    # the same flag without the warning text (an older result): a short line, still a failure
    res2 = dict(res, warnings=[])
    assert "a0 grid does not resolve" in S.cautions(res2)[0]
    assert next(c for c in SR.run_checks(None, None, rows, [res2])["checks"] if c["key"] == "convergence")["status"] == "Fail"
    res["borrowing"]["conflict_diagnostics"]["a0_grid_resolved"] = True
    res["warnings"] = []
    assert next(c for c in SR.run_checks(None, None, rows, [res])["checks"] if c["key"] == "convergence")["status"] == "Pass"
    assert S.cautions(res) == []


def test_validation_words_from_the_review_table():
    w = SR.validation_words
    assert w("validated (check)") == ("Checked", None)
    assert w("validated (check + package)") == ("Checked + authors' package", None)
    assert w("validated (package)") == ("Authors' package", None)
    assert w("validated (check), MAP part only") == ("Checked", "MAP part only")
    assert w("used, unchecked") == ("Used, not checked", None) and w("used, flagged") == ("Used, flagged", None)
    assert w("defect found in the WOW copy") == ("Defect found", "in the WOW copy")
    assert w("not run") == (None, None) and w("no code") == (None, None)
    assert w("partially validated")[0] == "Partly checked"
    v = SR.validation("SAM", "binary", R)
    assert v["label"] == "Checked + authors' package" and v["phrase"] == "validated (check + package)"
    assert v["summary"].startswith("Weights equal SAMprior's SAM_weight")          # the review table's English sentence
    assert "evidence" not in v                                                        # the Chinese evidence is not shown
    assert SR._endpoint_line("binary: Defect found: on a grid\nsurvival: x", "binary") == "Defect found: on a grid"
    assert SR._endpoint_line("", "binary") is None and SR._endpoint_line(None, "survival") is None
    assert SR.validation("SURV_EXNEX", "survival", R)["label"] == "Checked"      # through its review_row (A7)
    assert SR.validation("NO_BORROW", "binary", R) is None


def test_decision_record_is_append_only_and_deviations_need_a_reason(tmp_path):
    e1 = SR.decision_entry(rule_key="not_met", adopted_key="not_met", recorder="A", now="2026-11-29T22:00:00-05:00")
    assert e1["deviation_from_plan"] is False
    with pytest.raises(ValueError, match="deviation"):
        SR.decision_entry(rule_key="not_met", adopted_key="holds", recorder="A")
    with pytest.raises(ValueError, match="name"):
        SR.decision_entry(rule_key="not_met", adopted_key="not_met", recorder=" ")
    e2 = SR.decision_entry(rule_key="not_met", adopted_key="holds", recorder="B", reason="r")
    assert e2["deviation_from_plan"] is True and e2["adopted_conclusion"]["words"] == "Conclusion holds"
    SR.append_decision(tmp_path, e1)
    all_ = SR.append_decision(tmp_path, e2)
    assert SR.load_decisions(tmp_path) == all_ == [e1, e2]
    assert json.loads((tmp_path / SR.DECISION_FILE).read_text())["entries"][0] == e1      # the first entry is unchanged


def test_r_call_is_cut_from_the_script():
    script, blocks = SR.r_script("/runs/x", ["no_borrow", "sam"])
    assert all(b in script for b in blocks.values())
    assert 'read_json_file(file.path(run_dir, "sam.envelope.json"))' in blocks["sam"] and "run_configuration(env, dataset)" in blocks["sam"]
    assert "res$estimates$mean_difference" in script and "rmst_difference" in script


def test_method_appendix_is_a_word_document():
    import io
    import zipfile

    from dynborrow.app.studio_report import method_appendix
    plan, results, rows, v, chk = _fixture_run()
    ds, d = _ds("synthetic_pscl_balanced_v1")
    cfg = next(c for c in plan["configurations"] if c["config_id"] == "sam")
    rule = SR.rule_record(cfg, plan, 0.025, "tester", R)
    out = SR.rule_outcome("sam", v, chk["failed"])
    cards = SR.scorecard(rows, v, "sam", chk["failed"], plan, R)
    data = method_appendix(dataset=ds, label="x", check={"cov": S.covariate_check(ds, d), "outcome": S.outcome_check(ds)}, plan=plan,
                           rule=rule, outcome=out, checks=chk["checks"], cards=cards, results=results,
                           decisions=[SR.decision_entry(rule_key="not_met", adopted_key="not_met", recorder="tester")],
                           run_id="r1", register=R)
    xml = zipfile.ZipFile(io.BytesIO(data)).read("word/document.xml").decode()
    assert "Primary analysis: SAM (δ 0.15)" in xml and "Balance after adjustment" in xml and "Decision record" in xml
    assert rule["plan_hash"].startswith("sha256:") and rule["primary"]["config_id"] == "sam"


def test_sensitivity_line_counts_failed_analyses_and_undefined_covariates_are_not_a_pass(tmp_path):
    plan, results, rows, v, chk = _fixture_run()
    bad_rows = [dict(r, status="failed") if r["config_id"] == "npp" else r for r in rows]
    bad_v = [dict(x, status="failed", kind=None, value=None, meets=None) if x["config_id"] == "npp" else x for x in v]
    line = SR.sensitivity_line("sam", bad_rows, bad_v, chk["failed"], R)
    assert line.startswith("Sensitivity analyses: 2 of 4 meet the rule (PSCL, PS-SAM, each with a failed check); NPP failed.")
    cov = {"rows": [{"covariate": "x", "smd": float("nan")}], "flagged": []}
    st = {c["key"]: c for c in SR.run_checks(cov, None, [], [])["checks"]}
    assert st["covariates"]["status"] == "Attention" and "could not be worked out" in st["covariates"]["line"]
    cov2 = {"rows": [{"covariate": "x", "smd": 0.02}, {"covariate": "y", "smd": float("nan")}], "flagged": []}
    st2 = {c["key"]: c for c in SR.run_checks(cov2, None, [], [])["checks"]}
    assert st2["covariates"]["status"] == "Attention" and "1 of 2" in st2["covariates"]["line"]
    cfg = next(c for c in plan["configurations"] if c["config_id"] == "sam")
    path = SR.save_approval(tmp_path, SR.rule_record(cfg, plan, 0.025, "tester", R))
    assert path.parent.name == "approvals" and json.loads(path.read_text())["primary"]["config_id"] == "sam"


def test_missing_balance_numbers_are_not_a_pass():
    ps = {"thresholds": {"abs_smd": 0.1}, "smd": {"rows": [{"covariate": "x", "after_weighting": None},
                                                           {"covariate": "y", "after_weighting": float("nan")}]}}
    res = [{"config_id": "p", "method_id": "PS_SAM", "status": "ok", "borrowing": {"ps_diagnostics": ps}, "estimates": {}}]
    out = SR.run_checks(None, None, [{"config_id": "p", "method_id": "PS_SAM", "status": "ok"}], res)
    st = {c["key"]: c for c in out["checks"]}
    assert st["balance"]["status"] == "Attention" and "reported no balance" in st["balance"]["line"]
    assert out["attention"]["p"] == ["balance"] and "p" not in out["failed"]


def test_partly_missing_balance_unreadable_record_and_snapshot(tmp_path):
    ps = {"thresholds": {"abs_smd": 0.1}, "smd": {"rows": [{"covariate": "x1", "after_weighting": 0.02},
                                                           {"covariate": "x2", "after_weighting": None}]}}
    res = [{"config_id": "p", "method_id": "PS_SAM", "status": "ok", "borrowing": {"ps_diagnostics": ps}, "estimates": {}}]
    out = SR.run_checks(None, None, [{"config_id": "p", "method_id": "PS_SAM", "status": "ok"}], res)
    bal = next(c for c in out["checks"] if c["key"] == "balance")
    assert bal["status"] == "Attention" and "x2" in bal["line"]
    ps["smd"]["rows"][0]["after_weighting"] = 0.3                  # a known value over the limit still fails
    out = SR.run_checks(None, None, [{"config_id": "p", "method_id": "PS_SAM", "status": "ok"}], res)
    assert next(c for c in out["checks"] if c["key"] == "balance")["status"] == "Fail"
    (tmp_path / SR.DECISION_FILE).write_text("{not json")
    with pytest.raises(RuntimeError, match="cannot be read"):
        SR.append_decision(tmp_path, SR.decision_entry(rule_key="holds", adopted_key="holds", recorder="A"))
    assert (tmp_path / SR.DECISION_FILE).read_text() == "{not json"                  # left as it was
    a = SR.results_digest([{"config_id": "x", "estimates": {"m": 1}}])
    assert a == SR.results_digest([{"estimates": {"m": 1}, "config_id": "x"}]) and a != SR.results_digest([{"config_id": "x", "estimates": {"m": 2}}])


def test_convergence_says_what_was_reported():
    rmap = {"config_id": "r", "method_id": "RMAP", "status": "ok", "warnings": [], "estimates": {"p_control": {"basis": "mixture_exact"}},
            "borrowing": {"weight": {"max_rhat": 1.001}}}
    out = SR.run_checks(None, None, [{"config_id": "r", "method_id": "RMAP", "status": "ok"}], [rmap])
    cv = next(c for c in out["checks"] if c["key"] == "convergence")
    assert cv["status"] == "Pass" and "divergent transitions not reported" in cv["items"][0]
    na = dict(rmap, borrowing={"weight": {"max_rhat": None}})       # the engine wrote NA
    out = SR.run_checks(None, None, [{"config_id": "r", "method_id": "RMAP", "status": "ok"}], [na])
    assert next(c for c in out["checks"] if c["key"] == "convergence")["status"] == "Attention"
    plain = dict(rmap, borrowing={}, engine={"package": "RBesT", "function": "gMAP/automixfit/robustify/postmix"})
    out = SR.run_checks(None, None, [{"config_id": "r", "method_id": "RMAP", "status": "ok"}], [plain])
    assert next(c for c in out["checks"] if c["key"] == "convergence")["status"] == "Attention"      # sampled, no R-hat
    dp = {"config_id": "d", "method_id": "DISCOUNT_PRIOR", "status": "ok", "warnings": [], "estimates": {}, "borrowing": {},
          "engine": {"package": "bayesDP", "function": "bdpbinomial(method = 'fixed')"}}
    out = SR.run_checks(None, None, [{"config_id": "d", "method_id": "DISCOUNT_PRIOR", "status": "ok"}], [dp])
    assert next(c for c in out["checks"] if c["key"] == "convergence")["status"] == "Not applicable"     # Monte Carlo, no chains
    quad = {"config_id": "c", "method_id": "COMMENSURATE", "status": "ok", "warnings": [], "estimates": {"mean_control": {"basis": "quadrature"}},
            "borrowing": {}, "engine": {"package": "borrowengines", "function": "engine_commensurate_normal"}}
    out = SR.run_checks(None, None, [{"config_id": "c", "method_id": "COMMENSURATE", "status": "ok"}], [quad])
    assert next(c for c in out["checks"] if c["key"] == "convergence")["status"] == "Not applicable"     # quadrature engine
    from dynborrow.app.studio_report import _external_size
    assert _external_size([{"n": 100}, {"n": None}, {"n": 50}]) == "3 studies; size not given for 1, 150 controls in the others"
    assert _external_size([{"n": 100}, {"n": 50}]) == "2 studies, 150 controls"


def test_the_studio_says_external_controls():
    from dynborrow.app import studio
    from dynborrow.app.views import rates_fig
    ds, d = _ds("synthetic_conflict_v1")
    ys = list(studio._external_labels(rates_fig(ds)).data[0].y)
    assert any(y.startswith("external ") for y in ys) and not any("historical" in y for y in ys)
    oc = S.outcome_check(ds)
    assert oc["headline"].startswith("The external controls") and oc["tiles"][1]["label"] == "External controls"
    texts = " ".join(S.does_line(m, ds) for m in ("SAM", "TEST_THEN_POOL", "RMAP", "PP_FIXED", "COMMENSURATE", "DISCOUNT_PRIOR"))
    assert "historical" not in texts.lower()


@pytest.mark.parametrize("name,expected", [
    ("death (overall survival)", "higher_is_better"), ("progression or death (progression-free survival)", "higher_is_better"),
    ("first relapse", "higher_is_better"), ("overall survival", "higher_is_better"), ("time to treatment failure", "higher_is_better"),
    ("complete wound healing", None), ("discharge from hospital", None), ("clinical recovery", None),
    ("time to response or death", None), ("time to first event", None), ("engraftment", None),
    ("Overall Survival (OS)", "higher_is_better"), ("Progression-Free Survival", "higher_is_better"),
    ("time to disease progression.", "higher_is_better"), ("all-cause mortality", "higher_is_better"),
    ("time to clinical stabilization in acute heart failure", None), ("time to heart failure", None),
    ("death (or discharge)", None), ("overall survival in responders", None), ("survival without relapse", None),
    ("time to remission", None), ("treatment failure free", None), ("TTP", None), ("PFS", None), ("os", None),
    ("time to progression (TTP)", None), ("time to progression", None), ("time to disease progression (TTP)", "higher_is_better"),
    ("time to pregnancy (TTP)", None), ("death (TTP)", "higher_is_better"),
    ("overall survival (time to pregnancy)", None), ("", None), (None, None), ("()", None), ("death ()", None)])
def test_survival_direction_by_rule(name, expected):
    """The survival cases of stat_ai/borrowing_review/studio_direction_agent_2026-11-29/cases.json, and a few more: a plainly
    adverse event is set by rule; a good or unclear event goes to the model (None)."""
    r = S.survival_direction_by_rule(name)
    assert (r["direction"] if r else None) == expected
    if r:
        assert r["by"] == "rule" and "adverse" in r["reason"]


def test_rhat_uses_the_engines_own_flag_and_warnings_are_read_evenly():
    """Stats AI 常驻2's recompute (2026-11-30): the engines flag R-hat above 1.05 themselves, so a COMMENSURATE fit at 1.03
    without a flag passes; SAM's MAP fit records R-hat without a flag, so 1.01 applies to it. Both rstan spellings of the
    ESS warning fail the check, tree depth only asks for a look, and a warning's own full stop is not doubled."""
    def one(res, mid="COMMENSURATE"):
        out = SR.run_checks(None, None, [{"config_id": res["config_id"], "method_id": mid, "status": "ok"}], [res])
        return next(c for c in out["checks"] if c["key"] == "convergence"), out
    cv, out = one(_mcmc_result("a", rhat=1.03))
    assert cv["status"] == "Pass" and "the engine flags above 1.05" in cv["items"][0] and not out["failed"]
    sam = dict(_mcmc_result("s", rhat=1.03), method_id="SAM", method_version="1.4")
    cv, out = one(sam, "SAM")
    assert cv["status"] == "Fail" and "limit 1.01; the engine sets none" in cv["line"] and out["failed"] == {"s": ["convergence"]}
    cv, out = one(dict(sam, method_version="2.0"), "SAM")          # SAM 2.0 flags R-hat above 1.05 itself
    assert cv["status"] == "Pass" and not out["failed"]
    cv, out = one(dict(sam, method_version="unversioned"), "SAM")  # an unversioned result keeps the stricter limit
    assert cv["status"] == "Fail"
    for w in ("Bulk Effective Samples Size (ESS) is too low, indicating posterior means and medians may be unreliable.",
              "EXNEX fit: min effective sample size of theta = 210 (< 400)", "The largest R-hat is 1.07, indicating chains have not mixed."):
        cv, out = one(_mcmc_result("a", rhat=1.0, warnings=[w]))
        assert cv["status"] == "Fail", w
        assert ".." not in cv["line"]
    cv, out = one(_mcmc_result("a", rhat=1.0, warnings=["There were 12 transitions after warmup that exceeded the maximum treedepth."]))
    assert cv["status"] == "Attention" and "efficiency" in cv["line"] and ".." not in cv["line"] and not out["failed"]
    cv, _ = one(_mcmc_result("a", rhat=1.0, warnings=["prior ESS (ELIR) undefined when robust_mean is not 0.5"]))
    assert cv["status"] == "Pass"                       # a prior-ESS note is not a sampling problem


def test_checks_name_what_did_not_run_and_pscl_short_of_its_request():
    plan, results, rows, v, chk = _fixture_run()
    # PSCL realised less than it was asked to borrow: overlap asks for a look, on its row too
    pscl = json.loads(json.dumps(next(r for r in results if r["config_id"] == "pscl_a40")))
    pscl["borrowing"]["ps_diagnostics"]["allocation"].update(total_borrow_requested=200, total_borrow_realised=177.1)
    out = SR.run_checks(None, None, rows, [pscl if r["config_id"] == "pscl_a40" else r for r in results], R)
    ov = next(c for c in out["checks"] if c["key"] == "overlap")
    assert ov["status"] == "Attention" and "borrowed 177.1 of the requested 200" in ov["line"]
    assert "overlap" in out["attention"]["pscl_a40"]
    # the only adjusted methods gave no result: say so, not "no covariate-adjusted method"
    gone = [dict(r, status="failed", error="x") if r["config_id"] in ("pscl_a40", "ps_sam") else r for r in results]
    out = SR.run_checks(None, None, rows, gone, R)
    st = {c["key"]: c for c in out["checks"]}
    assert st["balance"]["status"] == st["overlap"]["status"] == "Not run"
    assert "gave no result (PSCL, PS-SAM)" in st["balance"]["line"]
    # COMMENSURATE with covariates adjusts by regression: it is named as not covered, never counted as a PS method
    com_row = {"config_id": "com", "method_id": "COMMENSURATE", "label": "commensurate", "uses_covariates": True, "status": "ok"}
    com_res = {"config_id": "com", "method_id": "COMMENSURATE", "status": "ok", "estimates": {},
               "borrowing": {"conflict_diagnostics": {"covariates": [{"covariate": "x1"}]}}}
    only = SR.run_checks(None, None, [r for r in rows if r["method_id"] not in ("PSCL", "PS_SAM")] + [com_row],
                         [r for r in results if r["method_id"] not in ("PSCL", "PS_SAM")] + [com_res], R)
    st = {c["key"]: c for c in only["checks"]}
    assert st["balance"]["status"] == st["overlap"]["status"] == "Not applicable"
    for key in ("balance", "overlap"):
        assert st[key]["line"].startswith("No propensity-score method in this run.")
        assert "Regression adjustment (Commensurate) is not covered by the balance and overlap checks." in st[key]["line"]
    both = SR.run_checks(None, None, rows + [com_row], results + [com_res], R)
    st = {c["key"]: c for c in both["checks"]}
    assert "Regression adjustment (Commensurate) is not covered" in st["balance"]["line"]
    assert "Every adjusted method" not in st["balance"]["line"] + st["overlap"]["line"]
    failed_com = SR.run_checks(None, None, [r for r in rows if r["method_id"] not in ("PSCL", "PS_SAM")] + [dict(com_row, status="failed")],
                               [r for r in results if r["method_id"] not in ("PSCL", "PS_SAM")] + [dict(com_res, status="failed")], R)
    assert {c["key"]: c["status"] for c in failed_com["checks"]}["balance"] == "Not applicable"   # not a missing PS method
    # a PS result without its diagnostics stays a PS method: never named as regression adjustment
    bare = [dict(r, borrowing={k: v for k, v in (r.get("borrowing") or {}).items() if k != "ps_diagnostics"})
            if r["method_id"] == "PSCL" else r for r in results]
    out = SR.run_checks(None, None, rows, bare, R)
    lines = " ".join(c["line"] for c in out["checks"])
    assert "Regression adjustment (PSCL)" not in lines and "Regression adjustment" not in lines
    # a failed ADJ_REG is a regression method, not a missing propensity-score method
    adj_row = {"config_id": "adj", "method_id": "ADJ_REG", "label": "adj", "uses_covariates": True, "status": "failed"}
    out = SR.run_checks(None, None, [r for r in rows if r["method_id"] not in ("PSCL", "PS_SAM")] + [adj_row],
                        [r for r in results if r["method_id"] not in ("PSCL", "PS_SAM")] + [{"config_id": "adj", "method_id": "ADJ_REG", "status": "failed"}], R)
    assert {c["key"]: c["status"] for c in out["checks"]}["balance"] == "Not applicable"
    # a configuration whose result is missing did not run; it did not fail
    nr_rows = [dict(r, status="not run") if r["config_id"] == "npp" else r for r in rows]
    nr_v = [dict(x, status="not run", meets=None, value=None) if x["config_id"] == "npp" else x for x in v]
    assert "NPP did not run" in SR.sensitivity_line("sam", nr_rows, nr_v, chk["failed"], R)
    assert {c["config_id"]: c["tag"] for c in SR.scorecard(nr_rows, nr_v, "sam", chk["failed"], plan, R)}["npp"] == "did not run"
    assert SR.headline(SR.rule_outcome("npp", nr_v, {}), "NPP") == "Primary analysis NPP did not run: no conclusion can be drawn."
    assert SR.headline(SR.rule_outcome(None, v, {}), "—") == "No primary analysis was chosen: no conclusion can be drawn."


def test_engine_and_shared_text_reads_external_in_the_studio():
    """Display only: engine and shared-code text says 'historical'; the Studio shows 'external' (Steve 2026-11-29)."""
    from dynborrow.screening import prior_ess_note
    w = S.external_words
    assert w("pooled: 300 historical controls added to 50 current controls") == "pooled: 300 external controls added to 50 current controls"
    assert w("Pooling indicator, one when the history was pooled: 1") == "Pooling indicator, one when the external data was pooled: 1"
    assert w("Synthetic: conflicting historical controls") == "Synthetic: conflicting external controls"
    assert w("Historical data not used. The history is old.") == "External data not used. The external data is old."
    assert w("RBesT gMAP, hdbayes glm.bhm and historicalborrow") == "RBesT gMAP, hdbayes glm.bhm and historicalborrow"
    assert w("historical_n_pooled") == "historical_n_pooled" and w("prehistorical") == "prehistorical"
    assert w(None) is None and w("") == ""
    plan, results, rows, v, chk = _fixture_run()
    note = w(prior_ess_note(rows))
    assert "with all 300 external control patients at full weight" in note and "historical" not in note


def test_overlap_informs_and_never_changes_the_conclusion():
    """Steve 2026-11-30 (option A): only balance after adjustment and sampling convergence on the primary change the
    conclusion; overlap stays Attention."""
    assert SR.RULE_CHECKS == ("balance", "convergence")
    rows = [{"config_id": "a", "status": "ok", "kind": "probability", "value": 0.99, "meets": True}]
    assert SR.rule_outcome("a", rows, {"a": ["overlap"]})["key"] == "holds"
    assert SR.rule_outcome("a", rows, {"a": ["balance"]})["key"] == "discuss"


def test_data_page_names_and_words():
    """Steve 2026-11-30: short example names, 'concurrent controls', no 'your trial', SMD and PS explained."""
    from dynborrow.app import studio
    names = studio._example_names()
    assert names["synthetic_pscl_imbalanced_drift_neg_v1"].startswith("Synthetic data set ")
    assert len(set(names.values())) == len(names)
    assert studio.data_name("synthetic_pscl_imbalanced_drift_neg_v1", "long title") == names["synthetic_pscl_imbalanced_drift_neg_v1"]
    assert studio.data_name("upload.csv", "Uploaded table (upload.csv)") == "upload.csv"
    assert studio._external_size([{"n": 300}]) == "1 external study, 300 patients"
    assert studio._external_size([{"n": 100}, {"n": None}]) == "2 external studies"
    assert "√((s²_external + s²_current) / 2)" in studio.SMD_NOTE and "c-statistic" in studio.PS_NOTE
    ds, d = _ds("synthetic_pscl_imbalanced_drift_neg_v1")
    oc = S.outcome_check(ds)
    assert [t["label"] for t in oc["tiles"] if not t.get("hide")] == ["Concurrent controls", "External controls"]
    assert "the concurrent controls" in oc["headline"] and "yours" not in oc["headline"]


def test_example_tags():
    """Steve 2026-11-30: a covariate tag (patient-level data only) and an outcome tag on every synthetic example."""
    from dynborrow.app import studio
    tags = {k: v for k, v in studio._example_tags().items()}
    assert tags["synthetic_pscl_imbalanced_drift_neg_v1"] == ["Covariate imbalance", "External controls worse"]
    assert tags["synthetic_pscl_imbalanced_drift_v1"] == ["Covariate imbalance", "External controls better"]
    assert tags["synthetic_pscl_poor_overlap_v1"][0] == "Poor overlap"
    assert tags["synthetic_conflict_v1"] == ["External controls better"]          # summary data: no covariate tag
    assert all(1 <= len(v) <= 2 for v in tags.values()) and not any(k.startswith("rbest") for k in tags)


def test_real_examples_keep_their_titles():
    from dynborrow.app import studio
    assert studio.data_name("rbest_as_placebo", "RBesT: ankylosing spondylitis placebo arms") == "RBesT: ankylosing spondylitis placebo arms"
    assert studio.data_name("sae_binary.csv", "Uploaded table (sae_binary.csv)") == "sae_binary.csv"


<<<<<<< Updated upstream
=======

def test_hypothesis_words():
    """Steve 2026-11-30: say what is tested instead of 'benefit'."""
    assert S.hypothesis({"quantity": "risk_difference", "direction": "greater", "threshold": 0}) == \
        {"event": "RD > 0", "complement": "RD ≤ 0", "null": "H₀: risk difference (treatment − control) ≤ 0.",
         "null_short": "risk difference ≤ 0"}
    assert S.hypothesis({"quantity": "log_hr", "direction": "less", "threshold": 0})["event"] == "HR < 1"
    assert S.hypothesis({"quantity": "log_hr", "direction": "less", "threshold": 0})["complement"] == "HR ≥ 1"
    assert S.hypothesis({"quantity": "mean_difference", "direction": "less", "threshold": 0})["null"] == \
        "H₀: mean difference (treatment − control) ≥ 0."
    assert set(SR.CONCLUSIONS.values()) == {"Reject H₀", "Do not reject H₀", "No conclusion yet"}

def test_setting_lines_in_words_with_real_defaults():
    """Steve 2026-11-30: settings in words, the value actually used (never 'not set'), defaults marked."""
    from dynborrow.app.studio import parameter_guide
    plan, results, rows, v, chk = _fixture_run()
    ds, d = _ds("synthetic_pscl_balanced_v1")
    tag = lambda r: " (default)" if r["source"] in ("register default", "engine default") else ""
    lines = {e["method_id"]: S.setting_lines(e["method_id"], e["rows"], ds, plan, tag) for e in parameter_guide(plan, ds, R)}
    assert "informative prior: pooled external controls, Beta(1 + Σx, 1 + Σ(n − x)) = Beta(124, 178)" in lines["SAM"]
    assert "prior odds of no conflict = 1 (default)" in lines["SAM"]
    assert lines["TEST_THEN_POOL"] == ["test at α = 0.05 (default)", "Fisher's exact test (default)"]
    assert all(lines.get(m, []) == [] for m in ("NO_BORROW", "FULL_POOL"))
    flat = " ".join(x for v in lines.values() for x in v)
    assert "not set" not in flat and "engine default" not in flat and "pooled_beta" not in flat and "chisq" not in flat
    assert S.setting_name("nf_prior") == "non-informative prior"



def test_results_panels_match_the_approved_mockup():
    """Steve 2026-11-30 approved the results mockup (run 20261130T135009-8c38d3, synthetic_pscl_imbalanced_drift_v1):
    one row order in all panels, 'smaller = more evidence' in panel 1, exact control densities, widths against no
    borrowing. The fixture here is the balanced example; the same rules apply."""
    import numpy as np

    from dynborrow.app import studio_panels as P
    plan, results, rows, v, chk = _fixture_run()
    ds, d = _ds("synthetic_pscl_balanced_v1")
    order = [r["config_id"] for r in P.ordered(rows)]
    assert order[0] == "no_borrow" and order[-1] == "full_pool"
    ctl = P.control_rows(rows, results, ds, plan, R)
    assert [x["config_id"] for x in ctl["rows"]] == order
    assert [x["config_id"] for x in P.effect_rows(rows, ds, R)["rows"]] == order
    g = ctl["grid"]
    for x in ctl["rows"]:
        if x["frequentist"]:
            assert x["density"] is None                       # PSCL, test-then-pool: interval only
        elif x["density"] is not None:                         # an exact density reproduces the engine's posterior mean
            m = np.trapezoid(g * x["density"], g) / np.trapezoid(x["density"], g)
            assert abs(m - x["point"]) < 3e-3, (x["name"], m, x["point"])
    assert {x["method_id"] for x in ctl["rows"] if x["density"] is not None} >= {"NO_BORROW", "FULL_POOL", "SAM", "NPP", "PS_SAM"}
    assert "frequentist and show a confidence interval only" in ctl["note"]
    eff = P.effect_rows(rows, ds, R)
    assert eff["rows"][0]["width"] == "ref." and all(x["width"].endswith("%") for x in eff["rows"][1:] if x["point"] is not None)
    assert "−" in "".join(x["text"] for x in eff["rows"]) or all(x["lower"] >= 0 for x in eff["rows"] if x["lower"] is not None)
    tiles = P.data_tiles(ds)
    assert [t["label"] for t in tiles] == ["Treatment", "Concurrent control", "External control"] and tiles[2]["sub"] == "123/300"
    tc = P.to_check(chk, rows, R)
    assert {i["key"] for i in tc["items"]} >= {"balance", "covariates"} and all(i["status"] in ("Fail", "Attention") for i in tc["items"])
    bal = next(i for i in tc["items"] if i["key"] == "balance")
    assert set(bal["tags"]) == {"PSCL", "PS-SAM"} and next(i for i in tc["items"] if i["key"] == "covariates")["tags"] == ["Data"]


def test_npp_density_integrates_over_a0():
    """NPP's control density from a 400-point a0 grid: the mockup run's numbers (x 18/50, external 169/300, Beta(1, 1))
    give mean 0.4674 and sd 0.0689, as the engine's quadrature did."""
    import numpy as np

    from dynborrow.app import studio_panels as P
    ds = {"endpoint": {"type": "binary"}, "current": {"control": {"x": 18, "n": 50}, "treatment": {"x": 49, "n": 100}},
          "historical": [{"x": 169, "n": 300}]}
    plan = {"estimand": {"control_vague_prior": {"a": 1, "b": 1}},
            "configurations": [{"config_id": "npp", "method_id": "NPP", "params": {"a0_prior": "Beta(1, 1)"}}]}
    g = np.linspace(0.0, 1.0, 4001)
    Q = {"engine": {"function": "engine_npp_quadrature"}}
    dens = P.control_density({"config_id": "npp", "method_id": "NPP", "status": "ok", "control": {"point": 0.4674}}, Q, ds, plan, g)
    z = np.trapezoid(dens, g); m = np.trapezoid(g * dens, g) / z; sd = np.sqrt(np.trapezoid((g - m) ** 2 * dens, g) / z)
    assert abs(m - 0.4674) < 5e-4 and abs(sd - 0.0689) < 5e-4
    assert P.control_density({"config_id": "npp", "method_id": "NPP", "status": "ok", "control": {"point": 0.40}}, Q, ds, plan, g) is None


def test_panel_fixes_from_review():
    """Codex on the panels (2026-11-30): survival external tile, digits beside the threshold, NPP only from the common-a0
    engine, the appendix's results rows."""
    import io
    import zipfile

    import numpy as np

    from dynborrow.app import studio_panels as P
    from dynborrow.app.studio_report import method_appendix
    sv, _ = _ds("synthetic_survival_v1")
    tiles = P.data_tiles(sv)
    assert [t["label"] for t in tiles] == ["Treatment", "Concurrent control", "External control"] and tiles[2]["value"] == "254/470"
    assert P._fmt_vs(0.0249, 0.025, True) == "0.0249" and P._fmt_vs(0.0251, 0.025, False) == "0.0251"
    assert P._fmt_vs(0.067, 0.025, False) == "0.067"
    ds = {"endpoint": {"type": "binary"}, "current": {"control": {"x": 18, "n": 50}}, "historical": [{"x": 169, "n": 300}]}
    plan = {"estimand": {"control_vague_prior": {"a": 1, "b": 1}},
            "configurations": [{"config_id": "npp", "method_id": "NPP", "params": {"a0_prior": "Beta(1, 1)"}}]}
    row = {"config_id": "npp", "method_id": "NPP", "status": "ok", "control": {"point": 0.4674}}
    g = np.linspace(0, 1, 401)
    assert P.control_density(row, {"engine": {"function": "engine_npp_quadrature"}}, ds, plan, g) is not None
    assert P.control_density(row, {"engine": {"function": "two.grp.random.a0"}}, ds, plan, g) is None
    plan_f, results, rows, v, chk = _fixture_run()
    b, d = _ds("synthetic_pscl_balanced_v1")
    test = P.test_rows(rows, v, 0.975, 0.025, S.plan_hypothesis(plan_f), R)
    data = method_appendix(dataset=b, label="x", check=None, plan=plan_f, rule=SR.rule_record(plan_f, 0.025, "t"), test=test,
                           effect=P.effect_rows(rows, b, R), control=P.control_rows(rows, results, b, plan_f, R),
                           checks=chk["checks"], rows=rows, results=results, decisions=[], run_id="r", register=R,
                           parameter_rows={"sam": [{"param": "δ", "value": "0.15", "default": "—"}]})
    xml = zipfile.ZipFile(io.BytesIO(data)).read("word/document.xml").decode()
    assert xml.count("Width vs no borrowing") == 1 and "Test-then-pool" in xml and "ref." in xml


def test_panel_fixes_round_two():
    """Codex round two: the sentence names methods that move the other way; small p-values keep threshold-aware digits;
    continuous decimals follow the interval width; the density's SD must match the engine's."""
    from dynborrow.app import studio_panels as P
    plan, results, rows, v, chk = _fixture_run()
    ds, d = _ds("synthetic_pscl_balanced_v1")
    ctl = P.control_rows(rows, results, ds, plan, R)
    assert ctl["sentence"].startswith("Methods that borrow more move the control rate from the concurrent 34% towards the external 41%.")
    assert ctl["sentence"].endswith("PS-SAM and PSCL borrow external controls re-weighted on the covariates, whose rates (34% and 39%) "
                                    "are closer to the concurrent rate than the raw external rate (41%).")
    assert "other way" not in ctl["sentence"]           # the concurrent observed rate is the reference, not no borrowing's mean
    assert P._fmt_vs(0.000999, 0.001, True) == "9.99e-04" and P._fmt_vs(0.0004, 0.001, True) == "4.0e-04"
    assert P._ctl_text({"point": 0.001, "lower": 0.0008, "upper": 0.0012}, "continuous") != "0.00 (0.00, 0.00)"


def test_panel_fixes_round_four():
    """Codex round four: a look is not reported as a failure; zero-weight components; a wide posterior keeps its curve;
    a tiny threshold stays a threshold; compare-all plans have no primary role."""
    import numpy as np

    from dynborrow.app import studio_panels as P
    from dynborrow.screening import comparison_plan
    rows = [{"config_id": c, "method_id": m, "status": "ok"} for c, m in (("c", "COMMENSURATE"), ("r", "RMAP"))]
    chk = {"checks": [{"key": "convergence", "name": "Sampling convergence", "status": "Fail", "line": "x", "items": []}],
           "failed": {"c": ["convergence"]}, "attention": {"r": ["convergence"]}}
    items = P.to_check(chk, rows, R)["items"]
    rmap, comm = S.short_name("RMAP", R), S.short_name("COMMENSURATE", R)
    assert [(i["status"], i["tags"]) for i in items] == [("Fail", [comm]), ("Attention", [rmap])]
    ds = {"endpoint": {"type": "binary"}, "current": {"control": {"x": 500, "n": 1000}}, "historical": [{"x": 500, "n": 1000}]}
    res = {"borrowing": {"control_prior_mixture": [{"weight": 1.0, "a": 501, "b": 501}, {"weight": 0.0, "a": 1, "b": 1}]}}
    row = {"config_id": "s", "method_id": "SAM", "status": "ok", "control": {"point": 0.5, "sd": math.sqrt(0.25 / 2004)}}
    assert P.control_density(row, res, ds, {"configurations": []}, np.linspace(0.45, 0.55, 201)) is not None
    cont = {"endpoint": {"type": "continuous"}, "current": {"control": {"mean": 0.0, "sd": 1.0, "n": 100}}, "historical": []}
    res_c = {"borrowing": {"control_prior_mixture": [{"weight": 1, "mean": 0.0, "sd": 1e4}]}}
    row_c = {"config_id": "n", "method_id": "NO_BORROW", "status": "ok", "control": {"point": 0.0, "sd": 0.1}}
    assert P.control_density(row_c, res_c, cont, {"configurations": []}, np.linspace(-0.22, 0.22, 201)) is not None
    v = [{"config_id": "a", "status": "ok", "kind": "probability", "value": 1 - 5e-12, "meets": True}]
    t = P.test_rows([{"config_id": "a", "method_id": "SAM", "status": "ok"}], v, 1 - 1e-11, 1e-11, S.plan_hypothesis(None), R)
    assert t["shared_threshold"] and t["shared_threshold"] > 0
    b, d = _ds("synthetic_concordant_v1")
    assert all(c["role"] != "primary" for c in comparison_plan(b, R, d)["configurations"])


def test_reweighted_external_rate():
    """Steve 2026-11-30: the control-rate sentence gives the rate PS-SAM and PSCL actually borrow. PS-SAM: the PS-weighted
    prior mean; PSCL: retained external stratum means weighted by their share of the control estimate (Codex)."""
    import copy

    from dynborrow.app import studio_panels as P
    plan, results, rows, v, chk = _fixture_run()
    res = {r["config_id"]: r for r in results}
    pscl = res["pscl_a40"]
    strata = pscl["borrowing"]["ps_diagnostics"]["strata"]
    sh = [s["n_current_control"] * s["n_borrow"] / (s["n_current_control"] + s["n_borrow"]) for s in strata]
    want = sum(c * s["external"]["estimate"] for c, s in zip(sh, strata)) / sum(sh)
    assert abs(P.reweighted_external("PSCL", pscl) - want) < 1e-12
    assert abs(P.reweighted_external("PS_SAM", res["ps_sam"]) - res["ps_sam"]["borrowing"]["conflict_diagnostics"]["theta_h"]) < 1e-12
    assert P.reweighted_external("SAM", res["sam"]) is None
    p2 = copy.deepcopy(pscl)
    for s in p2["borrowing"]["ps_diagnostics"]["strata"][1:]:
        s["n_borrow"] = 0                      # only the first stratum borrows: its external mean alone
    assert abs(P.reweighted_external("PSCL", p2) - strata[0]["external"]["estimate"]) < 1e-12
    for s in p2["borrowing"]["ps_diagnostics"]["strata"]:
        s["n_borrow"] = 0
    assert P.reweighted_external("PSCL", p2) is None and P._pscl_borrows_nothing(p2)
    out = [{"config_id": "a", "method_id": "PS_SAM", "name": "PS-SAM", "point": 0.4},
           {"config_id": "b", "method_id": "PSCL", "name": "PSCL", "point": 0.4}]
    f = lambda x: f"{100 * x:.0f}%"
    farther = {"a": {"borrowing": {"conflict_diagnostics": {"theta_h": 0.47}}}, "b": p2}
    assert P._reweighted_clause(out, farther, 0.34, 0.41, f, "rate") == \
        " PS-SAM borrows external controls re-weighted on the covariates, whose rate is 47%, against the raw external 41% and the concurrent 34%."
    missing = {"a": {"borrowing": {"conflict_diagnostics": {"theta_h": 0.36}}}, "b": {"borrowing": {}}}
    t = P._reweighted_clause(out, missing, 0.34, 0.41, f, "rate")
    assert "whose rate (36%) is closer to the concurrent rate than the raw external rate (41%)." in t
    assert t.endswith("PSCL borrows external controls re-weighted on the covariates, so how much it moves it need not follow how much it borrows.")


def test_reweighted_rate_shown_when_raw_rates_agree():
    """Codex: with the concurrent and raw external rates equal, the re-weighted rates are still given; a uniform 40%
    current rate with external strata 0.5/0.2/0.4/0.48/0 moves PSCL up, and the shown rate is above 40% too."""
    from dynborrow.app import studio_panels as P
    out = [{"config_id": "b", "method_id": "PSCL", "name": "PSCL", "point": 0.4021, "density": None, "frequentist": True,
            "lower": 0.3, "upper": 0.5, "text": "x"}]
    nb, e = [8.0, 6.676953, 9.403348, 8.957177, 5.374405], [0.5, 0.2020202, 0.3953488, 0.4761905, 0.0]
    nb[0] = 0.0
    strata = [{"n_current_control": 10, "n_borrow": b, "external": {"estimate": x}} for b, x in zip(nb, e)]
    r = {"borrowing": {"ps_diagnostics": {"strata": strata}}}
    v = P.reweighted_external("PSCL", r)
    sh = [10 * b / (10 + b) for b in nb]
    assert abs(v - sum(c * x for c, x in zip(sh, e)) / sum(sh)) < 1e-12
    t = P._reweighted_clause(out, {"b": r}, 0.44, 0.44, lambda x: f"{100 * x:.0f}%", "rate")
    assert t == f" PSCL borrows external controls re-weighted on the covariates, whose rate is {100 * v:.0f}%, against the raw external 44% and the concurrent 44%."


def test_reweighted_clause_uses_the_per_patient_external_mean():
    """Codex: with two continuous external studies of unequal SD the precision-weighted pool differs from the per-patient
    mean; the re-weighted comparison uses the per-patient mean, as the data tile does."""
    from dynborrow.app import studio_panels as P
    ds = {"endpoint": {"type": "continuous"}, "current": {"control": {"mean": 22.2, "sd": 5, "n": 50}, "treatment": {"mean": 25, "sd": 5, "n": 50}},
          "historical": [{"mean": 21.0, "sd": 10.0, "n": 100}, {"mean": 23.4, "sd": 2.0, "n": 100}]}
    refs = P.reference_values(ds)
    assert abs(refs["external_raw"] - 22.2) < 1e-12 and refs["external"] > 23
    far = {"endpoint": {"type": "continuous"}, "current": {"control": {"mean": 0.0, "sd": 1, "n": 50}, "treatment": {"mean": 1.0, "sd": 1, "n": 50}},
           "historical": [{"mean": 0.0, "sd": 1.0, "n": 100}, {"mean": 1000.0, "sd": 10000.0, "n": 100}]}
    assert P.reference_values(far)["external_raw"] == 500.0
    rows = [{"config_id": "nb", "method_id": "NO_BORROW", "status": "ok", "control": {"point": 0.0, "lower": -0.3, "upper": 0.3}}]
    assert P.control_rows(rows, [], far, None, R)["range"][1] < 5      # the per-patient mean is for the sentence, not the plot


def test_start_page_lists_the_demos_not_the_six_old_examples():
    """Steve 2026-11-30 (relayed): four demo data sets first, six old synthetic examples off the start page; their files
    stay and can still be opened by id; the simulated sets that stay continue as Demo 5-7, before the real data."""
    from dynborrow.app import studio
    ids = [c["id"] for c in studio.EXAMPLES]
    assert ids[:4] == ["demo1_borrowing_helps", "demo2_external_worse", "demo3_external_better", "demo4_covariates_explain"]
    assert not studio.HIDDEN_EXAMPLES & set(ids) and all(h in studio.DATASETS for h in studio.HIDDEN_EXAMPLES)
    assert len(ids) == 9
    assert list(studio._example_names().values()) == ["Demo 5: poor overlap", "Demo 6: continuous outcome", "Demo 7: survival outcome"]
    assert ids == ["demo1_borrowing_helps", "demo2_external_worse", "demo3_external_better", "demo4_covariates_explain",
                   "synthetic_pscl_poor_overlap_v1", "rbest_as_placebo", "synthetic_pscl_continuous_imbalanced_v1",
                   "rbest_crohn", "synthetic_survival_v1"]          # Steve 2026-11-30: demos numbered on, before real data
    assert studio.data_name("demo3_external_better", "Demo 3: external controls better") == "Demo 3: external controls better"


def test_start_page_upload_left_examples_right():
    """Jiayue via Steve 2026-12-01: upload on the left as the main thing, the examples a boxed list of small cards on the
    right, both columns the same width; every example keeps its size, patient-level and situation chips."""
    from dynborrow.app import studio
    html = str(studio.start_screen())
    assert html.index("upload-hero") < html.index("ex-list")
    assert "Your own data" in html and "Examples" in html and "Choose a CSV file" in html
    assert html.count('class="ex-row"') == len(studio.EXAMPLES) == 9
    assert html.count("concurrent controls</span>") == 9 and "patient-level" in html and "Covariate imbalance" in html
    assert "grid-template-columns:minmax(0,1fr) minmax(0,1fr)" in studio.STUDIO_CSS
    assert "event.target.closest(&apos;#open_upload&apos;)" in html          # a click inside the button: no 2nd dialog (Codex)


# ---------------------------------------------------------------------------------------------- settings panel
def _all_settings():
    for mid in R.ids():
        m = R.get(mid)
        for ep in m.endpoints or []:
            props = (m.params_schema_for(ep) or {}).get("properties") or {}
            for param in props:
                if param in (m.param_guide or {}):
                    yield mid, ep, param


@pytest.mark.parametrize("mid,ep,param", list(_all_settings()))
def test_every_setting_has_fields_and_its_defaults_pass(mid, ep, param):
    spec = S.setting_fields(mid, param, R, ep, None)
    if not spec["editable"]:
        assert param in S.FIXED_SETTINGS | S.LIST_SETTINGS or "const" in R.get(mid).params_schema_for(ep)["properties"][param]
        return
    assert spec["fields"]
    for f in spec["fields"]:
        assert f["kind"] in ("number", "integer", "choice", "yesno")
        if f.get("default") is not None and f["kind"] in ("number", "integer"):
            assert S.field_problem(f, f["default"]) is None, (mid, param, f)


def test_prior_fields_keep_the_distribution_and_range():
    spec = S.setting_fields("RMAP", "tau_prior", R, "binary", None)
    assert spec["prefix"] == "HalfNormal" and [f["path"] for f in spec["fields"]] == [["scale"]]
    new = S.with_field(None, ["scale"], 1.0, spec["base"])
    assert new == {"dist": "HalfNormal", "scale": 1.0}
    assert S.check_settings("RMAP", {"tau_prior": new}, R, "binary") is None
    # SAM's map prior has no default: a changed scale still carries its distribution
    spec = S.setting_fields("SAM", "tau_prior", R, "binary", None)
    assert S.with_field(None, ["scale"], 0.3, spec["base"]) == {"dist": "HalfNormal", "scale": 0.3}
    spec = S.setting_fields("COMMENSURATE", "tau_prior", R, "binary", None)
    assert spec["prefix"] == "Gamma" and [f["label"] for f in spec["fields"]] == ["shape", "rate"]
    assert S.with_field({"dist": "gamma", "shape": 0.001, "rate": 0.001}, ["rate"], 1.0) == {"dist": "gamma", "shape": 0.001, "rate": 1.0}


def test_a_prior_with_an_empty_number_waits():
    spec = S.setting_fields("SAM", "nf_prior", R, "continuous", None)   # no default: N(mean, sd) from the plan
    half = S.with_field(None, ["mean"], 0.0, spec["base"])
    assert S.missing_fields(spec, half) == ["SD"]
    assert S.missing_fields(spec, S.with_field(half, ["sd"], 10.0, spec["base"])) == []


def test_ranges_and_choices():
    f = S.setting_fields("RMAP", "robust_weight", R, "binary", None)["fields"][0]
    assert f["kind"] == "number" and f["min"] == 0 and f["max"] == 1 and f["value"] == 0.2
    assert S.field_problem(f, 1.2) == "Enter a number at most 1."
    assert S.field_problem(f, None) == "Enter a number."
    g = S.setting_fields("RMAP", "tau_prior", R, "binary", None)["fields"][0]
    assert S.field_problem(g, 0) == "Enter a number greater than 0."
    n = S.setting_fields("RMAP", "n_components", R, "binary", None)["fields"][0]
    assert n["kind"] == "integer" and S.field_problem(n, 2.5) == "Enter a whole number."
    c = S.setting_fields("SAM", "informative_prior", R, "binary", None)["fields"][0]
    assert c["kind"] == "choice" and c["options"] == ["map", "pooled_beta"] and c["value"] is None   # SAM 2.0: by study count
    y = S.setting_fields("DISCOUNT_PRIOR", "fix_alpha", R, "binary", None)["fields"][0]
    assert y["kind"] == "yesno" and S.field_problem(y, True) is None
    assert not S.setting_fields("NPP", "engine", R, "binary", None)["editable"]
    assert not S.setting_fields("RMAP", "robust_mean", R, "binary", None)["editable"]
    assert S.setting_fields("RMAP", "robust_mean", R, "continuous", None)["editable"]


def test_pairs_and_per_study_values():
    spec = S.setting_fields("PS_SAM", "trim", R, "binary", None)
    assert [f["value"] for f in spec["fields"]] == [0.1, 0.9]
    assert S.with_field([0.1, 0.9], [1], 0.8) == [0.1, 0.8]
    assert S.check_settings("PS_SAM", {"delta": 0.1, "trim": [0.1, 0.8]}, R, "binary") is None
    spec = S.setting_fields("SURV_EXNEX", "ex_probability", R, "survival", [0.2, 0.5, 0.8])
    assert spec["fields"][0]["list_value"] == [0.2, 0.5, 0.8] and spec["fields"][0]["value"] is None
    spec = S.setting_fields("SURV_EXNEX", "hyperpriors", R, "survival", None)
    new = S.with_field(None, ["heterogeneity_sd"], 1.0, spec["base"])
    assert new["heterogeneity_sd"] == 1.0 and new["initial_sd"] == spec["base"]["initial_sd"] and new["discount"] == [0, 1]
    assert S.check_settings("SURV_EXNEX", {"hyperpriors": new}, R, "survival") is None


def test_whole_set_is_checked_and_merged_into_the_run():
    assert S.check_settings("SAM", {"delta": 0.1, "prior_odds": 0.5}, R, "binary") is None
    assert "prior_odds" in S.check_settings("SAM", {"delta": 0.1, "prior_odds": -1}, R, "binary")
    merged = S.merged_values({"SAM": {"delta": 0.1}, "PSCL": {"total_borrow": None}},
                             {"SAM": {"prior_odds": 0.5}, "RMAP": {"robust_weight": 0.5}})
    assert merged == {"SAM": {"delta": 0.1, "prior_odds": 0.5}, "PSCL": {"total_borrow": None}, "RMAP": {"robust_weight": 0.5}}
    opts = S.run_options(["SAM", "PSCL", "RMAP"], ["SAM", "RMAP"], merged, 0.975)
    assert opts["overrides"] == {"SAM": {"delta": 0.1, "prior_odds": 0.5}, "RMAP": {"robust_weight": 0.5}}
    assert S.run_signature(["SAM"], merged, 0.975, None) != S.run_signature(["SAM"], {"SAM": {"delta": 0.1}}, 0.975, None)


def test_changed_settings_reach_the_drafted_plan(tmp_path):
    from dynborrow.app.studio import RunSession
    d = json.loads((EXAMPLES_DIR / "datasets" / "synthetic_pscl_balanced_v1.json").read_text())
    s = RunSession(d, R, dataset_dir=EXAMPLES_DIR / "datasets", out_root=tmp_path, workers=1)
    merged = {"RMAP": {"robust_weight": 0.5, "tau_prior": {"dist": "HalfNormal", "scale": 1.0}}}
    s.compare_all(S.run_options(["RMAP"], ["RMAP"], merged, 0.975))
    cfg = next(c for c in s.plan["configurations"] if c["method_id"] == "RMAP")
    assert cfg["params"]["robust_weight"] == 0.5 and cfg["params"]["tau_prior"] == {"dist": "HalfNormal", "scale": 1.0}


def test_readouts_follow_the_changed_settings():
    d = json.loads((EXAMPLES_DIR / "datasets" / "synthetic_pscl_balanced_v1.json").read_text())
    plain = S.value_meaning("SAM", "delta", 0.15, d)
    assert "borrows mostly if" in plain
    t = S.value_meaning("SAM", "delta", 0.15, d, {"prior_odds": 0.01})
    assert "borrows mostly" not in t and "depends on your" in t
    # SAM 2.0: map with one historical study uses the study itself, so the window is the same; with several studies the
    # MAP prior's mean is known only after the fit
    assert S.value_meaning("SAM", "delta", 0.15, d, {"informative_prior": "map"}) == plain
    three = json.loads((EXAMPLES_DIR / "datasets" / "synthetic_concordant_v1.json").read_text())
    assert "MAP prior's mean" in S.value_meaning("SAM", "delta", 0.1, three)
    assert "MAP prior's mean" not in S.value_meaning("SAM", "delta", 0.1, three, {"informative_prior": "pooled_beta"})
    assert S.value_meaning("SAM", "delta", 0.15, d, {"prior_odds": 1}) == plain
    g = S.plan_guide("TEST_THEN_POOL", d, None, {"alpha_test": 0.1})
    assert g["set"] == "test at 10%"
    assert g["note"] != S.plan_guide("TEST_THEN_POOL", d)["note"]
    assert S.ttp_pooling_range(d, 0.1)[0] >= S.ttp_pooling_range(d, 0.05)[0]
    assert "Pools all" not in (S.plan_guide("TEST_THEN_POOL", d, None, {"test": "fisher"})["note"] or "")
    assert "outside 0.2–0.8" in S.plan_guide("PS_SAM", d, 0.1, {"trim": [0.2, 0.8]})["note"]


def test_second_review_fixes():
    d = json.loads((EXAMPLES_DIR / "datasets" / "synthetic_pscl_balanced_v1.json").read_text())
    spec = S.setting_fields("PS_SAM", "trim", R, "binary", None)
    assert S.range_problem(spec, [0.95, 0.9]) == "The lower end must be below the upper end."
    assert S.range_problem(spec, [0.1, 0.9]) is None
    spec = S.setting_fields("SURV_EXNEX", "hyperpriors", R, "survival", None)
    assert S.range_problem(spec, S.with_field(None, ["discount", 0], 1, spec["base"])) is not None
    # NPP runs on hdbayes (one a0 per study): no common-a0 borrowing count, whatever the prior on a0
    for p in (None, {"a0_prior": {"dist": "beta", "a": 100, "b": 1}}):
        t = S.plan_guide("NPP", d, None, p)["note"]
        assert t.startswith("Never borrows all") and "of 300" not in t
    on = {"delta": 0.1, "informative_prior": "map", "tau_prior": {"dist": "HalfNormal", "scale": 1}}
    assert S.setting_in_force("SAM", "tau_prior", on, R, "continuous")
    assert not S.setting_in_force("SAM", "tau_prior", dict(on, informative_prior="pooled_normal"), R, "continuous")
    assert S.setting_in_force("SAM", "prior_odds", on, R, "continuous")


>>>>>>> Stashed changes
def test_continuous_robust_map_waits_for_the_analysts_centre():
    # RMAP 1.6: the centre of the intercept prior has no default; compare-all leaves RMAP out and says what to choose,
    # the page lists it with an empty field, and the analyst's choice becomes beta_prior {mean: ...}
    reg = MethodRegister()
    ds = json.loads((EXAMPLES_DIR / "datasets" / "rbest_crohn.json").read_text())
    plan = comparison_plan(ds, reg)
    assert "RMAP" not in {c["method_id"] for c in plan["configurations"]}
    assert any(q.startswith("RMAP is available but not included") and "historical_mean" in q for q in plan["review_questions"])
    assert S.required_methods(ds, reg) == ["RMAP", "EB_RMAP"]   # EB-rMAP needs the same centre
    vals, src = S.initial_values(plan, ds)
    assert vals["RMAP"] == {"beta_prior": None} and src["RMAP"] == "required"
    assert "no default" in S.value_source_note("required", "RMAP", "continuous")
    assert S.field_label("RMAP", "beta_prior", "continuous").startswith("Centre of the prior")
    assert S.check_value("RMAP", "beta_prior", None, reg, "continuous") == "Enter a value."
    assert S.check_value("RMAP", "beta_prior", S.HISTORICAL_MEAN, reg, "continuous") is None
    assert S.check_value("RMAP", "beta_prior", -50, reg, "continuous") is None
    pooled = sum(h["n"] * h["mean"] for h in ds["historical"]) / sum(h["n"] for h in ds["historical"])
    assert S.pooled_historical_mean(ds) == pytest.approx(pooled)
    assert f"{pooled:.4g}" in S.value_meaning("RMAP", "beta_prior", S.HISTORICAL_MEAN, ds)
    opts = S.run_options(["RMAP"], ["RMAP"], {"RMAP": {"beta_prior": S.HISTORICAL_MEAN}}, 0.975)
    assert opts["overrides"] == {"RMAP": {"beta_prior": {"mean": "historical_mean"}}}
    assert S.run_options(["RMAP"], ["RMAP"], {"RMAP": {"beta_prior": None}}, 0.975)["overrides"] == {}
    ran = comparison_plan(ds, reg, overrides=opts["overrides"])
    assert [c["params"]["beta_prior"] for c in ran["configurations"] if c["method_id"] == "RMAP"] == [{"mean": "historical_mean"}]
    # a centre given with an invalid sd: the reason names the real problem, not the missing centre
    bad = comparison_plan(ds, reg, overrides={"RMAP": {"beta_prior": {"mean": 0, "sd": -5}}})
    q = next(q for q in bad["review_questions"] if q.startswith("RMAP is available but not included"))
    assert "historical_mean (the pooled mean" not in q and "sd" in q
    # excluded on request: no question about its centre
    assert not any("beta_prior" in q for q in comparison_plan(ds, reg, exclude=["RMAP", "EB_RMAP"])["review_questions"])
    odd = comparison_plan(ds, reg, overrides={"RMAP": {"beta_prior": "historical_mean"}})   # not an object: skipped, no crash
    assert any(q.startswith("RMAP is available but not included: needs an analyst choice: RMAP params") for q in odd["review_questions"])
    # the binary endpoint has a default intercept prior: nothing to wait for
    binary = json.loads((EXAMPLES_DIR / "datasets" / "synthetic_conflict_v1.json").read_text())
    assert S.required_methods(binary, reg) == [] and "RMAP" not in S.initial_values(comparison_plan(binary, reg), binary)[0]
    # the assistant may propose historical_mean only for the value without a default, and numbers as before
    acts = [{"type": "set_value", "method_id": "RMAP", "param": "beta_prior", "value": "historical_mean"},
            {"type": "set_value", "method_id": "SAM", "param": "delta", "value": "historical_mean"},
            {"type": "set_value", "method_id": "RMAP", "param": "beta_prior", "value": -40}]
    kept = S.check_actions(acts, ["RMAP", "SAM"], {"RMAP": {"param": "beta_prior", "required": True}, "SAM": {"param": "delta", "required": False}})
    assert [(a["method_id"], a["value"]) for a in kept] == [("RMAP", "historical_mean"), ("RMAP", -40)]


def test_power_priors_take_the_covariate_answer_where_they_can_fit_covariates():
    """PP_FIXED and NPP fit covariates only with their hdbayes engine and only from records it can use
    (screening.covariates_possible, one rule for every endpoint): on survival every external study participant-level; on
    binary and continuous a study column when several historical studies can get different discounts (NPP, or PP_FIXED
    with different a0 values). There they follow the covariate answer like COMMENSURATE; otherwise (an external study
    given as interval summaries, records without a study column, a reference engine) they are unadjusted."""
    from dynborrow.screening import _row_uses_covariates, covariates_possible, uses_covariates
    binary, _ = _ds("synthetic_pscl_imbalanced_v1")              # participant-level records with covariates and a study column
    cont, _ = _ds("synthetic_pscl_continuous_imbalanced_v1")
    pskm, _ = _ds("synthetic_pskm_v1")                            # survival, every external study participant-level
    mixed = copy.deepcopy(pskm)                                   # the same with an external study given as interval summaries
    mixed["historical"] = [*mixed["historical"], dict(mixed["historical"][0], study_id="S2", format="interval_summary")]
    sel = ["NO_BORROW", "PP_FIXED", "NPP"]
    assert [R.get("PP_FIXED").participant_level(e) for e in ("binary", "continuous", "survival")] == ["optional"] * 3
    assert [R.get("NPP").participant_level(e) for e in ("binary", "continuous", "survival")] == ["optional"] * 3
    fits = [(m, ds) for ds in (binary, cont, pskm) for m in ("PP_FIXED", "NPP", "NO_BORROW", "FULL_POOL")]
    for mid, ds in fits:
        assert covariates_possible(mid, ds) and S.covariates_optional(R, mid, ds)
        assert S.keep_for_mode(mid, "adjust", R, ds) and S.keep_for_mode(mid, "ignore", R, ds)
        assert S.adjustment_label(mid, mode="adjust", dataset=ds) == "regression-adjusted" and S.covariate_chip(mid, "both", ds)
        # the engine decides: the reference engines fit no covariates, before a run and in a stored result
        ref = {"engine": "quadrature" if mid == "NPP" else "analytic"}
        assert uses_covariates(R, mid, None, ds) and not uses_covariates(R, mid, ref, ds)
        assert not uses_covariates(R, mid, {"adjust": False}, ds)
        stored = {"engine": {"name": ref["engine"]}, "borrowing": {"conflict_diagnostics": {"covariates": ["x1"]}}}
        cfg = {"method_id": mid, "params": {}}
        assert _row_uses_covariates(R, cfg, stored, ds) is False
        assert _row_uses_covariates(R, cfg, dict(stored, engine={"name": "hdbayes"}), ds) is True
    for ds in (binary, cont, pskm):
        # NO_BORROW (glm.post) fits the current trial's records also with no historical study (binary, continuous)
        if ds is not pskm:
            assert covariates_possible("NO_BORROW", dict(ds, historical=[])) and not covariates_possible("FULL_POOL", dict(ds, historical=[]))
        # the anchors (PP_FIXED's engine at a0 = 0 / 1) take the answer too, whether or not they are in the selection
        assert S.run_options(sel, sel, {}, 0.975, mode="ignore", register=R, dataset=ds)["overrides"] == {
            "NO_BORROW": {"adjust": False}, "FULL_POOL": {"adjust": False}, "PP_FIXED": {"adjust": False}, "NPP": {"adjust": False}}
    assert S.run_options(sel, sel, {}, 0.975, mode="adjust", register=R)["overrides"] == {}      # no dataset: nothing passed
    # survival with an external study as interval summaries: the engine fits the summaries without covariates
    for mid in ("PP_FIXED", "NPP"):
        assert not covariates_possible(mid, mixed) and not uses_covariates(R, mid, None, mixed)
        assert not S.keep_for_mode(mid, "adjust", R, mixed) and S.keep_for_mode(mid, "ignore", R, mixed)
        assert S.adjustment_label(mid, mode="adjust", dataset=mixed) == "unadjusted"
    assert S.run_options(sel, sel, {}, 0.975, mode="ignore", register=R, dataset=mixed)["overrides"] == {}
    # binary / continuous with two historical studies and records without a study column: one common a0 still fits the
    # covariates; per-study discounts (NPP, PP_FIXED with different a0 values) cannot, so the engine uses the summary data
    for ds in (binary, cont):
        two = copy.deepcopy(ds)
        two["historical"] = [*two["historical"], dict(two["historical"][0], study_id="EXT2")]
        nostudy = copy.deepcopy(two)
        del nostudy["participant_level"]["columns"]["study"]
        assert covariates_possible("PP_FIXED", nostudy, {"a0": 0.5}) and covariates_possible("PP_FIXED", nostudy, {"a0": [0.5, 0.5]})
        assert not covariates_possible("PP_FIXED", nostudy, {"a0": [0.5, 0.2]}) and covariates_possible("PP_FIXED", two, {"a0": [0.5, 0.2]})
        assert not covariates_possible("NPP", nostudy) and covariates_possible("NPP", two)
    for mid in ("PP_FIXED", "NPP"):
        assert S.adjustment_label(mid, mode="adjust") == "unadjusted"                         # no dataset: not adjusted
        assert S.adjustment_label(mid, True) == "regression-adjusted" and S.adjustment_label(mid, False) == "unadjusted"


def test_one_study_eb_rmap_is_not_read_as_mcmc(tmp_path):
    """EB-rMAP with one historical study uses the study directly (no gMAP fit, no chains): the Studio's convergence check
    must not ask it for an R-hat. With several studies it fits gMAP and is checked."""
    from dynborrow.engine.runner import run_plan
    from dynborrow.plans import example_plan
    reg = MethodRegister()
    ds = json.loads((EXAMPLES_DIR / "datasets" / "synthetic_concordant_v1.json").read_text())
    one = dict(ds, historical=ds["historical"][:1])
    out = {}
    for name, d in (("one", one), ("several", ds)):
        plan = example_plan(d, status="confirmed", include_sensitivity=False)
        base = next(c for c in plan["configurations"] if c["method_id"] == "NO_BORROW")
        plan["configurations"] = [dict(base, config_id="eb", method_id="EB_RMAP", params={}, role="primary")]
        plan = reg.pin_plan(plan, "binary")
        rec = run_plan(plan, d, reg, out_root=tmp_path / name)
        r = rec.results[0]
        assert r["status"] == "ok", r.get("error")
        out[name] = r
    assert not SR._uses_mcmc(out["one"]), out["one"]["engine"]
    assert SR._uses_mcmc(out["several"])


def test_test_then_pool_2_studio_reads_the_engine_only():
    """A two-sided Fisher acceptance set with gaps gets no range claim; a binary TEST_THEN_POOL 2.0 rule the engine
    leaves undecided (a margin, another quantity) gets no Wald test from the Studio either."""
    ds, _ = _ds("synthetic_pscl_imbalanced_v1")
    gap = json.loads(json.dumps(ds))
    gap["historical"] = [{**ds["historical"][0], "x": 0, "n": 8}]; gap["current"]["control"]["n"] = 119
    assert S.ttp_pooling_range(gap, 0.05) is None                # 44 and 45 reject, 46 pools
    far = json.loads(json.dumps(ds))                             # alpha 0 pools every count, as the engine does,
    far["historical"] = [{**ds["historical"][0], "x": 600, "n": 600}]; far["current"]["control"]["n"] = 600
    assert S.ttp_pooling_range(far, 0)[:2] == (0, 600)           # even where the Fisher p-value underflows to 0
    rule = {"name": "margin", "quantity": "risk_difference", "direction": "greater", "threshold": 0.1}
    res = {"method_id": "TEST_THEN_POOL", "method_version": "2.0", "frequentist_decisions": [],
           "estimates": {"p_control": {"estimate": 0.3, "se": 0.05}, "risk_difference": {"estimate": 0.3, "se": 0.05}}}
    assert S.frequentist_p(res, rule) == (None, None)
    assert S.frequentist_p({**res, "method_version": "1.2"}, rule)[0] is not None   # 1.x results keep their Wald reading
