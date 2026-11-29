"""Studio dashboard rules (src/dynborrow/app/studio_support.py) and the analyst's decision cut-off in compare-all plans."""
import json

import pytest

from dynborrow import EXAMPLES_DIR
from dynborrow.agent.explain import Quotable
from dynborrow.app import studio_support as S
from dynborrow.register import MethodRegister
from dynborrow.screening import assess_covariates, comparison_plan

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


def test_typical_runtime_uses_the_endpoints_engine(monkeypatch):
    monkeypatch.setenv("DYNBORROW_DEFAULT_SITE", "local")
    monkeypatch.delenv("DYNBORROW_LOCAL_STAN", raising=False)
    monkeypatch.delenv("DYNBORROW_LOCAL_JAGS", raising=False)
    # a machine that does not compile Stan or run JAGS: those fits go to the cluster
    assert S.typical_runtime("COMMENSURATE", R, "binary")["remote"] is True          # rstan
    assert S.typical_runtime("COMMENSURATE", R, "continuous")["remote"] is False     # quadrature, local
    assert S.typical_runtime("SURV_EXNEX", R, "survival")["label"].endswith("cluster")
    # a machine with local Stan and JAGS: nothing goes to the cluster
    monkeypatch.setenv("DYNBORROW_LOCAL_STAN", "1")
    monkeypatch.setenv("DYNBORROW_LOCAL_JAGS", "1")
    assert S.typical_runtime("COMMENSURATE", R, "binary")["remote"] is False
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
    assert "percentage points" in vals["SAM"]["hint"] and "50" in vals["PSCL"]["hint"]
    assert S.value_meaning("PP_FIXED", "a0", 0.17, ds) == "counts about 51 of the 300 historical controls"
    assert S.check_value("SAM", "delta", 0.1, R, "binary") is None
    assert S.check_value("SAM", "delta", 2.0, R, "binary") is not None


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


def test_unset_value_keeps_its_field_and_is_left_to_the_methods_default():
    ds, d = _ds("synthetic_pscl_continuous_imbalanced_v1")    # continuous PS-SAM: the plan leaves delta to the engine
    plan = comparison_plan(ds, R, d)
    vals, src = S.initial_values(plan, ds)
    assert vals["PS_SAM"] == {"delta": None} and src["PS_SAM"] == "unset"
    assert src["SAM"] == "example" and vals["SAM"]["delta"] == pytest.approx(3.295)
    note = S.value_source_note("unset", "PS_SAM", "continuous")
    assert note.startswith("not set") and "0.2 x the current-control sd" in note
    assert S.value_source_note("yours", "PS_SAM", "continuous") == "your value"
    assert S.value_source_note("example", "SAM", "continuous").startswith("prefilled example")
    # unset is no override (the method's default applies); a value the analyst enters is one, and the plan takes it
    opts = S.run_options(["SAM", "PS_SAM"], ["SAM", "PS_SAM"], vals, 0.975)
    assert "PS_SAM" not in opts["overrides"] and opts["overrides"]["SAM"] == vals["SAM"]
    mine = S.run_options(["SAM", "PS_SAM"], ["PS_SAM"], {**vals, "PS_SAM": {"delta": 2.5}}, 0.975)
    assert mine["overrides"] == {"PS_SAM": {"delta": 2.5}} and mine["exclude"] == ["SAM"]
    ran = comparison_plan(ds, R, d, overrides=mine["overrides"], exclude=mine["exclude"], decision_probability=0.975)
    assert next(c for c in ran["configurations"] if c["method_id"] == "PS_SAM")["params"]["delta"] == 2.5
    # the assistant may propose it too: every analyst value is offered, set or not
    act = {"type": "set_value", "method_id": "PS_SAM", "param": "delta", "value": 2.5, "label": ""}
    assert S.check_actions([act], ["PS_SAM"], {m: {"param": next(iter(v))} for m, v in vals.items()})[0]["value"] == 2.5
    binary, d2 = _ds("synthetic_pscl_balanced_v1")             # binary: every analyst value has an example
    assert set(S.initial_values(comparison_plan(binary, R, d2), binary)[1].values()) == {"example"}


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
    from scipy.stats import chi2_contingency
    ds, _ = _ds("synthetic_pscl_imbalanced_v1")
    X, N = ds["historical"][0]["x"], ds["historical"][0]["n"]
    for n in (50, 300):                                # the page gives counts: exact where a rounded rate is not
        big = json.loads(json.dumps(ds)); big["current"]["control"]["n"] = n
        lo, hi, ph = S.ttp_pooling_range(big)
        assert ph == pytest.approx(X / N)
        for x in range(n + 1):                         # prop.test(correct = FALSE) = Pearson chi-square, no correction
            pools = chi2_contingency([[x, n - x], [X, N - X]], correction=False)[1] > 0.05
            assert pools == (lo <= x <= hi)
    assert S.ttp_pooling_range(big)[:2] == (109, 155)


def test_plan_guide_numbers_and_words():
    ds, _ = _ds("synthetic_pscl_imbalanced_v1")
    assert S.npp_share_when_rates_match(ds) == (162, 300)          # a0 about 0.54 even when the rates match
    assert S.plan_guide("TEST_THEN_POOL", ds) == {
        "does": "All or nothing: pools all historical controls unless a test finds a difference.", "set": "test at 5%",
        "note": "Pools all of them if 15–29 of your 50 controls have the outcome."}
    assert S.plan_guide("NPP", ds)["note"] == "Never borrows all: on average about 162 of 300 even when the rates match."
    assert S.plan_guide("PSCL", ds, 40)["set"] == "up to 40 patients"
    assert S.plan_guide("SAM", ds, 0.15)["set"] == "δ = 0.15" and S.plan_guide("PS_SAM", ds, None)["set"] == "δ: method default"
    for mid in ("NPP", "SAM", "PS_SAM", "TEST_THEN_POOL", "PSCL", "RMAP", "SURV_EXNEX", "PP_FIXED", "COMMENSURATE",
                "DISCOUNT_PRIOR", "ADJ_REG"):
        g = S.plan_guide(mid, ds)
        assert g["does"] and len(g["does"].split()) <= 16                       # one short line each
        assert g["note"] is None or len(g["note"].split()) <= 16
    assert S.value_meaning("SAM", "delta", 0.10, ds).startswith("10 percentage points: leans on the history (weight above ½) "
                                                                 "while 20 to 24 of your 50 controls have the outcome")
    assert "±5.0 points" in S.value_meaning("PS_SAM", "delta", 0.10, ds)
    assert "when that rate is between 11% and 89%" in S.value_meaning("PS_SAM", "delta", 0.10, ds)
    assert S.field_label("SAM", "delta", "binary") == "δ, clinically significant difference in the control rate"
    assert [m for m, _ in S.benchmark_lines(ds)] == ["NO_BORROW", "FULL_POOL"]
    assert S.inference_word("PSCL") == "Frequentist" and S.inference_word("SAM") == "Bayesian" and S.inference_word("NO_BORROW") is None
    assert S.covariate_chip("PS_SAM") == "adjusts for covariates" and S.covariate_chip("SAM") is None


def test_delta_explainer_escapes_the_endpoint_name():
    from dynborrow.app import studio as St
    html = str(St.delta_details("SAM", "continuous", S.value_hint("SAM", "delta", {
        "endpoint": {"type": "continuous", "name": "<img src=x onerror=alert(1)>"}, "historical": [], "current": {}})))
    assert "<img" not in html and "&lt;img" in html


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
    assert "all the historical data" in dict(S.benchmark_lines(s2))["FULL_POOL"]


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
    assert f"while {a} to {b} of your 3000 controls" in S.value_meaning("SAM", "delta", 0.10, tiny)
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
