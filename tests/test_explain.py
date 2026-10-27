"""Result-explanation step: the number check, the submission gate, and a scripted end-to-end run (no LLM)."""
import pytest

from dynborrow.agent.backends.base import AgentTrace, LLMBackend
from dynborrow.agent.explain import ExplanationToolbox, check_explanation, results_facts
from dynborrow.agent.orchestrator import PlanningSession
from dynborrow.engine.runner import run_plan
from dynborrow.register import MethodRegister


def _cfg(cid, method, params, role="comparator"):
    return {"config_id": cid, "method_id": method, "role": role, "params": params, "label": cid}


def test_check_explanation_accepts_quoted_numbers_and_flags_invented_ones():
    facts = {"a": {"point": 0.3, "lower": 0.1521, "upper": 0.4837}, "n": 30, "level": 0.95, "w": 0.5}
    ok = check_explanation("The rate is 0.30 (95% credible interval 0.152 to 0.484) from 30 patients; weight 0.5, i.e. 50%.", facts)
    assert ok["verified"] and ok["numbers_checked"] == 7
    bad = check_explanation("The rate is 0.31 and the interval is 0.15 to 0.48; see Smith (2017).", facts)
    assert not bad["verified"] and bad["unverified"] == ["0.31"]   # 0.15 / 0.48 are 0.1521 / 0.4837 at 2 decimals; (2017) is a citation
    assert check_explanation("About 15 percent of patients responded.", {"rate": 0.1521})["verified"]
    assert not check_explanation("About 15 patients responded.", {"rate": 0.1521})["verified"]



def test_check_explanation_reads_e_notation():
    """Small continuous outcomes reach the agent in e-notation (Codex review 2026-10-26)."""
    facts = {"point": 3.1461e-06, "lower": 7.8282e-07, "upper": 5.5094e-06}
    assert check_explanation("The mean difference is 3.1461e-06 (interval 7.8282e-07 to 5.5094e-06).", facts)["verified"]
    assert check_explanation("It is 3.15e-06, or 0.0000031 in decimals.", facts)["verified"]
    bad = check_explanation("The mean difference is 3.1471e-06.", facts)   # a wrong fourth significant digit
    assert not bad["verified"] and bad["unverified"] == ["3.1471e-06"]

def test_submission_gate_rejects_unverified_numbers_then_keeps_the_last_attempt(dataset, plan_factory, tmp_path):
    plan = plan_factory(dataset, [_cfg("nb", "NO_BORROW", {}, "anchor_no_borrowing")])
    rec = run_plan(plan, dataset, MethodRegister(), out_root=tmp_path)
    tb = ExplanationToolbox(plan, rec.results, dataset, MethodRegister(), max_attempts=2)
    facts = tb.dispatch("get_results", {})
    pc = facts["configurations"][0]["estimates"]["p_control"]
    good = f"NO_BORROW gives a control response rate of {pc['point']} ({pc['interval_type']} interval {pc['lower']} to {pc['upper']})."
    r1 = tb.dispatch("submit_explanation", {"text": good + " The posterior probability was 0.123456."})
    assert r1["accepted"] is False and r1["unverified_numbers"] == ["0.123456"] and r1["attempts_left"] == 1
    r2 = tb.dispatch("submit_explanation", {"text": good + " The posterior probability was 0.123456."})
    assert r2["accepted"] is False and tb.explanation is not None and tb.explanation["check"]["verified"] is False  # kept, flagged
    tb2 = ExplanationToolbox(plan, rec.results, dataset, MethodRegister())
    tb2.dispatch("get_results", {})
    r3 = tb2.dispatch("submit_explanation", {"text": good})
    assert r3["accepted"] and r3["verified"] and tb2.explanation["text"] == good
    assert [c.name for c in tb2.calls] == ["get_results", "submit_explanation"]


class _ScriptedExplainer(LLMBackend):
    """Reads the results and writes an explanation from them, like a careful analyst would; one invented number first."""
    name = "scripted"
    model = "none"

    def run(self, system_prompt, user_message, toolbox, max_turns=16):
        f = toolbox.dispatch("get_results", {})
        cfgs = {c["config_id"]: c for c in f["configurations"]}
        nb, pool = cfgs["nb"]["estimates"]["p_control"], cfgs["pool"]["estimates"]["p_control"]
        text = (f"Without borrowing the control response rate is {nb['point']} ({nb['interval_type']} interval {nb['lower']} to {nb['upper']}); "
                f"with full pooling it is {pool['point']} ({pool['lower']} to {pool['upper']}). The {f['dataset']['pooled_historical']['studies']} historical "
                f"studies contribute {f['dataset']['pooled_historical']['n']} patients at a pooled rate of {f['dataset']['pooled_historical']['rate']}.")
        first = toolbox.dispatch("submit_explanation", {"text": text + " Roughly 97.531% of the information is borrowed."})
        assert first["accepted"] is False
        toolbox.dispatch("submit_explanation", {"text": text})
        return AgentTrace(backend=self.name, model=self.model, turns=3)


def test_session_explain_end_to_end_with_scripted_backend(dataset, plan_factory, tmp_path):
    s = PlanningSession(dataset, _ScriptedExplainer())
    s.plan = plan_factory(dataset, [_cfg("nb", "NO_BORROW", {}, "anchor_no_borrowing"), _cfg("pool", "FULL_POOL", {}, "anchor_full_pooling")])
    s.execute(out_root=tmp_path)
    with pytest.raises(RuntimeError):
        PlanningSession(dataset, _ScriptedExplainer()).explain()
    res = s.explain()
    assert res.verified and res.attempts == 2 and res.text.startswith("Without borrowing")
    assert res.check["unverified"] == [] and res.run_id == s.record.run_id
    assert s.explanation is res
