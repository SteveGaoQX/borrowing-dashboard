"""The four demonstration data sets (examples/datasets/demo*, scripts/make_examples.py): each one must show its point
when the engines run it at the default settings, with the decision threshold 0.975 (frequentist methods: one-sided
p < 0.025). A change of an engine or a default that moves a decision across the threshold fails here, so the demo is
never shown telling a different story."""
import json
from statistics import NormalDist

import pytest

from dynborrow import EXAMPLES_DIR
from dynborrow.engine.runner import run_plan
from dynborrow.ingest import check_dataset
from dynborrow.screening import comparison_plan

DATASETS = EXAMPLES_DIR / "datasets"
DEMOS = ("demo1_borrowing_helps", "demo2_external_worse", "demo3_external_better", "demo4_covariates_explain")
SKIP = ["PP_FIXED", "DISCOUNT_PRIOR", "COMMENSURATE"]     # not part of the demo's story; the Stan fit only costs time


def _load(name: str) -> dict:
    return json.loads((DATASETS / f"{name}.json").read_text())


def _rejects(result: dict) -> bool:
    """Reject H0: effect <= 0. Bayesian: P(RD > 0 | data) > 0.975; frequentist: one-sided Wald p < 0.025."""
    assert result["status"] == "ok", result.get("error")
    dp = result.get("decision_probabilities") or []
    if dp and dp[0].get("posterior_probability") is not None:
        return dp[0]["posterior_probability"] > 0.975
    rd = result["estimates"]["risk_difference"]
    return 1 - NormalDist().cdf(rd["estimate"] / rd["se"]) < 0.025


def _worst_smd(result: dict) -> float:
    rows = result["borrowing"]["ps_diagnostics"]["smd"]["rows"]
    key = "after_weighting" if any("after_weighting" in r for r in rows) else "within_strata"
    return max(abs(r[key]) for r in rows)


@pytest.fixture(scope="module")
def runs(tmp_path_factory):
    out = {}
    for name in DEMOS:
        ds = _load(name)
        pl = bool(ds.get("participant_level"))
        plan = comparison_plan(ds, dataset_dir=DATASETS, exclude=SKIP + (["RMAP"] if pl else []),
                               overrides={"PS_SAM": {"delta": 0.1}} if pl else None)
        plan["status"] = "confirmed"
        rec = run_plan(plan, ds, out_root=tmp_path_factory.mktemp(name), dataset_dir=DATASETS, allow_pending=True)
        out[name] = {r["config_id"]: r for r in rec.results}
    return out


def test_demo_datasets_are_valid_and_carry_their_truth():
    for name in DEMOS:
        ds = _load(name)
        check_dataset(ds, DATASETS)
        assert ds["title"].startswith("Demo ") and ds["provenance"]["source"] == "synthetic"
        assert ds["provenance"]["truth"]["p_treatment"] >= ds["provenance"]["truth"]["p_control"]
    assert _load("demo2_external_worse")["provenance"]["truth"]["p_treatment"] == _load("demo2_external_worse")["provenance"]["truth"]["p_control"]


def test_demo1_borrowing_helps(runs):
    r = runs["demo1_borrowing_helps"]
    assert not _rejects(r["no_borrow"])                               # the 30-patient control arm alone is not enough
    for cid in ("full_pool", "npp", "rmap", "sam", "test_then_pool"):
        assert _rejects(r[cid]), cid                                  # agreeing external controls: every method borrows and rejects
    assert r["test_then_pool"]["borrowing"]["weight"]["value"] == 1


def test_demo2_external_controls_worse_pooling_gives_a_false_positive(runs):
    r = runs["demo2_external_worse"]
    assert _rejects(r["full_pool"])                                   # no true effect: this rejection is false
    for cid in ("no_borrow", "npp", "rmap", "sam", "test_then_pool"):
        assert not _rejects(r[cid]), cid                              # the methods that see the conflict do not reject
    assert r["test_then_pool"]["borrowing"]["weight"]["value"] == 0 and r["sam"]["borrowing"]["weight"]["value"] < 0.1


def test_demo3_external_controls_better_pooling_hides_the_effect(runs):
    r = runs["demo3_external_better"]
    assert _rejects(r["no_borrow"])                                   # the effect is real and the trial alone shows it
    assert not _rejects(r["full_pool"]) and not _rejects(r["npp"])    # pooling hides it; NPP still borrows about a third
    for cid in ("sam", "pscl_a40", "ps_sam", "test_then_pool"):
        assert _rejects(r[cid]), cid                                  # these keep the conclusion
    for cid in ("pscl_a40", "ps_sam"):
        assert _worst_smd(r[cid]) <= 0.1, cid                         # balance after adjustment passes: no caveat on the page


def test_demo4_covariates_explain_the_gap(runs):
    r = runs["demo4_covariates_explain"]
    for cid in ("no_borrow", "full_pool", "npp", "sam", "test_then_pool"):
        assert not _rejects(r[cid]), cid                              # unadjusted: a conflict, so no borrowing and no rejection
    assert r["sam"]["borrowing"]["weight"]["value"] < 0.2 and r["test_then_pool"]["borrowing"]["weight"]["value"] == 0
    for cid in ("pscl_a40", "ps_sam"):
        assert _rejects(r[cid]), cid                                  # adjusted for the covariates: borrow and reject
        assert _worst_smd(r[cid]) <= 0.1, cid
    assert r["ps_sam"]["borrowing"]["weight"]["value"] > 0.5
