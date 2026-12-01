"""The four demonstration data sets (examples/datasets/demo*, scripts/make_examples.py): each one must show its point
when the engines run it at the default settings (every method's register default or example value, PS-SAM delta 0.15),
with the decision threshold 0.975 (frequentist methods: one-sided p < 0.025). A change of an engine or a default that
moves a decision across the threshold fails here, so the demo is never shown telling a different story. The committed
files must also be exactly what the generator writes from its seeds."""
import json
from statistics import NormalDist

import numpy as np
import pandas as pd
import pytest

from dynborrow import EXAMPLES_DIR
from dynborrow.engine.runner import run_plan
from dynborrow.ingest import check_dataset
from dynborrow.screening import comparison_plan
from dynborrow.sim.participants import DEMO_SCENARIOS, make_participant_dataset
from dynborrow.sim.scenarios import make_dataset

DATASETS = EXAMPLES_DIR / "datasets"
DEMOS = ("demo1_borrowing_helps", "demo2_external_worse", "demo3_external_better", "demo4_covariates_explain")
SKIP = ["PP_FIXED", "DISCOUNT_PRIOR", "COMMENSURATE"]     # not part of the demo's story; the Stan fit only costs time
DEMO_SEEDS = {"external_better": 1312, "covariates_explain": 887}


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


def _ps_checks_pass(result: dict) -> bool:
    """The results page's two checks on a propensity-score method, with the engine's own limits: balance after the
    adjustment (every |SMD| within the limit) and overlap (share of external controls dropped, stratum overlap,
    external controls per stratum, the requested amount borrowed). A failed balance check puts a caveat on the
    conclusion and an overlap problem puts 'Attention' on the page."""
    ps = result["borrowing"]["ps_diagnostics"]
    thr = ps.get("thresholds") or {}
    rows = ps["smd"]["rows"]
    key = "after_weighting" if any("after_weighting" in r for r in rows) else "within_strata"
    balance = max(abs(r[key]) for r in rows) <= thr.get("abs_smd", 0.1)
    trim = ps["trimming"]
    overlap = trim["n_trimmed"] / trim["n_external"] <= thr.get("trimmed_fraction", 0.2)
    for s in ps.get("strata") or []:
        overlap = overlap and s["n_external"] >= thr.get("min_external_per_stratum", 10) and s["overlap"] >= thr.get("stratum_overlap", 0.5)
    alloc = ps.get("allocation") or {}
    if alloc:
        overlap = overlap and alloc["total_borrow_realised"] >= alloc["total_borrow_requested"] - 0.5
    return balance and overlap


@pytest.fixture(scope="module")
def runs(tmp_path_factory):
    out = {}
    for name in DEMOS:
        ds = _load(name)
        pl = bool(ds.get("participant_level"))
        plan = comparison_plan(ds, dataset_dir=DATASETS, exclude=SKIP + (["RMAP"] if pl else []))
        assert not pl or next(c for c in plan["configurations"] if c["method_id"] == "PS_SAM")["params"]["delta"] == 0.15
        plan["status"] = "confirmed"
        rec = run_plan(plan, ds, out_root=tmp_path_factory.mktemp(name), dataset_dir=DATASETS, allow_pending=True)
        out[name] = {r["config_id"]: r for r in rec.results}
        if pl:   # PS-SAM at a second margin: the demo must not depend on this one setting
            only = comparison_plan(ds, dataset_dir=DATASETS, overrides={"PS_SAM": {"delta": 0.1}},
                                   exclude=[c["method_id"] for c in plan["configurations"] if c["method_id"] not in ("NO_BORROW", "FULL_POOL", "PS_SAM")] + SKIP + ["RMAP"])
            only["status"] = "confirmed"
            rec = run_plan(only, ds, out_root=tmp_path_factory.mktemp(name + "_d01"), dataset_dir=DATASETS, allow_pending=True)
            out[name]["ps_sam_delta_0.1"] = {r["config_id"]: r for r in rec.results}["ps_sam"]
    return out


def test_committed_files_are_what_the_generator_writes(tmp_path):
    """Same calls and seeds as scripts/make_examples.py. Counts, labels and seeds must be identical; the true rates (by
    quadrature) and the covariate values may differ in the last digits between platforms (seen on GitHub's Linux runner:
    16th significant digit), so numbers are compared to a relative 1e-12. The creation date is ignored."""
    hist3 = [{"study_id": "H1", "n": 100}, {"study_id": "H2", "n": 80}, {"study_id": "H3", "n": 120}]
    made = {
        "demo1_borrowing_helps": make_dataset("demo1_borrowing_helps", seed=3804, p_treatment=0.50, p_control=0.30, n_treatment=60, n_control=30,
                                              historical=[dict(h, p=0.30) for h in hist3],
                                              scenario="historical agreement; treatment effect +0.20; small current control arm", title="Demo 1: borrowing helps"),
        "demo2_external_worse": make_dataset("demo2_external_worse", seed=3260, p_treatment=0.45, p_control=0.45, n_treatment=100, n_control=50,
                                             historical=[dict(h, p=0.25) for h in hist3],
                                             scenario="no treatment effect; historical controls 20 points lower: pooling inflates the effect", title="Demo 2: external controls worse"),
        "demo3_external_better": make_participant_dataset("demo3_external_better", seed=DEMO_SEEDS["external_better"], sc=DEMO_SCENARIOS["external_better"], out_dir=tmp_path,
                                                          scenario="external_better", title="Demo 3: external controls better"),
        "demo4_covariates_explain": make_participant_dataset("demo4_covariates_explain", seed=DEMO_SEEDS["covariates_explain"], sc=DEMO_SCENARIOS["covariates_explain"],
                                                             out_dir=tmp_path, scenario="covariates_explain", title="Demo 4: covariates explain the gap"),
    }
    for name, new in made.items():
        old = _load(name)
        for d in (old, new):
            d["provenance"].pop("created_at", None)
        assert _flat(new).keys() == _flat(old).keys(), name
        for k, v in _flat(old).items():
            w = _flat(new)[k]
            if isinstance(v, float) or isinstance(w, float):
                assert w == pytest.approx(v, rel=1e-12, abs=1e-15), (name, k)
            else:
                assert w == v, (name, k)
    for name in ("demo3_external_better", "demo4_covariates_explain"):
        a = pd.read_csv(tmp_path / f"{name}.participants.csv"); b = pd.read_csv(DATASETS / f"{name}.participants.csv")
        assert list(a.columns) == list(b.columns), name
        for col in a.columns:
            if pd.api.types.is_float_dtype(b[col]):
                np.testing.assert_allclose(a[col].to_numpy(), b[col].to_numpy(), rtol=1e-12, atol=1e-15, err_msg=f"{name}: {col}")
            else:
                assert a[col].tolist() == b[col].tolist(), (name, col)


def _flat(obj, prefix=""):
    """{'a.b.0': leaf, ...}: every leaf of a nested JSON value with its path."""
    if isinstance(obj, dict):
        return {k2: v for k, val in obj.items() for k2, v in _flat(val, f"{prefix}{k}.").items()}
    if isinstance(obj, list):
        return {k2: v for i, val in enumerate(obj) for k2, v in _flat(val, f"{prefix}{i}.").items()}
    return {prefix.rstrip("."): obj}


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
    for cid in ("sam", "ps_sam", "test_then_pool"):
        assert _rejects(r[cid]), cid                                  # these see the conflict, stay out and keep the conclusion
    assert _rejects(r["ps_sam_delta_0.1"])
    assert r["sam"]["borrowing"]["weight"]["value"] < 0.1 and r["ps_sam"]["borrowing"]["weight"]["value"] < 0.2
    assert r["test_then_pool"]["borrowing"]["weight"]["value"] == 0
    # PSCL borrows its fixed 40 patients' worth whatever the outcome says: its control estimate moves towards the
    # external controls and the effect shrinks, but on this data set it still rejects
    nb, ps = r["no_borrow"]["estimates"], r["pscl_a40"]["estimates"]
    assert ps["p_control"]["estimate"] > nb["p_control"]["mean"] + 0.03 and _rejects(r["pscl_a40"])
    for cid in ("pscl_a40", "ps_sam"):
        assert _ps_checks_pass(r[cid]), cid                           # balance and overlap pass: no caveat or 'Attention' on the page


def test_demo4_covariates_explain_the_gap(runs):
    r = runs["demo4_covariates_explain"]
    for cid in ("no_borrow", "full_pool", "npp", "sam", "test_then_pool"):
        assert not _rejects(r[cid]), cid                              # unadjusted: none of them rejects
    # SAM and test-then-pool read the raw gap as a conflict and stay out; NPP and full pooling borrow the unadjusted
    # external controls and are pulled towards their higher raw rate
    assert r["sam"]["borrowing"]["weight"]["value"] < 0.2 and r["test_then_pool"]["borrowing"]["weight"]["value"] == 0
    nb = r["no_borrow"]["estimates"]["p_control"]["mean"]
    assert r["npp"]["estimates"]["p_control"]["mean"] > nb + 0.03 and r["full_pool"]["estimates"]["p_control"]["mean"] > nb + 0.08
    for cid in ("pscl_a40", "ps_sam"):
        assert _rejects(r[cid]), cid                                  # adjusted for the covariates: borrow and reject
        assert _ps_checks_pass(r[cid]), cid
    assert _rejects(r["ps_sam_delta_0.1"])
    assert r["ps_sam"]["borrowing"]["weight"]["value"] > 0.5
    # the rejection comes from precision, not from a control estimate pushed down: both adjusted control estimates stay
    # within 0.02 of the true control rate
    truth = _load("demo4_covariates_explain")["provenance"]["truth"]["p_control"]
    assert abs(r["pscl_a40"]["estimates"]["p_control"]["estimate"] - truth) <= 0.02
    assert abs(r["ps_sam"]["estimates"]["p_control"]["mean"] - truth) <= 0.02
