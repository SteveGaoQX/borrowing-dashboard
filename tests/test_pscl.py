"""PSCL covariate route: participant-level generator, participant-level checks, end-to-end run through the gates."""
import json
import math

import numpy as np
import pandas as pd
import pytest

from dynborrow import EXAMPLES_DIR
from dynborrow.app.views import results_table
from dynborrow.engine.runner import ExecutionRefused, run_plan
from dynborrow.provenance import dataset_hash
from dynborrow.register import MethodRegister
from dynborrow.schemas import SchemaError, check_dataset, participant_level_issues
from dynborrow.sim.participants import (
    PSCL_SCENARIOS,
    ParticipantScenario,
    expit,
    make_participant_dataset,
    scenario_truth,
    simulate_participants,
)

DATASETS = EXAMPLES_DIR / "datasets"


def _load(name: str) -> dict:
    return json.loads((DATASETS / f"synthetic_pscl_{name}_v1.json").read_text())


def test_quadrature_truth_matches_monte_carlo():
    rng = np.random.default_rng(11)
    n = 400_000
    for name, sc in PSCL_SCENARIOS.items():
        t = scenario_truth(sc)
        for dist, offset, target in ((sc.current, 0.0, t["p_control"]), (sc.current, sc.gamma, t["p_treatment"]),
                                     (sc.external(), sc.outcome_drift, t["historical_p"][0])):
            x = np.column_stack([rng.normal(dist.mean[0], dist.sd[0], n), rng.normal(dist.mean[1], dist.sd[1], n),
                                 rng.binomial(1, dist.prev[0], n), rng.binomial(1, dist.prev[1], n)])
            p = expit(sc.b0 + x @ np.asarray(sc.beta) + offset)
            assert abs(p.mean() - target) < 4 * p.std() / math.sqrt(n), (name, target, p.mean())
        assert t["risk_difference"] == pytest.approx(t["p_treatment"] - t["p_control"])


def test_scenarios_move_the_external_population_as_described():
    t = {k: scenario_truth(sc) for k, sc in PSCL_SCENARIOS.items()}
    # same current truth everywhere; external rate equals current only when nothing is shifted
    assert len({round(v["p_control"], 12) for v in t.values()}) == 1
    assert t["balanced"]["historical_p"][0] == pytest.approx(t["balanced"]["p_control"], abs=1e-12)
    assert t["imbalanced"]["historical_p"][0] > t["balanced"]["historical_p"][0]
    assert t["imbalanced_drift"]["historical_p"][0] > t["imbalanced"]["historical_p"][0]
    assert t["imbalanced_drift_neg"]["historical_p"][0] < t["balanced"]["p_control"]  # the type-I-inflating direction


def test_generator_is_deterministic_and_views_agree(tmp_path):
    sc = ParticipantScenario(n_treatment=40, n_control=20, n_external=60, ext_shift=0.3)
    a = simulate_participants(sc, seed=5)
    pd.testing.assert_frame_equal(a, simulate_participants(sc, seed=5))
    ds = make_participant_dataset("gen_test", 5, sc, tmp_path)
    check_dataset(ds, tmp_path)  # raises on any error
    assert participant_level_issues(ds, tmp_path) == []
    df = pd.read_csv(tmp_path / "gen_test.participants.csv")
    assert len(df) == 120 and set(df.source) == {"current", "historical"}
    assert ds["current"]["control"]["x"] == int(df[(df.source == "current") & (df.arm == "control")].outcome.sum())


@pytest.mark.parametrize("edit, message", [
    (lambda d: d.assign(outcome=d.outcome.where(d.index != 0, 3)), "outcome must be 0/1"),
    (lambda d: d.assign(x1=d.x1.where(d.index != 4, np.nan)), "covariate 'x1' has 1 missing"),
    (lambda d: d.drop(columns=["x3"]), "missing column(s): x3"),
    (lambda d: d.assign(arm=d.arm.where(~((d.source == "historical") & (d.index == d.index[d.source == "historical"][0])), "treatment")),
     "historical rows must be control arm"),
    (lambda d: d.iloc[1:], "current treatment has n=99"),
])
def test_participant_level_rejections(tmp_path, edit, message):
    ds = _load("balanced")
    df = pd.read_csv(DATASETS / ds["participant_level"]["path"])
    edit(df).to_csv(tmp_path / ds["participant_level"]["path"], index=False)
    issues = participant_level_issues(ds, tmp_path)
    assert any(message in i for i in issues), issues
    with pytest.raises(SchemaError):
        check_dataset(ds, tmp_path)


def test_missing_file_blocks_the_gate(plan_factory, tmp_path):
    ds = _load("balanced")
    plan = plan_factory(ds, [{"config_id": "pscl", "method_id": "PSCL", "role": "primary", "params": {"total_borrow": 40}, "label": "PSCL"}])
    with pytest.raises(SchemaError, match="file not found"):
        run_plan(plan, ds, MethodRegister(), out_root=tmp_path, dataset_dir=tmp_path)


def test_pscl_end_to_end(plan_factory, tmp_path):
    ds = _load("imbalanced")
    reg = MethodRegister()
    assert next(r for r in reg.compatibility(ds) if r["method_id"] == "PSCL")["compatible"]
    plan = plan_factory(ds, [
        {"config_id": "nb", "method_id": "NO_BORROW", "role": "anchor_no_borrowing", "params": {"engine": "analytic"}, "label": "no borrowing"},
        {"config_id": "pscl0", "method_id": "PSCL", "role": "comparator", "params": {"total_borrow": 0}, "label": "PSCL A = 0"},
        {"config_id": "pscl", "method_id": "PSCL", "role": "primary", "params": {"total_borrow": 50}, "label": "PSCL A = 50"},
    ])
    plan["dataset_ref"]["data_hash"] = dataset_hash(ds, DATASETS)
    rec = run_plan(plan, ds, reg, out_root=tmp_path, dataset_dir=DATASETS)
    by = {r["config_id"]: r for r in rec.results}
    assert all(r["status"] == "ok" for r in rec.results), [r.get("error") for r in rec.results]
    run_dir = tmp_path / rec.run_id
    snap = json.loads((run_dir / "dataset.json").read_text())["participant_level"]["path"]
    assert (run_dir / snap).read_bytes() == (DATASETS / ds["participant_level"]["path"]).read_bytes()
    r = by["pscl"]
    for q in ("p_control", "p_treatment", "risk_difference"):
        assert r["estimates"][q]["interval"]["type"] == "wald_confidence" and "mean" not in r["estimates"][q]
    assert r["borrowing"]["weight"]["definition"] == "ps_borrow_total"
    assert r["borrowing"]["weight"]["value"] == pytest.approx(50.0)
    dg = r["borrowing"]["ps_diagnostics"]
    assert {"strata", "smd", "trimming", "ps_histogram", "allocation"} <= set(dg)
    assert sum(s["n_borrow"] for s in dg["strata"]) == pytest.approx(50.0)
    assert dg["allocation"]["method"] == "distance" and "PS of all current participants" in dg["stratification"]
    # total_borrow = 0: strata weighted by current-control counts, so the control rate is the crude current rate
    cc = ds["current"]["control"]
    assert by["pscl0"]["estimates"]["p_control"]["estimate"] == pytest.approx(cc["x"] / cc["n"], abs=1e-14)
    assert by["pscl0"]["borrowing"]["weight"]["value"] == 0
    # the decision rule is not turned into a probability for the frequentist route
    assert r["decision_probabilities"] == [] and any("frequentist" in w for w in r["warnings"])
    tab = results_table(rec.results)
    assert set(tab.loc[tab.method == "PSCL", "point type"]) == {"frequentist estimate"}
    assert tab.loc[tab.config_id == "nb", "point type"].item() == "posterior mean"


def test_gate_refuses_a_stale_participant_file(plan_factory, tmp_path):
    ds = _load("balanced")
    src = DATASETS / ds["participant_level"]["path"]
    (tmp_path / src.name).write_bytes(src.read_bytes())
    plan = plan_factory(ds, [{"config_id": "pscl", "method_id": "PSCL", "role": "primary", "params": {"total_borrow": 40}, "label": "PSCL"}])
    plan["dataset_ref"]["data_hash"] = dataset_hash(ds, tmp_path)
    df = pd.read_csv(tmp_path / src.name)
    df.loc[0, "x1"] += 1.0  # records edited after the plan was drafted; counts still agree
    df.to_csv(tmp_path / src.name, index=False)
    with pytest.raises(ExecutionRefused, match="hash"):
        run_plan(plan, ds, MethodRegister(), out_root=tmp_path, dataset_dir=tmp_path)


@pytest.mark.parametrize("name", ["balanced", "continuous_imbalanced"])
def test_example_plan_prefills_pscl_a_at_most_the_external_controls(name):
    """The starting A is 80% of the current control arm, capped at the number of external controls."""
    from dynborrow.plans import example_plan, pscl_default_total_borrow
    ds = _load(name)
    n_c, n_ext = ds["current"]["control"]["n"], sum(h["n"] for h in ds["historical"])
    pscl = lambda d: next(c for c in example_plan(d, dataset_dir=DATASETS, include_sensitivity=False)["configurations"]
                          if c["method_id"] == "PSCL")
    assert pscl(ds)["params"]["total_borrow"] == round(0.8 * n_c) < n_ext          # enough external controls: 0.8 n_C
    few = json.loads(json.dumps(ds)); few["historical"][0]["n"] = 12                  # fewer than 0.8 n_C = 40
    if "x" in few["historical"][0]:
        few["historical"][0]["x"] = min(few["historical"][0]["x"], 12)
    assert pscl_default_total_borrow(few) == 12
    c = pscl(few)
    assert c["params"]["total_borrow"] == 12 and c["config_id"] == "pscl_a12" and "A = 12" in c["label"]
