"""PS_SAM operating characteristics (examples/oc_demo_ps_sam/FINDINGS.md): the cell table and its seeds (the binary main
grid reuses the PSCL replicates), the configurations against the register, the committed summary, and a small end-to-end
run through engines/exec/simulate_participant_level.R with the collector's design check."""
import importlib.util
import json
import shutil
from dataclasses import replace

import pandas as pd
import pytest

from dynborrow import REPO_ROOT
from dynborrow.register import MethodRegister
from dynborrow.sim.participants import CONTINUOUS_PSCL_SCENARIOS, PSCL_SCENARIOS, scenario_truth

SUMMARY = REPO_ROOT / "examples" / "oc_demo_ps_sam" / "oc_ps_sam_summary.csv"


def _script():
    spec = importlib.util.spec_from_file_location("run_oc_ps_sam", REPO_ROOT / "scripts" / "run_oc_ps_sam.py")
    mod = importlib.util.module_from_spec(spec); spec.loader.exec_module(mod)
    return mod


@pytest.fixture(scope="module")
def oc():
    return _script()


def test_cells_and_seeds(oc):
    cells = oc.cells()
    assert len(cells) == 62 and len({c["cell_id"] for c in cells}) == 62
    main = [c for c in cells if c["grid"] == "main"]
    assert len(main) == 20 and {c["endpoint"] for c in main} == {"binary", "continuous"}
    # binary main cells = scripts/run_oc_pscl.py's cells: same scenario objects and seeds (seed0 11)
    for j, (name, base) in enumerate(PSCL_SCENARIOS.items()):
        for k, (eff, gamma) in enumerate({"null": 0.0, "alt": 0.7}.items()):
            c = next(c for c in main if c["cell_id"] == f"{name}_{eff}")
            assert c["seed"] == 11 * 100 + 10 * j + k and c["scenario_obj"] == replace(base, gamma=gamma)
    assert len({c["seed"] for c in cells}) == 62


def test_continuous_family_truth():
    t = {k: scenario_truth(v) for k, v in CONTINUOUS_PSCL_SCENARIOS.items()}
    mc = t["continuous_balanced"]["mean_control"]
    assert all(v["mean_control"] == pytest.approx(mc) and v["mean_difference"] == pytest.approx(3.0) for v in t.values())
    assert t["continuous_balanced"]["historical_mean"][0] == pytest.approx(mc)
    imb = t["continuous_imbalanced"]["historical_mean"][0]
    assert t["continuous_imbalanced_drift"]["historical_mean"][0] == pytest.approx(imb + 3.0)
    assert t["continuous_imbalanced_drift_neg"]["historical_mean"][0] == pytest.approx(imb - 3.0)
    # the example dataset's scenario is unchanged
    assert CONTINUOUS_PSCL_SCENARIOS["continuous_imbalanced"].ext_shift == 0.5 and CONTINUOUS_PSCL_SCENARIOS["continuous_imbalanced"].outcome_drift == 0.0


def test_configurations_are_valid_plan_parameters(oc):
    reg = MethodRegister()
    for c in oc.cells():
        spec = oc.spec_for(c, 10)
        ids = [x["config_id"] for x in spec["configurations"]]
        assert ids[:2] == ["no_borrow", "full_pool"]
        assert ids[2:] == (["ps_sam", "ps_sam_trim01", "ps_sam_nf10"] if c["endpoint"] == "continuous" else ["ps_sam", "ps_sam_trim01"])
        assert [x["method_id"] for x in spec["configurations"]] == ["NO_BORROW", "FULL_POOL"] + ["PS_SAM"] * (len(ids) - 2)
        for x in spec["configurations"][2:]:
            p = reg.validate_params(x["method_id"], x["params"], c["endpoint"])
            assert p["trim"] == ([0.01, 0.99] if x["config_id"] == "ps_sam_trim01" else [0.1, 0.9])
            # continuous: PS_SAM 1.2 requires delta; the script gives 0.2 x the true marginal SD and pins a vague prior
            assert (p.get("delta") == oc.BINARY_DELTA) if c["endpoint"] == "binary" else (p["delta"] > 0 and "nf_prior" in p)


def test_committed_summary(oc):
    tab = pd.read_csv(SUMMARY, keep_default_na=False, na_values=[""])
    assert list(tab.columns) == oc.COLUMNS and len(tab) == 10 * 4 + 10 * 5 + 22 * 4 + 20 * 5 == 278
    # exactly one row per cell x configuration of the current design, with the right method
    want = [(c["scenario"], c["effect"], x["config_id"], x["method_id"]) for c in oc.cells() for x in oc.spec_for(c, 1000)["configurations"]]
    assert list(zip(tab.scenario, tab.effect, tab.config_id, tab.method_id)) == want
    assert set(tab.reps) == {1000} and (tab.fitted + tab.failed == tab.reps).all()
    failed = tab[tab.failed > 0]
    assert set(failed.scenario) == {"balanced_ext600", "continuous_balanced_ext600"} and set(failed.trim) == {"0.1-0.9"}
    # binary main-grid anchors = the anchors of examples/oc_demo_pscl (same replicates, engine and seeds)
    for _, r in tab[(tab.grid == "main") & (tab.endpoint == "binary") & tab.method_id.isin(["NO_BORROW", "FULL_POOL"])].iterrows():
        ref = json.loads((REPO_ROOT / "examples" / "oc_demo_pscl" / f"{r.scenario}_{r.effect}.oc.json").read_text())
        a = next(x for x in ref["results"] if x["config_id"] == r.config_id)
        for mine, theirs in ((r.rejection_rate, a["rd"]["rejection_rate"]), (r.coverage, a["rd"]["coverage"]),
                             (r.bias, a["rd"]["bias"]), (r.bias_control, a["p_control"]["bias"])):
            assert mine == pytest.approx(theirs, rel=1e-5, abs=1e-9)
    ps = tab[tab.method_id == "PS_SAM"]
    assert ((ps.mean_weight >= 0) & (ps.mean_weight <= 1)).all() and (ps.weight_q10 <= ps.weight_q90).all()


@pytest.mark.skipif(shutil.which("Rscript") is None, reason="needs R")
def test_small_end_to_end_run_and_design_check(oc, tmp_path):
    cells = oc.cells()
    for cid in ("imbalanced_null", "continuous_imbalanced_drift_neg_alt"):
        i = next(i for i, c in enumerate(cells) if c["cell_id"] == cid)
        assert oc.run_cell(i, tmp_path, 3) == 0
        res = json.loads((tmp_path / f"{cid}.oc.json").read_text())
        oc.check_result(cells[i], res, 3)
        assert [r["config_id"] for r in res["results"]] == [x["config_id"] for x in oc.spec_for(cells[i], 3)["configurations"]]
        for r in res["results"]:
            assert r["fitted"] == 3 and r["failed"] == 0
            if r["method_id"] == "PS_SAM":
                assert 0 <= r["mean_weight"] <= 1 and r["mean_kish_ess"] > 0 and 0 <= r["mean_trimmed_frac"] < 1
                assert r["mean_effect_sd"] > 0 and "mean_smd_after_x4" in r
        reps = pd.read_csv(tmp_path / f"{cid}.reps.csv.gz")
        assert len(reps) == 3 * len(res["results"]) and {"effect_sd", "kish_ess", "delta"} <= set(reps.columns)
        with pytest.raises(ValueError):
            oc.check_result(cells[i], dict(res, cell=dict(res["cell"], seed=res["cell"]["seed"] + 1)), 3)
        with pytest.raises(ValueError):
            oc.check_result(cells[i], res, 1000)
        with pytest.raises(ValueError):                                   # the result's own counts, not only the spec's
            oc.check_result(cells[i], dict(res, reps=4), 3)
        with pytest.raises(ValueError):
            oc.check_result(cells[i], dict(res, results=[dict(r, reps=4) if r["config_id"] == "full_pool" else r for r in res["results"]]), 3)
        swapped = [dict(r, method_id="FULL_POOL") if r["config_id"] == "no_borrow" else r for r in res["results"]]
        with pytest.raises(ValueError):
            oc.check_result(cells[i], dict(res, results=swapped), 3)
        short = [dict(r, fitted=r["fitted"] - 1) if r["config_id"] == "ps_sam" else r for r in res["results"]]
        with pytest.raises(ValueError):
            oc.check_result(cells[i], dict(res, results=short), 3)
