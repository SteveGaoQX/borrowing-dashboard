"""PS-SAM on the Python side: register schemas and defaults, compatibility (participant-level records required, as for
PSCL), the example plans, the round trip run_plan -> R engine -> result schema on both endpoints, the refusal of
aggregate-only data, and the dashboard's diagnostics figures and slider."""
import json

import pytest

from dynborrow import EXAMPLES_DIR
from dynborrow.app import views
from dynborrow.engine.runner import run_plan
from dynborrow.plans import example_plan
from dynborrow.register import MethodRegister, ParamError
from dynborrow.schemas import schema_errors
from conftest import reference_power_prior_engines

DATASETS = EXAMPLES_DIR / "datasets"


def _load(name: str) -> dict:
    return json.loads((DATASETS / f"{name}.json").read_text())


def test_register_entry_parameters_and_their_sources():
    reg = MethodRegister()
    m = reg.get("PS_SAM")
    assert m.status == "ready" and m.endpoints == ["binary", "continuous"] and m.data_requirements["participant_level"] is True
    assert reg.validate_params("PS_SAM", {"delta": 0.15}) == {"delta": 0.15, "trim": [0.1, 0.9]}
    with pytest.raises(ParamError):
        reg.validate_params("PS_SAM", {}, "continuous")                              # continuous: delta is required too (PS_SAM 1.2)
    assert reg.validate_params("PS_SAM", {"delta": 20, "nf_prior": {"mean": 0, "sd": 50}}, "continuous")["delta"] == 20
    with pytest.raises(ParamError):
        reg.validate_params("PS_SAM", {})                                            # binary: delta is required
    for bad in ({"delta": 1.5}, {"delta": 0.1, "trim": [0.1]}, {"delta": 0.1, "trim": [-0.1, 0.9]},
                {"delta": 0.1, "nf_prior": {"mean": 0, "sd": 1}}, {"delta": 0.1, "ps_method": "Matching"}):
        with pytest.raises(ParamError):
            reg.validate_params("PS_SAM", bad)
    with pytest.raises(ParamError):
        reg.validate_params("PS_SAM", {"nf_prior": {"dist": "beta", "a": 1, "b": 1}}, "continuous")
    # each default says where it comes from (codebase/methods/B4_ps_sam/HYPERPARAMS.md has the full table)
    for ep in ("binary", "continuous"):
        props = m.params_schema_for(ep)["properties"]
        assert "RWD_lang" in props["trim"]["description"] and "control_vague_prior" in props["nf_prior"]["description"]
    assert "required" in m.params_schema_for("continuous")["properties"]["delta"]["description"]
    assert "unit-information" in m.params_schema_for("continuous")["properties"]["nf_prior"]["description"]
    assert "required" in m.params_schema_for("binary")["properties"]["delta"]["description"]


def test_compatibility_needs_participant_level_records():
    reg = MethodRegister()
    for name in ("synthetic_concordant_v1", "rbest_crohn"):
        row = {r["method_id"]: r for r in reg.compatibility(_load(name))}["PS_SAM"]
        assert not row["compatible"] and any("participant-level" in x for x in row["reasons"]), name
    for name in ("synthetic_pscl_imbalanced_v1", "synthetic_pscl_continuous_imbalanced_v1"):
        assert {r["method_id"]: r for r in reg.compatibility(_load(name))}["PS_SAM"]["compatible"], name


@pytest.mark.parametrize("name, quantities", [
    ("synthetic_pscl_imbalanced_v1", ("p_control", "p_treatment", "risk_difference")),
    ("synthetic_pscl_continuous_imbalanced_v1", ("mean_control", "mean_treatment", "mean_difference")),
])
def test_example_plan_runs_ps_sam_end_to_end(name, quantities, tmp_path):
    ds = _load(name)
    plan = reference_power_prior_engines(example_plan(ds, status="confirmed", dataset_dir=DATASETS, include_sensitivity=False))   # no CmdStan: reference engines
    cfg = next(c for c in plan["configurations"] if c["method_id"] == "PS_SAM")
    rec = run_plan(plan, ds, MethodRegister(), out_root=tmp_path, dataset_dir=DATASETS)
    # RMAP with participant-level covariates fits through hdbayes (CmdStan); GitHub's CI has no CmdStan
    ran = [r for r in rec.results if "CmdStan was not found" not in (r.get("error") or "")]
    assert all(r["method_id"] == "RMAP" for r in rec.results if r not in ran)
    assert [r["status"] for r in ran] == ["ok"] * len(ran), [r.get("error") for r in ran]
    r = next(r for r in rec.results if r["method_id"] == "PS_SAM")
    assert schema_errors(r, "result") == []
    assert set(r["estimates"]) == set(quantities)
    b = r["borrowing"]
    assert b["weight"]["definition"] == "sam_data_dependent_weight" and 0 < b["weight"]["value"] < 1
    assert {"ps_model", "trimming", "weighting", "informative_prior", "smd", "ps_histogram", "thresholds"} <= set(b["ps_diagnostics"])
    assert b["ps_diagnostics"]["trimming"]["range"] == [0.1, 0.9]
    assert [c["component"] for c in b["control_prior_mixture"]] == ["ps_informative_1", "vague"]
    assert 0 < b["comparison"]["borrowed_fraction"] < 1
    cd = b["conflict_diagnostics"]
    assert cfg["params"] == {"delta": plan["estimand"]["clinical_margin"]} and cd["delta"] == pytest.approx(plan["estimand"]["clinical_margin"])
    if quantities[0] == "p_control":
        assert cd["nf_prior_source"] == "the plan's control_vague_prior"
    else:
        assert cd["nf_prior_source"].startswith("SAMprior's default unit-information")
    p = r["decision_probabilities"][0]["posterior_probability"]
    assert 0 <= p <= 1
    # the envelope sent to R carries the register defaults; the run record lists the call with its parameters
    env = json.loads((tmp_path / rec.run_id / "ps_sam.envelope.json").read_text())
    assert env["config"]["params"]["trim"] == [0.1, 0.9]
    assert next(c for c in rec.executed_calls if c["method_id"] == "PS_SAM")["params"]["trim"] == [0.1, 0.9]
    tab = views.results_table(rec.results)
    assert tab.loc[tab.method == "PS_SAM", "point type"].item() == "posterior mean"


def test_aggregate_only_data_is_refused_with_a_clear_message(plan_factory, tmp_path):
    ds = _load("synthetic_concordant_v1")
    plan = plan_factory(ds, [{"config_id": "nb", "method_id": "NO_BORROW", "role": "anchor_no_borrowing", "params": {"engine": "analytic"}, "label": "nb"},
                             {"config_id": "ps_sam", "method_id": "PS_SAM", "role": "primary", "params": {"delta": 0.15}, "label": "PS-SAM"}])
    rec = run_plan(plan, ds, MethodRegister(), out_root=tmp_path)
    by = {r["config_id"]: r for r in rec.results}
    assert by["nb"]["status"] == "ok"
    assert by["ps_sam"]["status"] == "failed" and "participant-level records" in by["ps_sam"]["error"]


def test_dashboard_figures_read_ps_sam_and_pscl_diagnostics():
    ps_sam = {"smd": {"rows": [{"covariate": "x1", "before": 0.4, "after_trimming": 0.1, "after_weighting": -0.05},
                               {"covariate": "x2", "before": None, "after_trimming": None, "after_weighting": None}]},
              "ps_histogram": {"breaks": [0, 0.5, 1], "current_control": [1, 2], "external_retained": [3, 1], "external_trimmed": [2, 0], "trim": [0.1, 0.9]},
              "thresholds": {"abs_smd": 0.1}}
    f = views.smd_fig(ps_sam)
    assert [t.name for t in f.data] == ["before trimming", "after trimming", "after PS weighting"]
    assert list(f.data[2].x) == [0.05, None]
    h = views.ps_hist_fig(ps_sam)
    assert [t.name for t in h.data] == ["current control", "external, retained", "external, trimmed"]
    assert sorted(s.x0 for s in h.layout.shapes) == [0.1, 0.9] and "trimming range" in h.layout.xaxis.title.text
    pscl = {"smd": {"rows": [{"covariate": "x1", "before": 0.4, "after_trimming": 0.1, "within_strata": 0.02}]},
            "ps_histogram": {"breaks": [0, 0.5, 1], "current_control": [1, 2], "current_treatment": [2, 2], "external_retained": [3, 1], "external_trimmed": [2, 0]},
            "strata": [{"ps_lower": 0.0, "ps_upper": 0.5}, {"ps_lower": 0.5, "ps_upper": 1.0}]}
    assert [t.name for t in views.smd_fig(pscl).data] == ["before trimming", "after trimming", "within strata (pooled)"]
    hp = views.ps_hist_fig(pscl)
    assert len(hp.layout.shapes) == 3 and "stratum boundaries" in hp.layout.xaxis.title.text


def test_sensitivity_rows_read_the_continuous_delta(tmp_path):
    """Continuous PS-SAM takes the plan's clinical margin as delta (PS_SAM 1.2: delta required); the sensitivity view
    reads it from the base configuration."""
    from dynborrow.app import app
    ds = _load("synthetic_pscl_continuous_imbalanced_v1")
    plan = example_plan(ds, status="confirmed", dataset_dir=DATASETS, include_sensitivity=False)
    base = next(c for c in plan["configurations"] if c["method_id"] == "PS_SAM")
    assert base["params"]["delta"] == plan["estimand"]["clinical_margin"]
    plan["configurations"] = [base]
    plan["sensitivity"] = [{"base_config_id": base["config_id"], "param": "delta", "values": [0.5, 2.0]}]
    rec = run_plan(plan, ds, MethodRegister(), out_root=tmp_path, dataset_dir=DATASETS)
    rows = app.sens_rows(base, "delta", [0.5, 2.0], rec.results, "continuous")
    margin = plan["estimand"]["clinical_margin"]
    assert [v for v, _ in rows][1:] == [0.5, 2.0] and rows[0][0] == pytest.approx(margin, rel=1e-6)
    assert app.effective_param(base, "delta", rec.results, "continuous") == pytest.approx(margin, rel=1e-6)
    # a register default fills a parameter the plan left out; an explicit value wins; unknown -> None
    assert app.effective_param({"config_id": "r", "method_id": "RMAP", "params": {}}, "robust_weight", [], "binary") == 0.2
    assert app.effective_param({"config_id": "s", "method_id": "SAM", "params": {"delta": 0.1}}, "delta", [], "binary") == 0.1
    assert app.effective_param({"config_id": "p", "method_id": "PS_SAM", "params": {}}, "delta", [], "continuous") is None


def test_ps_sam_delta_slider_follows_the_outcome_scale():
    from dynborrow.app import app
    cont = _load("synthetic_pscl_continuous_imbalanced_v1")
    lo, hi, step, _ = app.sens_params("PS_SAM", cont)["delta"]
    sd = cont["current"]["control"]["sd"]
    assert step == pytest.approx(sd / 20, rel=0.02) and lo == step and hi == pytest.approx(1.5 * sd, rel=0.02)
    assert app.sens_params("PS_SAM", _load("synthetic_pscl_imbalanced_v1"))["delta"][:3] == (0.02, 0.4, 0.01)
