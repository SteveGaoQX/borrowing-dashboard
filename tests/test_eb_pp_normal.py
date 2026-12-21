"""Continuous A3a (EB_PP 1.0, ready, continuous only): registration, gates and Python-to-R result validation."""
import pytest
from dynborrow.engine.runner import ExecutionRefused, gate_plan, run_plan
from dynborrow.register import MethodRegister, ParamError
from dynborrow.schemas import schema_errors
from conftest import base_plan


def inputs(current):
    data = dict(schema_version="0.1", dataset_id="eb_normal", endpoint=dict(type="continuous", name="score", direction="higher_is_better"),
                design=dict(arms=2, randomized=True),
                current=dict(control=dict(n=50, mean=current, sd=1), treatment=dict(n=50, mean=1, sd=1)),
                historical=[dict(study_id="H1", arm="control", n=10, mean=.4, sd=1)],
                provenance=dict(source="synthetic", created_at="2026-11-30"))
    plan = base_plan(data, [dict(config_id="eb_normal", method_id="EB_PP", role="primary", label="Continuous EB", params={})])
    plan["estimand"] = dict(quantities=["mean_control", "mean_treatment", "mean_difference"],
                            treatment_prior=dict(dist="normal", mean=0, sd=10), control_vague_prior=dict(dist="normal", mean=0, sd=1000))
    plan["decision_rules"] = [dict(name="superiority",quantity="mean_difference",direction="greater",threshold=0,probability=.975)]
    return data, plan


def test_registration_and_gates():
    reg = MethodRegister()
    data, plan = inputs(.4)
    m = reg.get("EB_PP")
    assert m.status == "ready" and m.version == "1.0" and m.endpoints == ["continuous"]
    assert reg.validate_params("EB_PP", {}, "continuous") == {"engine":"analytic", "initial_prior":"flat"}
    for endpoint in ("binary", "survival"):
        with pytest.raises(ParamError, match=f"no {endpoint} engine"):
            reg.validate_params("EB_PP", {}, endpoint)
    assert not any("development mode" in n for n in gate_plan(plan, data, reg))
    for params in ({"initial_prior":"normal"}, {"engine":"marginal_mle"}, {"a0":.5}):
        with pytest.raises(ParamError): reg.validate_params("EB_PP", params, "continuous")
    from test_register_engine_parity import _engine_reads, _schema_params
    assert _engine_reads(("32_engine_eb_pp_normal.R","engine_eb_pp_normal")) == _schema_params("EB_PP","continuous")
    # several historical studies are pooled (0.2); none is refused before anything runs, also in development mode
    none = dict(data, historical=[])
    plan0 = base_plan(none, plan["configurations"])
    plan0["estimand"], plan0["decision_rules"] = plan["estimand"], plan["decision_rules"]
    with pytest.raises(ExecutionRefused, match="EB_PP requires at least one historical study"):
        gate_plan(plan0, none, reg)


@pytest.mark.parametrize("current, expected", [(.4,1),(.9,.1/.23),(1.5,.1/1.19),(2.4,.1/3.98)])
def test_python_r_roundtrip(tmp_path, current, expected):
    data, plan = inputs(current)
    record = run_plan(plan, data, MethodRegister(), out_root=tmp_path)
    result = record.results[0]
    assert result["status"] == "ok", result.get("error")
    assert not schema_errors(result,"result")
    delta = result["borrowing"]["weight"]["value"]
    assert delta == pytest.approx(expected, abs=1e-12)
    assert result["borrowing"]["weight"]["definition"] == "eb_marginal_mle_delta"
    variance = 1/(50+expected/.1)
    mean = variance*(50*current+expected*.4/.1)
    control = result["estimates"]["mean_control"]
    assert control["mean"] == pytest.approx(mean, abs=1e-12)
    assert control["sd"]**2 == pytest.approx(variance, abs=1e-12)
    assert result["decision_probabilities"][0]["basis"] == "exact"
    assert result["provenance"]["mc_se_mean_difference"] == 0
    assert any("flat" in w for w in result["warnings"])


def test_several_histories_run_pooled(tmp_path):
    """Several historical studies: Gravestock & Held (2019) Pooled, one common delta (the gates no longer refuse them)."""
    data, _ = inputs(.9)
    data["historical"].append(dict(study_id="H2", arm="control", n=30, mean=.2, sd=1))
    _, plan = inputs(.9)
    from dynborrow.provenance import dataset_hash
    plan["dataset_ref"]["data_hash"] = dataset_hash(data)
    gate_plan(plan, data, MethodRegister())
    row = next(r for r in MethodRegister().compatibility(data) if r["method_id"] == "EB_PP")
    assert row["compatible"], row
    result = run_plan(plan, data, MethodRegister(), out_root=tmp_path).results[0]
    assert result["status"] == "ok", result.get("error")
    assert not schema_errors(result, "result")
    # the two studies as one: precision 10 + 30 = 40, mean (10 x .4 + 30 x .2) / 40 = .25; equation (4) with vh = 1/40, vc = .02
    vh, vc, d = 1 / 40, .02, .9 - .25
    expected = 1 if d**2 <= vh + vc else vh / (d**2 - vc)
    assert result["borrowing"]["weight"]["value"] == pytest.approx(expected, abs=1e-12)
    assert result["borrowing"]["conflict_diagnostics"]["pooled_historical_mean"] == pytest.approx(.25, abs=1e-12)
