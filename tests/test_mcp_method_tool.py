"""Tool-level calling test for the per-method tool prototype (docs/design/AGENT_DESIGN.md §5, Yao Zhao's task 5).

The saved run is examples/runs/rbest_as_placebo/rmap.* (RBesT ankylosing-spondylitis placebo data, register defaults,
seed 20261020): a regression snapshot made by the same engine on 2026-10-19, not a round-2 validated run
(codebase/methods/A5_rmap/runs/ has none yet). The call uses the shared per-method tool directly. Tolerances
follow the source of each number: fields fixed by construction or computed in closed form must match exactly;
MCMC-derived fields get Monte-Carlo-sized tolerances, because another machine or R build need not reproduce the Stan
chains bit for bit (on the machine and versions that made the snapshot they do).
"""
import json

import pytest
from jsonschema import Draft202012Validator

from dynborrow import EXAMPLES_DIR
from dynborrow.mcp import method_tools

SAVED = EXAMPLES_DIR / "runs" / "rbest_as_placebo"

# MCMC-derived fields: (path, absolute tolerance); the ESS and P(RD > 0) tolerances are those of the RBesT vignette test
MCMC_TOL = [
    ("estimates.p_control.mean", 0.01), ("estimates.p_control.sd", 0.01),
    ("estimates.p_control.interval.lower", 0.02), ("estimates.p_control.interval.upper", 0.02),
    ("estimates.risk_difference.mean", 0.015),
    ("decision_probabilities.0.posterior_probability", 0.01),
    ("borrowing.prior_ess.0.value", 3.0),                      # elir
    ("borrowing.comparison.prior_ess_elir", 3.0), ("borrowing.comparison.borrowed_fraction", 0.01),
    ("borrowing.comparison.prior_predictive.p_two_sided", 0.05),
    ("borrowing.conflict_diagnostics.posterior_informative_weight", 0.03),
]


def _get(d, path):
    for p in path.split("."):
        d = d[int(p)] if isinstance(d, list) else d[p]
    return d


def _saved_call():
    env = json.loads((SAVED / "rmap.envelope.json").read_text())
    # beta_prior_sd entered the register on 2026-10-25 with the value the engine had always used (2), so the saved run
    # (2026-10-19) ran with it although its envelope does not list it
    params = dict(env["config"]["params"], beta_prior_sd=2)
    args = {"dataset": json.loads((SAVED / "dataset.json").read_text()), "params": params,
            "estimand": env["estimand"], "execution": env["execution"], "decision_rules": env["decision_rules"]}
    return args, json.loads((SAVED / "rmap.result.json").read_text())


def test_rmap_tool_gates_run_before_any_engine_call(tmp_path):
    tool = method_tools()["rmap_binary"]
    Draft202012Validator.check_schema(tool.input_schema)
    args, _ = _saved_call()

    bad = tool.call(dict(args, params={"robust_weight": 1.5}), run_root=tmp_path)
    assert bad["status"] == "refused" and bad["gate"] == "input schema"
    no_history = tool.call(dict(args, dataset=dict(args["dataset"], historical=[])), run_root=tmp_path)
    assert no_history["status"] == "refused" and no_history["gate"] == "compatibility"
    assert any("historical stud" in p for p in no_history["problems"])
    assert not any(tmp_path.iterdir())  # refusals never reach R

    prep = tool.prepare(dict(args, params={}))
    assert prep["status"] == "prepared"
    # the saved run (2026-10-19) used the register defaults of its time: tau_prior scale 0.5 (until RMAP 1.3) and
    # n_components 3 (until RMAP 1.4); every other default is unchanged
    assert prep["params_resolved"] == dict(args["params"], tau_prior={"dist": "HalfNormal", "scale": 1}, n_components=4)
    assert set(prep["param_sources"].values()) == {"register_default"}


def test_rmap_tool_replays_saved_run_through_method_tool(tmp_path):
    args, saved = _saved_call()
    out = method_tools()["rmap_binary"].call(args, run_root=tmp_path)
    r = out["result"]

    # inputs reached the engine unchanged: no silent defaults, same data, same seed
    assert out["params_resolved"] == args["params"] and set(out["param_sources"].values()) == {"caller"}
    assert r["status"] == "ok" and r["method_id"] == "RMAP"
    assert r["provenance"]["data_hash"] == saved["provenance"]["data_hash"]
    assert r["provenance"]["seed"] == saved["provenance"]["seed"]

    # exact by construction: prespecified weight, robust component, closed-form anchors of the ESS scale, observed counts
    w = r["borrowing"]["weight"]
    assert (w["value"], w["definition"]) == (0.8, "rmap_prespecified_informative_weight")
    robust = r["borrowing"]["control_prior_mixture"][-1]
    # the weight is renormalised inside RBesT, so it is 0.2 only to rounding (0.20000000000000001 in CI on 2026-10-27)
    assert (robust["component"], robust["a"], robust["b"]) == ("robust", 1, 1)
    assert robust["weight"] == pytest.approx(0.2, abs=1e-12)
    c, c0 = r["borrowing"]["comparison"], saved["borrowing"]["comparison"]
    assert c["vague_prior_ess_elir"] == pytest.approx(0, abs=1e-9)
    assert c["full_pooling_ess_elir"] == pytest.approx(c0["full_pooling_ess_elir"], abs=1e-6)
    assert c["historical_n_total"] == 513
    assert (c["prior_predictive"]["x_control"], c["prior_predictive"]["n_control"]) == (1, 6)
    assert [e["definition"] for e in r["borrowing"]["prior_ess"]] == ["elir", "moment", "morita"]

    # MCMC-derived: within Monte-Carlo-sized tolerances
    for path, tol in MCMC_TOL:
        assert _get(r, path) == pytest.approx(_get(saved, path), abs=tol), path


def _map_mean(mixture):
    comps = [c for c in mixture if c["component"] != "robust"]
    return sum(c["weight"] * c["a"] / (c["a"] + c["b"]) for c in comps) / sum(c["weight"] for c in comps)


def test_rmap_tool_robust_component_and_intercept_sd(tmp_path):
    """2026-10-25 (RMAP 1.1): the robust component comes from robust_mean by the RBesT rule, Beta(2m, 2(1-m)), and no
    longer copies estimand.control_vague_prior; beta_prior_sd reaches RBesT::gMAP; robust_mean is fixed at 0.5 for binary
    (any other centre gives a Beta parameter below 1, where the ELIR ESS is undefined), so anything else is refused before R."""
    args, saved = _saved_call()
    tool = method_tools()["rmap_binary"]
    out = tool.call(dict(args, params={"beta_prior_sd": 0.5},
                         estimand=dict(args["estimand"], control_vague_prior={"dist": "beta", "a": 2, "b": 2})), run_root=tmp_path)
    assert out.get("result", {}).get("status") == "ok", out
    assert out["param_sources"]["beta_prior_sd"] == "caller" and out["param_sources"]["robust_mean"] == "register_default"
    mixture = out["result"]["borrowing"]["control_prior_mixture"]
    robust = mixture[-1]
    # not Beta(2, 2); the weight is renormalised inside RBesT, so it is 0.2 only to rounding (0.200000000000001 on Rockfish)
    assert (robust["component"], robust["a"], robust["b"]) == ("robust", 1, 1)
    assert robust["weight"] == pytest.approx(0.2, abs=1e-12)
    # N(0, 0.5^2) on the logit intercept pulls the MAP towards 50%: mean 0.256 with the default SD 2 (the saved run), about
    # 0.27 with SD 0.5; the Monte Carlo error of these means is about 0.001
    assert _map_mean(mixture) > _map_mean(saved["borrowing"]["control_prior_mixture"]) + 0.01

    # refused at the input-schema gate, before R; the engine's own check is tested in test-package-engines.R
    before = set(tmp_path.iterdir())
    refused = tool.call(dict(args, params={"robust_mean": 0.3}), run_root=tmp_path)
    assert refused["status"] == "refused" and refused["gate"] == "input schema"
    assert any("robust_mean" in p and "0.5" in p for p in refused["problems"]), refused["problems"]
    assert set(tmp_path.iterdir()) == before   # no run directory: R was never called
