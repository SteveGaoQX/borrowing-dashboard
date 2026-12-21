"""Register-engine parameter parity (docs/design/AGENT_DESIGN.md §2 and §5).

Every parameter in a method's params_schema must be read by its R engine, and every parameter the engine reads must be in
the schema. Otherwise a value is accepted and silently ignored, or a setting exists that no plan or tool can reach. Both
happened in RMAP (robust_mean ignored, beta_prior_sd unreachable), found while writing the rmap_binary prototype and fixed
on 2026-10-25. The check is static: it collects `params$<name>` in the engine's R functions.
"""
import re
from pathlib import Path

import pytest

from dynborrow.register import MethodRegister, ParamError

ENGINE_R = Path(__file__).resolve().parents[1] / "engines" / "R"
READ = re.compile(r"params\$([A-Za-z_][A-Za-z0-9_]*)")


def _function_body(src: str, name: str) -> str:
    start = src.index(f"{name} <- function(")
    depth = 0
    for j in range(src.index("{", start), len(src)):
        depth += {"{": 1, "}": -1}.get(src[j], 0)
        if depth == 0:
            return src[start:j + 1]
    raise ValueError(f"unbalanced braces in {name}")


def _engine_reads(*functions: tuple[str, str]) -> set[str]:
    return set().union(*(READ.findall(_function_body((ENGINE_R / f).read_text(), fn)) for f, fn in functions))


def _schema_params(method_id: str, endpoint: str | None = None) -> set[str]:
    return set(MethodRegister(include_benchmark=True).get(method_id).params_schema_for(endpoint)["properties"])


def test_rmap_register_parameters_equal_engine_reads():
    reads = _engine_reads(("14_engine_rmap.R", "engine_rmap_rbest"), ("14_engine_rmap.R", "fit_map_mixture"), ("14_engine_rmap.R", "fit_map_mixture_uncached"),
                          ("38_engine_rmap_hdbayes.R", "rmap_try_covariates"), ("38_engine_rmap_hdbayes.R", "rmap_hdbayes_settings_binary"))
    assert reads == _schema_params("RMAP")


def test_sam_register_parameters_are_read_and_known_gaps_are_listed():
    reads = _engine_reads(("15_engine_sam.R", "engine_sam_samprior"), ("14_engine_rmap.R", "fit_map_mixture"), ("14_engine_rmap.R", "fit_map_mixture_uncached"))
    schema = _schema_params("SAM")
    assert schema <= reads, schema - reads
    # SAM 2.0 (2026-12-21): the engine no longer reads theta_h or method_w (theta_h is the informative mean, the weight
    # method follows prior_odds), and the MAP branch's n_components and mcmc are in the schema
    assert reads == schema


def test_sam_binary_prior_odds_is_exposed_and_read():
    # 2026-10-31 (SAM 1.3, Track S binary calibration): the binary SAM's prior odds is a parameter, as the continuous one
    reads = _engine_reads(("15_engine_sam.R", "engine_sam_samprior"))
    assert "prior_odds" in _schema_params("SAM") and "prior_odds" in reads
    reg = MethodRegister()
    assert reg.validate_params("SAM", {"delta": 0.1, "prior_odds": 0.1})["prior_odds"] == 0.1
    assert "prior_odds" not in reg.validate_params("SAM", {"delta": 0.1})   # no default: earlier plans unchanged
    assert reg.get("SAM").version == "2.0"
    # SAM 2.0 changed the binary / continuous default informative prior (MAP with two or more studies): an approval
    # under 1.x, or one without a version that leaves informative_prior to the default, is refused; pinning it settles it
    from dynborrow.engine.runner import approval_issues
    cfg = {"config_id": "s", "method_id": "SAM", "params": {"delta": 0.1}}
    assert "approved under SAM 1.4" in approval_issues({**cfg, "method_version": "1.4"}, reg, "binary")
    assert "SAM 2.0 on binary" in approval_issues(cfg, reg, "binary") and "SAM 2.0 on continuous" in approval_issues(cfg, reg, "continuous")
    assert approval_issues({**cfg, "params": {"delta": 0.1, "informative_prior": "pooled_beta"}}, reg, "binary") is None
    assert approval_issues(cfg, reg, "survival") is None
    asked = {**cfg, "params": {"delta": 0.1, "informative_prior": "map"}}       # the MAP route itself changed too
    assert "runs informative_prior map" in approval_issues(asked, reg, "binary")
    assert approval_issues({**asked, "method_version": "2.0"}, reg, "binary") is None
    for bad in ({"chains": 0}, {"iter": 50}, {"adapt_delta": 0.9}):
        with pytest.raises(ParamError):
            reg.validate_params("SAM", {"delta": 0.1, "mcmc": bad}, "binary")
    for bad in (0, -1, "1"):
        with pytest.raises(ParamError):
            reg.validate_params("SAM", {"delta": 0.1, "prior_odds": bad})


def test_sam_continuous_prior_odds_is_exposed_and_read():
    # Steve, 2026-10-28: the continuous SAM's prior odds is a parameter (SAMprior's PPR weight; absent = LRT)
    reads = _engine_reads(("22_engines_continuous.R", "engine_sam_samprior_normal"))
    schema = _schema_params("SAM", "continuous")
    assert "prior_odds" in schema and "prior_odds" in reads
    reg = MethodRegister()
    assert reg.validate_params("SAM", {"delta": 2, "prior_odds": 0.1}, endpoint="continuous")["prior_odds"] == 0.1
    assert "prior_odds" not in reg.validate_params("SAM", {"delta": 2}, endpoint="continuous")   # no default: earlier plans unchanged
    for bad in (0, -1, "1"):
        with pytest.raises(ParamError):
            reg.validate_params("SAM", {"delta": 2, "prior_odds": bad}, endpoint="continuous")


def test_ps_sam_prior_odds_is_validated_and_has_no_default():
    # PS_SAM's prior odds on both endpoints (absent = the LRT weight); delta is required on both since PS_SAM 1.2
    reg = MethodRegister()
    assert reg.validate_params("PS_SAM", {"delta": 0.15, "prior_odds": 0.1})["prior_odds"] == 0.1
    assert "prior_odds" not in reg.validate_params("PS_SAM", {"delta": 0.15}) and "prior_odds" not in reg.validate_params("PS_SAM", {"delta": 2}, endpoint="continuous")
    assert reg.validate_params("PS_SAM", {"delta": 2, "prior_odds": 0.03}, endpoint="continuous")["prior_odds"] == 0.03
    for bad in (0, -1, "1"):
        with pytest.raises(ParamError):
            reg.validate_params("PS_SAM", {"delta": 0.15, "prior_odds": bad})
        with pytest.raises(ParamError):
            reg.validate_params("PS_SAM", {"delta": 2, "prior_odds": bad}, endpoint="continuous")


def test_intercept_prior_sd_is_validated():
    reg = MethodRegister()
    assert reg.validate_params("RMAP", {})["beta_prior_sd"] == 2
    assert reg.validate_params("RMAP", {"beta_prior_sd": 0.5})["beta_prior_sd"] == 0.5
    assert reg.validate_params("SAM", {"delta": 0.15, "informative_prior": "map", "beta_prior_sd": 5})["beta_prior_sd"] == 5
    for bad in (0, -1, "2"):
        with pytest.raises(ParamError):
            reg.validate_params("RMAP", {"beta_prior_sd": bad})


def test_rmap_binary_tau_prior_needs_its_scale():
    reg = MethodRegister()
    assert reg.validate_params("RMAP", {"tau_prior": {"dist": "HalfNormal", "scale": 0.5}})["tau_prior"]["scale"] == 0.5
    with pytest.raises(ParamError):
        reg.validate_params("RMAP", {"tau_prior": {"dist": "HalfNormal"}})


def test_robust_mean_is_fixed_at_one_half_for_binary():
    # Another centre gives a robust component with a Beta parameter below 1, where the ELIR ESS is undefined, so Steve
    # fixed it at 0.5, i.e. Beta(1, 1), for the binary endpoint (2026-10-25); the continuous endpoint has its own, free
    # robust_mean (test_continuous_robust_mean_is_free_and_binary_names_are_refused below).
    reg = MethodRegister()
    assert reg.validate_params("RMAP", {})["robust_mean"] == 0.5
    assert reg.validate_params("RMAP", {"robust_mean": 0.5})["robust_mean"] == 0.5
    for bad in (0.3, 0.7, 0.4999):
        with pytest.raises(ParamError):
            reg.validate_params("RMAP", {"robust_mean": bad})


# Continuous endpoint (docs/design/CONTINUOUS_ENDPOINT.md): the engines in 22_engines_continuous.R read the parameters of
# params_schema_by_endpoint.continuous, and the binary entry points hand over to them without reading any parameter.
def test_continuous_register_parameters_equal_engine_reads():
    # PP_FIXED 2.0: the hdbayes engine (default) and the analytic reference; pp_hdbayes_fit serves PP_FIXED (a0) and NPP
    # (a0_prior), pp_hdbayes_adjust reads adjust; `engine` is read by the dispatcher and the reference's guard
    hd = _engine_reads(("35_engine_power_prior_hdbayes.R", "pp_hdbayes_fit"), ("35_engine_power_prior_hdbayes.R", "pp_hdbayes_adjust"))
    assert _engine_reads(("22_engines_continuous.R", "engine_pp_fixed_normal")) | (hd - {"a0_prior"}) == _schema_params("PP_FIXED", "continuous")
    assert _engine_reads(("22_engines_continuous.R", "engine_rmap_rbest_normal"),
                         ("22_engines_continuous.R", "fit_map_mixture_normal"),
                         ("22_engines_continuous.R", "fit_map_mixture_normal_uncached"),
                         ("38_engine_rmap_hdbayes.R", "rmap_try_covariates"), ("38_engine_rmap_hdbayes.R", "rmap_hdbayes_settings_normal")) == _schema_params("RMAP", "continuous")
    reads = _engine_reads(("22_engines_continuous.R", "engine_sam_samprior_normal"), ("22_engines_continuous.R", "fit_map_mixture_normal"),
                         ("22_engines_continuous.R", "fit_map_mixture_normal_uncached"))
    schema = _schema_params("SAM", "continuous")
    assert schema <= reads, schema - reads
    assert reads == schema                              # SAM 2.0: the MAP branch's n_components and mcmc are settings too


def test_continuous_stage3_register_parameters_equal_engine_reads():
    # stage 3 (2026-10-27): the continuous engines in 23_engines_continuous_stage3.R, plus the parameter helpers they share
    # with the binary engines; `engine` is read by the continuous engines themselves as a guard (one engine only).
    assert _engine_reads(("23_engines_continuous_stage3.R", "engine_test_then_pool_normal")) == _schema_params("TEST_THEN_POOL", "continuous")
    assert _engine_reads(("23_engines_continuous_stage3.R", "engine_discount_prior_normal"),
                         ("20_engine_discount_prior.R", "discount_params")) == _schema_params("DISCOUNT_PRIOR", "continuous")
    hd = _engine_reads(("35_engine_power_prior_hdbayes.R", "pp_hdbayes_fit"), ("35_engine_power_prior_hdbayes.R", "pp_hdbayes_adjust"))
    assert _engine_reads(("23_engines_continuous_stage3.R", "engine_npp_quadrature_normal")) | (hd - {"a0"}) == _schema_params("NPP", "continuous")   # NPP 2.0: hdbayes + the quadrature reference
    assert _engine_reads(("23_engines_continuous_stage3.R", "engine_commensurate_normal"), ("23_engines_continuous_stage3.R", "commensurate_params_normal"),
                         ("23_engines_continuous_stage3.R", "commensurate_fit_normal")) == _schema_params("COMMENSURATE", "continuous")


def test_power_prior_binary_register_parameters_equal_engine_reads():
    # PP_FIXED 2.0 binary: the hdbayes engine and the analytic / BayesPPD references read a0, adjust, mcmc; engine is the
    # dispatcher's (90_run.R)
    hd = _engine_reads(("35_engine_power_prior_hdbayes.R", "pp_hdbayes_fit"), ("35_engine_power_prior_hdbayes.R", "pp_hdbayes_adjust"))
    reads = _engine_reads(("10_engine_pp_fixed.R", "engine_pp_fixed_analytic")) | (hd - {"a0_prior"})
    assert reads | {"engine"} == _schema_params("PP_FIXED")
    # NPP 3.0 binary: the hdbayes engine (glm.npp; a0_grid read by npp_a0_grid) and the quadrature reference
    hd_npp = hd | _engine_reads(("35_engine_power_prior_hdbayes.R", "npp_a0_grid"))
    assert _engine_reads(("11_engine_npp.R", "engine_npp_quadrature")) | (hd_npp - {"a0"}) | {"engine"} == _schema_params("NPP")


def test_ps_sam_register_parameters_equal_engine_reads():
    # one engine function for both endpoints; the two schemas name the same four parameters (prior_odds since 2026-10-29)
    reads = _engine_reads(("24_engine_ps_sam.R", "engine_ps_sam"))
    assert reads == _schema_params("PS_SAM") == _schema_params("PS_SAM", "continuous") == {"delta", "trim", "nf_prior", "prior_odds"}


def test_continuous_robust_mean_is_free_and_binary_names_are_refused():
    reg = MethodRegister()
    with pytest.raises(ParamError, match="beta_prior"):      # the centre of the intercept prior has no default (RMAP 1.6)
        reg.validate_params("RMAP", {}, "continuous")
    with pytest.raises(ParamError, match="mean"):
        reg.validate_params("RMAP", {"beta_prior": {"sd": "wide"}}, "continuous")
    bp = {"beta_prior": {"mean": "historical_mean"}}
    assert reg.validate_params("RMAP", bp, "continuous") == {**bp, "robust_weight": 0.2, "robust_n": 1, "n_components": 4}
    assert reg.validate_params("RMAP", {**bp, "robust_mean": -50}, "continuous")["robust_mean"] == -50
    for bad in ({"beta_prior_sd": 2}, {"robust_n": 0}, {"tau_prior": {"dist": "HalfNormal", "scale": 0}}):
        with pytest.raises(ParamError):
            reg.validate_params("RMAP", {**bp, **bad}, "continuous")


def test_adj_reg_register_parameters_equal_engine_reads():
    # benchmark-only entry (audience benchmark, docs/design/BENCHMARK_TRACK_P.md)
    assert _engine_reads(("28_engine_adjusted_regression.R", "engine_adj_reg")) == _schema_params("ADJ_REG")


def test_eb_rmap_register_parameters_equal_engine_reads():
    binary = _engine_reads(("39_engine_eb_rmap.R", "engine_eb_rmap"), ("39_engine_eb_rmap.R", "eb_rmap_gamma"),
                           ("14_engine_rmap.R", "fit_map_mixture"), ("14_engine_rmap.R", "fit_map_mixture_uncached"))
    assert binary == _schema_params("EB_RMAP")
    continuous = _engine_reads(("39_engine_eb_rmap.R", "engine_eb_rmap_normal"), ("39_engine_eb_rmap.R", "eb_rmap_gamma"),
                               ("22_engines_continuous.R", "fit_map_mixture_normal"), ("22_engines_continuous.R", "fit_map_mixture_normal_uncached"))
    assert continuous == _schema_params("EB_RMAP", "continuous")


def test_leap_register_parameters_equal_engine_reads():
    reads = _engine_reads(("40_engine_leap.R", "engine_leap"), ("40_engine_leap.R", "leap_settings"))
    assert reads == _schema_params("LEAP") == _schema_params("LEAP", "continuous")


def test_test_then_pool_2_approvals():
    """TEST_THEN_POOL 2.0 changed the binary test and decision and the continuous weights: approvals under 1.x, and
    unversioned ones on either endpoint, are refused (the binary decision and the continuous weights changed whatever
    the values: default_changes always); a 2.0 approval passes."""
    from dynborrow.engine.runner import approval_issues
    reg = MethodRegister()
    assert reg.get("TEST_THEN_POOL").version == "2.0" and reg.validate_params("TEST_THEN_POOL", {}, "binary")["test"] == "fisher"
    cfg = {"config_id": "t", "method_id": "TEST_THEN_POOL", "params": {"alpha_test": 0.05}}
    assert "approved under TEST_THEN_POOL 1.2" in approval_issues({**cfg, "method_version": "1.2"}, reg, "binary")
    assert "leaves test to the default" in approval_issues(cfg, reg, "binary")
    named = {**cfg, "params": {"alpha_test": 0.05, "test": "chisq"}}
    assert "decision rules became" in approval_issues(named, reg, "binary")
    assert "combined by patients" in approval_issues(cfg, reg, "continuous")
    assert approval_issues({**cfg, "method_version": "2.0"}, reg, "binary") is None
    assert approval_issues({**cfg, "method_version": "2.0"}, reg, "continuous") is None
