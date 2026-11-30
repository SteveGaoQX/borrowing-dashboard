# Binary commensurate prior: the plug-in prior ESS (19_engine_commensurate.R). No Stan here: the rule takes the tau
# draws as an argument, so it is checked on tau values given directly.
bp <- list(dist = "normal", mean = 0, sd = 10)
ess_of <- function(r) setNames(vapply(r$prior_ess, `[[`, 0, "value"), vapply(r$prior_ess, `[[`, "", "definition"))
by_integration <- function(x, n, lower, upper) {
  f <- function(a, k) a^k * stats::dnorm(a, bp$mean, bp$sd) * stats::dbinom(x, n, stats::plogis(a))
  z <- vapply(0:2, function(k) stats::integrate(f, lower, upper, k = k, rel.tol = 1e-11, subdivisions = 2000L)$value, 0)
  list(mean = z[2] / z[1], var = z[3] / z[1] - (z[2] / z[1])^2)
}

test_that("external-only log-odds moments match direct integration, also with no responders; no external data returns the prior", {
  me <- commensurate_external_logit_moments(30, 100, bp)
  ref <- by_integration(30, 100, -6, 4)
  expect_equal(me$mean, ref$mean, tolerance = 1e-7); expect_equal(me$var, ref$var, tolerance = 1e-6)
  expect_equal(c(me$mean, sqrt(me$var)), c(-0.8565, 0.2197), tolerance = 2e-4)        # the 2026-11-22 worked example
  # 0 of 20: the likelihood is flat to the left, the prior N(0, 10^2) closes the tail
  z <- commensurate_external_logit_moments(0, 20, bp); zr <- by_integration(0, 20, -80, 10)
  expect_equal(z$mean, zr$mean, tolerance = 1e-6); expect_equal(z$var, zr$var, tolerance = 1e-5)
  expect_equal(commensurate_external_logit_moments(0, 0, bp), list(mean = 0, var = 100))
})

test_that("plug-in prior ESS: the two ends in tau, the worked example, and no external data", {
  me <- commensurate_external_logit_moments(30, 100, bp); pe <- stats::plogis(me$mean)
  big <- commensurate_prior_ess_binary(rep(1e9, 5), 30, 100, bp)
  # tau -> infinity: the control log-odds is the external one, P = 1 / v_e, close to the 100 external controls
  expect_equal(ess_of(big)[["logit_precision_plug_in"]], 1 / (me$var * pe * (1 - pe)), tolerance = 1e-6)
  expect_lt(abs(ess_of(big)[["logit_precision_plug_in"]] - 100), 2)
  expect_lt(ess_of(commensurate_prior_ess_binary(rep(1e-9, 5), 30, 100, bp))[["logit_precision_plug_in"]], 1e-6)
  # a constant tau that gives the worked example's 1 / P (0.09230 with agreeing data, 0.36690 with conflicting data):
  # ELIR 53.21 and 14.55, precision form 51.8 and 13.0 (borrowing_review/commensurate_ess_2026-11-22, ess_definition_2026-11-30)
  at <- function(s2) ess_of(commensurate_prior_ess_binary(1 / (s2 - me$var), 30, 100, bp))
  expect_equal(unname(at(0.09230)), c(51.8, 53.21), tolerance = 2e-3)
  expect_equal(unname(at(0.36690)), c(13.03, 14.55), tolerance = 2e-3)
  # the rule averages the precision, not tau: half the draws at each end give half the upper end
  mix <- commensurate_prior_ess_binary(c(rep(1e9, 50), rep(1e-9, 50)), 30, 100, bp)
  expect_equal(ess_of(mix)[["logit_precision_plug_in"]], ess_of(big)[["logit_precision_plug_in"]] / 2, tolerance = 1e-6)
  d <- mix$diagnostics
  expect_equal(d$effective_prior_logit_sd^2, 1 / d$effective_prior_precision_logit, tolerance = 1e-12)
  expect_equal(d$external_logit_mean_given_historical_only, me$mean)
  # no external data (drop_external): the baseline prior alone, at most 1 / sd0^2 = 0.01 on the logit scale
  none <- commensurate_prior_ess_binary(rep(1e9, 5), 0, 0, bp)
  expect_equal(ess_of(none)[["logit_precision_plug_in"]], 0.01 / 0.25, tolerance = 1e-6)
})

test_that("a wide plug-in prior reports the precision form only: every value in the result is finite", {
  # the ELIR of a logit-normal grows without bound as its variance grows (the prior piles up at rates 0 and 1) and
  # overflows for a tiny fixed tau; the result schema takes finite numbers only
  for (tau in c(1e-4, 1e-6, 0.4)) {
    r <- commensurate_prior_ess_binary(rep(tau, 5), 30, 100, bp)
    expect_equal(names(ess_of(r)), "logit_precision_plug_in", info = tau)
    expect_true(all(is.finite(unlist(lapply(r$prior_ess, `[[`, "value")))) && all(is.finite(unlist(r$diagnostics))), info = tau)
    expect_match(r$prior_ess[[1]]$note, "no ELIR beside it", info = tau)
  }
  # both forms while the plug-in prior has one mode (variance below 2), and the precision form is monotone in tau throughout
  expect_setequal(names(ess_of(commensurate_prior_ess_binary(rep(1, 5), 30, 100, bp))), c("logit_precision_plug_in", "elir_logit_normal_plug_in"))
  v <- vapply(c(1e-6, 1e-2, 0.4, 1, 10, 1e3, 1e9), function(tau) ess_of(commensurate_prior_ess_binary(tau, 30, 100, bp))[["logit_precision_plug_in"]], 0)
  expect_true(all(diff(v) > 0))
  expect_no_match(commensurate_prior_ess_binary(rep(1, 5), 30, 100, bp)$prior_ess[[1]]$note, "no ELIR")
  # an extreme external rate under a very wide baseline prior (20 of 20, N(0, 50^2)): p_e rounds to 1 but p_e (1 - p_e)
  # does not round to 0, so the precision form is still reported, the same as for 0 of 20
  wide <- list(dist = "normal", mean = 0, sd = 50)
  hi <- commensurate_prior_ess_binary(rep(5, 5), 20, 20, wide); lo <- commensurate_prior_ess_binary(rep(5, 5), 0, 20, wide)
  expect_true(is.finite(ess_of(hi)[["logit_precision_plug_in"]]))
  expect_equal(ess_of(hi)[["logit_precision_plug_in"]], ess_of(lo)[["logit_precision_plug_in"]], tolerance = 1e-6)
})
