# Binary commensurate prior: the plug-in prior ESS (19_engine_commensurate.R). No Stan here: the rule takes the tau
# draws as an argument, so it is checked on tau values given directly.
bp <- list(dist = "normal", mean = 0, sd = 10)
ess_of <- function(r) setNames(vapply(r$prior_ess, `[[`, 0, "value"), vapply(r$prior_ess, `[[`, "", "definition"))
patients <- function(tau, x, n, prior = bp) ess_of(commensurate_prior_ess_binary(tau, x, n, prior))[["logit_precision_plug_in"]]
by_integration <- function(x, n, lower, upper, prior = bp) {
  f <- function(a, k) a^k * stats::dnorm(a, prior$mean, prior$sd) * stats::dbinom(x, n, stats::plogis(a))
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
  # a baseline prior centred far from the data (the mode is far from the prior mean) and a very tight one
  # (reference on a fixed fine grid with log weights: the prior density underflows in integrate() here)
  far <- list(dist = "normal", mean = 100, sd = 2)
  f <- commensurate_external_logit_moments(30, 100, far)
  a <- seq(-3, 4, length.out = 400001)
  l <- stats::dnorm(a, far$mean, far$sd, log = TRUE) + stats::dbinom(30, 100, stats::plogis(a), log = TRUE)
  w <- exp(l - max(l)); w <- w / sum(w); fm <- sum(w * a)
  expect_equal(f$mean, fm, tolerance = 1e-7); expect_equal(f$var, sum(w * (a - fm)^2), tolerance = 1e-6)
  expect_equal(c(f$mean, f$var), c(0.2006, 0.0404), tolerance = 2e-3)
  tight <- commensurate_external_logit_moments(30, 100, list(dist = "normal", mean = 0.5, sd = 1e-3))
  expect_equal(c(tight$mean, sqrt(tight$var)), c(0.5, 1e-3), tolerance = 1e-3)
})

test_that("plug-in prior ESS: 0 to the number of external controls in tau, the worked example, and no external data", {
  me <- commensurate_external_logit_moments(30, 100, bp); pe <- stats::plogis(me$mean)
  # tau -> infinity: the control log-odds is the external one, the prior keeps all of the external precision
  expect_equal(patients(rep(1e12, 5), 30, 100), 100, tolerance = 1e-6)
  expect_lt(patients(rep(1e-9, 5), 30, 100), 1e-6)
  # away from rates 0 and 1 it agrees with the information form P / (p_e (1 - p_e)) (99.05 of 100 at the upper end)
  expect_equal(1 / (me$var * pe * (1 - pe)), 100, tolerance = 0.011)
  # a constant tau that gives the worked example's 1 / P (0.09230 with agreeing data, 0.36690 with conflicting data;
  # borrowing_review/commensurate_ess_2026-11-22): 100 x v_e / 0.09230 and 100 x v_e / 0.36690
  at <- function(s2) patients(1 / (s2 - me$var), 30, 100)
  expect_equal(at(0.09230), 100 * me$var / 0.09230, tolerance = 1e-8); expect_equal(at(0.09230), 52.3, tolerance = 2e-3)
  expect_equal(at(0.36690), 13.15, tolerance = 2e-3)
  # the rule averages the precision, not tau: half the draws at each end give half the external controls
  mix <- commensurate_prior_ess_binary(c(rep(1e12, 50), rep(1e-12, 50)), 30, 100, bp)
  expect_equal(ess_of(mix)[["logit_precision_plug_in"]], 50, tolerance = 1e-6)
  d <- mix$diagnostics
  expect_equal(d$effective_prior_logit_sd^2, 1 / d$effective_prior_precision_logit, tolerance = 1e-12)
  expect_equal(d$external_logit_mean_given_historical_only, me$mean)
  expect_equal(d$external_precision_share, 0.5, tolerance = 1e-6)
  # increasing in tau throughout
  v <- vapply(c(1e-6, 1e-2, 0.4, 1, 10, 1e3, 1e9), function(tau) patients(tau, 30, 100), 0)
  expect_true(all(diff(v) > 0))
  # no external data (drop_external): nothing to borrow
  expect_equal(patients(rep(1e9, 5), 0, 0), 0)
  expect_equal(names(ess_of(mix)), "logit_precision_plug_in")
})

test_that("never above the number of external controls: no or only responders, extreme rates, wide or odd baseline priors", {
  # with 0 of 20 the external log-odds is set by the baseline prior (m_e about -10), where an information form
  # P / (p_e (1 - p_e)) would report hundreds of patients from 20 external controls
  cases <- list(list(0, 20, bp), list(20, 20, bp), list(0, 100, bp), list(40, 40, bp), list(1, 20, bp), list(2, 50, bp), list(299, 300, bp),
                list(20, 20, list(dist = "normal", mean = 0, sd = 50)), list(0, 20, list(dist = "normal", mean = 0, sd = 1000)),
                list(30, 100, list(dist = "normal", mean = 100, sd = 2)), list(5e5, 1e6, bp))
  for (k in cases) for (tau in c(1e-3, 1, 5, 1e6, Inf)) {
    v <- patients(rep(tau, 3), k[[1]], k[[2]], k[[3]])
    expect_true(is.finite(v) && v >= 0 && v <= k[[2]] * (1 + 1e-9), info = sprintf("%g of %g, sd0 %g, tau %g: %g", k[[1]], k[[2]], k[[3]]$sd, tau, v))
  }
  expect_equal(patients(Inf, 0, 20), 20, tolerance = 1e-9)
  # symmetric in responders / non-responders under a prior centred at 0
  expect_equal(patients(rep(5, 5), 20, 20), patients(rep(5, 5), 0, 20), tolerance = 1e-6)
  expect_equal(patients(rep(5, 5), 3, 40), patients(rep(5, 5), 37, 40), tolerance = 1e-6)
})

test_that("skipped with the skip_ess option; a failure becomes a warning, not a failed analysis", {
  out <- list(borrowing = list(conflict_diagnostics = list(a = 1)))
  old <- options(borrowengines.skip_ess = TRUE)
  expect_identical(commensurate_add_prior_ess(out, rep(1, 5), 30, 100, bp), out)
  options(old)
  ok <- commensurate_add_prior_ess(out, rep(1, 5), 30, 100, bp)
  expect_equal(ok$borrowing$prior_ess[[1]]$definition, "logit_precision_plug_in")
  expect_true(all(c("a", "external_precision_share") %in% names(ok$borrowing$conflict_diagnostics)))
  bad <- commensurate_add_prior_ess(out, rep(1, 5), 30, 100, list(dist = "normal", mean = NA_real_, sd = 10))
  expect_null(bad$borrowing$prior_ess); expect_match(bad$prior_ess_note, "prior ESS not computed")
})
