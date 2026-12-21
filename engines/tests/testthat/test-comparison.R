# Cross-method comparison block (21_comparison_metrics.R): ELIR ESS of the effective control prior, borrowed ESS,
# Box's prior-predictive tails. Exact checks on the conjugate cases, then presence on every engine that runs here.

run_cfg <- function(method_id, params, ds, est = example_estimand(), ex = example_execution(n_draws = 4000)) {
  run_configuration(list(config = list(config_id = tolower(method_id), method_id = method_id, params = closed_form_anchor(method_id, params)),
                         estimand = est, execution = ex, decision_rules = list(list(name = "rd_gt_0", quantity = "risk_difference", direction = "greater", threshold = 0))), ds)
}

test_that("anchors: fixed power prior ELIR ESS and prior-predictive tails are exact", {
  skip_if_not_installed("RBesT")
  ds <- example_dataset(hist = list(list(study_id = "H1", arm = "control", n = 80, x = 20)), xc = 13, nc = 30, xt = 18, nt = 30)
  full <- run_cfg("FULL_POOL", list(), ds)
  none <- run_cfg("NO_BORROW", list(), ds)
  half <- run_cfg("PP_FIXED", list(a0 = 0.5, engine = "analytic"), ds)
  expect_equal(full$status, "ok"); expect_equal(none$status, "ok"); expect_equal(half$status, "ok")
  cf <- full$borrowing$comparison; c0 <- none$borrowing$comparison; ch <- half$borrowing$comparison
  # ELIR ESS of a single Beta(a, b) with a binomial likelihood is a + b for a, b > 1, and 0 for the flat Beta(1, 1):
  # Beta(21, 61) -> 82, Beta(11, 31) -> 42, Beta(1, 1) -> 0
  expect_equal(cf$prior_ess_elir, 82, tolerance = 1e-3)
  expect_equal(c0$prior_ess_elir, 0, tolerance = 1e-3)
  expect_equal(ch$prior_ess_elir, 42, tolerance = 1e-3)
  expect_equal(cf$full_pooling_ess_elir, 82, tolerance = 1e-3)
  expect_equal(cf$borrowed_ess, 82, tolerance = 1e-2)
  expect_equal(cf$borrowed_fraction, 1, tolerance = 1e-3)
  expect_equal(c0$borrowed_ess, 0, tolerance = 1e-3)
  expect_equal(c0$borrowed_fraction, 0, tolerance = 1e-3)
  expect_equal(ch$borrowed_fraction, 42 / 82, tolerance = 1e-3)
  expect_equal(cf$historical_n_total, 80)
  # uniform prior: X is discrete uniform on 0..n, so P(X <= 13) = 14/31 and P(X >= 13) = 18/31
  expect_equal(c0$prior_predictive$p_lower, 14 / 31, tolerance = 1e-10)
  expect_equal(c0$prior_predictive$p_upper, 18 / 31, tolerance = 1e-10)
  expect_equal(c0$prior_predictive$p_two_sided, 28 / 31, tolerance = 1e-10)
  # pooled prior Beta(21, 61): exact beta-binomial upper tail at x = 13 of n = 30
  k <- 13:30
  p_up <- sum(exp(lchoose(30, k) + lbeta(k + 21, 30 - k + 61) - lbeta(21, 61)))
  expect_equal(cf$prior_predictive$p_upper, p_up, tolerance = 1e-10)
  expect_lt(cf$prior_predictive$p_two_sided, c0$prior_predictive$p_two_sided)   # the 25% history conflicts with 43%
  expect_equal(cf$prior_predictive$expected_x, 30 * 21 / 82, tolerance = 1e-10)
  expect_match(cf$ess_definition, "ELIR")
})

test_that("ELIR of a two-component mixture equals RBesT::ess on the same mixture", {
  skip_if_not_installed("RBesT")
  w <- c(0.7, 0.3); a <- c(21, 1); b <- c(61, 1)
  mix <- RBesT::mixbeta(c(0.7, 21, 61), c(0.3, 1, 1))
  expect_equal(elir_ess(w, a, b), unname(RBesT::ess(mix, method = "elir")), tolerance = 1e-8)
  t <- betabinom_tails(w, a, b, 13, 30)
  expect_equal(t$p_lower + t$p_upper, 1 + sum(sapply(1:2, function(j) w[j] * exp(lchoose(30, 13) + lbeta(13 + a[j], 17 + b[j]) - lbeta(a[j], b[j])))), tolerance = 1e-10)
})

test_that("every engine that runs here reports a comparison block with the same fields", {
  skip_if_not_installed("RBesT")
  ds <- example_dataset(xc = 13, nc = 30, xt = 18, nt = 30)
  res <- list(
    NPP = run_cfg("NPP", list(engine = "quadrature", grid_size = 401), ds),
    SAM = run_cfg("SAM", list(delta = 0.15), ds),
    DISCOUNT = run_cfg("DISCOUNT_PRIOR", list(), ds),
    TTP = run_cfg("TEST_THEN_POOL", list(), ds))
  for (nm in names(res)) {
    r <- res[[nm]]
    expect_equal(r$status, "ok", info = nm)
    cmp <- r$borrowing$comparison
    expect_false(is.null(cmp), info = nm)
    expect_true(is.finite(cmp$prior_ess_elir) && cmp$prior_ess_elir >= 0, info = nm)
    expect_true(cmp$prior_predictive$p_two_sided >= 0 && cmp$prior_predictive$p_two_sided <= 1, info = nm)
    expect_true(cmp$borrowed_fraction >= -1e-6 && cmp$borrowed_fraction <= 1 + 1e-6, info = nm)
  }
  Nh <- sum(sapply(ds$historical, `[[`, "n"))
  # NPP plug-in prior Beta(1 + a0 Sx, 1 + a0 Sf): ELIR = 2 + a0_posterior_mean * Nh (within the ESS integration tolerance)
  npp <- res$NPP
  expect_equal(npp$borrowing$comparison$prior_ess_elir, 2 + npp$borrowing$weight$value * Nh, tolerance = 1e-2)
  # test-then-pool: pooled -> the full-pooling prior (ELIR = 2 + Nh, fraction 1), not pooled -> flat prior (0, 0)
  ttp <- res$TTP
  pooled <- isTRUE(ttp$borrowing$conflict_diagnostics$pooled)
  expect_equal(ttp$borrowing$comparison$prior_ess_elir, if (pooled) 2 + Nh else 0, tolerance = 1e-2)
  expect_equal(ttp$borrowing$comparison$borrowed_fraction, if (pooled) 1 else 0, tolerance = 1e-3)
})
