test_that("fixed power prior posterior is the conjugate Beta", {
  d <- example_dataset(); est <- example_estimand(); ex <- example_execution()
  r <- engine_pp_fixed_analytic(d, list(a0 = 0.5), est, ex)
  a <- 1 + 0.5 * (30 + 20) + 9; b <- 1 + 0.5 * ((100 - 30) + (80 - 20)) + (30 - 9)
  expect_equal(r$estimates$p_control$mean, a / (a + b), tolerance = 1e-12)
  expect_equal(r$estimates$p_control$interval$lower, qbeta(0.025, a, b), tolerance = 1e-12)
  expect_equal(r$borrowing$prior_ess[[1]]$value, 2 + 0.5 * 180)
  expect_equal(r$estimates$p_treatment$mean, 31 / 62)
})

test_that("a0 = 0 ignores history and a0 = 1 pools it", {
  d <- example_dataset(); est <- example_estimand(); ex <- example_execution()
  r0 <- engine_pp_fixed_analytic(d, list(a0 = 0), est, ex)
  r1 <- engine_pp_fixed_analytic(d, list(a0 = 1), est, ex)
  expect_equal(r0$estimates$p_control$mean, (1 + 9) / (2 + 30))
  expect_equal(r1$estimates$p_control$mean, (1 + 59) / (2 + 210))
  expect_equal(r0$borrowing$prior_ess[[1]]$value, 2)
  expect_equal(r1$borrowing$prior_ess[[1]]$value, 182)
})

test_that("per-study a0 vectors are honoured and bad inputs rejected", {
  d <- example_dataset(); est <- example_estimand(); ex <- example_execution()
  r <- engine_pp_fixed_analytic(d, list(a0 = c(1, 0)), est, ex)
  expect_equal(r$estimates$p_control$mean, (1 + 30 + 9) / (2 + 100 + 30))
  expect_error(engine_pp_fixed_analytic(d, list(a0 = 1.5), est, ex), "a0 must lie")
  expect_error(engine_pp_fixed_analytic(d, list(a0 = c(0.5, 0.5, 0.5)), est, ex), "one value per")
})

test_that("risk-difference draws are seeded and have the right moments", {
  d <- example_dataset(); est <- example_estimand(); ex <- example_execution(seed = 7, n_draws = 50000)
  r1 <- engine_pp_fixed_analytic(d, list(a0 = 0.3), est, ex)
  r2 <- engine_pp_fixed_analytic(d, list(a0 = 0.3), est, ex)
  expect_identical(r1$estimates$risk_difference, r2$estimates$risk_difference)
  expect_equal(r1$estimates$risk_difference$mean,
               r1$estimates$p_treatment$mean - r1$estimates$p_control$mean, tolerance = 4 * r1$mc_se_mean_rd)
})
