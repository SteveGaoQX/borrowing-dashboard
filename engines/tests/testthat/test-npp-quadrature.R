test_that("quadrature weights are a proper density and p_c lies between the anchors", {
  d <- example_dataset(); est <- example_estimand(); ex <- example_execution()
  r <- engine_npp_quadrature(d, list(), est, ex)
  r0 <- engine_pp_fixed_analytic(d, list(a0 = 0), est, ex)
  r1 <- engine_pp_fixed_analytic(d, list(a0 = 1), est, ex)
  m <- r$estimates$p_control$mean
  expect_true(m > min(r0$estimates$p_control$mean, r1$estimates$p_control$mean))
  expect_true(m < max(r0$estimates$p_control$mean, r1$estimates$p_control$mean))
  expect_true(r$borrowing$weight$value > 0 && r$borrowing$weight$value < 1)
  expect_equal(r$borrowing$weight$definition, "a0_posterior_mean")
})

test_that("concordant history raises a0, conflicting history lowers it", {
  est <- example_estimand(); ex <- example_execution()
  conc <- example_dataset(hist = list(list(study_id = "H1", arm = "control", n = 200, x = 60)), xc = 9, nc = 30)   # 30% vs 30%
  conf <- example_dataset(hist = list(list(study_id = "H1", arm = "control", n = 200, x = 140)), xc = 9, nc = 30)  # 70% vs 30%
  a_conc <- engine_npp_quadrature(conc, list(), est, ex)$borrowing$weight$value
  a_conf <- engine_npp_quadrature(conf, list(), est, ex)$borrowing$weight$value
  expect_gt(a_conc, 0.5)
  expect_lt(a_conf, 0.2)
  expect_gt(a_conc, a_conf)
})

test_that("grid refinement changes the answer by less than 1e-4", {
  d <- example_dataset(); est <- example_estimand(); ex <- example_execution()
  r1 <- engine_npp_quadrature(d, list(grid_size = 501), est, ex)
  r2 <- engine_npp_quadrature(d, list(grid_size = 4001), est, ex)
  expect_equal(r1$estimates$p_control$mean, r2$estimates$p_control$mean, tolerance = 1e-4)
  expect_equal(r1$borrowing$weight$value, r2$borrowing$weight$value, tolerance = 1e-3)
})
