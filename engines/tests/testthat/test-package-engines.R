skip_if_not_installed("BayesPPD")

test_that("BayesPPD fixed-a0 engine matches the closed form exactly", {
  d <- example_dataset(); est <- example_estimand(); ex <- example_execution()
  for (a0 in c(0, 0.3, 1)) {
    ref <- engine_pp_fixed_analytic(d, list(a0 = a0), est, ex)
    pkg <- engine_pp_fixed_bayesppd(d, list(a0 = a0), est, ex)
    expect_equal(pkg$estimates$p_control$mean, ref$estimates$p_control$mean, tolerance = 1e-10)
    expect_equal(pkg$estimates$p_control$interval, ref$estimates$p_control$interval, tolerance = 1e-10)
    expect_equal(pkg$borrowing$prior_ess[[1]]$value, ref$borrowing$prior_ess[[1]]$value, tolerance = 1e-10)
  }
})

test_that("BayesPPD and NPP random-a0 samplers agree with the quadrature reference for one historical study", {
  skip_if_not_installed("NPP")
  d <- example_dataset(hist = list(list(study_id = "H1", arm = "control", n = 150, x = 40)), xc = 9, nc = 30)
  est <- example_estimand(); ex <- example_execution(seed = 11, n_draws = 40000)
  ref <- engine_npp_quadrature(d, list(), est, ex)
  bp <- engine_npp_bayesppd(d, list(mcmc = list(n_iter = 40000, burnin = 4000)), est, ex)
  np <- engine_npp_npp(d, list(mcmc = list(n_iter = 40000, burnin = 4000)), est, ex)
  # tolerance: ~4 Monte Carlo standard errors of a mean of 40000 autocorrelated draws; generous but prespecified
  tol_p <- 0.01; tol_a0 <- 0.03
  expect_equal(bp$estimates$p_control$mean, ref$estimates$p_control$mean, tolerance = tol_p / ref$estimates$p_control$mean)
  expect_equal(np$estimates$p_control$mean, ref$estimates$p_control$mean, tolerance = tol_p / ref$estimates$p_control$mean)
  expect_lt(abs(bp$borrowing$weight$value - ref$borrowing$weight$value), tol_a0)
  expect_lt(abs(np$borrowing$weight$value - ref$borrowing$weight$value), tol_a0)
})

test_that("rMAP engine runs, labels ESS definitions, and robust weight updates under conflict", {
  skip_if_not_installed("RBesT")
  est <- example_estimand(); ex <- example_execution(seed = 5, n_draws = 20000)
  hist3 <- list(list(study_id = "H1", arm = "control", n = 100, x = 30), list(study_id = "H2", arm = "control", n = 80, x = 22),
                list(study_id = "H3", arm = "control", n = 120, x = 38))
  conc <- example_dataset(hist = hist3, xc = 9, nc = 30)
  conf <- example_dataset(hist = hist3, xc = 24, nc = 30)
  p <- list(robust_weight = 0.2, mcmc = list(chains = 2, iter = 3000, warmup = 1000))
  r_conc <- engine_rmap_rbest(conc, p, est, ex)
  r_conf <- engine_rmap_rbest(conf, p, est, ex)
  expect_setequal(vapply(r_conc$borrowing$prior_ess, `[[`, character(1), "definition"), c("elir", "moment", "morita"))
  expect_equal(r_conc$borrowing$weight$definition, "rmap_prespecified_informative_weight")
  expect_gt(r_conc$borrowing$conflict_diagnostics$posterior_informative_weight, r_conf$borrowing$conflict_diagnostics$posterior_informative_weight)
  expect_true(abs(sum(vapply(r_conc$borrowing$control_prior_mixture, `[[`, numeric(1), "weight")) - 1) < 1e-8)
})

test_that("rMAP robust component follows robust_mean by the RBesT rule, Beta(2m, 2(1 - m))", {
  skip_if_not_installed("RBesT")
  map <- RBesT::mixbeta(c(0.6, 20, 60), c(0.4, 5, 12))
  for (m in c(0.5, 0.3, 0.9)) {
    rob <- rmap_robustify(map, 0.2, m)
    expect_equal(rob, RBesT::robustify(map, weight = 0.2, mean = m))
    expect_equal(unname(rob[, ncol(rob)]), c(0.2, 2 * m, 2 * (1 - m)))
    expect_equal(unname(rob[1, 1:2]), 0.8 * c(0.6, 0.4))
  }
  expect_identical(rmap_robustify(map, 0, 0.3), map)   # robust_weight 0 = plain MAP
  # ELIR ESS is undefined for a Beta parameter below 1, which the rule gives for every mean other than 0.5
  expect_error(RBesT::ess(rmap_robustify(map, 0.2, 0.3), method = "elir"), "less than 1")
  expect_error(rmap_check_robust_component(0.2, 0.3), "Beta\\(0.6, 1.4\\).*ELIR")
  expect_error(rmap_check_robust_component(0.2, 0.7), "ELIR")
  expect_true(rmap_check_robust_component(0.2, 0.5))
  expect_true(rmap_check_robust_component(0, 0.3))      # no robust component, nothing to check
})

test_that("SAM weight falls under conflict and the engine reproduces SAMprior::SAM_weight", {
  skip_if_not_installed("SAMprior")
  est <- example_estimand(); ex <- example_execution()
  h <- list(list(study_id = "H1", arm = "control", n = 100, x = 40))
  conc <- example_dataset(hist = h, xc = 12, nc = 30)   # 40% vs 40%
  conf <- example_dataset(hist = h, xc = 3, nc = 30)    # 10% vs 40%
  s_conc <- engine_sam_samprior(conc, list(delta = 0.15), est, ex)
  s_conf <- engine_sam_samprior(conf, list(delta = 0.15), est, ex)
  expect_gt(s_conc$borrowing$weight$value, s_conf$borrowing$weight$value)
  expect_lt(s_conf$borrowing$weight$value, 0.1)
  w_direct <- suppressMessages(SAMprior::SAM_weight(if.prior = RBesT::mixbeta(c(1, 41, 61)), delta = 0.15, n = 30, r = 12))
  expect_equal(s_conc$borrowing$weight$value, unname(w_direct), tolerance = 1e-10)
  expect_error(engine_sam_samprior(conc, list(), est, ex), "delta")
})
