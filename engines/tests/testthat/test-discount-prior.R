# Discount prior: degenerate limits (fixed alpha reproduces fixed power priors), behaviour under conflict,
# exact vs Monte Carlo p_hat, dispatcher round trip, and the bayesDP cross-check.
dp_est <- example_estimand()
dp_ex <- function(seed = 5) list(seed = seed, n_draws = 6000, credible_level = 0.95)
dp_conc <- example_dataset(hist = list(list(study_id = "H1", arm = "control", n = 150, x = 45), list(study_id = "H2", arm = "control", n = 150, x = 46)), xc = 9, nc = 30)
dp_conf <- example_dataset(hist = list(list(study_id = "H1", arm = "control", n = 150, x = 105), list(study_id = "H2", arm = "control", n = 150, x = 104)), xc = 9, nc = 30)

test_that("fixed alpha reproduces the fixed power prior exactly; alpha_max = 0 is no borrowing", {
  for (a in c(1, 0.5)) {
    r_dp <- engine_discount_prior(dp_conc, list(fix_alpha = TRUE, alpha_max = a), dp_est, dp_ex())
    r_pp <- engine_pp_fixed_analytic(dp_conc, list(a0 = a), dp_est, dp_ex())
    expect_equal(r_dp$estimates$p_control$mean, r_pp$estimates$p_control$mean, tolerance = 1e-10)
    expect_equal(r_dp$estimates$p_control$interval$lower, r_pp$estimates$p_control$interval$lower, tolerance = 1e-10)
    expect_equal(r_dp$borrowing$prior_ess[[1]]$value, r_pp$borrowing$prior_ess[[1]]$value, tolerance = 1e-10)
    expect_equal(r_dp$borrowing$weight$value, a)
  }
  r0 <- engine_discount_prior(dp_conc, list(alpha_max = 0), dp_est, dp_ex())
  nb <- engine_pp_fixed_analytic(dp_conc, list(a0 = 0), dp_est, dp_ex())
  expect_equal(r0$estimates$p_control$mean, nb$estimates$p_control$mean, tolerance = 1e-10)
  expect_equal(r0$borrowing$weight$value, 0)
})

test_that("alpha and the p_hat behind it: near 1 under agreement, near 0 under conflict; identity and Weibull ordering", {
  r1 <- engine_discount_prior(dp_conc, list(), dp_est, dp_ex())
  r2 <- engine_discount_prior(dp_conf, list(), dp_est, dp_ex())
  expect_equal(r1$borrowing$weight$definition, "discount_alpha")
  expect_gt(r1$borrowing$conflict_diagnostics$p_hat_two_sided, 0.5)
  expect_lt(r2$borrowing$conflict_diagnostics$p_hat_two_sided, 1e-3)
  expect_gt(r1$borrowing$weight$value, 0.99); expect_lt(r2$borrowing$weight$value, 1e-6)
  expect_lt(r1$estimates$p_control$sd, r2$estimates$p_control$sd)
  # p_hat is a two-sided tail probability in [0, 1]; the identity discount returns it unchanged
  ri <- engine_discount_prior(dp_conc, list(discount_function = "identity"), dp_est, dp_ex())
  expect_equal(ri$borrowing$weight$value, ri$borrowing$conflict_diagnostics$p_hat_two_sided)
  # Weibull(3, 0.135) is a step-like function of p_hat: it keeps most of the borrowing at a moderate p_hat (above the
  # identity line) and removes it almost entirely once p_hat is small (below the identity line)
  mild <- example_dataset(hist = list(list(study_id = "H1", arm = "control", n = 300, x = 135)), xc = 9, nc = 30)
  rw <- engine_discount_prior(mild, list(), dp_est, dp_ex()); rid <- engine_discount_prior(mild, list(discount_function = "identity"), dp_est, dp_ex())
  ph <- rw$borrowing$conflict_diagnostics$p_hat_two_sided
  expect_true(ph > 0.08 && ph < 0.3)
  expect_equal(rw$borrowing$weight$value, pweibull(ph, 3, 0.135))
  expect_gt(rw$borrowing$weight$value, rid$borrowing$weight$value)
  strong <- example_dataset(hist = list(list(study_id = "H1", arm = "control", n = 300, x = 165)), xc = 9, nc = 30)
  rw2 <- engine_discount_prior(strong, list(), dp_est, dp_ex()); rid2 <- engine_discount_prior(strong, list(discount_function = "identity"), dp_est, dp_ex())
  expect_lt(rw2$borrowing$conflict_diagnostics$p_hat_two_sided, 0.06)
  expect_lt(rw2$borrowing$weight$value, rid2$borrowing$weight$value)
})

test_that("exact p_hat (quadrature) equals the Monte Carlo p_hat within Monte Carlo error", {
  for (d in list(dp_conc, example_dataset(hist = list(list(study_id = "H1", arm = "control", n = 100, x = 40)), xc = 9, nc = 30))) {
    re <- engine_discount_prior(d, list(), dp_est, dp_ex())
    rm <- engine_discount_prior(d, list(p_hat_method = "monte_carlo", number_mcmc = 200000), dp_est, dp_ex(11))
    expect_lt(abs(re$borrowing$conflict_diagnostics$p_less - rm$borrowing$conflict_diagnostics$p_less), 0.005)
    expect_lt(abs(re$borrowing$weight$value - rm$borrowing$weight$value), 0.02)
  }
})

test_that("dispatcher runs DISCOUNT_PRIOR with defaults and the result carries the weight, ESS and diagnostics", {
  env <- list(config = list(config_id = "dp", method_id = "DISCOUNT_PRIOR", role = "comparator", params = list(), label = "discount prior"),
              estimand = dp_est, execution = dp_ex(), decision_rules = list(list(name = "sup", quantity = "risk_difference", direction = "greater", threshold = 0, probability = 0.975)),
              data_hash = "sha256:test", config_hash = "sha256:test", method_version = "1.0")
  r <- run_configuration(env, dp_conc)
  expect_equal(r$status, "ok")
  expect_equal(r$borrowing$weight$definition, "discount_alpha")
  expect_equal(r$borrowing$prior_ess[[1]]$definition, "beta_a_plus_b")
  expect_equal(r$estimates$p_control$basis, "closed_form")
  expect_true(all(c("p_less", "p_hat_two_sided", "discount_function") %in% names(r$borrowing$conflict_diagnostics)))
  expect_error(engine_discount_prior(example_dataset(hist = list()), list(), dp_est, dp_ex()), "requires at least one")
  expect_error(engine_discount_prior(dp_conc, list(discount_function = "cauchy"), dp_est, dp_ex()), "discount_function")
})

test_that("bayesDP (method = 'fixed') agrees with the analytic engine: alpha, p_hat and the control posterior", {
  skip_if_not_installed("bayesDP")
  for (d in list(dp_conc, dp_conf, example_dataset(hist = list(list(study_id = "H1", arm = "control", n = 200, x = 76)), xc = 9, nc = 30))) {
    for (fn in c("weibull", "identity")) {
      a <- engine_discount_prior(d, list(discount_function = fn), dp_est, dp_ex())
      b <- engine_discount_prior_bayesdp(d, list(discount_function = fn, number_mcmc = 200000), dp_est, dp_ex(21))
      expect_lt(abs(a$borrowing$conflict_diagnostics$p_hat_two_sided - b$borrowing$conflict_diagnostics$p_hat_two_sided), 0.01)
      expect_lt(abs(a$borrowing$weight$value - b$borrowing$weight$value), 0.02)
      expect_lt(abs(a$estimates$p_control$mean - b$estimates$p_control$mean), 0.005)
      expect_lt(abs(a$estimates$p_control$sd - b$estimates$p_control$sd), 0.005)
      expect_lt(abs(a$estimates$risk_difference$mean - b$estimates$risk_difference$mean), 0.01)
    }
  }
  # fixed alpha: bayesDP's posterior is the conjugate power prior, so the match is tight
  a <- engine_discount_prior(dp_conc, list(fix_alpha = TRUE, alpha_max = 0.5), dp_est, dp_ex())
  b <- engine_discount_prior_bayesdp(dp_conc, list(fix_alpha = TRUE, alpha_max = 0.5, number_mcmc = 200000), dp_est, dp_ex(21))
  expect_equal(b$borrowing$weight$value, 0.5)
  expect_lt(abs(a$estimates$p_control$mean - b$estimates$p_control$mean), 0.003)
})
