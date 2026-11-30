# Commensurate prior: internal consistency of the rstan engine (degenerate limits), behaviour under conflict,
# dispatcher round trip, and (where CmdStan + psborrow2 exist, i.e. on Rockfish) the psborrow2 cross-check.
skip_if_not_installed("rstan")
skip_if(Sys.getenv("DYNBORROW_LOCAL_STAN") != "1", "Stan models are not compiled on this machine (set DYNBORROW_LOCAL_STAN=1 where R can build them)")

com_est <- example_estimand()
com_ex <- function(seed = 3) list(seed = seed, n_draws = 6000, credible_level = 0.95)
fast <- list(mcmc = list(chains = 2, iter = 3000, warmup = 1000))
# A handful of divergent transitions out of 4,000 post-warmup draws is tolerated: they are reported in the result
# (conflict_diagnostics + warnings) rather than hidden, and the estimates below are checked against anchors anyway.
fast_draws <- 2 * (3000 - 1000); div_tol <- ceiling(0.005 * fast_draws)
conc <- example_dataset(hist = list(list(study_id = "H1", arm = "control", n = 150, x = 45), list(study_id = "H2", arm = "control", n = 150, x = 46)), xc = 9, nc = 30)
conf <- example_dataset(hist = list(list(study_id = "H1", arm = "control", n = 150, x = 105), list(study_id = "H2", arm = "control", n = 150, x = 104)), xc = 9, nc = 30)

test_that("fixed-tau limits reproduce pooling and no borrowing within Monte Carlo error", {
  pr <- commensurate_params(fast)
  # tau huge: alpha_c == alpha_ext, i.e. one control log-odds fitted to current + external controls together
  r_big <- engine_commensurate_rstan(conc, c(fast, list(tau_fixed = 1e6)), com_est, com_ex())
  f_pool <- commensurate_fit_counts(n_c = 30 + 300, x_c = 9 + 91, n_t = 60, x_t = 30, n_h = 0, x_h = 0, modifyList(pr, list(tau_fixed = 1e6)), seed = 4)
  # tau tiny: the external data no longer inform alpha_c; compare with the same program without external data
  r_small <- engine_commensurate_rstan(conc, c(fast, list(tau_fixed = 1e-6)), com_est, com_ex())
  f_lone <- commensurate_fit_counts(n_c = 30, x_c = 9, n_t = 60, x_t = 30, n_h = 0, x_h = 0, modifyList(pr, list(tau_fixed = 1e-6)), seed = 4)
  expect_lt(abs(r_big$estimates$p_control$mean - mean(f_pool$draws$p_control)), 0.01)
  expect_lt(abs(r_small$estimates$p_control$mean - mean(f_lone$draws$p_control)), 0.015)
  expect_lt(r_big$estimates$p_control$sd, r_small$estimates$p_control$sd)
  # prior ESS at the two ends: close to the 300 external controls, and next to nothing with finite values only
  expect_lt(abs(r_big$borrowing$prior_ess[[1]]$value - 300), 6)
  expect_equal(vapply(r_small$borrowing$prior_ess, `[[`, "", "definition"), "logit_precision_plug_in")
  expect_lt(r_small$borrowing$prior_ess[[1]]$value, 1e-4)
  expect_lte(r_big$borrowing$conflict_diagnostics$divergent_transitions, div_tol)
})

test_that("drop_external: the same model without the external likelihood, whatever the history (COMMENSURATE 1.2)", {
  pr <- commensurate_params(fast)
  p <- c(fast, list(drop_external = TRUE, tau_fixed = 1))
  a <- engine_commensurate_rstan(conc, p, com_est, com_ex())
  b <- engine_commensurate_rstan(conf, p, com_est, com_ex())                      # a conflicting history: nothing changes
  # equal up to rounding: on Apple silicon the two fits differ around the 16th digit; any real use of the history moves them far more
  expect_equal(a$estimates, b$estimates, tolerance = 1e-12); expect_equal(a$decision_probabilities, b$decision_probabilities, tolerance = 1e-12)
  lone <- commensurate_fit_counts(n_c = 30, x_c = 9, n_t = 60, x_t = 30, n_h = 0, x_h = 0, modifyList(pr, list(tau_fixed = 1)), seed = com_ex()$seed)
  expect_equal(a$estimates$p_control$mean, mean(lone$draws$p_control), tolerance = 1e-12)
  expect_match(a$borrowing$conflict_diagnostics$external_likelihood, "dropped")
  expect_match(a$borrowing$prior_description, "DROPPED")
  # no external data in the fit: the plug-in prior is the baseline prior widened by 1 / tau, worth next to no patients
  expect_lt(a$borrowing$prior_ess[[1]]$value, 0.05)
  expect_equal(a$borrowing$conflict_diagnostics$external_logit_sd_given_historical_only, pr$baseline_prior$sd)
  # all-zero current controls: the proper prior keeps the posterior proper and the fit converges
  z <- example_dataset(hist = conc$historical, xc = 0, nc = 20)
  rz <- engine_commensurate_rstan(z, p, com_est, com_ex())
  expect_lt(rz$borrowing$conflict_diagnostics$max_rhat, 1.05)
  expect_lt(rz$estimates$p_control$mean, 0.1)
  expect_null(engine_commensurate_rstan(conc, fast, com_est, com_ex())$borrowing$conflict_diagnostics$external_likelihood)
})

test_that("estimated tau: more borrowing under agreement than under conflict; p_c between the anchors", {
  r1 <- engine_commensurate_rstan(conc, fast, com_est, com_ex())
  r2 <- engine_commensurate_rstan(conf, fast, com_est, com_ex())
  expect_equal(r1$borrowing$weight$definition, "commensurate_tau_posterior_median")
  expect_gt(r1$borrowing$weight$value, r2$borrowing$weight$value)
  expect_lt(r1$estimates$p_control$sd, r2$estimates$p_control$sd)
  # conflict: current control 30% vs external 70% -> p_c stays nearer the current data than the external rate
  expect_lt(r2$estimates$p_control$mean, 0.5)
  expect_gt(r1$estimates$p_control$mean, 0.25); expect_lt(r1$estimates$p_control$mean, 0.33)
  expect_true(is.finite(r1$borrowing$conflict_diagnostics$max_rhat))
  expect_lte(r1$borrowing$conflict_diagnostics$max_rhat, 1.05)
  expect_lte(r2$borrowing$conflict_diagnostics$divergent_transitions, div_tol)
  if (r2$borrowing$conflict_diagnostics$divergent_transitions > 0) expect_match(paste(r2$warnings, collapse = " "), "divergent")
  # plug-in prior ESS (commensurate_prior_ess_binary): both definitions reported, larger under agreement, never above the
  # tau -> infinity end, which is close to the 300 external controls
  ess <- function(r) setNames(vapply(r$borrowing$prior_ess, `[[`, 0, "value"), vapply(r$borrowing$prior_ess, `[[`, "", "definition"))
  e1 <- ess(r1); e2 <- ess(r2)
  expect_setequal(names(e1), c("logit_precision_plug_in", "elir_logit_normal_plug_in"))
  expect_true(all(is.finite(c(e1, e2))) && all(c(e1, e2) > 0))
  expect_gt(e1[["logit_precision_plug_in"]], e2[["logit_precision_plug_in"]])
  # under conflict the plug-in prior may be too wide for an ELIR (reported only below a log-odds variance of 2)
  wide <- r2$borrowing$conflict_diagnostics$effective_prior_logit_sd^2 >= 2
  expect_equal("elir_logit_normal_plug_in" %in% names(e2), !wide)
  if (!wide) expect_gt(e1[["elir_logit_normal_plug_in"]], e2[["elir_logit_normal_plug_in"]])
  d1 <- r1$borrowing$conflict_diagnostics
  pe <- stats::plogis(d1$external_logit_mean_given_historical_only)
  top <- 1 / (d1$external_logit_sd_given_historical_only^2 * pe * (1 - pe))
  expect_lt(abs(top - 300), 6); expect_lt(e1[["logit_precision_plug_in"]], top)
  expect_equal(e1[["logit_precision_plug_in"]], d1$effective_prior_precision_logit / (pe * (1 - pe)), tolerance = 1e-12)
  expect_equal(d1$effective_prior_logit_sd, 1 / sqrt(d1$effective_prior_precision_logit), tolerance = 1e-12)
})

test_that("dispatcher runs COMMENSURATE and the result carries decision probabilities and MCMC diagnostics", {
  env <- list(config = list(config_id = "com", method_id = "COMMENSURATE", role = "comparator", params = fast, label = "commensurate"),
              estimand = com_est, execution = com_ex(), decision_rules = list(list(name = "sup", quantity = "risk_difference", direction = "greater", threshold = 0, probability = 0.975)),
              data_hash = "sha256:test", config_hash = "sha256:test", method_version = "1.0")
  r <- run_configuration(env, conc)
  expect_equal(r$status, "ok")
  expect_equal(r$decision_probabilities[[1]]$name, "sup")
  # from the Stan draws: the Monte Carlo SE uses the effective sample size over the chains (draws in chain order)
  d <- r$decision_probabilities[[1]]
  expect_equal(d$basis, "mcmc"); expect_true(is.finite(d$mc_se) && d$mc_se > 0 && d$mc_se < 0.05)
  expect_equal(r$estimates$p_control$basis, "mcmc")
  expect_true(all(c("tau_posterior_median", "logit_gap_posterior_mean", "divergent_transitions") %in% names(r$borrowing$conflict_diagnostics)))
  expect_error(engine_commensurate_rstan(example_dataset(hist = list()), fast, com_est, com_ex()), "requires at least one")
})

test_that("psborrow2 (CmdStan) agrees with the rstan engine on the same model", {
  skip_if_not_installed("psborrow2"); skip_if_not_installed("cmdstanr")
  skip_if(is.null(tryCatch(cmdstanr::cmdstan_path(), error = function(e) NULL)), "CmdStan not available")
  p <- list(mcmc = list(chains = 4, iter = 6000, warmup = 1000), baseline_prior = list(dist = "normal", mean = 0, sd = 10),
            trt_prior = list(dist = "normal", mean = 0, sd = 10), tau_prior = list(dist = "gamma", shape = 0.001, rate = 0.001))
  for (d in list(conc, conf)) {
    a <- engine_commensurate_rstan(d, p, com_est, com_ex(21))
    b <- engine_commensurate_psborrow2(d, p, com_est, com_ex(21))
    expect_lt(abs(a$estimates$p_control$mean - b$estimates$p_control$mean), 0.01)
    expect_lt(abs(a$estimates$risk_difference$mean - b$estimates$risk_difference$mean), 0.012)
    expect_lt(abs(a$estimates$p_control$sd - b$estimates$p_control$sd), 0.01)
    expect_lt(abs(log(a$borrowing$weight$value) - log(b$borrowing$weight$value)), 0.5)  # tau posterior median, heavy-tailed
  }
})
