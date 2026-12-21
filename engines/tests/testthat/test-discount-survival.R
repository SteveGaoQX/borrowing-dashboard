# DISCOUNT_PRIOR 1.2 on a survival endpoint (40_engine_discount_survival.R): bayesDP 1.3.9 bdpsurvival(method = "fixed"),
# control arm only, through bayesDP's own internal functions on per-interval summaries. Reference: the public
# bayesDP::bdpsurvival() on patient-level data with the same breaks, priors and seed; the dataset carries that fit's interval
# events and exposure, so p_hat, alpha and every draw must be identical. Plus the closed-form Gamma posterior and the
# power-prior limits. The reported log HR is the platform's PH working model with the discount control prior (equal to
# PP_FIXED with a0 = alpha); bayesDP's weighted log HR is checked draw for draw too.

g01 <- list(dist = "gamma", shape = 0.1, rate = 0.1)

# the engine runs only with bayesDP 1.3.9; every block that runs it skips otherwise
skip_without_bayesdp139 <- function() {
  skip_if_not_installed("bayesDP")
  skip_if_not(identical(as.character(utils::packageVersion("bayesDP")), "1.3.9"), "needs bayesDP 1.3.9")
}

disc_ds <- function(ctl_r = c(8, 6, 5), ctl_E = c(150, 130, 200), hist = list(list(r = c(20, 14, 12), E = c(400, 340, 520))),
                    breaks = c(0, 3, 6, 12), trt_r = c(6, 4, 3), trt_E = c(160, 150, 240))
  surv_dataset(breaks = breaks, ctl = list(r = ctl_r, E = ctl_E), trt = list(r = trt_r, E = trt_E), hist = hist)

# patient-level data -> bayesDP::bdpsurvival fit and the platform dataset with the fit's own interval summaries
bdp_case <- function(seed_data, hazards, n = c(t = 80, c = 60, h = 150), breaks = c(3, 6), cens = 12, pr, n_mcmc, seed) {
  set.seed(seed_data)
  arm <- function(m, h, trt, hist) { tm <- rexp(m, h); data.frame(time = pmin(tm, cens), status = as.numeric(tm <= cens), treatment = trt, historical = hist) }
  cur <- rbind(arm(n[["t"]], hazards[1], 1, 0), arm(n[["c"]], hazards[2], 0, 0)); his <- arm(n[["h"]], hazards[3], 0, 1)
  set.seed(seed)
  fit <- bayesDP::bdpsurvival(survival::Surv(time, status) ~ treatment, data = cur, data0 = his, breaks = breaks, a0 = 0.1, b0 = 0.1,
                              discount_function = pr$discount_function, alpha_max = c(1, pr$alpha_max), fix_alpha = isTRUE(pr$fix_alpha),
                              number_mcmc = n_mcmc, weibull_shape = c(3, pr$weibull_shape), weibull_scale = c(0.135, pr$weibull_scale),
                              method = "fixed")
  sp <- fit$args1$data; K <- length(breaks) + 1
  summ <- function(rows) { d <- sp[rows, ]; k <- as.integer(d$interval)
    list(r = vapply(seq_len(K), function(j) sum(d$status[k == j]), 0), E = vapply(seq_len(K), function(j) sum(d$exposure[k == j]), 0)) }
  ct <- summ(sp$historical == 0 & sp$treatment == 0); tt <- summ(sp$historical == 0 & sp$treatment == 1); ht <- summ(sp$historical == 1)
  ds <- surv_dataset(breaks = c(0, breaks, cens), ctl = ct, trt = tt, hist = list(ht))
  list(fit = fit, ds = ds)
}

test_that("DISCOUNT_PRIOR survival equals bayesDP 1.3.9 bdpsurvival(method = 'fixed') draw for draw", {
  skip_without_bayesdp139()
  est <- surv_estimand(); est$control_vague_prior <- g01; est$treatment_prior <- g01
  rules <- list(list(name = "hr", quantity = "log_hr", direction = "less", threshold = 0))
  cases <- list(list(h = c(0.04, 0.06, 0.06), pr = list(discount_function = "identity", alpha_max = 1, weibull_shape = 3, weibull_scale = 0.135)),
                list(h = c(0.04, 0.09, 0.05), pr = list(discount_function = "weibull", alpha_max = 1, weibull_shape = 3, weibull_scale = 0.135)),
                list(h = c(0.05, 0.07, 0.06), pr = list(discount_function = "scaledweibull", alpha_max = 0.6, weibull_shape = 2, weibull_scale = 0.3)),
                list(h = c(0.05, 0.07, 0.06), pr = list(discount_function = "identity", alpha_max = 0.7, weibull_shape = 3, weibull_scale = 0.135, fix_alpha = TRUE)))
  for (i in seq_along(cases)) {
    cs <- cases[[i]]; n <- 20000
    env <- surv_env("DISCOUNT_PRIOR", c(cs$pr, list(number_mcmc = n)), rules = rules, estimand = est, n_draws = n)
    bc <- bdp_case(10 + i, cs$h, pr = cs$pr, n_mcmc = n, seed = env$execution$seed)
    ds <- bc$ds; fit <- bc$fit
    res <- run_configuration(env, ds)
    expect_identical(res$status, "ok")
    pr <- discount_surv_params(c(cs$pr, list(number_mcmc = n)))
    r0 <- unlist(ds$historical[[1]]$interval_events); E0 <- unlist(ds$historical[[1]]$interval_exposure)
    dr <- discount_surv_draws(pr, g01, g01, arm_surv(ds$current$control), arm_surv(ds$current$treatment), r0, E0, n, env$execution$seed, breaks = c(3, 6))
    expect_identical(unname(dr$log_lc), unname(fit$posterior_control$posterior_log_hazard))
    expect_identical(unname(dr$log_lt), unname(fit$posterior_treatment$posterior_log_hazard))
    expect_identical(unname(dr$bayesdp_log_hr), unname(drop(fit$final$posterior_loghazard)))
    if (!isTRUE(cs$pr$fix_alpha)) {
      expect_identical(dr$cmp$p_hat, fit$posterior_control$p_hat)
      expect_equal(2 * min(dr$cmp$q, 1 - dr$cmp$q), dr$cmp$p_hat, tolerance = 1e-12)   # the direction kept is bayesDP's comparison
    }
    expect_identical(dr$alpha, fit$posterior_control$alpha_discount)
    # the run reports those draws
    expect_equal(res$borrowing$weight$value, dr$alpha, tolerance = 0)
    ts <- res$survival$t_star; b <- unlist(ds$endpoint$time_breaks)
    S <- function(lh) exp(-drop(exp(lh) %*% pmax(0, pmin(ts, b[-1]) - b[-length(b)])))
    expect_equal(res$estimates$survival_control$mean, mean(S(fit$posterior_control$posterior_log_hazard)), tolerance = 1e-12)
    expect_equal(res$estimates$survival_treatment$mean, mean(S(fit$posterior_treatment$posterior_log_hazard)), tolerance = 1e-12)
    expect_equal(res$borrowing$conflict_diagnostics$bayesdp_log_hr$mean, mean(fit$final$posterior_loghazard), tolerance = 1e-12)
    # the reported log HR: PP_FIXED's analytic engine (its PH working model) with a0 = alpha
    pp <- run_configuration(surv_env("PP_FIXED", list(a0 = dr$alpha, engine = "analytic"), rules = rules, estimand = est, n_draws = n), ds)
    expect_equal(res$estimates$log_hr, pp$estimates$log_hr, tolerance = 1e-10)
    p1 <- res$decision_probabilities[[1]]$posterior_probability; p2 <- pp$decision_probabilities[[1]]$posterior_probability
    expect_lt(abs(p1 - p2), 5 * sqrt(2 * max(p2 * (1 - p2), 1 / n) / n))   # same distribution, its own random draws
  }
})

test_that("DISCOUNT_PRIOR survival: closed-form control posterior, power-prior limits and the comparison block", {
  skip_without_bayesdp139()
  ds <- disc_ds()
  r0 <- c(20, 14, 12); E0 <- c(400, 340, 520); rc <- c(8, 6, 5); Ec <- c(150, 130, 200)
  res <- run_configuration(surv_env("DISCOUNT_PRIOR", list(discount_function = "identity")), ds)
  expect_identical(res$status, "ok")
  alpha <- res$borrowing$weight$value
  expect_equal(alpha, res$borrowing$conflict_diagnostics$p_hat_two_sided)            # identity, alpha_max 1
  sh <- .001 + alpha * r0; rt <- .001 + alpha * E0
  # survival at t* = 12 has a closed form per interval: E exp(-lambda len) = (rate / (rate + len))^shape
  exact <- prod(((rt + Ec) / (rt + Ec + c(3, 3, 6)))^(sh + rc))
  expect_lt(abs(res$estimates$survival_control$mean - exact), 5 * res$estimates$survival_control$sd / sqrt(40000))
  cmp <- res$borrowing$comparison
  expect_equal(cmp$prior_ess_elir, sum(sh)); expect_equal(cmp$vague_prior_ess_elir, 3 * .001)
  expect_equal(cmp$full_pooling_ess_elir, 3 * .001 + sum(r0)); expect_equal(cmp$borrowed_fraction, alpha, tolerance = 1e-12)
  # fix_alpha with alpha_max 0 and 1 gives no borrowing and full pooling exactly (same seed, same treatment draws)
  nb <- run_configuration(surv_env("NO_BORROW"), ds); fp <- run_configuration(surv_env("FULL_POOL"), ds)
  d0 <- run_configuration(surv_env("DISCOUNT_PRIOR", list(fix_alpha = TRUE, alpha_max = 0)), ds)
  d1 <- run_configuration(surv_env("DISCOUNT_PRIOR", list(fix_alpha = TRUE, alpha_max = 1)), ds)
  expect_equal(d0$borrowing$comparison$prior_ess_elir, nb$borrowing$comparison$prior_ess_elir)
  expect_equal(d1$borrowing$comparison$prior_ess_elir, fp$borrowing$comparison$prior_ess_elir)
  expect_lt(abs(d0$estimates$rmst_control$mean - nb$estimates$rmst_control$mean), 5 * nb$estimates$rmst_control$sd / sqrt(40000))
  expect_lt(abs(d1$estimates$rmst_control$mean - fp$estimates$rmst_control$mean), 5 * fp$estimates$rmst_control$sd / sqrt(40000))
})

test_that("DISCOUNT_PRIOR survival: RMST superiority with no events in either arm is decided on the hazards, not on ties", {
  skip_without_bayesdp139()
  # one interval, no events, equal exposure, no borrowing: both arms have the same posterior, so P(RMST difference > 0) = 1/2
  ds <- surv_dataset(breaks = c(0, 12), ctl = list(r = 0, E = 100), trt = list(r = 0, E = 100), hist = list(list(r = 5, E = 50)))
  rules <- list(list(name = "rmst", quantity = "rmst_difference", direction = "greater", threshold = 0))
  res <- run_configuration(surv_env("DISCOUNT_PRIOR", list(fix_alpha = TRUE, alpha_max = 0), rules = rules), ds)
  expect_identical(res$status, "ok")
  dp <- res$decision_probabilities[[1]]
  expect_lt(abs(dp$posterior_probability - 0.5), 5 * dp$mc_se)
  # the tie rule agrees with the plain comparison wherever the RMSTs differ
  set.seed(3); lt <- matrix(log(rgamma(2000 * 2, 3, 30)), ncol = 2); lc <- matrix(log(rgamma(2000 * 2, 3, 30)), ncol = 2)
  b <- c(0, 4, 12)
  expect_identical(discount_rmst_sign(lt, lc, 10, b), sign(rmst_at(exp(lt), 10, b) - rmst_at(exp(lc), 10, b)))
  tiny <- discount_rmst_sign(lt - 800, lc - 800, 10, b)
  c_k <- c(4^2 / 2 + 4 * 6, 6^2 / 2)
  expect_identical(tiny, sign(drop(exp(lc) %*% c_k) - drop(exp(lt) %*% c_k)))
})

test_that("DISCOUNT_PRIOR survival: one arm's survival and RMST rules are not lost to rounding when there are no events", {
  skip_without_bayesdp139()
  # no treatment events, exposure 100, t* = 12, Gamma(0.001, 0.001): S_t(12) rounds to 1 in most draws, but S < 1 and
  # RMST < t* hold in every draw (Gamma hazards are positive)
  ds <- surv_dataset(breaks = c(0, 12), ctl = list(r = 5, E = 100), trt = list(r = 0, E = 100), hist = list(list(r = 5, E = 100)))
  rules <- list(list(name = "s1", quantity = "survival_treatment", direction = "less", threshold = 1),
                list(name = "r1", quantity = "rmst_treatment", direction = "less", threshold = 12),
                list(name = "s0", quantity = "survival_treatment", direction = "greater", threshold = 0),
                list(name = "s2", quantity = "survival_treatment", direction = "greater", threshold = 1),
                list(name = "si", quantity = "survival_treatment", direction = "less", threshold = 1 - 1e-12),
                list(name = "ri", quantity = "rmst_treatment", direction = "less", threshold = 12 - 1e-9),
                list(name = "sc", quantity = "survival_control", direction = "less", threshold = 0.6))
  env <- surv_env("DISCOUNT_PRIOR", list(), rules = rules)
  env$estimand$treatment_prior <- list(dist = "gamma", shape = 0.001, rate = 0.001)
  res <- run_configuration(env, ds)
  expect_identical(res$status, "ok")
  pp <- vapply(res$decision_probabilities, function(d) d$posterior_probability, 0)
  expect_equal(pp[1:4], c(1, 1, 1, 0))
  expect_identical(vapply(res$decision_probabilities, function(d) d$basis, ""), c(rep("exact", 4), rep("monte_carlo", 3)))
  expect_false("mc_se" %in% names(res$decision_probabilities[[1]]))
  # inside the support: decided on the log scale where the plain value rounds to 1 (or t*), so close to the exact answer
  b <- c(0, 12)
  set.seed(1); ll <- matrix(log(rgamma(4000, 0.001, 100.001)), ncol = 1)
  H <- exp(ll[, 1]) * 12
  expect_identical(discount_arm_rule(ll, "survival_treatment", 1 - 1e-12, "less", 12, b), H > -log1p(-1e-12))
  expect_identical(discount_arm_rule(ll, "rmst_treatment", 12 - 1e-9, "less", 12, b), exp(ll[, 1]) * 72 > 1e-9)
  expect_gt(pp[5], 0); expect_gt(pp[6], 0)
  # away from the boundary the plain comparison is used unchanged
  set.seed(2); lm <- matrix(log(rgamma(2000 * 2, 3, 30)), ncol = 2); b2 <- c(0, 4, 12)
  expect_identical(discount_arm_rule(lm, "survival_control", 0.6, "less", 10, b2), surv_at(exp(lm), 10, b2) < 0.6)
  expect_identical(discount_arm_rule(lm, "rmst_control", 7, "greater", 10, b2), rmst_at(exp(lm), 10, b2) > 7)
})

test_that("DISCOUNT_PRIOR survival borrows less under conflict and refuses what it cannot do", {
  skip_without_bayesdp139()
  agree <- run_configuration(surv_env("DISCOUNT_PRIOR", list()), disc_ds(ctl_r = c(7, 5, 4)))
  conflict <- run_configuration(surv_env("DISCOUNT_PRIOR", list()), disc_ds(ctl_r = c(24, 18, 15)))
  expect_gt(agree$borrowing$weight$value, 0.5); expect_lt(conflict$borrowing$weight$value, 0.05)
  two <- run_configuration(surv_env("DISCOUNT_PRIOR", list()), disc_ds(hist = list(list(r = c(20, 14, 12), E = c(400, 340, 520)), list(r = c(9, 8, 6), E = c(200, 180, 150)))))
  expect_equal(two$borrowing$conflict_diagnostics$historical_events, c(29, 22, 18))
  expect_true(any(grepl("pooled", two$warnings)))
  expect_match(run_configuration(surv_env("DISCOUNT_PRIOR", list(p_hat_method = "exact")), disc_ds())$error, "Monte Carlo")
  expect_match(run_configuration(surv_env("DISCOUNT_PRIOR", list(engine = "bayesDP")), disc_ds())$error, "analytic")
  expect_match(run_configuration(surv_env("DISCOUNT_PRIOR", list()), disc_ds(hist = list()))$error, "historical")
  # draws use the first n_draws of number_mcmc; a larger n_draws raises number_mcmc
  big <- run_configuration(surv_env("DISCOUNT_PRIOR", list(number_mcmc = 1000), n_draws = 3000), disc_ds())
  expect_identical(big$borrowing$conflict_diagnostics$number_mcmc, 3000L)
})
