# Continuous discount prior (stage 3, docs/design/CONTINUOUS_ENDPOINT.md): the closed form, the PP_FIXED / NO_BORROW
# limits, the link to test-then-pool, Monte Carlo p_hat, behaviour under conflict, and bayesDP's bdpnormal. bdpnormal
# treats each arm's variance as unknown (sigma^2 ~ Inv-Gamma((N - 1) / 2, (N - 1) s^2 / 2) and mean | sigma^2 ~
# N(ybar, sigma^2 / N), so t-type posteriors of the means), while the engine treats the sds as known. The cross-check
# therefore has two parts: (a) with every arm's n multiplied by 10^4 and its sd by 100 the standard errors are unchanged
# and the variances are pinned, so bdpnormal must equal the engine within Monte Carlo error; (b) on the data as given,
# bdpnormal must equal the exact t-based quantities, which shows that the variance treatment is the only difference.

dp_ex <- function(seed = 5, n_draws = 40000) list(seed = seed, n_draws = n_draws, credible_level = 0.95)
dp_one <- function(mean_h, n_h = 150, sd_h = 4, ctl = list(n = 30, mean = 10.4, sd = 4.2))
  cont_dataset(hist = list(list(study_id = "H1", arm = "control", n = n_h, mean = mean_h, sd = sd_h)), ctl = ctl)

dp_by_hand <- function(ds, est, alpha_max = 1, fun = "weibull", shape = 3, scale = 0.135) {
  v <- est$control_vague_prior; cc <- ds$current$control
  w <- vapply(ds$historical, function(s) s$n / s$sd^2, 0); m_h <- sum(w * vapply(ds$historical, function(s) s$mean, 0)) / sum(w)
  upd <- function(y, prec_y) { p <- 1 / v$sd^2 + prec_y; c(mean = (v$mean / v$sd^2 + y * prec_y) / p, var = 1 / p) }
  pc <- upd(cc$mean, cc$n / cc$sd^2); ph <- upd(m_h, sum(w))
  p_less <- pnorm((ph[["mean"]] - pc[["mean"]]) / sqrt(pc[["var"]] + ph[["var"]]))
  p_hat <- 2 * min(p_less, 1 - p_less)
  alpha <- alpha_max * switch(fun, weibull = pweibull(p_hat, shape, scale), identity = p_hat,
                              scaledweibull = pweibull(p_hat, shape, scale) / pweibull(1, shape, scale))
  prec0 <- 1 / v$sd^2 + alpha * sum(w); m0 <- (v$mean / v$sd^2 + alpha * sum(w) * m_h) / prec0
  prec1 <- prec0 + cc$n / cc$sd^2; m1 <- (m0 * prec0 + cc$mean * cc$n / cc$sd^2) / prec1
  list(p_less = p_less, p_hat = p_hat, alpha = alpha, prior_mean = m0, prior_sd = sqrt(1 / prec0), post_mean = m1, post_sd = sqrt(1 / prec1), m_h = m_h, prec_h = sum(w))
}

test_that("continuous discount prior equals the closed form (p_hat, alpha, control prior and posterior, ESS)", {
  est <- cont_estimand()
  for (ds in list(cont_dataset(), dp_one(10.4), dp_one(11.6), dp_one(13))) for (fun in c("weibull", "identity", "scaledweibull")) {
    b <- dp_by_hand(ds, est, fun = fun)
    r <- engine_discount_prior(ds, list(discount_function = fun), est, dp_ex())   # binary entry point hands over
    cd <- r$borrowing$conflict_diagnostics
    expect_equal(c(cd$p_less, cd$p_hat_two_sided, r$borrowing$weight$value), c(b$p_less, b$p_hat, b$alpha), tolerance = 1e-12)
    expect_equal(r$borrowing$weight$definition, "discount_alpha")
    expect_equal(mix_matrix(r$borrowing$control_prior_mixture), matrix(c(1, b$prior_mean, b$prior_sd), ncol = 1), tolerance = 1e-12)
    mc <- r$estimates$mean_control
    expect_equal(c(mc$mean, mc$sd), c(b$post_mean, b$post_sd), tolerance = 1e-12)
    expect_equal(c(mc$interval$lower, mc$interval$upper), b$post_mean + c(-1, 1) * qnorm(0.975) * b$post_sd, tolerance = 1e-12)
    expect_equal(mc$basis, "closed_form")
    expect_equal(r$borrowing$prior_ess[[1]]$value, ds$current$control$sd^2 / b$prior_sd^2, tolerance = 1e-12)
    expect_equal(r$borrowing$prior_ess[[1]]$definition, "normal_precision_sigma_ref")
    expect_equal(c(cd$historical_pooled$mean, cd$historical_pooled$se), c(b$m_h, sqrt(1 / b$prec_h)), tolerance = 1e-12)
  }
})

test_that("fix_alpha and alpha_max reproduce PP_FIXED and NO_BORROW; with a flat vague prior p_hat is the test-then-pool p-value", {
  for (ds in list(cont_dataset(), dp_one(13))) {
    for (a in c(1, 0.5)) {
      r <- run_configuration(cont_env("DISCOUNT_PRIOR", list(fix_alpha = TRUE, alpha_max = a)), ds)
      p <- run_configuration(cont_env("PP_FIXED", list(a0 = a, engine = "analytic")), ds)
      expect_equal(r$estimates$mean_control, p$estimates$mean_control, tolerance = 1e-12)
      expect_equal(mix_matrix(r$borrowing$control_prior_mixture), mix_matrix(p$borrowing$control_prior_mixture), tolerance = 1e-12)
      expect_equal(r$borrowing$prior_ess[[1]]$value, p$borrowing$prior_ess[[1]]$value, tolerance = 1e-12)
      expect_equal(r$borrowing$comparison$borrowed_fraction, a, tolerance = 1e-6)
    }
    r0 <- run_configuration(cont_env("DISCOUNT_PRIOR", list(alpha_max = 0)), ds); nb <- run_configuration(cont_env("NO_BORROW"), ds)
    expect_equal(r0$borrowing$weight$value, 0)
    expect_equal(r0$estimates$mean_control, nb$estimates$mean_control, tolerance = 1e-12)
    flat <- cont_estimand(c_sd = 1e8)
    dp <- engine_discount_prior(ds, list(), flat, dp_ex()); tp <- engine_test_then_pool(ds, list(), flat, dp_ex())
    # the same z-test when there is one historical study (TEST_THEN_POOL 2.0 combines several studies by patients, Li 2020;
    # the discount prior by precision)
    if (length(ds$historical) == 1)
      expect_equal(dp$borrowing$conflict_diagnostics$p_hat_two_sided, tp$borrowing$conflict_diagnostics$p_value, tolerance = 1e-10)
  }
})

test_that("Monte Carlo p_hat agrees with the closed form; alpha falls under conflict; the Weibull withdraws faster than identity", {
  est <- cont_estimand()
  for (ds in list(dp_one(10.9), dp_one(11.6))) {
    ex <- engine_discount_prior(ds, list(), est, dp_ex())$borrowing$conflict_diagnostics
    mc <- engine_discount_prior(ds, list(p_hat_method = "monte_carlo", number_mcmc = 200000), est, dp_ex())$borrowing$conflict_diagnostics
    expect_lt(abs(mc$p_less - ex$p_less), mc_tol(ex$p_less, 200000))
    expect_equal(mc$p_hat_method, "monte_carlo")
  }
  alpha <- function(mean_h, fun = "weibull") engine_discount_prior(dp_one(mean_h), list(discount_function = fun), est, dp_ex())$borrowing$weight$value
  shifts <- c(10.4, 11, 11.6, 12.2, 13, 15)
  a <- vapply(shifts, alpha, 0)
  expect_gt(a[1], 0.999); expect_lt(a[6], 1e-6)
  expect_true(all(diff(a) <= 0))
  # a shift with p_hat near 0.02: Weibull(3, 0.135) keeps far less than the identity function
  b <- dp_by_hand(dp_one(12.3), est)
  expect_true(b$p_hat > 0.005 && b$p_hat < 0.04)
  expect_lt(alpha(12.3, "weibull"), 0.5 * alpha(12.3, "identity"))
  expect_error(engine_discount_prior(dp_one(11), list(p_hat_method = "x"), est, dp_ex()), "p_hat_method")
  expect_error(engine_discount_prior(cont_dataset(hist = list()), list(), est, dp_ex()), "requires at least one")
  expect_error(engine_discount_prior(dp_one(11), list(engine = "bayesDP"), est, dp_ex()), "only the analytic engine")
  expect_error(engine_discount_prior_bayesdp(dp_one(11), list(), est, dp_ex()), "binary only")
})

bdp_run <- function(ds, k, alpha_max = 1, fix_alpha = FALSE, fun = "weibull", seed = 31, number_mcmc = 200000) {
  # one historical cohort for bdpnormal: the precision-weighted pooled mean with the same standard error
  cc <- ds$current$control; tt <- ds$current$treatment
  w <- vapply(ds$historical, function(s) s$n / s$sd^2, 0); m_h <- sum(w * vapply(ds$historical, function(s) s$mean, 0)) / sum(w)
  n0 <- sum(vapply(ds$historical, function(s) s$n, 0)); sd0 <- sqrt(n0 / sum(w))
  set.seed(seed)
  fit <- suppressWarnings(bayesDP::bdpnormal(mu_t = tt$mean, sigma_t = tt$sd * sqrt(k), N_t = tt$n * k,
                                             mu_c = cc$mean, sigma_c = cc$sd * sqrt(k), N_c = cc$n * k,
                                             mu0_c = m_h, sigma0_c = sd0 * sqrt(k), N0_c = n0 * k,
                                             discount_function = fun, alpha_max = alpha_max, fix_alpha = fix_alpha,
                                             number_mcmc = number_mcmc, method = "fixed"))
  pc <- fit$posterior_control
  list(p_hat = as.numeric(pc$p_hat), alpha = as.numeric(pc$alpha_discount), mu = as.numeric(pc$posterior_mu), n0 = n0, sd0 = sd0, m_h = m_h)
}

test_that("bdpnormal with the variances pinned (n x 10^4, sd x 100) equals the engine within Monte Carlo error", {
  skip_if_not_installed("bayesDP")
  flat <- cont_estimand(c_sd = 1e8)   # bdpnormal's prior on each mean is flat
  N <- 200000
  cases <- list(list(ds = dp_one(10.6), fun = "weibull"), list(ds = dp_one(11.6), fun = "identity"), list(ds = dp_one(12.1), fun = "weibull"),
                list(ds = cont_dataset(), fun = "scaledweibull"))
  for (cs in cases) {
    b <- bdp_run(cs$ds, k = 1e4, fun = cs$fun, number_mcmc = N)
    r <- engine_discount_prior(cs$ds, list(discount_function = cs$fun), flat, dp_ex())
    cd <- r$borrowing$conflict_diagnostics
    expect_lt(abs(b$p_hat - cd$p_hat_two_sided), 2 * mc_tol(cd$p_less, N), label = paste(cs$fun, "p_hat"))
    expect_equal(b$alpha, discount_alpha(b$p_hat, cs$fun, 1, 3, 0.135), tolerance = 1e-12)   # same discount function
    # the posterior at bdpnormal's alpha: same control posterior within Monte Carlo error
    ra <- engine_discount_prior(cs$ds, list(fix_alpha = TRUE, alpha_max = b$alpha), flat, dp_ex())$estimates$mean_control
    expect_lt(abs(mean(b$mu) - ra$mean), 4 * ra$sd / sqrt(N))
    expect_lt(abs(sd(b$mu) / ra$sd - 1), 0.01)
  }
})

test_that("bdpnormal on the data as given: t-type posteriors of the means, the only difference from the engine", {
  skip_if_not_installed("bayesDP")
  N <- 200000
  for (ds in list(dp_one(11.2, n_h = 40, ctl = list(n = 12, mean = 10.4, sd = 4.2)), dp_one(11.6))) {
    b <- bdp_run(ds, k = 1, number_mcmc = N)
    cc <- ds$current$control; se_c <- cc$sd / sqrt(cc$n); se_h <- b$sd0 / sqrt(b$n0)
    # exact P(theta_c < theta_h) with theta_c = ybar_c + se_c T(n_c - 1), theta_h = m_h + se_h T(n_0 - 1)
    # (finite limits: integrate() over (-Inf, Inf) can miss a narrow peak far from 0; the t(n_0 - 1) density 60 scale units out is < 1e-20)
    p_less_t <- integrate(function(x) pt((x - cc$mean) / se_c, cc$n - 1) * dt((x - b$m_h) / se_h, b$n0 - 1) / se_h,
                          b$m_h - 60 * se_h, b$m_h + 60 * se_h, rel.tol = 1e-10, subdivisions = 2000L)$value
    p_hat_t <- 2 * min(p_less_t, 1 - p_less_t)
    expect_lt(abs(b$p_hat - p_hat_t), 2 * mc_tol(p_less_t, N))
    p_hat_normal <- engine_discount_prior(ds, list(), cont_estimand(c_sd = 1e8), dp_ex())$borrowing$conflict_diagnostics$p_hat_two_sided
    expect_gt(p_hat_t, p_hat_normal)   # heavier tails: the t comparison sees less conflict than the known-sd one
    # no borrowing: bdpnormal's posterior of the control mean is t(n_c - 1), sd larger by sqrt((n_c - 1) / (n_c - 3))
    b0 <- bdp_run(ds, k = 1, alpha_max = 0, fix_alpha = TRUE, number_mcmc = N)
    expect_lt(abs(mean(b0$mu) - cc$mean), 4 * se_c * sqrt((cc$n - 1) / (cc$n - 3)) / sqrt(N))
    expect_lt(abs(sd(b0$mu) / se_c - sqrt((cc$n - 1) / (cc$n - 3))), 0.015)
  }
})
