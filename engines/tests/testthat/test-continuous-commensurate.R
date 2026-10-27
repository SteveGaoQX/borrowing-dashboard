# Continuous commensurate prior (stage 3, docs/design/CONTINUOUS_ENDPOINT.md). Engine 'quadrature' (default): tau
# integrated numerically, the rest exactly. Checked against the joint normal posterior written as a 3 x 3 matrix
# problem (fixed tau), the same matrix form integrated over tau with integrate() (random tau), the pooling / no-borrowing
# limits, the units of the outcome, the Stan engine on the same model, and psborrow2's normal outcome with the outcome sd
# pinned (pseudo-patients with each arm's exact mean and sd; CmdStan).

com_ex <- function(seed = 7, n_draws = 40000) list(seed = seed, n_draws = n_draws, credible_level = 0.95)
com_ds <- function(mean_h = 10, mean_c = 10.4, sd = 4.2, n_h = 150, n_c = 40, n_t = 60, mean_t = 12.5, scale = 1)
  cont_dataset(hist = list(list(study_id = "H1", arm = "control", n = n_h, mean = scale * mean_h, sd = scale * sd)),
               ctl = list(n = n_c, mean = scale * mean_c, sd = scale * sd), trt = list(n = n_t, mean = scale * mean_t, sd = scale * sd))

# The model as one Gaussian linear system in theta = (mu_ext, mu_c, beta) given tau: prior precision P0 (the hierarchy
# mu_ext -> mu_c, and beta), posterior precision Q = P0 + A' R^-1 A, and the marginal likelihood by Bayes' rule at the
# posterior mean, log p(y) = log p(y | m) + log p(m) - log p(m | y). No scalar reductions as in the engine.
com_matrix <- function(ds, tau, pr) {
  h <- hist_pooled_normal(hist_normal(ds)); cc <- arm_normal(ds$current$control); tt <- arm_normal(ds$current$treatment)
  bp <- pr$baseline_prior; tp <- pr$trt_prior
  P0 <- matrix(c(1 / bp$sd^2 + tau, -tau, 0, -tau, tau, 0, 0, 0, 1 / tp$sd^2), 3)
  m0 <- c(bp$mean, bp$mean, tp$mean)
  A <- rbind(c(1, 0, 0), c(0, 1, 0), c(0, 1, 1)); r <- c(h$se^2, cc$se^2, tt$se^2); y <- c(h$mean, cc$mean, tt$mean)
  Q <- P0 + crossprod(A / sqrt(r)); S <- solve(Q)
  m <- drop(S %*% (c(bp$mean / bp$sd^2, 0, tp$mean / tp$sd^2) + crossprod(A, y / r)))
  lp_prior <- 0.5 * (log(tau) - 2 * log(bp$sd) - 2 * log(tp$sd)) - 1.5 * log(2 * pi) -
    0.5 * ((m[1] - bp$mean)^2 / bp$sd^2 + tau * (m[2] - m[1])^2 + (m[3] - tp$mean)^2 / tp$sd^2)
  lp_post <- 0.5 * as.numeric(determinant(Q)$modulus) - 1.5 * log(2 * pi)
  list(mean = m, cov = S, loglik = sum(dnorm(y, drop(A %*% m), sqrt(r), log = TRUE)) + lp_prior - lp_post)
}

com_pr <- function(ds, params = list(), est = cont_estimand()) commensurate_params_normal(params, ds, est)

test_that("fixed tau: the quadrature engine equals the joint normal posterior; huge / tiny tau are FULL_POOL / NO_BORROW", {
  for (ds in list(com_ds(), com_ds(mean_h = 13))) for (tau in c(0.02, 0.5, 30)) {
    pr <- com_pr(ds, list(tau_fixed = tau))
    mx <- com_matrix(ds, tau, pr)
    r <- engine_commensurate_rstan(ds, list(tau_fixed = tau), cont_estimand(), com_ex())   # binary entry point hands over
    e <- r$estimates
    expect_equal(c(e$mean_control$mean, e$mean_control$sd), c(mx$mean[2], sqrt(mx$cov[2, 2])), tolerance = 1e-10)
    expect_equal(c(e$mean_treatment$mean, e$mean_treatment$sd), c(mx$mean[2] + mx$mean[3], sqrt(sum(mx$cov[2:3, 2:3]))), tolerance = 1e-10)
    expect_lt(abs(e$mean_difference$mean - mx$mean[3]), 4 * sqrt(mx$cov[3, 3]) / sqrt(40000))
    expect_equal(e$mean_control$basis, "closed_form")
    expect_equal(r$borrowing$weight$value, tau)
    expect_equal(r$borrowing$conflict_diagnostics$mean_external_posterior_mean, mx$mean[1], tolerance = 1e-10)
  }
  for (ds in list(com_ds(), com_ds(mean_h = 13))) {
    fp <- run_configuration(cont_env("FULL_POOL"), ds)$estimates$mean_control; nb <- run_configuration(cont_env("NO_BORROW"), ds)$estimates$mean_control
    big <- run_configuration(cont_env("COMMENSURATE", list(tau_fixed = 1e10)), ds); small <- run_configuration(cont_env("COMMENSURATE", list(tau_fixed = 1e-10)), ds)
    expect_lt(abs(big$estimates$mean_control$mean - fp$mean), 1e-4 * fp$sd); expect_equal(big$estimates$mean_control$sd, fp$sd, tolerance = 1e-4)
    expect_lt(abs(small$estimates$mean_control$mean - nb$mean), 1e-4 * nb$sd); expect_equal(small$estimates$mean_control$sd, nb$sd, tolerance = 1e-4)
    expect_equal(big$borrowing$comparison$borrowed_fraction, 1, tolerance = 1e-6)
    expect_equal(small$borrowing$comparison$borrowed_fraction, 0, tolerance = 1e-6)
  }
})

test_that("random tau: the quadrature engine equals integrate() over tau of the matrix-form posterior", {
  for (ds in list(com_ds(), com_ds(mean_h = 11.5), com_ds(mean_h = 13))) for (tp in list(NULL, list(dist = "gamma", shape = 1, rate = 0.5))) {
    params <- if (is.null(tp)) list() else list(tau_prior = tp)
    pr <- com_pr(ds, params)
    r <- run_configuration(cont_env("COMMENSURATE", params), ds)
    expect_equal(r$status, "ok")
    a <- pr$tau_prior$shape; b <- pr$tau_prior$rate
    lpost <- function(t) vapply(t, function(tt) dgamma(exp(tt), a, b, log = TRUE) + tt + com_matrix(ds, exp(tt), pr)$loglik, 0)
    t0 <- optimize(lpost, c(-30, 15), maximum = TRUE)$maximum; c0 <- lpost(t0)
    f <- function(t, g = function(t) 1) exp(lpost(t) - c0) * g(t)
    mc <- function(t) vapply(t, function(tt) com_matrix(ds, exp(tt), pr)$mean[2], 0)
    v2 <- function(t) vapply(t, function(tt) { m <- com_matrix(ds, exp(tt), pr); m$cov[2, 2] + m$mean[2]^2 }, 0)
    rng <- c(t0 - 35, min(t0 + 35, log(qgamma(1e-14, a, b, lower.tail = FALSE))))   # the low tail falls like tau^(1/2)
    Z <- integrate(f, rng[1], rng[2], rel.tol = 1e-10, subdivisions = 5000L)$value
    m1 <- integrate(function(t) f(t, mc), rng[1], rng[2], rel.tol = 1e-10, subdivisions = 5000L)$value / Z
    m2 <- integrate(function(t) f(t, v2), rng[1], rng[2], rel.tol = 1e-10, subdivisions = 5000L)$value / Z
    expect_equal(r$estimates$mean_control$mean, m1, tolerance = 1e-6)
    expect_equal(r$estimates$mean_control$sd, sqrt(m2 - m1^2), tolerance = 1e-5)
    med <- uniroot(function(x) integrate(f, rng[1], x, rel.tol = 1e-10, subdivisions = 5000L)$value / Z - 0.5, rng)$root
    expect_equal(log(r$borrowing$weight$value), med, tolerance = 1e-3, scale = 1)
    expect_equal(r$estimates$mean_control$basis, "quadrature")
    expect_lt(r$borrowing$conflict_diagnostics$end_density_relative, 1e-8)
  }
})

test_that("behaviour: borrowing falls under conflict; the default tau prior makes the answer independent of the outcome's units", {
  agree <- run_configuration(cont_env("COMMENSURATE"), com_ds()); clash <- run_configuration(cont_env("COMMENSURATE"), com_ds(mean_h = 14))
  expect_gt(agree$borrowing$weight$value, clash$borrowing$weight$value)
  expect_lt(agree$estimates$mean_control$sd, clash$estimates$mean_control$sd)
  expect_gt(agree$borrowing$comparison$borrowed_fraction, clash$borrowing$comparison$borrowed_fraction)
  expect_lt(abs(clash$estimates$mean_control$mean - 10.4), abs(clash$estimates$mean_control$mean - 14))
  cd <- agree$borrowing$conflict_diagnostics
  expect_true(cd$tau_prior$default_from_sigma_ref); expect_equal(cd$tau_prior$rate, 0.001 * 4.2^2, tolerance = 1e-12)
  # the same trial measured in units 10 times smaller: estimates x 10, tau / 100, the borrowed fraction unchanged
  for (s in c(10, 0.01)) {
    est_s <- cont_estimand(c_sd = 1000 * s); est_s$treatment_prior$sd <- 1000 * s
    r1 <- run_configuration(cont_env("COMMENSURATE"), com_ds()); rs <- run_configuration(cont_env("COMMENSURATE", estimand = est_s), com_ds(scale = s))
    expect_equal(rs$estimates$mean_control$mean, s * r1$estimates$mean_control$mean, tolerance = 1e-8)
    expect_equal(rs$estimates$mean_control$sd, s * r1$estimates$mean_control$sd, tolerance = 1e-8)
    expect_equal(rs$borrowing$weight$value, r1$borrowing$weight$value / s^2, tolerance = 1e-6)
    expect_equal(rs$borrowing$comparison$borrowed_fraction, r1$borrowing$comparison$borrowed_fraction, tolerance = 1e-8)
  }
  # plug-in effective prior: N(m_e, 1 / E[1 / (v_e + 1 / tau)]) and its ESS in current-control patients
  m <- agree$borrowing$control_prior_mixture[[1]]
  expect_equal(agree$borrowing$prior_ess[[1]]$value, 4.2^2 / m$sd^2, tolerance = 1e-10)
  expect_equal(agree$borrowing$prior_ess[[1]]$definition, "normal_precision_sigma_ref")
  expect_equal(m$mean, cd$external_mean_given_historical_only, tolerance = 1e-12)
  expect_gt(m$sd, cd$external_sd_given_historical_only)
})

test_that("dispatcher, decision rules and guards", {
  rule <- list(list(name = "sup", quantity = "mean_difference", direction = "greater", threshold = 0, probability = 0.975))
  r <- run_configuration(cont_env("COMMENSURATE", rules = rule), com_ds())
  expect_equal(r$status, "ok"); expect_equal(r$decision_probabilities[[1]]$name, "sup")
  expect_true(is.finite(r$provenance$mc_se_mean_difference))
  expect_equal(r$engine$name, "quadrature")
  for (e in c("psborrow2", "nonsense")) {
    bad <- run_configuration(cont_env("COMMENSURATE", list(engine = e)), com_ds())
    expect_equal(bad$status, "failed"); expect_match(bad$error, sprintf("COMMENSURATE engine '%s' has no continuous-endpoint path", e), fixed = TRUE)
  }
  expect_error(engine_commensurate_psborrow2(com_ds(), list(), cont_estimand(), com_ex()), "binary only")
  expect_error(engine_commensurate_normal(cont_dataset(hist = list()), list(), cont_estimand(), com_ex()), "requires at least one")
  expect_error(engine_commensurate_normal(com_ds(), list(tau_prior = list(dist = "gamma", shape = 0, rate = 1)), cont_estimand(), com_ex()), "tau_prior")
})

com_stan_ok <- function() requireNamespace("rstan", quietly = TRUE) && Sys.getenv("DYNBORROW_LOCAL_STAN") == "1"

test_that("Stan engine (same model, sampled) agrees with the quadrature engine", {
  skip_if_not(com_stan_ok(), "Stan models are not compiled on this machine (set DYNBORROW_LOCAL_STAN=1 where R can build them)")
  mc <- list(chains = 4, iter = 6000, warmup = 1000)
  for (ds in list(com_ds(), com_ds(mean_h = 12))) {
    q <- run_configuration(cont_env("COMMENSURATE"), ds)
    s <- run_configuration(cont_env("COMMENSURATE", list(engine = "rstan", mcmc = mc)), ds)
    expect_equal(s$status, "ok"); expect_equal(s$estimates$mean_control$basis, "mcmc")
    cd <- s$borrowing$conflict_diagnostics
    expect_lte(cd$max_rhat, 1.01); expect_lte(cd$divergent_transitions, 10)
    for (k in c("mean_control", "mean_treatment", "mean_difference")) {
      expect_lt(abs(s$estimates[[k]]$mean - q$estimates[[k]]$mean), 0.05 * q$estimates[[k]]$sd, label = k)
      expect_lt(abs(s$estimates[[k]]$sd / q$estimates[[k]]$sd - 1), 0.05, label = k)
    }
    expect_lt(abs(log(s$borrowing$weight$value / q$borrowing$weight$value)), 0.3)
    expect_lt(abs(s$borrowing$comparison$borrowed_fraction - q$borrowing$comparison$borrowed_fraction), 0.03)
  }
  # fixed tau: Stan against the closed form
  ds <- com_ds(mean_h = 12); mx <- com_matrix(ds, 0.5, com_pr(ds, list(tau_fixed = 0.5)))
  s <- run_configuration(cont_env("COMMENSURATE", list(engine = "rstan", tau_fixed = 0.5, mcmc = mc)), ds)
  expect_lt(abs(s$estimates$mean_control$mean - mx$mean[2]), 0.03 * sqrt(mx$cov[2, 2]))
  expect_lt(abs(s$estimates$mean_control$sd / sqrt(mx$cov[2, 2]) - 1), 0.03)
})

test_that("psborrow2 normal outcome (CmdStan, outcome sd pinned) agrees with the quadrature engine", {
  skip_if_not_installed("psborrow2"); skip_if_not_installed("cmdstanr")
  skip_if(is.null(tryCatch(cmdstanr::cmdstan_path(), error = function(e) NULL)), "CmdStan not available")
  # psborrow2 fits patient records with one outcome sd for every arm; with all arm sds equal and that sd held at the
  # common value (normal prior with sd 0.01, every chain started there) its likelihood for the means is the engine's
  # (the arm means are sufficient). A tighter prior (sd 0.001) left the chains stuck where they started (Rhat 3.4).
  pseudo <- function(n, m, s) { z <- stats::qnorm(stats::ppoints(n)); m + s * (z - mean(z)) / stats::sd(z) }
  for (mean_h in c(10, 12)) {
    ds <- com_ds(mean_h = mean_h, sd = 10, n_h = 150, n_c = 40, n_t = 60)
    pr <- com_pr(ds)
    q <- run_configuration(cont_env("COMMENSURATE"), ds)
    df <- rbind(data.frame(y = pseudo(40, 10.4, 10), trt = 0L, ext = 0L), data.frame(y = pseudo(60, 12.5, 10), trt = 1L, ext = 0L),
                data.frame(y = pseudo(150, mean_h, 10), trt = 0L, ext = 1L))
    an <- psborrow2::create_analysis_obj(
      data_matrix = psborrow2::create_data_matrix(df, outcome = "y", trt_flag_col = "trt", ext_flag_col = "ext"),
      outcome = psborrow2::outcome_cont_normal("y", baseline_prior = psborrow2::prior_normal(pr$baseline_prior$mean, pr$baseline_prior$sd),
                                               std_dev_prior = psborrow2::prior_normal(10, 0.01)),
      borrowing = psborrow2::borrowing_hierarchical_commensurate("ext", tau_prior = psborrow2::prior_gamma(pr$tau_prior$shape, pr$tau_prior$rate)),
      treatment = psborrow2::treatment_details("trt", psborrow2::prior_normal(pr$trt_prior$mean, pr$trt_prior$sd)), quiet = TRUE)
    fit <- psborrow2::mcmc_sample(an, iter_warmup = 1500, iter_sampling = 5000, chains = 4, seed = 11, verbose = FALSE,
                                  init = function() list(std_dev_outcome = 10))
    dr <- posterior::as_draws_df(fit$draws(c("alpha[1]", "alpha[2]", "beta_trt", "tau", "std_dev_outcome")))
    sm <- posterior::summarise_draws(dr, "rhat")
    expect_lte(max(sm$rhat, na.rm = TRUE), 1.02)
    expect_lt(abs(mean(dr$std_dev_outcome) - 10), 0.01)
    mcq <- q$estimates$mean_control; mdq <- q$estimates$mean_difference
    expect_lt(abs(mean(dr[["alpha[1]"]]) - mcq$mean), 0.06 * mcq$sd)
    expect_lt(abs(sd(dr[["alpha[1]"]]) / mcq$sd - 1), 0.06)
    expect_lt(abs(mean(dr$beta_trt) - mdq$mean), 0.06 * mdq$sd)
    expect_lt(abs(stats::median(dr$tau) / q$borrowing$weight$value - 1), 0.35)
  }
})
