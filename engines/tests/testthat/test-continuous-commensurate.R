# Continuous commensurate prior (COMMENSURATE 2.0, docs/design/CONTINUOUS_ENDPOINT.md). The default engine is psborrow2
# (19_engine_commensurate.R): a normal model with one outcome sd for all patients, estimated, fitted to pseudo-patients
# with each arm's exact mean and sd (or to the participant-level records with their covariates). Our own engines stay as
# references for tests and benchmarks, with the arm sds known: 'quadrature' (tau integrated numerically, the rest
# exactly) and 'rstan'. The quadrature reference is checked against the joint normal posterior written as a 3 x 3 matrix
# problem (fixed tau), the same matrix form integrated over tau with integrate() (random tau), the pooling / no-borrowing
# limits and the units of the outcome; the rstan reference and psborrow2 (outcome sd held at the common value, and
# estimated) against the quadrature reference.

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
qd <- list(engine = "quadrature")   # the quadrature reference engine
com_stan_ok <- function() requireNamespace("rstan", quietly = TRUE) && Sys.getenv("DYNBORROW_LOCAL_STAN") == "1"
com_cmdstan_ok <- function() Sys.getenv("DYNBORROW_LOCAL_STAN") == "1" && requireNamespace("psborrow2", quietly = TRUE) &&
  requireNamespace("cmdstanr", quietly = TRUE) && !is.null(tryCatch(cmdstanr::cmdstan_version(error_on_NA = FALSE), error = function(e) NULL))
no_cmdstan <- "psborrow2 needs psborrow2, cmdstanr and CmdStan where Stan programs are compiled (DYNBORROW_LOCAL_STAN=1)"

test_that("fixed tau: the quadrature engine equals the joint normal posterior; huge / tiny tau are FULL_POOL / NO_BORROW", {
  for (ds in list(com_ds(), com_ds(mean_h = 13))) for (tau in c(0.02, 0.5, 30)) {
    pr <- com_pr(ds, c(qd, list(tau_fixed = tau)))
    mx <- com_matrix(ds, tau, pr)
    r <- engine_commensurate_rstan(ds, c(qd, list(tau_fixed = tau)), cont_estimand(), com_ex())   # binary entry point hands over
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
    big <- run_configuration(cont_env("COMMENSURATE", c(qd, list(tau_fixed = 1e10))), ds); small <- run_configuration(cont_env("COMMENSURATE", c(qd, list(tau_fixed = 1e-10))), ds)
    expect_lt(abs(big$estimates$mean_control$mean - fp$mean), 1e-4 * fp$sd); expect_equal(big$estimates$mean_control$sd, fp$sd, tolerance = 1e-4)
    expect_lt(abs(small$estimates$mean_control$mean - nb$mean), 1e-4 * nb$sd); expect_equal(small$estimates$mean_control$sd, nb$sd, tolerance = 1e-4)
  }
})

test_that("random tau: the quadrature engine equals integrate() over tau of the matrix-form posterior", {
  for (ds in list(com_ds(), com_ds(mean_h = 11.5), com_ds(mean_h = 13))) for (tp in list(NULL, list(dist = "gamma", shape = 1, rate = 0.5))) {
    params <- c(qd, if (is.null(tp)) list() else list(tau_prior = tp))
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

test_that("quadrature reference, behaviour: borrowing falls under conflict; the default tau prior makes the answer independent of the outcome's units", {
  agree <- run_configuration(cont_env("COMMENSURATE", qd), com_ds()); clash <- run_configuration(cont_env("COMMENSURATE", qd), com_ds(mean_h = 14))
  expect_gt(agree$borrowing$weight$value, clash$borrowing$weight$value)
  expect_lt(agree$estimates$mean_control$sd, clash$estimates$mean_control$sd)
  expect_lt(abs(clash$estimates$mean_control$mean - 10.4), abs(clash$estimates$mean_control$mean - 14))
  cd <- agree$borrowing$conflict_diagnostics
  expect_true(cd$tau_prior$default_from_sigma_ref); expect_equal(cd$tau_prior$rate, 0.001 * 4.2^2, tolerance = 1e-12)
  # the same trial measured in units s times larger: estimates x s, tau / s^2
  for (s in c(10, 0.01)) {
    est_s <- cont_estimand(c_sd = 1000 * s); est_s$treatment_prior$sd <- 1000 * s
    r1 <- run_configuration(cont_env("COMMENSURATE", qd), com_ds()); rs <- run_configuration(cont_env("COMMENSURATE", qd, estimand = est_s), com_ds(scale = s))
    expect_equal(rs$estimates$mean_control$mean, s * r1$estimates$mean_control$mean, tolerance = 1e-8)
    expect_equal(rs$estimates$mean_control$sd, s * r1$estimates$mean_control$sd, tolerance = 1e-8)
    expect_equal(rs$borrowing$weight$value, r1$borrowing$weight$value / s^2, tolerance = 1e-6)
  }
  # no prior ESS and no effective control prior (COMMENSURATE 2.0), so no cross-method comparison block either
  expect_null(agree$borrowing$prior_ess); expect_null(agree$borrowing$control_prior_mixture); expect_null(agree$borrowing$comparison)
})

test_that("dispatcher, decision rules and guards", {
  rule <- list(list(name = "sup", quantity = "mean_difference", direction = "greater", threshold = 0, probability = 0.975))
  r <- run_configuration(cont_env("COMMENSURATE", qd, rules = rule), com_ds())
  expect_equal(r$status, "ok"); expect_equal(r$decision_probabilities[[1]]$name, "sup")
  expect_true(is.finite(r$provenance$mc_se_mean_difference))
  expect_equal(r$engine$name, "quadrature")
  # a configuration without an engine runs the one the data allow (summary data: quadrature)
  bad <- run_configuration(cont_env("COMMENSURATE", list(engine = "nonsense")), com_ds())
  expect_equal(bad$status, "failed"); expect_match(bad$error, "COMMENSURATE engine 'nonsense' has no continuous-endpoint path", fixed = TRUE)
  expect_error(commensurate_params_normal(list(engine = "nonsense"), com_ds(), cont_estimand()), "no continuous-endpoint path")
  # summary data without an engine: quadrature, the same numbers as named
  fx <- run_configuration(cont_env("COMMENSURATE", list(tau_fixed = 1)), com_ds())
  expect_equal(fx$status, "ok"); expect_equal(fx$engine$name, "quadrature")
  expect_equal(fx$estimates, run_configuration(cont_env("COMMENSURATE", c(qd, list(tau_fixed = 1))), com_ds())$estimates)
  expect_equal(fx$calculation, list(route = "summary", engine = "quadrature", endpoint = "continuous"))
  # psborrow2 named with tau_fixed: the quadrature reference runs, with a note
  fp <- run_configuration(cont_env("COMMENSURATE", list(tau_fixed = 1, engine = "psborrow2")), com_ds())
  expect_equal(fp$status, "ok"); expect_equal(fp$engine$name, "quadrature")
  expect_match(fp$warnings[[1]], "^tau_fixed given: ran the reference engine 'quadrature'")
  expect_match(fp$borrowing$conflict_diagnostics$engine_note, "no fixed tau")
  # drop_external exists only for the binary reference: refused on the continuous endpoint, whatever the engine
  for (eng in list(NULL, "psborrow2", "quadrature", "rstan")) {
    dx <- run_configuration(cont_env("COMMENSURATE", list(tau_fixed = 1, drop_external = TRUE, engine = eng)), com_ds())
    expect_equal(dx$status, "failed"); expect_match(dx$error, "drop_external is not available on the continuous endpoint")
  }
  # the rescaled priors are rounded relative to their own scale: a plan's 6-digit 100 sigma_ref gives the same numbers
  # for any sigma_ref (plans.py: f"{100 * sigma_ref:.6g}"), and outcome units keep the numbers as given
  sp <- lapply(c(1.234564, 7.654321, 4.2), function(sr) {
    d <- com_ds(sd = sr)
    commensurate_std_priors(com_pr(d, list(), cont_estimand(c_sd = signif(100 * sr, 6))), sr, 100 * sr)
  })
  expect_identical(sp[[1]], sp[[2]]); expect_identical(sp[[1]], sp[[3]])
  expect_identical(sp[[1]], list(baseline = c(0, 100), trt = c(0, 100), tau = c(0.001, 0.001), sd = c(1, 5), slope_sd = 100))
  pr1 <- com_pr(com_ds(sd = 1.234564), list(), cont_estimand(c_sd = 123.456))
  expect_equal(commensurate_std_priors(pr1, 1, 100)$baseline, c(0, 123.456))
  expect_error(engine_commensurate_normal(cont_dataset(hist = list()), list(), cont_estimand(), com_ex()), "requires at least one")
  expect_error(engine_commensurate_normal(com_ds(), list(tau_prior = list(dist = "gamma", shape = 0, rate = 1)), cont_estimand(), com_ex()), "tau_prior")
  expect_error(engine_commensurate_normal(com_ds(), list(sd_prior = list(dist = "HalfCauchy", location = 1, scale = 0)), cont_estimand(), com_ex()), "sd_prior")
  # psborrow2 is fitted to records only; summary data are refused before anything is compiled
  expect_error(engine_commensurate_normal(com_ds(), list(engine = "psborrow2"), cont_estimand(), com_ex()), "summary data only")
  # the default settings of the psborrow2 engine, from the current-control sd (4.2)
  pr <- com_pr(com_ds())
  expect_equal(pr$engine, "psborrow2")
  expect_equal(c(pr$sd_prior$location, pr$sd_prior$scale), c(4.2, 21)); expect_true(pr$sd_default)
  expect_equal(pr$covariate_prior_scale, 100); expect_true(pr$adjust)
  expect_equal(pr$tau_prior$rate, 0.001 * 4.2^2, tolerance = 1e-12)
})

test_that("Stan engine (same model, sampled) agrees with the quadrature engine", {
  skip_if_not(com_stan_ok(), "Stan models are not compiled on this machine (set DYNBORROW_LOCAL_STAN=1 where R can build them)")
  mc <- list(chains = 4, iter = 6000, warmup = 1000)
  for (ds in list(com_ds(), com_ds(mean_h = 12))) {
    q <- run_configuration(cont_env("COMMENSURATE", qd), ds)
    s <- run_configuration(cont_env("COMMENSURATE", list(engine = "rstan", mcmc = mc)), ds)
    expect_equal(s$status, "ok"); expect_equal(s$estimates$mean_control$basis, "mcmc")
    cd <- s$borrowing$conflict_diagnostics
    expect_lte(cd$max_rhat, 1.01); expect_lte(cd$divergent_transitions, 10)
    for (k in c("mean_control", "mean_treatment", "mean_difference")) {
      expect_lt(abs(s$estimates[[k]]$mean - q$estimates[[k]]$mean), 0.05 * q$estimates[[k]]$sd, label = k)
      expect_lt(abs(s$estimates[[k]]$sd / q$estimates[[k]]$sd - 1), 0.05, label = k)
    }
    expect_lt(abs(log(s$borrowing$weight$value / q$borrowing$weight$value)), 0.3)
  }
  # fixed tau: Stan against the closed form
  ds <- com_ds(mean_h = 12); mx <- com_matrix(ds, 0.5, com_pr(ds, list(tau_fixed = 0.5)))
  s <- run_configuration(cont_env("COMMENSURATE", list(engine = "rstan", tau_fixed = 0.5, mcmc = mc)), ds)
  expect_lt(abs(s$estimates$mean_control$mean - mx$mean[2]), 0.03 * sqrt(mx$cov[2, 2]))
  expect_lt(abs(s$estimates$mean_control$sd / sqrt(mx$cov[2, 2]) - 1), 0.03)
})

test_that("psborrow2 normal outcome (CmdStan, outcome sd pinned) agrees with the quadrature reference", {
  skip_if_not(com_cmdstan_ok(), no_cmdstan)
  # psborrow2 fits patient records with one outcome sd for every arm; with all arm sds equal and that sd held at the
  # common value (normal prior with sd 0.01, every chain started there) its likelihood for the means is the engine's
  # (the arm means are sufficient). A tighter prior (sd 0.001) left the chains stuck where they started (Rhat 3.4).
  for (mean_h in c(10, 12)) {
    ds <- com_ds(mean_h = mean_h, sd = 10, n_h = 150, n_c = 40, n_t = 60)
    pr <- com_pr(ds)
    q <- run_configuration(cont_env("COMMENSURATE", qd), ds)
    df <- rbind(data.frame(y = fixture_values(40, 10.4, 10), trt = 0L, ext = 0L), data.frame(y = fixture_values(60, 12.5, 10), trt = 1L, ext = 0L),
                data.frame(y = fixture_values(150, mean_h, 10), trt = 0L, ext = 1L))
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

test_that("psborrow2 on records (outcome sd estimated) agrees with quadrature on their summaries (arm sds known) for equal arm sds and large n", {
  skip_if_not(com_cmdstan_ok(), no_cmdstan)
  # With every arm's sd equal to s the pseudo-patients' residual sd is s, and with N = 800 patients the posterior of the
  # common sd is concentrated there (relative sd about 1 / sqrt(2 N) = 2.5%). Given the sd, the means' posterior is the
  # quadrature engine's normal model; estimating the sd instead of knowing it changes the means' posterior sd by a factor
  # of order 1 + 1 / N. So the two agree up to Monte Carlo error: 0.1 posterior sd for the means, 8% for the sds, and the
  # heavy-tailed tau posterior median within a factor exp(0.35).
  mc <- list(chains = 4, iter = 6000, warmup = 1000)
  for (mean_h in c(10, 11.5)) {
    ds <- com_ds(mean_h = mean_h, sd = 4.2, n_h = 400, n_c = 200, n_t = 200)
    q <- run_configuration(cont_env("COMMENSURATE", qd), ds)
    p <- run_configuration(cont_env("COMMENSURATE", list(mcmc = mc)), as_records(ds))   # psborrow2 on records with these summaries
    expect_equal(p$status, "ok"); expect_equal(p$engine$name, "psborrow2")
    cd <- p$borrowing$conflict_diagnostics
    expect_equal(cd$patient_data, "participant_level"); expect_lte(cd$max_rhat, 1.01)
    expect_lt(abs(cd$outcome_sd_posterior_median / 4.2 - 1), 0.03)
    expect_true(cd$sd_prior$default_from_sigma_ref); expect_equal(c(cd$sd_prior$location, cd$sd_prior$scale), c(4.2, 21))
    for (k in c("mean_control", "mean_treatment", "mean_difference")) {
      expect_lt(abs(p$estimates[[k]]$mean - q$estimates[[k]]$mean), 0.1 * q$estimates[[k]]$sd, label = k)
      expect_lt(abs(p$estimates[[k]]$sd / q$estimates[[k]]$sd - 1), 0.08, label = k)
    }
    expect_lt(abs(log(p$borrowing$weight$value / q$borrowing$weight$value)), 0.35)
    if (cd$divergent_transitions > 0) expect_match(paste(p$warnings, collapse = " "), "divergent transitions")
    message(sprintf("psborrow2 continuous, external mean %g vs current 10.4: %d divergent transitions in %d draws, max Rhat %.3f",
                    mean_h, cd$divergent_transitions, 4L * 5000L, cd$max_rhat))
  }
})

test_that("psborrow2 with participant-level covariates: the mean difference is the treatment coefficient; means averaged over the current trial", {
  skip_if_not(com_cmdstan_ok(), no_cmdstan)
  ds <- example_json("synthetic_pscl_continuous_imbalanced_v1")
  est <- cont_estimand(c_sd = 100 * ds$current$control$sd)
  pr <- com_pr(ds, list(mcmc = list(chains = 2, iter = 2000, warmup = 1000)), est)
  f <- commensurate_psborrow2_fit(ds, pr, com_ex(5))
  s <- commensurate_psborrow2_summary(f, ds, pr, com_ex(5))
  expect_equal(f$frame$source, "participant_level"); expect_equal(unname(f$frame$labels), c("x1", "x2", "x3", "x4"))
  expect_equal(f$slope_prior_sd, 100 * ds$current$control$sd)
  expect_equal(s$estimates$mean_difference$mean, mean(f$draws$beta_trt), tolerance = 1e-12)
  X <- as.matrix(f$frame$data[f$frame$data$ext == 0, f$frame$covariates])
  G <- sweep(do.call(cbind, unname(f$draws[sprintf("beta[%d]", 1:4)])), 2, f$covariate_sd, "/")
  expect_equal(s$estimates$mean_control$mean, mean(f$draws[["alpha[1]"]] + drop(G %*% colMeans(X))), tolerance = 1e-12)
  cd <- s$borrowing$conflict_diagnostics
  expect_equal(cd$averaging_population, "all 150 current-trial participants (both arms)")
  expect_true(all(c("outcome_sd_posterior_median", "mean_gap_posterior_mean", "mean_external_posterior_mean", "sd_prior", "covariates") %in% names(cd)))
  expect_null(s$borrowing$prior_ess)
  r <- run_configuration(cont_env("COMMENSURATE", list(mcmc = list(chains = 2, iter = 2000, warmup = 1000)), estimand = est), ds)
  expect_equal(r$status, "ok"); expect_equal(r$engine$name, "psborrow2")
  expect_equal(r$borrowing$conflict_diagnostics$patient_data, "participant_level")
  expect_match(r$borrowing$prior_description, "covariates x1, x2, x3, x4")
  # adjust = false: the same records, no covariates
  r0 <- run_configuration(cont_env("COMMENSURATE", list(adjust = FALSE, mcmc = list(chains = 2, iter = 2000, warmup = 1000)), estimand = est), ds)
  expect_equal(r0$status, "ok"); expect_equal(r0$engine$name, "psborrow2")
  expect_equal(r0$borrowing$conflict_diagnostics$patient_data, "participant_level"); expect_null(r0$borrowing$conflict_diagnostics$covariates)
  expect_match(r0$borrowing$prior_description, "no covariates")
  expect_equal(r0$borrowing$conflict_diagnostics$draws_retained, 2000L)
})

test_that("psborrow2 continuous is fitted to y / sigma_ref: the posterior of the fit in outcome units, and one program for datasets with different sds", {
  skip_if_not(com_cmdstan_ok(), no_cmdstan)
  # the same model up to the 6-digit rounding of the rescaled priors: two independent runs agree within Monte Carlo error
  mc <- list(chains = 4, iter = 6000, warmup = 1000)
  ds <- com_ds(mean_h = 11.5, sd = 4.2, n_h = 400, n_c = 200, n_t = 200)
  est <- cont_estimand(c_sd = signif(100 * 4.2, 6))
  pr <- com_pr(ds, list(mcmc = mc), est)
  rd <- as_records(ds)                                                         # psborrow2 is fitted to records
  a <- commensurate_psborrow2_fit(rd, pr, com_ex(5))                          # y / sigma_ref (the default)
  b <- commensurate_psborrow2_fit(rd, pr, com_ex(6), standardize = FALSE)     # outcome units
  expect_match(a$diag$fitted_outcome_unit, "^y / sigma_ref"); expect_equal(b$diag$fitted_outcome_unit, "outcome units")
  sa <- commensurate_psborrow2_summary(a, ds, pr, com_ex()); sb <- commensurate_psborrow2_summary(b, ds, pr, com_ex())
  for (k in c("mean_control", "mean_treatment", "mean_difference")) {
    expect_lt(abs(sa$estimates[[k]]$mean - sb$estimates[[k]]$mean), 0.1 * sb$estimates[[k]]$sd, label = k)
    expect_lt(abs(sa$estimates[[k]]$sd / sb$estimates[[k]]$sd - 1), 0.08, label = k)
  }
  expect_lt(abs(log(median(a$draws$tau) / median(b$draws$tau))), 0.35)
  expect_lt(abs(median(a$draws$std_dev_outcome) / median(b$draws$std_dev_outcome) - 1), 0.03)
  # default priors and the baseline prior a plan writes (100 sigma_ref to 6 significant digits, plans.py): the same Stan
  # code and one executable for sds 1.234564 (plan sd 123.456) and 7.654321
  withr::local_envvar(DYNBORROW_CMDSTAN_CACHE = tempfile("cmdstan_cache"))
  files <- function(code) { f <- list.files(cmdstan_setup()$cache_dir, pattern = "^model_"); if (code) grep("\\.stan$", f, value = TRUE) else f[!grepl("\\.[A-Za-z]+$", f)] }
  quick <- list(mcmc = list(chains = 2, iter = 600, warmup = 300))
  for (sr in c(1.234564, 7.654321)) {
    d <- as_records(com_ds(sd = sr))
    r <- commensurate_psborrow2_fit(d, com_pr(d, quick, cont_estimand(c_sd = signif(100 * sr, 6))), com_ex(5))
    expect_equal(c(length(files(TRUE)), length(files(FALSE))), c(1L, 1L), label = sprintf("Stan files and programs after sd %g", sr))
  }
  # in outcome units the second dataset needs its own program (psborrow2 writes the prior numbers into the code)
  d <- as_records(com_ds(sd = 7.654321))
  commensurate_psborrow2_fit(d, com_pr(d, quick, cont_estimand(c_sd = signif(100 * 7.654321, 6))), com_ex(5), standardize = FALSE)
  expect_equal(length(files(FALSE)), 2L)
})
