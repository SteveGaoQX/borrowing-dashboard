# A4 PWE prototype: fixed-tau numerical reference and input/summary checks.
# No paper reproduction or psborrow2 comparison is claimed here.

test_that("survival commensurate input pools histories and rejects invalid data", {
  ds <- surv_dataset(); est <- surv_estimand(); ex <- list(seed = 12, n_draws = 4000)
  x <- commensurate_survival_inputs(ds, list(tau_fixed = 2), est, ex)
  expect_equal(as.vector(x$data$d_h), as.integer(c(35, 26, 21)))
  expect_equal(as.vector(x$data$e_h), c(700, 600, 900))
  expect_equal(x$data$tau_fixed, 2)
  expect_equal(x$mcmc$iter, 2000L)  # 1000 warmup + 4000 requested draws / 4 chains
  expect_equal(x$data$baseline_mean, log(0.1))
  expect_error(commensurate_survival_inputs(ds, list(tau_fixed = -1), est, ex), "tau_fixed")
  expect_error(commensurate_survival_inputs(ds, list(tau_prior = list(dist = "gamma", shape = 0, rate = 1)), est, ex), "tau_prior")
  empty <- ds; empty$historical <- list()
  expect_error(commensurate_survival_inputs(empty, list(), est, ex), "historical")
  bad <- ds; bad$current$control$interval_exposure[[1]] <- 0
  expect_error(commensurate_survival_inputs(bad, list(), est, ex), "positive exposure")
})

test_that("survival summaries use paired PH hazards when supplied", {
  ds <- surv_dataset(); est <- surv_estimand(log_hr = TRUE)
  Lc <- matrix(rep(c(.1, .2, .3), each = 1000), nrow = 1000)
  beta <- rep(log(.5), 1000); Lt <- Lc * exp(beta)
  out <- assemble_survival(Lc, ds, est, list(seed = 1, credible_level = .95), list(),
                           log_hr = list(draws = beta, basis = "mcmc"), treatment_hazards = Lt)
  expect_equal(out$estimates$survival_control$mean, surv_at(Lc, 12, surv_breaks(ds))[1])
  expect_equal(out$estimates$survival_treatment$mean, surv_at(Lt, 12, surv_breaks(ds))[1])
  expect_equal(out$estimates$log_hr$mean, log(.5))
  expect_error(assemble_survival(Lc, ds, est, list(seed = 1), list(), treatment_hazards = matrix(1, 1000, 1)), "matching")
})

# Two nested adaptive integrations of the raw one-interval posterior. Treatment
# exposure/events are zero, so beta integrates out and does not affect control.
comm_surv_numerical_reference <- function(tau, time = 5) {
  fh <- function(h, c) dnorm(h, log(.1), .7) * dnorm(c, h, 1 / sqrt(tau)) *
    exp(10 * h - 100 * exp(h) + 5 * c - 50 * exp(c) + 40)
  marginal <- function(c) vapply(c, function(z) integrate(function(u) fh(z + u / sqrt(tau), z) / sqrt(tau), -10, 10, rel.tol = 1e-9)$value, numeric(1))
  q <- function(f) integrate(function(c) marginal(c) * f(c), -12, 3, rel.tol = 1e-8, subdivisions = 1000)$value
  z <- q(function(c) rep(1, length(c)))
  list(log_hazard = q(identity) / z, survival = q(function(c) exp(-time * exp(c))) / z)
}

test_that("one-interval numerical reference approaches the matching pooled model", {
  ref <- comm_surv_numerical_reference(1e4)
  f <- function(c) dnorm(c, log(.1), .7) * exp(15 * c - 150 * exp(c) + 40)
  z <- integrate(f, -12, 3, rel.tol = 1e-10)$value
  mean_surv <- integrate(function(c) f(c) * exp(-5 * exp(c)), -12, 3, rel.tol = 1e-10)$value / z
  expect_equal(ref$survival, mean_surv, tolerance = 1e-4)
})

test_that("a fixed tau does not enter the convergence summary", {
  skip_if_not_installed("rstan")
  skip_if(Sys.getenv("DYNBORROW_LOCAL_STAN") != "1", "Stan compilation disabled; run where R can compile Stan")
  ds <- surv_dataset(breaks = c(0, 5), ctl = list(r = 5, E = 50), trt = list(r = 0, E = 0), hist = list(list(r = 10, E = 100)))
  est <- surv_estimand(t_star = 5, log_hr = TRUE); est$log_hr_prior <- list(dist = "normal", mean = 0, sd = .5)
  params <- list(tau_fixed = 0.3, baseline_prior = list(dist = "normal", mean = log(.1), sd = .7),
                 mcmc = list(chains = 4, iter = 1500, warmup = 500))
  d <- engine_commensurate_survival(ds, params, est, list(seed = 12, n_draws = 4000, credible_level = .95))$borrowing$conflict_diagnostics
  # a constant tau has no effective sample size of its own; it must not set the minimum over the sampled parameters
  expect_gt(d$min_n_eff, 400)
  expect_lt(d$max_rhat, 1.05)
})

test_that("Stan fixed-tau posterior matches independent numerical integration", {
  skip_if_not_installed("rstan")
  skip_if(Sys.getenv("DYNBORROW_LOCAL_STAN") != "1", "Stan compilation disabled; run where R can compile Stan")
  ds <- surv_dataset(breaks = c(0, 5), ctl = list(r = 5, E = 50), trt = list(r = 0, E = 0), hist = list(list(r = 10, E = 100)))
  est <- surv_estimand(t_star = 5, log_hr = TRUE); est$log_hr_prior <- list(dist = "normal", mean = 0, sd = .5)
  params <- list(tau_fixed = 2, baseline_prior = list(dist = "normal", mean = log(.1), sd = .7),
                 mcmc = list(chains = 4, iter = 2500, warmup = 1000))
  out <- engine_commensurate_survival(ds, params, est, list(seed = 12, n_draws = 6000, credible_level = .95))
  ref <- comm_surv_numerical_reference(2)
  d <- out$borrowing$conflict_diagnostics
  expect_lt(d$max_rhat, 1.05); expect_gt(d$min_n_eff, 400); expect_equal(d$divergent_transitions, 0)
  expect_lt(abs(out$estimates$survival_control$mean - ref$survival), 6 * out$estimates$survival_control$sd / sqrt(d$min_n_eff))
  expect_lt(abs(d$control_log_hazard_mean[1] - ref$log_hazard), 6 * d$control_log_hazard_sd[1] / sqrt(d$min_n_eff))
  expect_equal(out$borrowing$weight$value, 2, tolerance = 1e-12)
  expect_equal(out$estimates$log_hr$mean, 0, tolerance = .06)
})

test_that("treatment and control summaries agree with independent three-dimensional quadrature", {
  skip_if_not_installed("rstan")
  skip_if(Sys.getenv("DYNBORROW_LOCAL_STAN") != "1", "Stan compilation disabled")
  for (id in c(6:8, 10)) {
    path <- file.path(root, "..", "codebase", "methods", "A4_commensurate", "runs", as.character(id))
    input <- jsonlite::fromJSON(file.path(path, "input.json"))
    reference <- jsonlite::fromJSON(file.path(path, "expected.json"))
    expected <- reference$values
    ds <- surv_dataset(breaks = c(0, 5), ctl = list(r = input$dc, E = input$ec),
                       trt = list(r = input$dt, E = input$et), hist = list(list(r = input$dh, E = input$eh)))
    est <- surv_estimand(t_star = 5, log_hr = TRUE); est$log_hr_prior <- list(dist = "normal", mean = 0, sd = .5)
    params <- list(tau_fixed = input$tau, baseline_prior = list(dist = "normal", mean = log(.1), sd = .7),
                   mcmc = list(chains = 4, iter = 2500, warmup = 1000))
    got <- engine_commensurate_survival(ds, params, est, list(seed = 20261123 + id, n_draws = 6000, credible_level = .95))
    d <- got$borrowing$conflict_diagnostics
    expect_lt(d$max_rhat, 1.05); expect_gt(d$min_n_eff, 400); expect_equal(d$divergent_transitions, 0)
    if (identical(Sys.getenv("A4_REPORT_COMPARISON"), "1"))
      cat(sprintf("\nA4 reference diagnostics %s max_rhat=%.6f min_ess=%.1f divergences=%d treedepth=%d\n",
                  input$name, d$max_rhat, d$min_n_eff, d$divergent_transitions, d$max_treedepth_hits))
    values <- c(log_hazard = d$control_log_hazard_mean[1], log_hr = got$estimates$log_hr$mean,
                survival_control = got$estimates$survival_control$mean, survival_treatment = got$estimates$survival_treatment$mean,
                rmst_difference = got$estimates$rmst_difference$mean)
    for (name in names(values)) {
      expect_true(is.finite(d$posterior_mcse[[name]]) && d$posterior_mcse[[name]] > 0)
      expect_lt(abs(values[[name]] - expected[[name]]), 6 * d$posterior_mcse[[name]] + 1e-6,
                label = paste(input$name, name))
      if (id == 10)
        expect_lt(abs(values[[name]] - reference$pooled_values[[name]]), 6 * d$posterior_mcse[[name]] + 1e-4,
                  label = paste("pooled limit", name))
      if (identical(Sys.getenv("A4_REPORT_COMPARISON"), "1"))
        cat(sprintf("\nA4 reference %s %s engine=%.9f expected=%.9f mcse=%.9f\n", input$name, name,
                    values[[name]], expected[[name]], d$posterior_mcse[[name]]))
    }
  }
})

test_that("PWE commensurate posterior agrees with matched psborrow2", {
  skip_if_not_installed("rstan"); skip_if(Sys.getenv("DYNBORROW_LOCAL_STAN") != "1", "local Stan compilation disabled")
  skip_if_not_installed("psborrow2"); skip_if_not_installed("cmdstanr"); skip_if_not_installed("posterior")
  skip_if(as.character(utils::packageVersion("psborrow2")) != "0.0.5.1", "mapping checked only for psborrow2 0.0.5.1")
  skip_if(is.null(tryCatch(cmdstanr::cmdstan_path(), error = function(e) NULL)), "CmdStan unavailable")
  # Version 0.0.5.1 uses Z0=ext and Z1=1-ext, but alpha1 has the
  # historical baseline prior. Invert that package's ext indicator explicitly;
  # verify the resulting design matrix and exposure/event totals below.
  set.seed(731)
  make_arm <- function(n, rate, ext, trt) {
    t <- rexp(n, rate); data.frame(time = pmin(t, 12), cens = as.integer(t > 12), ext = ext, trt = trt)
  }
  h <- make_arm(80, .11, 0, 0); cc <- make_arm(65, .085, 1, 0); tt <- make_arm(65, .07, 1, 1)
  people <- rbind(h, cc, tt); breaks <- c(0, 4, 8, 12)
  aggregate_arm <- function(x) {
    exposure <- vapply(seq_len(3), function(k) sum(pmax(0, pmin(x$time, breaks[k+1]) - breaks[k])), numeric(1))
    event <- vapply(seq_len(3), function(k) sum(x$cens == 0 & x$time > breaks[k] & x$time <= breaks[k+1]), numeric(1))
    list(r = event, E = exposure)
  }
  ds <- surv_dataset(breaks = breaks, ctl = aggregate_arm(cc), trt = aggregate_arm(tt), hist = list(aggregate_arm(h)))
  est <- surv_estimand(t_star = 8, log_hr = TRUE); est$log_hr_prior <- list(dist = "normal", mean = 0, sd = .5)
  params <- list(baseline_prior = list(dist = "normal", mean = log(.1), sd = .7),
                 tau_prior = list(dist = "gamma", shape = 2, rate = 2),
                 mcmc = list(chains = 4, iter = 2500, warmup = 1000, adapt_delta = .99))
  ours <- engine_commensurate_survival(ds, params, est, list(seed = 917, n_draws = 6000, credible_level = .95))
  dm <- psborrow2::create_data_matrix(people, outcome = c("time", "cens"), trt_flag_col = "trt", ext_flag_col = "ext")
  analysis <- psborrow2::create_analysis_obj(data_matrix = dm,
    outcome = psborrow2::outcome_surv_pem("time", "cens", baseline_prior = psborrow2::prior_normal(log(.1), .7), cut_points = c(4, 8)),
    borrowing = psborrow2::borrowing_hierarchical_commensurate("ext", psborrow2::prior_gamma(2, 2)),
    treatment = psborrow2::treatment_details("trt", psborrow2::prior_normal(0, .5)), quiet = TRUE)
  dat <- psborrow2:::prepare_stan_data_inputs(analysis@outcome, analysis@borrowing, analysis)
  expect_equal(as.numeric(crossprod(dat$Z1, dat$time)), aggregate_arm(h)$E, tolerance = 1e-8)
  expect_equal(as.numeric(crossprod(dat$Z0, dat$time * (1 - dat$trt))), aggregate_arm(cc)$E, tolerance = 1e-8)
  expect_equal(as.numeric(crossprod(dat$Z0, dat$time * dat$trt)), aggregate_arm(tt)$E, tolerance = 1e-8)
  expect_equal(as.numeric(crossprod(dat$Z1, 1 - dat$cens)), aggregate_arm(h)$r)
  expect_equal(as.numeric(crossprod(dat$Z0, (1 - dat$cens) * (1 - dat$trt))), aggregate_arm(cc)$r)
  expect_equal(as.numeric(crossprod(dat$Z0, (1 - dat$cens) * dat$trt)), aggregate_arm(tt)$r)
  fit <- psborrow2::mcmc_sample(analysis, chains = 4, iter_warmup = 1000, iter_sampling = 1500,
                                seed = 918, adapt_delta = .99)
  dr <- posterior::as_draws_df(fit$draws(c("alpha0", "beta_trt", "tau")))
  sm <- posterior::summarise_draws(dr, "rhat", "ess_bulk", "mcse_mean")
  expect_lt(max(sm$rhat, na.rm = TRUE), 1.05); expect_gt(min(sm$ess_bulk, na.rm = TRUE), 400)
  expect_equal(sum(fit$diagnostic_summary()$num_divergent), 0)
  expect_lt(ours$borrowing$conflict_diagnostics$max_rhat, 1.05)
  expect_gt(ours$borrowing$conflict_diagnostics$min_n_eff, 400)
  expect_equal(ours$borrowing$conflict_diagnostics$divergent_transitions, 0)
  report <- function(name, a, b, se) {
    if (identical(Sys.getenv("A4_REPORT_COMPARISON"), "1"))
      cat(sprintf("\nA4 comparison %s: engine=%.8f psborrow2=%.8f abs_diff=%.8f tolerance=%.8f\n", name, a, b, abs(a-b), 6*se))
  }
  if (identical(Sys.getenv("A4_REPORT_COMPARISON"), "1"))
    cat(sprintf("\nA4 diagnostics: rstan max_rhat=%.5f min_ess=%.1f divergences=%d; cmdstan max_rhat=%.5f min_ess=%.1f divergences=%d\n",
                ours$borrowing$conflict_diagnostics$max_rhat, ours$borrowing$conflict_diagnostics$min_n_eff,
                ours$borrowing$conflict_diagnostics$divergent_transitions, max(sm$rhat, na.rm = TRUE),
                min(sm$ess_bulk, na.rm = TRUE), sum(fit$diagnostic_summary()$num_divergent)))
  for (k in seq_len(3)) {
    ref <- dr[[paste0("alpha0[", k, "]")]]
    got <- ours$borrowing$conflict_diagnostics$control_log_hazard_mean[k]
    se <- sqrt(ours$borrowing$conflict_diagnostics$posterior_mcse$control_log_hazards[k]^2 +
                 sm$mcse_mean[sm$variable == paste0("alpha0[", k, "]")]^2)
    report(paste0("log_hazard_", k), got, mean(ref), se)
    expect_lt(abs(got - mean(ref)), 6 * se, label = paste("interval", k))
  }
  se_beta <- sqrt(ours$borrowing$conflict_diagnostics$posterior_mcse$log_hr^2 + sm$mcse_mean[sm$variable == "beta_trt"]^2)
  report("log_hr", ours$estimates$log_hr$mean, mean(dr$beta_trt), se_beta)
  expect_lt(abs(ours$estimates$log_hr$mean - mean(dr$beta_trt)), 6 * se_beta)
  se_tau <- sqrt(ours$borrowing$conflict_diagnostics$posterior_mcse$tau^2 + sm$mcse_mean[sm$variable == "tau"]^2)
  report("tau", ours$borrowing$conflict_diagnostics$tau_posterior_mean, mean(dr$tau), se_tau)
  expect_lt(abs(ours$borrowing$conflict_diagnostics$tau_posterior_mean - mean(dr$tau)), 6 * se_tau)
  ar <- posterior::as_draws_array(fit$draws(c("alpha0[1]", "alpha0[2]")))
  surv <- exp(-4 * exp(ar[, , "alpha0[1]"]) - 4 * exp(ar[, , "alpha0[2]"]))
  se_surv <- sqrt(ours$borrowing$conflict_diagnostics$posterior_mcse$survival_control^2 + posterior::mcse_mean(surv)^2)
  report("survival_8", ours$estimates$survival_control$mean, mean(surv), se_surv)
  expect_lt(abs(ours$estimates$survival_control$mean - mean(surv)), 6 * se_surv)
})
