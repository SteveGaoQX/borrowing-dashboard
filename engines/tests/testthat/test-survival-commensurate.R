# COMMENSURATE_SURV: the psborrow2 wrapper (records, direction watch, agreement with the prototype) and the A4 prototype
# kept as its reference (commensurate_survival_reference: fixed-tau numerical reference and input/summary checks).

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
  d <- commensurate_survival_reference(ds, params, est, list(seed = 12, n_draws = 4000, credible_level = .95))$borrowing$conflict_diagnostics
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
  out <- commensurate_survival_reference(ds, params, est, list(seed = 12, n_draws = 6000, credible_level = .95))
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
    got <- commensurate_survival_reference(ds, params, est, list(seed = 20261123 + id, n_draws = 6000, credible_level = .95))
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


# ---- the psborrow2 wrapper ----------------------------------------------------------------------------------------------

# Events and exposure per interval implied by weighted records (time, cens, w) on `breaks`, as psborrow2 splits them.
records_totals <- function(rec, breaks) {
  K <- length(breaks) - 1
  list(r = vapply(seq_len(K), function(k) sum(rec[rec[, "cens"] == 0 & rec[, "time"] > breaks[k] & rec[, "time"] <= breaks[k + 1], "w"]), 0),
       E = vapply(seq_len(K), function(k) sum(rec[, "w"] * pmax(0, pmin(rec[, "time"], breaks[k + 1]) - breaks[k])), 0))
}

test_that("weighted records carry exactly the interval events and exposure, and impossible summaries are refused", {
  br <- c(0, 3, 6, 12)
  set.seed(5); t <- rexp(70, .08); people <- data.frame(time = pmin(t, 12), ev = as.integer(t <= 12))
  r <- vapply(1:3, function(k) sum(people$ev == 1 & people$time > br[k] & people$time <= br[k + 1]), 0)
  E <- vapply(1:3, function(k) sum(pmax(0, pmin(people$time, br[k + 1]) - br[k])), 0)
  for (case in list(list(r = r, E = E), list(r = c(20, 14, 12), E = c(400, 340, 520)), list(r = c(0, 0, 3), E = c(90, 60, 40)),
                    list(r = c(5, 0, 0), E = c(100, 0, 0)))) {
    rec <- commensurate_survival_records(case$r, case$E, br, "test")
    got <- records_totals(rec, br)
    expect_equal(got$r, case$r); expect_equal(got$E, case$E, tolerance = 1e-12)
    expect_true(all(rec[, "w"] > 0) && all(rec[, "time"] > 0) && all(rec[, "time"] <= 12))
  }
  # the second interval cannot hold less exposure than the follow-up that passes through it to the third
  expect_error(commensurate_survival_records(c(2, 0, 1), c(30, 6, 60), br, "H1"), "cannot come from one set of patients")
  # events in an interval whose exposure is all follow-up passing through
  expect_error(commensurate_survival_records(c(0, 2, 0), c(60, 30, 60), br, "H1"), "no exposure of its own")
  # a group with no follow-up at all gives no records, in the same three columns
  none <- commensurate_survival_records(c(0, 0, 0), c(0, 0, 0), br, "H1")
  expect_identical(dim(none), c(0L, 3L)); expect_identical(colnames(none), c("time", "cens", "w"))
})

test_that("the wrapper's parameters and the cases it refuses before fitting", {
  est <- surv_estimand(); ex <- list(seed = 1, n_draws = 4000)
  pr <- commensurate_survival_params(list(), ex)
  expect_equal(pr$tau_prior, list(shape = 0.001, rate = 0.001))
  expect_equal(pr$baseline_prior$mean, 0); expect_equal(pr$baseline_prior$sd, 10)
  expect_equal(pr$mcmc$iter, 2000L); expect_equal(pr$mcmc$adapt_delta, 0.99)
  expect_error(commensurate_survival_params(list(engine = "rstan"), ex), "one engine, psborrow2")
  expect_error(commensurate_survival_params(list(tau_prior = list(dist = "gamma", shape = 0, rate = 1)), ex), "tau_prior")
  expect_error(commensurate_survival_params(list(mcmc = list(chains = 2, iter = 600, warmup = 500)), ex), "1000 retained")
  # tau cannot be fixed in psborrow2; a direct call must not silently estimate it instead
  expect_error(commensurate_survival_params(list(tau_fixed = 2), ex), "no tau_fixed")
  expect_error(commensurate_survival_params(list(tau_fixed = 0), ex), "no tau_fixed")
  # CmdStan's own limits: warmup >= 1 with adaptation, 0.1 <= adapt_delta < 1
  expect_error(commensurate_survival_params(list(mcmc = list(warmup = 0, iter = 1000)), ex), "warmup")
  expect_error(commensurate_survival_params(list(mcmc = list(adapt_delta = 0.05)), ex), "adapt_delta")
  expect_equal(commensurate_survival_params(list(mcmc = list(adapt_delta = 0.1, warmup = 1)), ex)$mcmc$warmup, 1L)
  one <- surv_dataset(breaks = c(0, 5), ctl = list(r = 5, E = 50), trt = list(r = 3, E = 55), hist = list(list(r = 10, E = 100)))
  expect_error(engine_commensurate_survival(one, list(), est, ex), "at least two intervals")
  none <- surv_dataset(); none$historical <- list()
  expect_error(engine_commensurate_survival(none, list(), est, ex), "historical")
  empty_last <- surv_dataset(ctl = list(r = c(8, 6, 0), E = c(150, 130, 0)), trt = list(r = c(6, 4, 0), E = c(160, 150, 0)),
                             hist = list(list(r = c(20, 14, 0), E = c(400, 340, 0))))
  expect_error(engine_commensurate_survival(empty_last, list(), est, ex), "no arm has follow-up in the last interval")
  no_hist <- surv_dataset(hist = list(list(r = c(0, 0, 0), E = c(0, 0, 0))))
  expect_error(engine_commensurate_survival(no_hist, list(), est, ex), "historical has no follow-up in any interval")
})

cmdstan_ready <- function() {
  skip_if_not_installed("psborrow2"); skip_if_not_installed("cmdstanr"); skip_if_not_installed("posterior")
  skip_if(is.null(tryCatch(cmdstanr::cmdstan_version(error_on_NA = FALSE), error = function(e) NULL)), "CmdStan unavailable")
}

test_that("psborrow2 0.0.5.1 still reverses the external flag (the wrapper passes it reversed; fails when upstream changes)", {
  cmdstan_ready()
  # create_analysis_obj compiles psborrow2's program when the cache is cold
  skip_if(Sys.getenv("DYNBORROW_LOCAL_STAN") != "1", "Stan compilation disabled; run where R can compile Stan")
  expect_identical(as.character(utils::packageVersion("psborrow2")), COMMENSURATE_SURV_PSBORROW2)
  # the Stan program: alpha1 gets the baseline prior and alpha0 is centred on alpha1
  stan <- readLines(system.file("stan", "surv", "pem_hcp.stan", package = "psborrow2"))
  expect_true(any(grepl("alpha1\\[i\\] ~ \\{\\{ baseline.prior \\}\\}", stan)))
  expect_true(any(grepl("alpha0\\[i\\] ~ normal\\(alpha1\\[i\\]", stan)))
  # the data: rows with ext = 1 go on alpha0 (Z0), rows with ext = 0 on alpha1 (Z1); exposure from the "time" column
  M <- cbind(time = c(2, 5, 1, 4), cens = c(0, 1, 0, 1), trt = c(0, 0, 0, 1), ext = c(1, 1, 0, 0), w = 1)
  cs <- cmdstan_setup("psborrow2")
  an <- cmdstan_cached(cs, psborrow2::create_analysis_obj(
    data_matrix = M, outcome = psborrow2::outcome_surv_pem("time", "cens", weight_var = "w", cut_points = 3, baseline_prior = psborrow2::prior_normal(0, 10)),
    borrowing = psborrow2::borrowing_hierarchical_commensurate("ext", tau_prior = psborrow2::prior_gamma(0.001, 0.001)),
    treatment = psborrow2::treatment_details("trt", psborrow2::prior_normal(0, 10)), quiet = TRUE))
  dat <- psborrow2:::prepare_stan_data_inputs(an@outcome, an@borrowing, an)
  ext_rows <- dat$Z0[, 1] + dat$Z0[, 2] == 1
  expect_equal(sum(dat$time[ext_rows]), 2 + 5)        # ext = 1 rows: exposures 2 and 3 + 2
  expect_equal(sum(dat$time[!ext_rows]), 1 + 4)
  expect_equal(as.numeric(colSums(dat$Z1)), c(2, 1))   # ext = 0: two rows in (0, 3], one in (3, Inf)
})

test_that("the psborrow2 wrapper agrees with the prototype on the same data, intervals and priors", {
  cmdstan_ready()
  skip_if_not_installed("rstan"); skip_if(Sys.getenv("DYNBORROW_LOCAL_STAN") != "1", "local Stan compilation disabled")
  set.seed(731)
  arm <- function(n, rate) { t <- rexp(n, rate); data.frame(time = pmin(t, 12), ev = as.integer(t <= 12)) }
  br <- c(0, 4, 8, 12)
  agg <- function(x) list(r = vapply(1:3, function(k) sum(x$ev == 1 & x$time > br[k] & x$time <= br[k + 1]), 0),
                          E = vapply(1:3, function(k) sum(pmax(0, pmin(x$time, br[k + 1]) - br[k])), 0))
  cases <- list(
    agree = surv_dataset(breaks = br, ctl = agg(arm(65, .085)), trt = agg(arm(65, .07)), hist = list(agg(arm(80, .11)))),
    # two historical studies (pooled by both) in conflict with the current control
    conflict = surv_dataset(breaks = br, ctl = agg(arm(65, .2)), trt = agg(arm(65, .15)), hist = list(agg(arm(120, .06)), agg(arm(80, .07)))))
  est <- surv_estimand(t_star = 8, log_hr = TRUE)
  priors <- list(baseline_prior = list(dist = "normal", mean = 0, sd = 10), tau_prior = list(dist = "gamma", shape = 0.001, rate = 0.001))
  ex <- list(n_draws = 12000, credible_level = .95)
  for (nm in names(cases)) {
    ds <- cases[[nm]]
    ours <- engine_commensurate_survival(ds, priors, est, c(ex, seed = 917))
    ref <- commensurate_survival_reference(ds, c(priors, list(mcmc = list(chains = 4, warmup = 1000, iter = 4000, adapt_delta = .99))), est, c(ex, seed = 918))
    a <- ours$borrowing$conflict_diagnostics; b <- ref$borrowing$conflict_diagnostics
    expect_lt(a$max_rhat, 1.05); expect_gt(a$min_ess_bulk, 400); expect_lt(b$max_rhat, 1.05)
    rows <- c(list(log_hr = c(ours$estimates$log_hr$mean, ref$estimates$log_hr$mean, a$posterior_mcse$log_hr, b$posterior_mcse$log_hr)),
              lapply(setNames(1:3, paste0("log_hazard_", 1:3)), function(k)
                c(a$control_log_hazard_mean[k], b$control_log_hazard_mean[k], a$posterior_mcse$control_log_hazards[k], b$posterior_mcse$control_log_hazards[k])))
    for (q in names(rows)) {
      v <- rows[[q]]; se <- sqrt(v[3]^2 + v[4]^2)
      if (identical(Sys.getenv("A4_REPORT_COMPARISON"), "1"))
        cat(sprintf("\nCOMMENSURATE_SURV vs prototype %s %s: psborrow2=%.5f prototype=%.5f diff=%.5f combined_mcse=%.5f divergences=%d/%d\n",
                    nm, q, v[1], v[2], v[1] - v[2], se, a$divergent_transitions, b$divergent_transitions))
      expect_lt(abs(v[1] - v[2]), 4 * se, label = paste(nm, q))
    }
  }
})
