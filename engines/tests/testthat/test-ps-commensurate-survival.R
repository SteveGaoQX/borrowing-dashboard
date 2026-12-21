# PS commensurate prior on a survival endpoint (37_engine_ps_commensurate_survival.R). The four checks of the binary
# version: (1) the engine's draws are those of a direct psborrow2 fit with the same rows, weights and seed (each of the
# three models; also the same model as COMMENSURATE_SURV when every external weight is 1); (2) step 1 is the binary
# version's on the survival records; (3) every external weight 0 is the current-only analysis; (4) inputs the method
# cannot use are refused with the reason. psborrow2 tests need psborrow2, cmdstanr and CmdStan, only where Stan programs
# may be compiled (DYNBORROW_LOCAL_STAN=1).

pcs_ex <- function(seed = 5) list(seed = seed, n_draws = 2000, credible_level = 0.95)
pcs_mc <- list(chains = 2, iter = 2000, warmup = 1000)
pcs_est <- list(quantities = list("log_hr"), t_star = 12)
pcs_skip <- function() {
  skip_if_not_installed("psborrow2"); skip_if_not_installed("cmdstanr")
  skip_if(Sys.getenv("DYNBORROW_LOCAL_STAN") != "1", "Stan models are not compiled on this machine (set DYNBORROW_LOCAL_STAN=1 where R can build them)")
  skip_if(is.null(tryCatch(cmdstanr::cmdstan_version(error_on_NA = FALSE), error = function(e) NULL)), "CmdStan not available")
}
pcs_data <- function() example_json("synthetic_pskm_v1")   # 120 treated + 80 controls, 300 external controls, 3 covariates, breaks to 30

# Independent of the engine's code: the records straight from the CSV, censored at the last break, one row per patient,
# the flag as psborrow2 needs it (pem with the commensurate prior: reversed; borrowing_none drops the rows flagged
# external, so there the external rows keep ext = 1), psborrow2 called directly; survival at t* from the draws by hand.
pcs_direct <- function(ds, w, model, borrowing, seed, t_star = 12) {
  none <- is(borrowing, "BorrowingNone")
  df <- utils::read.csv(file.path(attr(ds, "base_dir"), ds$participant_level$path))
  b <- unlist(ds$endpoint$time_breaks); last <- max(b); K <- length(b) - 1
  cur <- df$source == "current"
  M <- data.frame(time = pmin(df$time, last), cens = 1 - df$event * (df$time <= last), trt = as.numeric(df$arm == "treatment"),
                  ext = if (model == "pem" && !none) as.numeric(cur) else as.numeric(!cur), w = w)
  base <- psborrow2::prior_normal(0, 10)
  outcome <- switch(model,
    pem = psborrow2::outcome_surv_pem("time", "cens", weight_var = "w", cut_points = b[2:K], baseline_prior = base),
    exponential = psborrow2::outcome_surv_exponential("time", "cens", weight_var = "w", baseline_prior = base),
    weibull_ph = psborrow2::outcome_surv_weibull_ph("time", "cens", weight_var = "w", baseline_prior = base, shape_prior = psborrow2::prior_exponential(1e-4)))
  an <- cmdstan_cached(cmdstan_setup("psborrow2"), psborrow2::create_analysis_obj(
    data_matrix = psborrow2::create_data_matrix(M, outcome = c("time", "cens"), trt_flag_col = "trt", ext_flag_col = "ext", weight_var = "w"),
    outcome = outcome, borrowing = borrowing, treatment = psborrow2::treatment_details("trt", psborrow2::prior_normal(0, 10)), quiet = TRUE))
  od <- tempfile("pcs-direct-"); dir.create(od); on.exit(unlink(od, recursive = TRUE))
  utils::capture.output(fit <- psborrow2::mcmc_sample(an, iter_warmup = 1000, iter_sampling = 1000, chains = 2, seed = seed, verbose = FALSE,
                                                      adapt_delta = 0.99, max_treedepth = 12, output_dir = od))
  dr <- as.data.frame(posterior::as_draws_df(fit$draws()))
  a <- if (none) { if (model == "pem") sprintf("alpha[%d]", 1:K) else "alpha" } else { if (model == "pem") sprintf("alpha0[%d]", 1:K) else "alpha[1]" }
  H <- switch(model,
    pem = { ov <- pmax(0, pmin(t_star, b[-1]) - b[-length(b)]); as.numeric(exp(as.matrix(dr[, a])) %*% ov) },
    exponential = exp(dr[[a]]) * t_star,
    weibull_ph = exp(dr[[a]]) * t_star^dr$shape_weibull)
  list(survival_control = exp(-H), log_hr = dr$beta_trt)
}

test_that("check 1: each model equals a direct psborrow2 fit with the same rows, weights and seed", {
  pcs_skip()
  ds <- pcs_data(); af <- pskm_frame(ds); fr <- af$frame
  ps <- ps_commensurate_ps(fr, af$covariates)
  for (case in list(c("pem", "weighting"), c("exponential", "weighting"), c("weibull_ph", "weighting"), c("pem", "matching"))) {
    model <- case[1]; route <- case[2]
    r <- engine_ps_commensurate(ds, list(model = model, route = route, mcmc = pcs_mc), pcs_est, pcs_ex())
    w <- if (route == "weighting") ps_commensurate_weights(ps, fr$grp, "n_external") else ps_commensurate_match(fr, af$covariates, 5)
    d <- pcs_direct(ds, w, model, psborrow2::borrowing_hierarchical_commensurate("ext", tau_prior = psborrow2::prior_gamma(0.01, 0.01)), 5)
    for (q in c("survival_control", "log_hr")) {
      expect_equal(r$estimates[[q]]$mean, mean(d[[q]]), tolerance = 1e-10, label = paste(model, route, q, "mean"))
      expect_equal(r$estimates[[q]]$sd, sd(d[[q]]), tolerance = 1e-10, label = paste(model, route, q, "sd"))
    }
    cd <- r$borrowing$conflict_diagnostics
    expect_equal(cd$model, model); expect_lt(cd$max_rhat, 1.05)
    expect_equal(cd$n_external_pooled, if (route == "weighting") 300L else 40L); expect_equal(cd$n_external_cohort, 300L)
    expect_equal(r$n_draws, 2000L)
    expect_equal(r$survival$time_breaks, unlist(ds$endpoint$time_breaks))
    expect_match(r$borrowing$prior_description, "tau ~ Gamma\\(0.01, 0.01\\)")
    expect_equal(r$borrowing$ps_diagnostics$route, route)
    expect_null(r$survival$note)   # not a field of the result schema
    expect_equal(r$survival$log_hr$definition, PS_COMMENSURATE_SURV_LOG_HR[[model]])
  }
})

test_that("Weibull: the closed-form RMST equals numerical integration, also for decreasing hazards and a small lambda", {
  num <- function(lam, k, t) {   # piecewise on log-spaced pieces, so a long flat tail does not defeat integrate()
    p <- sort(unique(c(0, pmin(t, 10^(-3:3)), t)))
    sum(vapply(seq_len(length(p) - 1), function(j) stats::integrate(function(u) exp(-lam * u^k), p[j], p[j + 1], rel.tol = 1e-12, abs.tol = 0)$value, 0))
  }
  for (k in c(0.3, 0.6, 1, 2, 4)) for (lam in c(1e-6, 0.05, 1, 20)) for (t in c(1, 12, 1000)) {
    ref <- num(lam, k, t)
    expect_equal(ps_commensurate_weibull_rmst(log(lam), k, t), ref, tolerance = 1e-8, label = sprintf("k %g, lambda %g, t %g", k, lam, t))
  }
})

test_that("Weibull: RMST is right when the cumulative hazard at t underflows or is negligible, on both sides of the switch, and when it overflows", {
  num <- function(lam, k, t) stats::integrate(function(u) exp(-lam * u^k), 0, t, rel.tol = 1e-13, abs.tol = 0)$value
  # lambda = 1, k = 1100, t = 0.5: lambda t^k underflows to 0 on the ordinary scale; RMST = 0.5 - 0.5^1101 / 1101
  expect_equal(ps_commensurate_weibull_rmst(0, 1100, 0.5), 0.5, tolerance = 1e-14)
  expect_equal(ps_commensurate_weibull_rmst(log(1e-300), 50, 1e-3), 1e-3, tolerance = 1e-14)
  expect_equal(ps_commensurate_weibull_rmst(-Inf, 2, 3), 3)                       # lambda = 0
  expect_equal(ps_commensurate_weibull_rmst(0.3, 2, 0), 0)                        # t = 0
  # cumulative hazard just below and just above the 1e-8 switch, small and large shapes
  for (k in c(0.3, 1, 4, 200)) for (x in c(1e-12, 0.99e-8, 1.01e-8, 1e-6)) {
    t <- 2; lam <- x / t^k
    expect_equal(ps_commensurate_weibull_rmst(log(lam), k, t), num(lam, k, t), tolerance = 1e-12, label = sprintf("k %g, x %g", k, x))
  }
  # lambda t^k overflows: RMST is its limit Gamma(1 + 1/k) lambda^(-1/k)
  expect_equal(ps_commensurate_weibull_rmst(log(1e300), 4, 1e3), gamma(1.25) * 1e-75, tolerance = 1e-12)
  # vectorised over draws, mixing both branches
  ll <- c(0, log(0.05), log(1e-300)); k <- c(1100, 1, 50); t <- c(0.5, 12, 1e-3)
  expect_equal(ps_commensurate_weibull_rmst(ll, k, t), mapply(ps_commensurate_weibull_rmst, ll, k, t))
})

test_that("Weibull: RMST and survival at t* in the result are exact for each shape, with t* far below the last break", {
  num <- function(lam, k, t) stats::integrate(function(u) exp(-lam * u^k), 0, t, rel.tol = 1e-12, abs.tol = 0)$value
  ds <- pcs_data(); ds$endpoint$time_breaks <- list(0, 1000)
  est <- list(quantities = list("rmst_control", "rmst_treatment", "survival_control", "log_hr"), t_star = 1)
  set.seed(3); nd <- 1000
  for (k0 in c(0.6, 1, 2)) {                     # one shape at a time: errors of opposite sign cannot cancel
    a <- stats::rnorm(nd, 0, 0.2); k <- k0 + stats::rnorm(nd, 0, 1e-3); beta <- stats::rnorm(nd, -0.2, 0.1)
    f <- list(model = "weibull_ph", breaks = c(0, 1000), current_log_hazard = matrix(a), external_log_hazard = matrix(a),
              beta = beta, tau = stats::rgamma(nd, 1), shape = k, chains = 2L,
              diag = list(max_rhat = 1, divergent_transitions = 0L, max_treedepth_hits = 0L, draws_retained = nd),
              pr = commensurate_survival_params(list(tau_prior = PS_COMMENSURATE_SURV_DEFAULTS$tau_prior), list()),
              beta_prior = log_hr_prior(est), note = NULL)
    r <- ps_commensurate_survival_summary(f, ds, est, pcs_ex(), list())
    lam <- exp(a)
    expect_equal(r$estimates$rmst_control$mean, mean(mapply(num, lam, k, 1)), tolerance = 1e-8, label = paste("rmst_control, shape", k0))
    expect_equal(r$estimates$rmst_treatment$mean, mean(mapply(num, lam * exp(beta), k, 1)), tolerance = 1e-8, label = paste("rmst_treatment, shape", k0))
    expect_equal(r$estimates$survival_control$mean, mean(exp(-lam)), tolerance = 1e-10)
    expect_lte(length(r$survival$curves$time), 45)   # the curves stay on their own small grid
    expect_match(r$borrowing$conflict_diagnostics$summary_grid, "closed form")
  }
  expect_equal(r$survival$time_breaks, c(0, 1000))
})

test_that("piecewise exponential: a patient censored at time 0 is left out of the fit (no exposure, no event), not refused", {
  pcs_skip()
  ds <- pcs_data(); fr <- survival_records_frame(ds, who = "PS commensurate prior")$frame
  pr <- commensurate_survival_params(list(tau_prior = PS_COMMENSURATE_SURV_DEFAULTS$tau_prior, mcmc = pcs_mc), pcs_ex())
  b <- unlist(ds$endpoint$time_breaks); w <- rep(1, nrow(fr))
  k <- which(fr$grp == 1L & fr$arm == "control")[1]
  z <- fr; z$time[k] <- 0; z$event[k] <- 0
  f0 <- ps_commensurate_survival_fit(z, w, b, "pem", pr, log_hr_prior(pcs_est), pcs_ex())
  f1 <- ps_commensurate_survival_fit(fr[-k, ], w[-k], b, "pem", pr, log_hr_prior(pcs_est), pcs_ex())
  expect_equal(f0$beta, f1$beta, tolerance = 1e-12)
  z$event[k] <- 1
  expect_error(ps_commensurate_survival_fit(z, w, b, "pem", pr, log_hr_prior(pcs_est), pcs_ex()), "event at time 0")
})

test_that("a tau or baseline prior given without dist is read as Gamma / normal", {
  pcs_skip()
  ds <- pcs_data()
  r0 <- engine_ps_commensurate(ds, list(model = "exponential", mcmc = pcs_mc), pcs_est, pcs_ex())
  r1 <- engine_ps_commensurate(ds, list(model = "exponential", mcmc = pcs_mc, tau_prior = list(shape = 0.01, rate = 0.01),
                                        baseline_prior = list(mean = 0, sd = 10)), pcs_est, pcs_ex())
  expect_equal(r1$estimates$log_hr$mean, r0$estimates$log_hr$mean, tolerance = 1e-12)
})

test_that("check 1: with every external weight 1 the piecewise exponential model is COMMENSURATE_SURV's model", {
  pcs_skip()
  ds <- pcs_data(); af <- pskm_frame(ds); fr <- af$frame
  mc <- list(chains = 4, iter = 3000, warmup = 1000)
  pr <- commensurate_survival_params(list(tau_prior = PS_COMMENSURATE_SURV_DEFAULTS$tau_prior, mcmc = mc), list())
  f <- ps_commensurate_survival_fit(fr, rep(1, nrow(fr)), unlist(ds$endpoint$time_breaks), "pem", pr, log_hr_prior(pcs_est), pcs_ex(7))
  a <- ps_commensurate_survival_summary(f, ds, pcs_est, pcs_ex(7), list())
  c0 <- engine_commensurate_survival(ds, list(tau_prior = list(dist = "gamma", shape = 0.01, rate = 0.01), baseline_prior = list(dist = "normal", mean = 0, sd = 10), mcmc = mc),
                                     pcs_est, pcs_ex(8))
  for (q in c("survival_control", "rmst_difference", "log_hr")) {
    s <- c0$estimates[[q]]$sd
    expect_lt(abs(a$estimates[[q]]$mean - c0$estimates[[q]]$mean), 0.15 * s, label = paste(q, "mean"))
    expect_lt(abs(a$estimates[[q]]$sd / s - 1), 0.1, label = paste(q, "sd"))
  }
})

test_that("check 2: step 1 on the survival records is the binary version's (glm PS, weights, matching)", {
  ds <- pcs_data(); af <- survival_records_frame(ds, who = "PS commensurate prior"); fr <- af$frame
  cur <- as.integer(fr$grp == 1L)
  e <- fitted(glm(stats::reformulate(af$covariates, "cur"), data = data.frame(cur = cur, fr[af$covariates]), family = binomial()))
  ps <- ps_commensurate_ps(fr, af$covariates)
  expect_equal(ps, unname(e), tolerance = 1e-8)
  r <- e[cur == 0] / (1 - e[cur == 0])
  w <- ps_commensurate_weights(ps, fr$grp, "n_external")
  expect_equal(w[cur == 0], unname(r * 300 / sum(r)), tolerance = 1e-8)
  wm <- ps_commensurate_match(fr, af$covariates, 5)
  expect_equal(sum(wm[cur == 0]), 120 - 80); expect_equal(wm[cur == 1], rep(1, 200))
  # the weighted interval totals handed to psborrow2's piecewise exponential model (checked again on every fit)
  b <- unlist(ds$endpoint$time_breaks)
  tot <- ps_commensurate_survival_totals(fr$time, fr$event, rep(1, nrow(fr)), b, fr$grp == 0L)
  h <- ds$historical[[1]]
  expect_equal(tot$r, unlist(h$interval_events)); expect_equal(tot$E, unlist(h$interval_exposure), tolerance = 1e-6)
})

test_that("check 3: every external weight 0 is the current-only analysis (psborrow2 borrowing_none, same model)", {
  pcs_skip()
  ds <- pcs_data(); fr <- pskm_frame(ds)$frame
  w0 <- as.numeric(fr$grp == 1L)
  mc <- list(chains = 4, iter = 3000, warmup = 1000)
  for (model in c("exponential", "pem")) {
    pr <- commensurate_survival_params(list(tau_prior = PS_COMMENSURATE_SURV_DEFAULTS$tau_prior, mcmc = mc), list())
    f <- ps_commensurate_survival_fit(fr, w0, unlist(ds$endpoint$time_breaks), model, pr, log_hr_prior(pcs_est), pcs_ex(9))
    s <- ps_commensurate_survival_summary(f, ds, pcs_est, pcs_ex(9), list())
    expect_true(any(grepl("every external weight is 0", s$warnings)))
    none <- pcs_direct(ds, w0, model, psborrow2::borrowing_none("ext"), 4)
    for (q in c("survival_control", "log_hr")) {
      expect_lt(abs(s$estimates[[q]]$mean - mean(none[[q]])), 0.15 * sd(none[[q]]), label = paste(model, q, "mean"))
      expect_lt(abs(s$estimates[[q]]$sd / sd(none[[q]]) - 1), 0.12, label = paste(model, q, "sd"))
    }
  }
})

test_that("check 4: inputs the method cannot use are refused with the reason", {
  run <- function(ds, params = list()) tryCatch(engine_ps_commensurate(ds, params, pcs_est, pcs_ex()), error = conditionMessage)
  ds <- pcs_data()
  expect_match(run(ds, list(model = "cox")), "model must be one of pem, exponential, weibull_ph")
  expect_match(run(ds, list(tau_fixed = 1)), "no tau_fixed")
  expect_match(run(ds, list(route = "trimming")), "route must be")
  expect_match(run(ds, list(tau_prior = list(dist = "gamma", shape = 0, rate = 1))), "tau_prior must be Gamma")
  nc <- ds; nc$participant_level$columns$covariates <- list()
  expect_match(run(nc), "PS commensurate prior needs at least one covariate")
  ag <- ds; ag$historical[[1]]$format <- NULL
  expect_match(run(ag), "PS commensurate prior needs every external study as participant-level records")
  # separation of current and external patients (the binary check, on the survival records)
  sep <- pskm_frame(ds)$frame; sep$cov_1 <- ifelse(sep$grp == 1L, 1, 0)
  expect_error(ps_commensurate_ps(sep, "cov_1"), "the covariates separate current and external patients|did not converge")
  # piecewise exponential needs a cut point; Weibull cannot take an event at time 0
  pr <- commensurate_survival_params(list(tau_prior = PS_COMMENSURATE_SURV_DEFAULTS$tau_prior), list())
  fr <- pskm_frame(ds)$frame
  expect_error(ps_commensurate_survival_fit(fr, rep(1, nrow(fr)), c(0, 30), "pem", pr, log_hr_prior(pcs_est), pcs_ex()), "needs at least two intervals")
  z <- fr; z$time[1] <- 0; z$event[1] <- 1
  expect_error(ps_commensurate_survival_fit(z, rep(1, nrow(z)), unlist(ds$endpoint$time_breaks), "weibull_ph", pr, log_hr_prior(pcs_est), pcs_ex()),
               "event at time 0")
  # a continuous endpoint has no PS commensurate route
  cont <- example_json("synthetic_pscl_imbalanced_v1"); cont$endpoint$type <- "continuous"
  expect_match(tryCatch(engine_ps_commensurate(cont, list(), list(), pcs_ex()), error = conditionMessage), "binary and survival outcomes only")
})

test_that("the dispatcher runs PS_COMMENSURATE on a survival dataset", {
  pcs_skip()
  env <- list(config = list(config_id = "pcs", method_id = "PS_COMMENSURATE", role = "primary", label = "PS commensurate",
                            params = list(model = "exponential", mcmc = pcs_mc)),
              estimand = pcs_est, execution = pcs_ex(), decision_rules = list(),
              data_hash = "sha256:test", config_hash = "sha256:test", method_version = "1.1")
  r <- run_configuration(env, pcs_data())
  expect_equal(r$status, "ok")
  expect_equal(r$provenance$n_draws, 2000L)
  expect_false(is.null(r$borrowing$ps_diagnostics$smd))
})
