# PS commensurate prior on a survival endpoint (PS_COMMENSURATE, survival). Wang et al. (2022) have the binary model
# only; the survival version wraps psborrow2's survival commensurate models with per-patient PS weights, as psborrow2's
# own "propensity scores" vignette does (IPTW + commensurate + survival outcome, weight_var).
#   step 1, as binary (36_engine_ps_commensurate.R): PS of current-trial membership (logistic, main effects, all current
#           patients against the external controls), then weighting (default; e/(1 - e), total = n external or Kish ESS)
#           or matching (optimal 1:1, N_E - N_CD kept). Covariates enter the PS only.
#   step 2: psborrow2 hierarchical commensurate prior, current control log hazard ~ N(external log hazard, 1 / tau),
#           tau ~ Gamma(0.01, 0.01) by default (psborrow2's PS-weighted survival example); one log HR beta for treatment
#           (proportional hazards), every patient's log-likelihood multiplied by its weight. Three outcome models:
#     pem (default)  piecewise exponential on the dataset's time breaks: one (current, external) pair of log hazards per
#                    interval, one tau for every interval. psborrow2 centres the external hazards on the current ones on
#                    this route; the flag is passed reversed, as in COMMENSURATE_SURV (31_engine_commensurate_survival.R),
#                    so the current hazards are centred on the external ones, as in the other two models;
#     exponential    one constant hazard per source;
#     weibull_ph     Weibull PH, h(t) = k lambda t^(k - 1), one shape k for everyone, k ~ Exponential(rate 1e-4) (psborrow2's
#                    vignette prior).
# Follow-up beyond the last time break is censored there in every model (the comparison is at t* <= the last break).
# RMST and survival at t* and the log HR come from the one fit, as for the other survival methods.

PS_COMMENSURATE_SURV_DEFAULTS <- list(tau_prior = list(dist = "gamma", shape = 0.01, rate = 0.01),
                                      baseline_prior = list(dist = "normal", mean = 0, sd = 10),
                                      shape_prior_rate = 1e-4)
PS_COMMENSURATE_SURV_MODELS <- c("pem", "exponential", "weibull_ph")

engine_ps_commensurate_survival <- function(dataset, params, estimand, execution, rules = list()) {
  need_package("psborrow2")
  route <- params$route %||% "weighting"
  if (!route %in% c("weighting", "matching")) stop("route must be 'weighting' or 'matching'", call. = FALSE)
  scale <- params$weight_scale %||% "n_external"
  if (!scale %in% c("n_external", "kish")) stop("weight_scale must be 'n_external' or 'kish'", call. = FALSE)
  model <- params$model %||% "pem"
  if (!model %in% PS_COMMENSURATE_SURV_MODELS)
    stop(sprintf("model must be one of %s", paste(PS_COMMENSURATE_SURV_MODELS, collapse = ", ")), call. = FALSE)
  if (!is.null(params$tau_fixed)) stop("PS commensurate prior has no tau_fixed: psborrow2 estimates tau from its Gamma prior (tau_prior)", call. = FALSE)
  # the register's schema lets a given prior leave out dist (each has one family): fill it in before the shared checks
  with_dist <- function(p, d) if (is.list(p) && is.null(p$dist)) c(list(dist = d), p) else p
  pr <- commensurate_survival_params(list(tau_prior = with_dist(params$tau_prior %||% PS_COMMENSURATE_SURV_DEFAULTS$tau_prior, "gamma"),
                                          baseline_prior = with_dist(params$baseline_prior %||% PS_COMMENSURATE_SURV_DEFAULTS$baseline_prior, "normal"),
                                          mcmc = params$mcmc), execution)
  af <- survival_records_frame(dataset, who = "PS commensurate prior")
  fr <- af$frame
  ps <- ps_commensurate_ps(fr, af$covariates)
  set.seed(execution$seed)
  w <- if (route == "weighting") ps_commensurate_weights(ps, fr$grp, scale) else ps_commensurate_match(fr, af$covariates, execution$seed)
  f <- ps_commensurate_survival_fit(fr, w, surv_breaks(dataset), model, pr, log_hr_prior(estimand), execution)
  out <- ps_commensurate_survival_summary(f, dataset, estimand, execution, rules)
  ext_w <- w[fr$grp == 0L]
  out$borrowing$ps_diagnostics <- ps_commensurate_diagnostics(fr, af$covariates, af$labels, ps, w, route, scale)
  out$borrowing$conflict_diagnostics$n_external_pooled <- sum(fr$grp == 0L & w > 0)
  out$borrowing$conflict_diagnostics$n_external_cohort <- sum(fr$grp == 0L)
  out$borrowing$prior_description <- sprintf(
    "step 1: propensity score of current-trial membership (logistic regression on %s), %s; step 2: %s",
    paste(af$labels, collapse = ", "),
    if (route == "weighting") sprintf("weights e/(1 - e) on the external controls, adding up to %s (%.4g)",
                                      if (scale == "kish") "their Kish effective sample size" else "the number of external controls", sum(ext_w))
    else sprintf("optimal 1:1 matching of all current patients to external controls, %d matched external controls kept", sum(ext_w > 0)),
    out$borrowing$prior_description)
  out$warnings <- c(out$warnings, out$borrowing$ps_diagnostics$flags)
  out$engine <- engine_meta("psborrow2", "psborrow2",
                            sprintf("glm PS -> %s -> create_analysis_obj(%s, borrowing_hierarchical_commensurate, weight_var) + mcmc_sample",
                                    route, c(pem = "outcome_surv_pem", exponential = "outcome_surv_exponential", weibull_ph = "outcome_surv_weibull_ph")[[model]]))
  out
}

# Weighted events and exposure per interval (b_{k-1}, b_k] of the rows in `m`, after censoring at the last break.
ps_commensurate_survival_totals <- function(time, event, w, b, m) {
  K <- length(b) - 1L
  ov <- t(vapply(time[m], interval_overlap, numeric(K), b = b))
  if (K == 1L) ov <- t(ov)
  k <- pmax(findInterval(time[m], b, left.open = TRUE, rightmost.closed = TRUE), 1L)   # an event at time 0 is in the first interval
  list(r = vapply(seq_len(K), function(j) sum((w[m] * event[m])[k == j]), 0), E = as.numeric(crossprod(ov, w[m])))
}

# The psborrow2 fit from the analysis frame (grp, arm, time, event), the weights (current 1; external from step 1, 0 =
# not used) and the time breaks. Returns the draws needed for the summaries and the diagnostics.
ps_commensurate_survival_fit <- function(fr, w, b, model, pr, beta, execution) {
  K <- length(b) - 1L; last <- b[K + 1L]
  time <- pmin(fr$time, last); event <- fr$event * (fr$time <= last)            # censored at the last break
  cur <- fr$grp == 1L; trt <- as.integer(fr$arm == "treatment")
  if (!any(cur & trt == 0L)) stop("PS commensurate prior needs current controls", call. = FALSE)
  if (!any(!cur & w > 0)) warning_note <- "every external weight is 0: nothing is borrowed" else warning_note <- NULL
  if (identical(model, "pem")) {
    if (K < 2) stop("the piecewise exponential model needs at least two intervals: psborrow2 needs one cut point between 0 and the last time break; choose model 'exponential' or add a time break", call. = FALSE)
    if (!any(w > 0 & time > b[K]))
      stop(sprintf("no patient has follow-up in the last interval (%g, %g]: psborrow2 drops a cut point at or beyond the longest follow-up; leave the empty interval out of time_breaks", b[K], last), call. = FALSE)
  }
  if (identical(model, "pem") && any(w > 0 & event == 1 & time <= 0))
    stop("the piecewise exponential model in psborrow2 cannot take an event at time 0 (its interval split needs every time above 0); choose model 'exponential'", call. = FALSE)
  if (identical(model, "weibull_ph") && any(w > 0 & event == 1 & time <= 0))
    stop("the Weibull model cannot use an event at time 0 (its density is 0 or infinite there); choose model 'pem' or 'exponential'", call. = FALSE)
  cs <- cmdstan_setup("psborrow2")
  ver <- as.character(utils::packageVersion("psborrow2"))
  if (!identical(ver, COMMENSURATE_SURV_PSBORROW2))
    stop(sprintf("PS commensurate survival is checked with psborrow2 %s only (the piecewise exponential route passes the external flag reversed to work around its defect); found %s",
                 COMMENSURATE_SURV_PSBORROW2, ver), call. = FALSE)
  # psborrow2 reads the flag from a column named "ext" and a split row's exposure from a column named "time" (see
  # 31_engine_commensurate_survival.R); pem: external rows ext = 0 (they get alpha1, the baseline prior), current ext = 1
  ext <- if (identical(model, "pem")) as.numeric(cur) else as.numeric(!cur)
  M <- data.frame(time = time, cens = 1 - event, trt = trt, ext = ext, w = w)
  # pem: psborrow2 splits the rows at the cut points, which needs every time above 0; a patient censored at time 0 adds
  # nothing to the likelihood (no exposure, no event), so the row is left out of the fit (the patient stays in step 1)
  if (identical(model, "pem")) M <- M[time > 0, , drop = FALSE]
  dm <- psborrow2::create_data_matrix(M, outcome = c("time", "cens"), trt_flag_col = "trt", ext_flag_col = "ext", weight_var = "w")
  base <- psborrow2::prior_normal(pr$baseline_prior$mean, pr$baseline_prior$sd)
  outcome <- switch(model,
    pem = psborrow2::outcome_surv_pem("time", "cens", weight_var = "w", cut_points = b[2:K], baseline_prior = base),
    exponential = psborrow2::outcome_surv_exponential("time", "cens", weight_var = "w", baseline_prior = base),
    weibull_ph = psborrow2::outcome_surv_weibull_ph("time", "cens", weight_var = "w", baseline_prior = base,
                                                    shape_prior = psborrow2::prior_exponential(PS_COMMENSURATE_SURV_DEFAULTS$shape_prior_rate)))
  an <- cmdstan_cached(cs, psborrow2::create_analysis_obj(
    data_matrix = dm, outcome = outcome,
    borrowing = psborrow2::borrowing_hierarchical_commensurate("ext", tau_prior = psborrow2::prior_gamma(pr$tau_prior$shape, pr$tau_prior$rate)),
    treatment = psborrow2::treatment_details("trt", psborrow2::prior_normal(beta$mean, beta$sd)), quiet = TRUE))
  if (identical(model, "pem"))   # the weighted totals psborrow2 built: external on alpha1, current on alpha0
    commensurate_survival_check_mapping(an, list(historical = ps_commensurate_survival_totals(time, event, w, b, !cur),
                                                 control = ps_commensurate_survival_totals(time, event, w, b, cur & trt == 0L),
                                                 treatment = ps_commensurate_survival_totals(time, event, w, b, cur & trt == 1L)))
  mc <- pr$mcmc
  out_dir <- tempfile("cmdstan-"); dir.create(out_dir)   # own folder per fit (see engine_commensurate_survival)
  on.exit(unlink(out_dir, recursive = TRUE), add = TRUE)
  sampler_log <- utils::capture.output(fit <- tryCatch(
    psborrow2::mcmc_sample(an, iter_warmup = mc$warmup, iter_sampling = mc$iter - mc$warmup, chains = mc$chains, verbose = FALSE,
                           seed = execution$seed, adapt_delta = mc$adapt_delta, max_treedepth = mc$max_treedepth, output_dir = out_dir),
    error = function(e) e))
  if (inherits(fit, "error"))
    stop(paste(c(sprintf("psborrow2 sampling failed: %s", conditionMessage(fit)), utils::tail(sampler_log[nzchar(sampler_log)], 5)), collapse = "\n"), call. = FALSE)
  on.exit(cmdstan_remove_files(fit), add = TRUE)
  cmdstan_check_chains(fit, sampler_log, "psborrow2 sampling")
  # current and external log hazards: pem alpha0 / alpha1 per interval; exponential and Weibull alpha[1] / alpha[2]
  cur_v <- if (identical(model, "pem")) sprintf("alpha0[%d]", seq_len(K)) else "alpha[1]"
  ext_v <- if (identical(model, "pem")) sprintf("alpha1[%d]", seq_len(K)) else "alpha[2]"
  vars <- c(cur_v, ext_v, "beta_trt", "tau", if (identical(model, "weibull_ph")) "shape_weibull")
  dr <- cmdstan_draws_by_chain(fit, vars)
  diag <- c(cmdstan_fit_diagnostics(fit, vars), list(cmdstan_version = cs$version, psborrow2_version = ver))
  list(model = model, breaks = b, current_log_hazard = do.call(cbind, dr[cur_v]), external_log_hazard = do.call(cbind, dr[ext_v]),
       beta = dr[["beta_trt"]], tau = dr[["tau"]], shape = dr[["shape_weibull"]], chains = attr(dr, "chains"), diag = diag,
       pr = pr, beta_prior = beta, note = warning_note)
}

# Summaries from the draws. pem and exponential hazards are constant within the dataset's intervals and go to
# assemble_survival() as they are. The Weibull hazard is not: survival is exact at any time (exp(-lambda t^k)), so its
# hazards go in on the grid of the survival curves (the 40 curve steps, the breaks and t*), each step's hazard set so
# that the cumulative hazard is exact at every grid point; survival at t* and on the curves is then exact, and RMST at
# t* comes from its closed form (ps_commensurate_weibull_rmst), not from the grid.
ps_commensurate_weibull_grid <- function(b, ts) sort(unique(c(seq(0, b[length(b)], length.out = 41), b, ts)))

# Weibull RMST(t) = int_0^t exp(-lambda u^k) du = lambda^(-a) * Gamma(a + 1) * P(a, x), with a = 1/k, x = lambda t^k (the
# cumulative hazard at t) and P the regularised lower incomplete gamma. Takes log(lambda) and works on the log scale.
# When x is negligible (below 1e-8, including x = 0 after underflow, e.g. a very large shape with t below 1) the same
# quantity is t * exp(-x) * sum_n x^n / ((a+1)...(a+n)); three terms leave a relative error below 1e-24, and RMST -> t.
PS_COMMENSURATE_WEIBULL_SMALL_X <- 1e-8
ps_commensurate_weibull_rmst <- function(log_lambda, k, t) {
  n <- max(length(log_lambda), length(k), length(t))
  log_lambda <- rep_len(log_lambda, n); k <- rep_len(k, n); t <- rep_len(t, n)
  a <- 1 / k; log_x <- log_lambda + k * log(t); x <- exp(log_x)
  small <- log_x < log(PS_COMMENSURATE_WEIBULL_SMALL_X)
  out <- numeric(n)
  xs <- x[small]; as <- a[small]
  out[small] <- t[small] * exp(-xs + log1p(xs / (as + 1) * (1 + xs / (as + 2))))
  big <- !small
  out[big] <- exp(lgamma(a[big] + 1) - a[big] * log_lambda[big] + stats::pgamma(x[big], shape = a[big], log.p = TRUE))
  out
}

# The log-HR definition shown with each model's result (assemble_survival's default describes a piecewise-exponential
# working model added to a method; here the log HR is the fitted model's own treatment coefficient).
PS_COMMENSURATE_SURV_LOG_HR <- c(
  pem = "log hazard ratio of psborrow2's piecewise exponential proportional-hazards model (treatment vs control, no covariates in the outcome model, patients weighted by step 1): the model's own treatment coefficient, the same in every interval",
  exponential = "log hazard ratio of psborrow2's exponential model (one constant hazard per arm, no covariates in the outcome model, patients weighted by step 1): log(lambda_t / lambda_c), the model's own treatment coefficient",
  weibull_ph = "log hazard ratio of psborrow2's Weibull proportional-hazards model (one shape for everyone, no covariates in the outcome model, patients weighted by step 1): the model's own treatment coefficient")
ps_commensurate_survival_summary <- function(f, dataset, estimand, execution, rules) {
  b <- f$breaks; K <- length(b) - 1L
  ts <- survival_t_star(dataset, estimand)$value
  ds <- dataset
  Lc <- switch(f$model,
    pem = exp(f$current_log_hazard),
    exponential = matrix(exp(f$current_log_hazard[, 1]), length(f$beta), K),
    weibull_ph = {
      g <- ps_commensurate_weibull_grid(b, ts)
      ds$endpoint$time_breaks <- as.list(g)
      H <- outer(exp(f$current_log_hazard[, 1]), rep(1, length(g))) * outer(rep(1, length(f$shape)), g)^f$shape
      t(t(H[, -1, drop = FALSE] - H[, -length(g), drop = FALSE]) / diff(g))
    })
  Lt <- Lc * exp(f$beta)
  loghr <- if (wants_log_hr(estimand, rules)) list(draws = f$beta, basis = "mcmc") else NULL
  rm <- if (identical(f$model, "weibull_ph")) {
    ll <- f$current_log_hazard[, 1]
    list(control = ps_commensurate_weibull_rmst(ll, f$shape, ts), treatment = ps_commensurate_weibull_rmst(ll + f$beta, f$shape, ts))
  }
  out <- assemble_survival(Lc, ds, estimand, execution, rules, log_hr = loghr, basis = "mcmc", chains = f$chains, treatment_hazards = Lt, rmst = rm)
  out$survival$time_breaks <- b
  out$survival$log_hr$definition <- PS_COMMENSURATE_SURV_LOG_HR[[f$model]]
  mcse <- function(v) { e <- survival_ess(v, f$chains); if (is.finite(e)) stats::sd(v) / sqrt(e) else NA_real_ }
  model_text <- c(pem = sprintf("piecewise exponential on the %d intervals of the time breaks (log hazards per interval, one tau for every interval)", K),
                  exponential = "exponential (one constant hazard per source)",
                  weibull_ph = sprintf("Weibull PH (one shape for everyone, shape ~ Exponential(rate %g))", PS_COMMENSURATE_SURV_DEFAULTS$shape_prior_rate))[[f$model]]
  out$borrowing <- list(
    weight = list(value = unname(stats::median(f$tau)), definition = "commensurate_tau_posterior_median",
                  note = "precision linking the current and the weighted external control log hazards; larger values borrow more"),
    conflict_diagnostics = c(list(model = f$model,
                                  tau_posterior_median = unname(stats::median(f$tau)), tau_posterior_mean = mean(f$tau), tau_posterior_sd = stats::sd(f$tau),
                                  control_log_hazard_mean = unname(colMeans(f$current_log_hazard)),
                                  external_log_hazard_mean = unname(colMeans(f$external_log_hazard)),
                                  weibull_shape_mean = if (!is.null(f$shape)) mean(f$shape),
                                  summary_grid = if (identical(f$model, "weibull_ph"))
                                    "Weibull: survival at t* and on the curves exact (cumulative hazard at each point), RMST at t* from its closed form (incomplete gamma)",
                                  posterior_mcse = list(log_hr = mcse(f$beta), tau = mcse(f$tau))),
                             f$diag),
    prior_description = sprintf("psborrow2 %s; current control log hazard N(external log hazard, 1/tau), tau ~ Gamma(%g, %g); external log hazard N(%g, %g^2); treatment PH log HR N(%g, %g^2); no covariates in the outcome model",
                                model_text, f$pr$tau_prior$shape, f$pr$tau_prior$rate, f$pr$baseline_prior$mean, f$pr$baseline_prior$sd,
                                f$beta_prior$mean, f$beta_prior$sd))
  out$warnings <- c(out$warnings, f$note, "The plan's Gamma control and treatment priors are not used by this model.", mcmc_warnings(f$diag))
  out$n_draws <- f$diag$draws_retained
  out
}
