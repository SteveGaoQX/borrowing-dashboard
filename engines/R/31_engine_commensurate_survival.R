# COMMENSURATE_SURV 1.0: the commensurate prior on a survival endpoint, fitted by psborrow2 (piecewise exponential
# outcome_surv_pem + borrowing_hierarchical_commensurate) with CmdStan. Model, on the dataset's time breaks
# 0 = b_0 < b_1 < ... < b_K (follow-up beyond b_K is censored at b_K):
#   historical control (every study pooled into one): log hazard theta_h,k ~ baseline_prior, independent over k
#   current control:  theta_c,k ~ N(theta_h,k, 1 / tau), one precision tau shared by every interval, no smoothing
#                     between intervals;  tau ~ tau_prior (default Gamma(0.001, 0.001))
#   treatment:        hazard = control hazard x exp(beta) in every interval (proportional hazards), beta ~ log_hr_prior
# RMST, survival and the log HR all come from this one fit. The A4 prototype (commensurate_survival_reference, below)
# fits the same model with our own Stan program and is kept as the reference the wrapper is checked against in tests.
#
# Data. psborrow2 is fitted to the participant-level records (every external study as records; follow-up beyond b_K
# censored at b_K), without covariates. With interval summaries only the method is computed from the summaries by
# commensurate_survival_reference() (engine rstan, below): the same model with the Poisson likelihood of each group's
# events and exposure per interval, which is all the piecewise exponential likelihood depends on. Rows are never
# rebuilt from the summaries.
#
# psborrow2 0.0.5.1, the version this wrapper is pinned to, has three defects on this route, all avoided from the outside:
#   1. the external flag is reversed: prepare_stan_data_inputs puts rows with ext = 1 on alpha0, which is centred on
#      alpha1, the parameter with the baseline prior. Following its documentation (historical rows ext = 1) would fit
#      "current with the baseline prior, historical centred on current". The historical rows are passed with ext = 0
#      and the current rows with ext = 1, and the totals of the Stan data are checked against the dataset before sampling;
#   2. the flag is read from a column named "ext" whatever ext_flag_col says: the flag column is named "ext";
#   3. the exposure of a split row is computed from a column named "time" whatever time_var says: the time column is
#      named "time".
# Another psborrow2 version is refused (the direction test in test-survival-commensurate.R fails if upstream changes).
COMMENSURATE_SURV_PSBORROW2 <- "0.0.5.1"

# MCMC: 4 chains, 1000 warmup; iter (warmup included) defaults to warmup + ceiling(n_draws / chains), so the plan's
# n_draws sets the draws kept, as in the prototype. adapt_delta 0.99, as for the binary and continuous psborrow2 wrapper.
commensurate_survival_params <- function(params, execution = list()) {
  if (!identical(params$engine %||% "psborrow2", "psborrow2"))
    stop("COMMENSURATE_SURV engine psborrow2 settings asked for another engine (engines: psborrow2 on the records, rstan on the interval summaries)", call. = FALSE)
  if (!is.null(params$tau_fixed))
    stop("COMMENSURATE_SURV 1.0 has no tau_fixed: psborrow2 estimates tau from its Gamma prior (tau_prior)", call. = FALSE)
  base <- need_normal_prior(params$baseline_prior %||% list(dist = "normal", mean = 0, sd = 10), "params.baseline_prior")
  tau <- params$tau_prior %||% list(dist = "gamma", shape = 0.001, rate = 0.001)
  if (!identical(tau$dist, "gamma") || length(tau$shape) != 1 || length(tau$rate) != 1 ||
      !is.finite(tau$shape) || !is.finite(tau$rate) || tau$shape <= 0 || tau$rate <= 0)
    stop("tau_prior must be Gamma with positive finite shape and rate", call. = FALSE)
  mc <- params$mcmc %||% list()
  chains <- as.integer(mc$chains %||% 4L); warmup <- as.integer(mc$warmup %||% 1000L)
  iter <- as.integer(mc$iter %||% (warmup + ceiling((execution$n_draws %||% 20000L) / chains)))
  adapt <- as.numeric(mc$adapt_delta %||% 0.99); depth <- as.integer(mc$max_treedepth %||% 12L)
  # CmdStan 2.40 limits: warmup >= 1 while adaptation is on (it always is here), 0.1 <= adapt_delta < 1
  if (any(!is.finite(c(chains, iter, warmup))) || chains < 2 || warmup < 1 || iter <= warmup || chains * (iter - warmup) < 1000)
    stop("mcmc needs at least two chains, at least one warmup iteration and 1000 retained draws", call. = FALSE)
  if (!is.finite(adapt) || adapt < 0.1 || adapt >= 1 || !is.finite(depth) || depth < 1)
    stop("mcmc adapt_delta must be in [0.1, 1) and max_treedepth at least 1", call. = FALSE)
  list(baseline_prior = base, tau_prior = list(shape = as.numeric(tau$shape), rate = as.numeric(tau$rate)),
       mcmc = list(chains = chains, iter = iter, warmup = warmup, adapt_delta = adapt, max_treedepth = depth))
}

engine_commensurate_survival <- function(dataset, params, estimand, execution, rules = list()) {
  if (!is_survival(dataset)) stop("COMMENSURATE_SURV requires survival data", call. = FALSE)
  pr <- commensurate_survival_params(params, execution)
  b <- surv_breaks(dataset); K <- length(b) - 1L
  if (K < 2) stop("COMMENSURATE_SURV needs at least two intervals: psborrow2's piecewise exponential model needs one cut point between 0 and the last time break", call. = FALSE)
  hs <- hist_surv(dataset)
  if (!hs$H) stop("COMMENSURATE_SURV requires at least one historical study", call. = FALSE)
  cc <- arm_surv(dataset$current$control); tt <- arm_surv(dataset$current$treatment)
  grp <- list(historical = list(r = colSums(hs$r), E = colSums(hs$E)), control = cc[c("r", "E")], treatment = tt[c("r", "E")])
  for (g in names(grp)) {
    v <- grp[[g]]
    if (length(v$r) != K || length(v$E) != K || any(!is.finite(c(v$r, v$E))) || any(v$r < 0) || any(v$r != floor(v$r)) || any(v$E < 0))
      stop(sprintf("%s: events and exposure must be %d finite nonnegative numbers (events whole)", g, K), call. = FALSE)
    if (sum(v$E) <= 0)
      stop(sprintf("%s has no follow-up in any interval (0 events and 0 exposure throughout); COMMENSURATE_SURV needs follow-up in the historical, current control and treatment groups", g), call. = FALSE)
  }
  if (!any(vapply(grp, function(v) v$E[K] > 0, logical(1))))
    stop(sprintf("no arm has follow-up in the last interval (%g, %g]: psborrow2 drops a cut point at or beyond the longest follow-up; leave the empty interval out of time_breaks",
                 b[K], b[K + 1]), call. = FALSE)
  M <- commensurate_survival_patient_rows(dataset, b)       # the records; summaries only are refused here
  beta <- log_hr_prior(estimand)
  cs <- cmdstan_setup("psborrow2")
  ver <- as.character(utils::packageVersion("psborrow2"))
  if (!identical(ver, COMMENSURATE_SURV_PSBORROW2))
    stop(sprintf("COMMENSURATE_SURV is checked with psborrow2 %s only (the external flag is passed reversed to work around its defect); found %s",
                 COMMENSURATE_SURV_PSBORROW2, ver), call. = FALSE)
  # defect 1: historical rows ext = 0 (they get alpha1, the baseline prior), current rows ext = 1 (alpha0 ~ N(alpha1, 1/tau))
  dm <- psborrow2::create_data_matrix(as.data.frame(M), outcome = c("time", "cens"), trt_flag_col = "trt", ext_flag_col = "ext")
  an <- cmdstan_cached(cs, psborrow2::create_analysis_obj(
    data_matrix = dm,
    outcome = psborrow2::outcome_surv_pem("time", "cens", cut_points = b[2:K],
                                          baseline_prior = psborrow2::prior_normal(pr$baseline_prior$mean, pr$baseline_prior$sd)),
    borrowing = psborrow2::borrowing_hierarchical_commensurate("ext", tau_prior = psborrow2::prior_gamma(pr$tau_prior$shape, pr$tau_prior$rate)),
    treatment = psborrow2::treatment_details("trt", psborrow2::prior_normal(beta$mean, beta$sd)), quiet = TRUE))
  commensurate_survival_check_mapping(an, grp)
  mc <- pr$mcmc
  # Each run writes to its own folder: cmdstanr names its files from the minute and R's random numbers, so two fits started
  # in the same minute after the same set.seed() would share file names and one fit's clean-up would delete the other's.
  out_dir <- tempfile("cmdstan-"); dir.create(out_dir)
  on.exit(unlink(out_dir, recursive = TRUE), add = TRUE)
  sampler_log <- utils::capture.output(fit <- tryCatch(
    psborrow2::mcmc_sample(an, iter_warmup = mc$warmup, iter_sampling = mc$iter - mc$warmup, chains = mc$chains, verbose = FALSE,
                           seed = execution$seed, adapt_delta = mc$adapt_delta, max_treedepth = mc$max_treedepth, output_dir = out_dir),
    error = function(e) e))
  if (inherits(fit, "error"))
    stop(paste(c(sprintf("psborrow2 sampling failed: %s", conditionMessage(fit)), utils::tail(sampler_log[nzchar(sampler_log)], 5)), collapse = "\n"), call. = FALSE)
  on.exit(cmdstan_remove_files(fit), add = TRUE)
  cmdstan_check_chains(fit, sampler_log, "psborrow2 sampling")
  vars <- c(sprintf("alpha0[%d]", seq_len(K)), sprintf("alpha1[%d]", seq_len(K)), "beta_trt", "tau")
  dr <- cmdstan_draws_by_chain(fit, vars)
  diag <- c(cmdstan_fit_diagnostics(fit, vars), list(cmdstan_version = cs$version, psborrow2_version = ver))
  th <- do.call(cbind, dr[sprintf("alpha0[%d]", seq_len(K))])          # current control log hazards
  beta_d <- dr[["beta_trt"]]; tau <- dr[["tau"]]; chains <- attr(dr, "chains")
  Lc <- exp(th); Lt <- Lc * exp(beta_d)
  mcse <- function(v) { e <- survival_ess(v, chains); if (is.finite(e)) stats::sd(v) / sqrt(e) else NA_real_ }
  ts <- survival_t_star(dataset, estimand)$value
  loghr <- if (wants_log_hr(estimand, rules)) list(draws = beta_d, basis = "mcmc") else NULL
  out <- assemble_survival(Lc, dataset, estimand, execution, rules, log_hr = loghr, basis = "mcmc", chains = chains, treatment_hazards = Lt)
  out$borrowing <- list(
    weight = list(value = unname(stats::median(tau)), definition = "commensurate_tau_posterior_median",
                  note = "one precision shared by every interval's control log hazards; larger values link the historical and current control hazards more strongly"),
    conflict_diagnostics = c(list(tau_posterior_median = unname(stats::median(tau)), tau_posterior_mean = mean(tau), tau_posterior_sd = stats::sd(tau),
                                  historical_studies_pooled = hs$H,
                                  control_log_hazard_mean = unname(colMeans(th)), control_log_hazard_sd = unname(apply(th, 2, stats::sd)),
                                  historical_log_hazard_mean = unname(vapply(sprintf("alpha1[%d]", seq_len(K)), function(p) mean(dr[[p]]), numeric(1))),
                                  posterior_mcse = list(log_hr = mcse(beta_d), tau = mcse(tau),
                                                        survival_control = mcse(surv_at(Lc, ts, b)),
                                                        control_log_hazards = unname(apply(th, 2, mcse)))),
                             diag),
    prior_description = sprintf("historical log hazards (studies pooled) N(%g, %g^2) per interval; current control log hazard N(historical, 1/tau), one tau for every interval, no smoothing between intervals; tau ~ Gamma(%g, %g); treatment PH log HR N(%g, %g^2)",
                                pr$baseline_prior$mean, pr$baseline_prior$sd, pr$tau_prior$shape, pr$tau_prior$rate, beta$mean, beta$sd))
  out$warnings <- c(out$warnings, "The plan's Gamma control and treatment priors are not used by this model.", mcmc_warnings(diag))
  out$engine <- engine_meta("psborrow2", "psborrow2", "create_analysis_obj(outcome_surv_pem, borrowing_hierarchical_commensurate) + mcmc_sample")
  out$n_draws <- diag$draws_retained
  out
}

# The participant-level records as psborrow2's rows: time (censored at the last time break), cens (1 = censored), trt,
# ext (historical rows 0 and current rows 1: defect 1). Stops when the records cannot be used (route_records_reason).
commensurate_survival_patient_rows <- function(dataset, b) {
  why <- route_records_reason("COMMENSURATE_SURV", dataset)
  if (!is.null(why))
    stop(sprintf("COMMENSURATE_SURV (engine psborrow2) is fitted to participant-level records, and %s; on these data the method is computed directly from the interval summaries (engine rstan): draft the configuration again (it then names that calculation)", why), call. = FALSE)
  cols <- dataset$participant_level$columns
  df <- read_participant_level(dataset)
  src <- as.character(df[[cols$source]]); arm <- as.character(df[[cols$arm]])
  tm <- suppressWarnings(as.numeric(df[[cols$time]])); ev <- suppressWarnings(as.numeric(df[[cols$event]]))
  keep <- src %in% c("current", "historical")
  if (anyNA(tm[keep]) || any(tm[keep] < 0) || anyNA(ev[keep]) || !all(ev[keep] %in% c(0, 1)))
    stop("participant_level: time must be numeric >= 0 and event 0 or 1, with no missing values", call. = FALSE)
  bK <- tail(b, 1)
  cbind(time = pmin(tm, bK), cens = as.numeric(!(ev == 1 & tm <= bK)), trt = as.numeric(arm == "treatment"),
        ext = as.numeric(src == "current"))[keep, , drop = FALSE]
}

# Before sampling: the Stan data psborrow2 built carry the dataset's totals, the historical ones on alpha1 (Z1) and the
# current ones on alpha0 (Z0). Guards the reversed flag (defect 1) and the "time" column (defect 3) on every fit.
commensurate_survival_check_mapping <- function(an, grp, tol = 1e-6) {
  dat <- psborrow2:::prepare_stan_data_inputs(an@outcome, an@borrowing, an)
  w <- dat$weight %||% rep(1, length(dat$time)); ev <- (1 - dat$cens) * w; ex <- dat$time * w
  got <- list(historical = list(r = crossprod(dat$Z1, ev), E = crossprod(dat$Z1, ex)),
              control = list(r = crossprod(dat$Z0, ev * (1 - dat$trt)), E = crossprod(dat$Z0, ex * (1 - dat$trt))),
              treatment = list(r = crossprod(dat$Z0, ev * dat$trt), E = crossprod(dat$Z0, ex * dat$trt)))
  for (g in names(grp)) for (q in c("r", "E")) {
    a <- as.numeric(got[[g]][[q]]); e <- grp[[g]][[q]]
    if (length(a) != length(e) || any(abs(a - e) > tol * pmax(1, abs(e))))
      stop(sprintf("psborrow2 data mapping check failed for %s %s: %s vs %s", g, if (q == "r") "events" else "exposure",
                   paste(signif(a, 6), collapse = ", "), paste(signif(e, 6), collapse = ", ")), call. = FALSE)
  }
  invisible(TRUE)
}

# ---- reference: the A4 prototype (tests only) -------------------------------------------------------------------------
# Our own Stan program, kept as the reference the psborrow2 wrapper below is checked against (same model). Pooled
# historical log hazards have independent normal priors; current log hazards are commensurate with one shared precision
# tau. Treatment uses a single PH log hazard ratio; all summaries use the same fit. Not reachable from a plan: the
# register's only engine for COMMENSURATE_SURV is psborrow2.
.commensurate_survival_cache <- new.env(parent = emptyenv())
# Compile the PWE Stan model once per R session and reuse it for subsequent fits.
commensurate_survival_model <- function() {
  if (!is.null(.commensurate_survival_cache$model)) return(.commensurate_survival_cache$model)
  need_package("rstan")
  file <- file.path(engines_root(), "inst", "stan", "commensurate_survival.stan")
  if (!file.exists(file)) stop("Stan program not found: ", file)
  .commensurate_survival_cache$model <- rstan::stan_model(file = file, model_name = "commensurate_survival", auto_write = TRUE)
  .commensurate_survival_cache$model
}

# Validate the dataset, priors and MCMC settings; return the Stan data and controls.
# Historical event counts and exposures are pooled across studies within each interval.
# tau is a precision: tau_fixed = 0 estimates it, while a positive value fixes it.
commensurate_survival_inputs <- function(dataset, params, estimand, execution) {
  if (!is_survival(dataset)) stop("COMMENSURATE survival engine requires survival data")
  if (!identical(params$engine %||% "rstan", "rstan")) stop("COMMENSURATE survival supports only the rstan engine")
  hs <- hist_surv(dataset); cc <- arm_surv(dataset$current$control); tt <- arm_surv(dataset$current$treatment)
  if (!hs$H) stop("COMMENSURATE requires at least one historical study")
  base <- params$baseline_prior %||% list(dist = "normal", mean = log(0.1), sd = 2)
  base <- need_normal_prior(base, "params.baseline_prior")
  beta <- log_hr_prior(estimand)
  if (length(base$mean) != 1 || !is.finite(base$mean) || length(beta$mean) != 1 || !is.finite(beta$mean))
    stop("baseline and treatment prior means must be finite scalars")
  tau <- params$tau_prior %||% list(dist = "gamma", shape = 2, rate = 2)
  if (!identical(tau$dist, "gamma") || length(tau$shape) != 1 || length(tau$rate) != 1 ||
      !is.finite(tau$shape) || !is.finite(tau$rate) || tau$shape <= 0 || tau$rate <= 0)
    stop("tau_prior must be Gamma with positive finite shape and rate")
  fixed <- params$tau_fixed %||% 0
  if (length(fixed) != 1 || !is.numeric(fixed) || !is.finite(fixed) || fixed < 0) stop("tau_fixed must be finite and nonnegative")
  counts <- c(hs$r, cc$r, tt$r); exposure <- c(hs$E, cc$E, tt$E)
  if (any(!is.finite(counts)) || any(counts < 0) || any(counts != floor(counts)) ||
      any(!is.finite(exposure)) || any(exposure < 0)) stop("events and exposure must be finite and nonnegative")
  if (any(hs$r > 0 & hs$E <= 0) || any(cc$r > 0 & cc$E <= 0) || any(tt$r > 0 & tt$E <= 0))
    stop("positive events require positive exposure")
  mc <- params$mcmc %||% list(); chains <- mc$chains %||% 4L; warmup <- mc$warmup %||% 1000L
  iter <- mc$iter %||% (warmup + ceiling((execution$n_draws %||% 20000L) / chains))
  if (any(!is.finite(c(chains, iter, warmup))) || any(c(chains, iter, warmup) != floor(c(chains, iter, warmup))) ||
      chains < 2 || warmup < 0 || iter <= warmup || chains * (iter - warmup) < 1000)
    stop("mcmc needs at least two chains and 1000 retained draws")
  adapt <- mc$adapt_delta %||% 0.95; depth <- mc$max_treedepth %||% 12L
  if (length(adapt) != 1 || !is.finite(adapt) || adapt <= 0 || adapt >= 1 ||
      length(depth) != 1 || !is.finite(depth) || depth < 1 || depth != floor(depth))
    stop("invalid mcmc adapt_delta or max_treedepth")
  # Keep a one-dimensional array even when K = 1: Stan expects interval arrays,
  # whereas a plain length-one R vector can be interpreted as a scalar.
  list(data = list(K = hs$K, d_h = array(as.integer(colSums(hs$r))), d_c = array(as.integer(cc$r)), d_t = array(as.integer(tt$r)),
       e_h = array(colSums(hs$E)), e_c = array(cc$E), e_t = array(tt$E), baseline_mean = base$mean, baseline_sd = base$sd,
       beta_mean = beta$mean, beta_sd = beta$sd, tau_shape = tau$shape, tau_rate = tau$rate, tau_fixed = fixed),
       mcmc = list(chains = as.integer(chains), iter = as.integer(iter), warmup = as.integer(warmup),
                   adapt_delta = adapt, max_treedepth = as.integer(depth)), H = hs$H)
}

# Fit the pooled-history model and return dashboard-format survival, RMST,
# optional log-HR, borrowing and sampler diagnostics. Control and treatment
# summaries use paired posterior draws from the same proportional-hazards fit.
commensurate_survival_reference <- function(dataset, params, estimand, execution, rules = list()) {
  x <- commensurate_survival_inputs(dataset, params, estimand, execution); mc <- x$mcmc
  need_package("coda")  # Chain-aware MCSE for posterior summaries.
  fit <- rstan::sampling(commensurate_survival_model(), data = x$data, chains = mc$chains, iter = mc$iter,
                         warmup = mc$warmup, seed = execution$seed, refresh = 0,
                         control = list(adapt_delta = mc$adapt_delta, max_treedepth = mc$max_treedepth))
  # Explicit chain-by-chain stacking preserves chain identity for MCSE.
  dr <- rstan::extract(fit, pars = c("theta_c", "beta", "tau"), permuted = FALSE)
  stacked <- do.call(rbind, lapply(seq_len(dim(dr)[2]), function(i) matrix(dr[, i, ], nrow = dim(dr)[1], dimnames = list(NULL, dimnames(dr)[[3]]))))
  th <- stacked[, paste0("theta_c[", seq_len(x$data$K), "]"), drop = FALSE]
  beta <- stacked[, "beta"]; tau <- stacked[, "tau"]
  Lc <- exp(th); Lt <- Lc * exp(beta)  # Per draw and interval: treatment hazard = control hazard * exp(log HR).
  ts <- survival_t_star(dataset, estimand)$value; b <- surv_breaks(dataset)
  targets <- list(log_hazard = th[, 1], log_hr = beta, tau = tau, survival_control = surv_at(Lc, ts, b),
                  survival_treatment = surv_at(Lt, ts, b),
                  rmst_difference = rmst_at(Lt, ts, b) - rmst_at(Lc, ts, b))
  # MCSE is specific to each reported quantity and accounts for chain autocorrelation.
  mcse <- lapply(targets, function(v) {
    ess <- survival_ess(v, mc$chains)
    if (!is.finite(ess)) return(NA_real_)
    stats::sd(v) / sqrt(ess)
  })
  mcse$control_log_hazards <- unname(vapply(seq_len(ncol(th)), function(k) {
    ess <- survival_ess(th[, k], mc$chains)
    if (!is.finite(ess)) return(NA_real_)
    stats::sd(th[, k]) / sqrt(ess)
  }, numeric(1)))
  loghr <- if (wants_log_hr(estimand, rules)) list(draws = beta, basis = "mcmc") else NULL
  out <- assemble_survival(Lc, dataset, estimand, execution, rules, log_hr = loghr, basis = "mcmc", chains = mc$chains, treatment_hazards = Lt)
  # Report convergence and geometry diagnostics so unstable fits are visible.
  # A fixed tau is a constant, so it has no Rhat or effective sample size of its own (rstan reports n_eff 2 for it):
  # it stays out of the convergence summary.
  sm <- rstan::summary(fit, pars = c("theta_h", "theta_c", "beta", if (x$data$tau_fixed <= 0) "tau"))$summary
  sp <- rstan::get_sampler_params(fit, inc_warmup = FALSE)
  diag <- list(max_rhat = max(sm[, "Rhat"], na.rm = TRUE), min_n_eff = min(sm[, "n_eff"], na.rm = TRUE),
               divergent_transitions = sum(vapply(sp, function(m) sum(m[, "divergent__"]), numeric(1))),
               max_treedepth_hits = sum(vapply(sp, function(m) sum(m[, "treedepth__"] >= mc$max_treedepth), numeric(1))))
  out$borrowing <- list(weight = list(value = unname(stats::median(tau)), definition = "commensurate_tau_posterior_median",
    note = "shared precision on log hazards; larger values link historical and current control hazards more strongly"),
    conflict_diagnostics = c(list(tau_posterior_median = unname(stats::median(tau)), tau_posterior_mean = mean(tau),
                                  tau_posterior_sd = stats::sd(tau), historical_studies_pooled = x$H,
                                  control_log_hazard_mean = unname(colMeans(th)),
                                  control_log_hazard_sd = unname(apply(th, 2, stats::sd)), posterior_mcse = mcse, mcmc = mc), diag),
    prior_description = sprintf("independent historical log hazards N(%g,%g^2); current log hazard N(historical,1/tau), shared tau; treatment PH log HR N(%g,%g^2)",
                                x$data$baseline_mean, x$data$baseline_sd, x$data$beta_mean, x$data$beta_sd))
  out$warnings <- c("A4 survival prototype: shared tau, pooled historical controls and proportional hazards; baseline and tau priors require prespecification. The plan's Gamma control and treatment priors are not used by this model.",
                    if (is.finite(diag$max_rhat) && diag$max_rhat > 1.05) sprintf("max Rhat %.3f > 1.05", diag$max_rhat),
                    if (diag$divergent_transitions > 0) sprintf("%d divergent transitions", diag$divergent_transitions),
                    if (diag$max_treedepth_hits > 0) sprintf("%d iterations hit max treedepth", diag$max_treedepth_hits))
  out$engine <- engine_meta("rstan", "rstan", "sampling(commensurate_survival.stan)")
  out
}

# ---- the calculation from the interval summaries (engine rstan) -------------------------------------------------------
# COMMENSURATE_SURV on data without usable records (route_engine(), 05_wrapper_helpers.R): the reference program above
# with the method's own defaults, so the model and priors are psborrow2's (historical log hazards N(0, 10^2), tau ~
# Gamma(0.001, 0.001), sampler adapt_delta 0.99, max_treedepth 12), fitted to each group's events and exposure per
# interval. tau is estimated (the register offers no tau_fixed for this method).
engine_commensurate_survival_summaries <- function(dataset, params, estimand, execution, rules = list()) {
  if (!identical(params$engine %||% "rstan", "rstan")) stop("engine_commensurate_survival_summaries runs engine rstan", call. = FALSE)
  if (!is.null(params$tau_fixed)) stop("COMMENSURATE_SURV has no tau_fixed: tau is estimated from its Gamma prior (tau_prior)", call. = FALSE)
  # every group needs follow-up, as on the psborrow2 route: an empty history would borrow nothing but its prior
  hs <- hist_surv(dataset)
  if (!hs$H) stop("COMMENSURATE_SURV requires at least one historical study", call. = FALSE)
  grp <- list(historical = colSums(hs$E), control = arm_surv(dataset$current$control)$E, treatment = arm_surv(dataset$current$treatment)$E)
  for (g in names(grp)) if (sum(grp[[g]]) <= 0)
    stop(sprintf("%s has no follow-up in any interval (0 events and 0 exposure throughout); COMMENSURATE_SURV needs follow-up in the historical, current control and treatment groups", g), call. = FALSE)
  mc <- params$mcmc %||% list()
  p <- list(engine = "rstan",
            baseline_prior = params$baseline_prior %||% list(dist = "normal", mean = 0, sd = 10),
            tau_prior = params$tau_prior %||% list(dist = "gamma", shape = 0.001, rate = 0.001),
            mcmc = utils::modifyList(list(adapt_delta = 0.99, max_treedepth = 12L), mc))
  out <- commensurate_survival_reference(dataset, p, estimand, execution, rules)
  out$warnings <- c("The plan's Gamma control and treatment priors are not used by this model.",
                    out$warnings[!startsWith(out$warnings, "A4 survival prototype")])
  out$engine <- engine_meta("rstan", "rstan", "sampling(commensurate_survival.stan) on the interval summaries")
  out
}
