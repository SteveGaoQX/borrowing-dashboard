# A4 survival prototype. Pooled historical log hazards have independent normal
# priors; current log hazards are commensurate with one shared precision tau.
# Treatment uses a single PH log hazard ratio; all summaries use the same fit.
# Registered separately as COMMENSURATE_SURV and gated pending validation/review.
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
engine_commensurate_survival <- function(dataset, params, estimand, execution, rules = list()) {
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
