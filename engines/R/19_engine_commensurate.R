# Commensurate prior (COMMENSURATE 2.0): psborrow2's hierarchical commensurate prior, fitted with CmdStan, on both
# endpoints. Only the control intercept is borrowed: alpha_c ~ N(alpha_ext, 1 / tau) with one precision tau; covariate
# slopes are shared by current and external patients; the treatment coefficient is never borrowed. The model is fitted to
# one row per patient (patient_frame(), 05_wrapper_helpers.R): the participant-level records, with their covariates
# unless adjust is false. Data without usable records are computed from the summaries (binary 'rstan' on the counts,
# continuous 'quadrature' with the arm sds known; route_engine()), never fitted to rebuilt rows. Binary: logistic model;
# p_control, p_treatment and the risk difference are averaged over all current-trial participants (g-computation, which
# without covariates is plogis(alpha_c) and plogis(alpha_c + beta)). Continuous: normal model with one estimated outcome sd
# for all patients; the mean difference is the treatment coefficient. No prior ESS is reported.
#
# Engines: psborrow2 on the records (the only engine with covariates). Our own programs on the summaries: binary 'rstan'
# (inst/stan/commensurate_logit.stan, below), continuous 'quadrature' and 'rstan' (engine_commensurate_normal,
# 23_engines_continuous_stage3.R; arm sds known); binary rstan and continuous quadrature are the calculation for summary
# data. tau_fixed and drop_external exist only there:
# given without a reference engine, the configuration runs the reference (binary rstan, continuous quadrature) and the
# result says so, since psborrow2 has no fixed tau (the benchmarks' own no-borrowing reference uses them).
# 90_run.R gives a configuration without an engine the one the data allow (route_engine()); engine_commensurate_rstan
# called directly without an engine hands it to psborrow2.

# ---- settings -------------------------------------------------------------------------------------------------------
# Binary settings, register defaults filled in. The continuous ones are commensurate_params_normal() (23_...).
commensurate_params <- function(params) {
  pr <- list(baseline_prior = params$baseline_prior %||% list(dist = "normal", mean = 0, sd = 10),
             trt_prior = params$trt_prior %||% list(dist = "normal", mean = 0, sd = 10),
             tau_prior = params$tau_prior %||% list(dist = "gamma", shape = 0.001, rate = 0.001),
             tau_fixed = as.numeric(params$tau_fixed %||% 0),
             drop_external = isTRUE(params$drop_external),
             covariate_prior_scale = as.numeric(params$covariate_prior_scale %||% 10),
             adjust = params$adjust %||% TRUE,
             engine = params$engine %||% "psborrow2",
             mcmc = params$mcmc %||% list())
  for (k in c("baseline_prior", "trt_prior")) {
    p <- pr[[k]]
    if (!is.finite(as.numeric(p$mean %||% NA)) || !is.finite(as.numeric(p$sd %||% NA)) || p$sd <= 0) stop(sprintf("%s must be {dist: normal, mean, sd > 0}", k), call. = FALSE)
  }
  tp <- pr$tau_prior
  if (!is.finite(as.numeric(tp$shape %||% NA)) || !is.finite(as.numeric(tp$rate %||% NA)) || tp$shape <= 0 || tp$rate <= 0)
    stop("tau_prior must be {dist: gamma, shape > 0, rate > 0}", call. = FALSE)
  if (!is.finite(pr$tau_fixed) || pr$tau_fixed < 0) stop("tau_fixed must be >= 0", call. = FALSE)
  if (length(pr$covariate_prior_scale) != 1 || !is.finite(pr$covariate_prior_scale) || pr$covariate_prior_scale <= 0)
    stop("covariate_prior_scale must be a number > 0", call. = FALSE)
  pr
}

# tau_fixed and drop_external are reference settings: psborrow2 estimates tau and always uses the external data. A
# configuration that gives them without a reference engine runs the reference engine instead (binary 'rstan', continuous
# 'quadrature'); commensurate_reference_note() is the result's note saying so.
commensurate_reference_settings <- function(pr) {
  c(if (pr$tau_fixed > 0) "tau_fixed", if (isTRUE(pr$drop_external)) "drop_external")
}
commensurate_reference_note <- function(settings, engine) {
  sprintf("%s given: ran the reference engine '%s' (our own program on the summary data, no covariates; tests and benchmarks), not psborrow2, which has no %s",
          paste(settings, collapse = " and "), engine, if ("tau_fixed" %in% settings) "fixed tau" else "option to drop the external data")
}

# A reference engine is fitted to the summary data: say so when the dataset offers covariates that were asked for.
commensurate_reference_warning <- function(dataset, pr, engine) {
  if (isTRUE(pr$adjust) && !is.null(dataset$participant_level) && length(unlist(dataset$participant_level$columns$covariates)))
    sprintf("engine '%s' is a reference fitted to the summary data: the participant-level covariates are not used", engine)
  else character()
}

# Both current arms with no events: the data cannot separate the arms' response rates from 0, the log-odds of both run to
# minus infinity and the sampler drifts; the result is kept but says so first.
commensurate_zero_events_warning <- function(dataset) {
  cc <- dataset$current$control; ct <- dataset$current$treatment
  if (!is_continuous(dataset) && identical(as.numeric(cc$x), 0) && identical(as.numeric(ct$x), 0))
    "both current arms have 0 events: the treatment effect is weakly identified on the logit scale and rests largely on the priors; check how the results change with the priors (prior sensitivity)"
  else character()
}

# ---- default engine: psborrow2 ----------------------------------------------------------------------------------------
engine_commensurate_psborrow2 <- function(dataset, params, estimand, execution, rules = list()) {
  if (is_continuous(dataset)) return(engine_commensurate_normal(dataset, params, estimand, execution, rules))  # 23_...
  pr <- commensurate_params(params)
  ref <- commensurate_reference_settings(pr)
  if (length(ref)) {
    out <- engine_commensurate_rstan(dataset, utils::modifyList(params, list(engine = "rstan")), estimand, execution, rules)
    note <- commensurate_reference_note(ref, "rstan")
    out$warnings <- c(note, out$warnings)
    out$borrowing$conflict_diagnostics$engine_note <- note
    return(out)
  }
  commensurate_psborrow2_run(dataset, pr, estimand, execution, rules)
}

commensurate_psborrow2_run <- function(dataset, pr, estimand, execution, rules = list()) {
  f <- commensurate_psborrow2_fit(dataset, pr, execution)
  out <- commensurate_psborrow2_summary(f, dataset, pr, execution, rules)
  out$warnings <- c(commensurate_zero_events_warning(dataset), f$frame$warnings, mcmc_warnings(f$diag))
  out$engine <- engine_meta("psborrow2", "psborrow2", "create_analysis_obj(borrowing_hierarchical_commensurate) + mcmc_sample")
  out$n_draws <- f$diag$draws_retained   # the draws actually kept (chains x sampling iterations), not execution$n_draws
  out
}

# Fit psborrow2's hierarchical commensurate model (borrowing_hierarchical_commensurate) to the patient rows. Covariates
# enter divided by their sd over the records used, with slope prior N(0, m^2), m = covariate_prior_scale (binary, log-odds
# per covariate sd) or covariate_prior_scale x sigma_ref (continuous): the same model as the slope prior N(0, (m / sd_k)^2)
# per unit of covariate k, written so that the Stan program depends on the settings and the number of covariates only
# and its compiled executable is reused across datasets. Returns the draws in chain order (psborrow2's names: alpha[1]
# current intercept, alpha[2] external intercept, beta_trt, tau, beta[k] slope per covariate sd, std_dev_outcome), the
# patient frame, each covariate's sd (covariate_sd), the slope prior sd per covariate sd (slope_prior_sd) and diagnostics.
# Continuous: the model is fitted to y / sigma_ref (standardize = TRUE, the default) with every prior rescaled to that unit
# (tau by sigma_ref^2) and rounded relative to the prior's own scale (commensurate_std_priors()), and the draws are
# scaled back: the same model up to that rounding, but the default priors become fixed numbers (tau Gamma(0.001, 0.001), treatment N(0, 100^2), sd
# half-Cauchy(1, 5), slopes N(0, 100^2) per covariate sd), so datasets with different sds share one compiled program
# whenever the baseline prior is also proportional to sigma_ref (psborrow2 writes prior numbers into the Stan code).
# pf and weights: a patient frame built elsewhere and one likelihood weight per row (psborrow2 weight_var); the PS
# commensurate prior (36_engine_ps_commensurate.R) passes its PS weights this way. Without them: patient_frame(), weight 1.
commensurate_psborrow2_fit <- function(dataset, pr, execution, standardize = TRUE, pf = NULL, weights = NULL) {
  cont <- is_continuous(dataset)
  n_hist <- length(dataset$historical %||% list())
  if (n_hist == 0) stop("COMMENSURATE requires at least one historical study")
  pf <- pf %||% patient_frame(dataset, pr$adjust, who = "COMMENSURATE (engine psborrow2)")
  d <- pf$data
  if (!any(d$ext == 1L)) stop("COMMENSURATE needs at least one external control")
  K <- length(pf$covariates)
  m <- if (cont) pr$covariate_prior_scale * pr$sigma_ref else pr$covariate_prior_scale
  s <- if (cont && standardize) pr$sigma_ref else 1                 # outcome unit of the fit
  sp <- commensurate_std_priors(pr, s, if (cont) pr$covariate_prior_scale * pr$sigma_ref else pr$covariate_prior_scale)
  M <- cbind(y = as.numeric(d$y) / s, trt = as.numeric(d$trt), ext = as.numeric(d$ext))
  wv <- ""   # psborrow2: "" = no weights
  if (!is.null(weights)) {
    if (length(weights) != nrow(d) || any(!is.finite(weights)) || any(weights < 0)) stop("weights: one finite value >= 0 per patient row", call. = FALSE)
    M <- cbind(M, w = as.numeric(weights)); wv <- "w"
  }
  sdk <- numeric()
  if (K) {
    X <- as.matrix(d[pf$covariates])
    sdk <- apply(X, 2, stats::sd)
    flat <- !is.finite(sdk) | sdk <= 0
    if (any(flat))
      stop(sprintf("covariate(s) %s take one value in every record used, so their slopes cannot be estimated; leave them out of participant_level.covariates",
                   paste(pf$labels[flat], collapse = ", ")), call. = FALSE)
    M <- cbind(M, sweep(X, 2, sdk, "/"))
  }
  cs <- cmdstan_setup("psborrow2")
  covs <- if (K) psborrow2::add_covariates(pf$covariates, psborrow2::prior_normal(0, sp$slope_sd)) else NULL
  outcome <- if (cont) {
    psborrow2::outcome_cont_normal("y", baseline_prior = psborrow2::prior_normal(sp$baseline[1], sp$baseline[2]),
                                   std_dev_prior = psborrow2::prior_half_cauchy(sp$sd[1], sp$sd[2]), weight_var = wv)
  } else psborrow2::outcome_bin_logistic("y", baseline_prior = psborrow2::prior_normal(sp$baseline[1], sp$baseline[2]), weight_var = wv)
  an <- cmdstan_cached(cs, psborrow2::create_analysis_obj(
    data_matrix = M, outcome = outcome,
    borrowing = psborrow2::borrowing_hierarchical_commensurate("ext", tau_prior = psborrow2::prior_gamma(sp$tau[1], sp$tau[2])),
    treatment = psborrow2::treatment_details("trt", psborrow2::prior_normal(sp$trt[1], sp$trt[2])),
    covariates = covs, quiet = TRUE))
  mc <- pr$mcmc
  chains <- as.integer(mc$chains %||% 4); iter <- as.integer(mc$iter %||% 3000); warmup <- as.integer(mc$warmup %||% 1000)
  if (!(chains >= 1 && warmup >= 0 && iter > warmup)) stop("mcmc: need chains >= 1 and iter > warmup >= 0 (iter counts warmup)")
  # cmdstanr prints its progress to standard output; keep it out of the logs, and show its last lines if sampling fails.
  # Each fit writes to its own folder: cmdstanr names the files from the minute and R's random numbers, so two fits
  # started in the same minute after the same set.seed() get the same names, and one fit's clean-up removed the other's.
  out_dir <- tempfile("cmdstan-"); dir.create(out_dir)
  on.exit(unlink(out_dir, recursive = TRUE), add = TRUE)
  sampler_log <- utils::capture.output(fit <- tryCatch(
    psborrow2::mcmc_sample(an, iter_warmup = warmup, iter_sampling = iter - warmup, chains = chains, verbose = FALSE, output_dir = out_dir,
                           seed = execution$seed, adapt_delta = as.numeric(mc$adapt_delta %||% 0.99),   # 0.99, as the rstan engine on the counts
                           max_treedepth = as.integer(mc$max_treedepth %||% 12)),
    error = function(e) e))
  if (inherits(fit, "error"))
    stop(paste(c(sprintf("psborrow2 sampling failed: %s", conditionMessage(fit)), utils::tail(sampler_log[nzchar(sampler_log)], 5)), collapse = "\n"), call. = FALSE)
  on.exit(cmdstan_remove_files(fit), add = TRUE)
  cmdstan_check_chains(fit, sampler_log, "psborrow2 sampling")
  vars <- c("alpha[1]", "alpha[2]", "beta_trt", "tau", sprintf("beta[%d]", seq_len(K)), if (cont) "std_dev_outcome")
  dr <- cmdstan_draws_by_chain(fit, vars)
  if (s != 1) {   # back to outcome units: intercepts, treatment effect, slopes and sd times s; the precision tau over s^2
    for (v in setdiff(vars, "tau")) dr[[v]] <- dr[[v]] * s
    dr[["tau"]] <- dr[["tau"]] / s^2
  }
  diag <- c(cmdstan_fit_diagnostics(fit, vars), list(cmdstan_version = cs$version),
            if (cont) list(fitted_outcome_unit = if (s != 1) "y / sigma_ref (priors rescaled and rounded relative to their own scale; draws scaled back)" else "outcome units"))
  list(draws = dr, frame = pf, covariate_sd = sdk, slope_prior_sd = m, n_historical = n_hist, diag = diag)
}

# The prior numbers psborrow2 writes into the Stan code, for a fit in units of s (s = 1: the numbers as given). With
# s != 1 each prior is rescaled (tau's rate by s^2) and rounded relative to its own scale, so that datasets whose priors
# are the same multiples of sigma_ref give identical code even after a plan has rounded them (plans.py writes
# 100 sigma_ref to 6 significant digits): sds, scales and the tau rate to 4 significant digits (a relative change below
# 5e-4), means and the half-Cauchy location to a multiple of 1e-4 of the matching sd or scale. m: the slope prior sd
# per covariate sd in outcome units. Returns c(mean, sd) / c(shape, rate) / c(location, scale) pairs and slope_sd.
commensurate_std_priors <- function(pr, s, m) {
  bp <- pr$baseline_prior; tp <- pr$trt_prior; tau <- pr$tau_prior; sdp <- pr$sd_prior
  if (s == 1) return(list(baseline = c(bp$mean, bp$sd), trt = c(tp$mean, tp$sd), tau = c(tau$shape, tau$rate),
                          sd = if (!is.null(sdp)) c(sdp$location, sdp$scale), slope_sd = m))
  sd4 <- function(x) signif(x, 4)
  on_grid <- function(x, unit) signif(round(x / (1e-4 * unit)) * (1e-4 * unit), 12)   # signif: no binary noise in the code
  b_sd <- sd4(bp$sd / s); t_sd <- sd4(tp$sd / s); c_sc <- sd4(sdp$scale / s)
  list(baseline = c(on_grid(bp$mean / s, b_sd), b_sd), trt = c(on_grid(tp$mean / s, t_sd), t_sd),
       tau = c(tau$shape, sd4(tau$rate / s^2)), sd = c(on_grid(sdp$location / s, c_sc), c_sc), slope_sd = sd4(m / s))
}

# Estimates, decision probabilities and the borrowing block from a commensurate_psborrow2_fit() result. Slopes are turned
# back into units of each covariate (divided by its sd). p_control, p_treatment and the risk difference (binary) or the
# control and treatment means (continuous) are averaged over all current-trial participants draw by draw; the external
# model's mean (p_external / mean_external) over the same participants.
commensurate_psborrow2_summary <- function(f, dataset, pr, execution, rules = list()) {
  cont <- is_continuous(dataset)
  dr <- f$draws; pf <- f$frame; sdk <- f$covariate_sd; m <- f$slope_prior_sd; n_hist <- f$n_historical; diag <- f$diag
  K <- length(pf$covariates)
  alpha_c <- dr[["alpha[1]"]]; alpha_e <- dr[["alpha[2]"]]; beta <- dr[["beta_trt"]]; tau <- dr[["tau"]]
  G <- if (K) sweep(do.call(cbind, unname(dr[sprintf("beta[%d]", seq_len(K))])), 2, sdk, "/") else NULL   # per unit
  Xcur <- if (K) as.matrix(pf$data[pf$data$ext == 0L, pf$covariates, drop = FALSE]) else NULL
  link <- if (cont) "identity" else "logit"
  g <- gcomp_draws(alpha_c, beta, G, Xcur, link)
  ext_mean <- gcomp_draws(alpha_e, numeric(length(alpha_e)), G, Xcur, link)$control
  q <- if (cont) c("mean_control", "mean_treatment", "mean_difference") else c("p_control", "p_treatment", "risk_difference")
  draws <- setNames(list(g$control, g$treatment, g$difference), q)
  level <- execution$credible_level %||% 0.95
  tau_q <- stats::quantile(tau, c(0.05, 0.5, 0.95), names = FALSE)
  labels <- unname(pf$labels)
  cov_rows <- if (K) lapply(seq_len(K), function(k) list(name = labels[k], sd_in_records = unname(sdk[k]), prior_sd_per_unit = unname(m / sdk[k]),
                                                          posterior_mean_per_unit = mean(G[, k]))) else NULL
  avg <- sprintf("all %d current-trial participants (both arms)", pf$n_current)
  sref <- pr$sigma_ref
  cd <- c(list(tau_posterior_median = tau_q[2], tau_posterior_q05 = tau_q[1], tau_posterior_q95 = tau_q[3],
               tau_prior = if (cont) c(pr$tau_prior, list(default_from_sigma_ref = pr$tau_default)) else pr$tau_prior),
          if (cont) list(mean_gap_posterior_mean = mean(alpha_c - alpha_e), mean_external_posterior_mean = mean(ext_mean),
                         outcome_sd_posterior_median = stats::median(dr[["std_dev_outcome"]]),
                         sd_prior = c(pr$sd_prior, list(default_from_sigma_ref = pr$sd_default)))
          else list(logit_gap_posterior_mean = mean(alpha_c - alpha_e), p_external_posterior_mean = mean(ext_mean)),
          list(n_external_pooled = pf$n_external, n_historical_studies = n_hist, patient_data = pf$source, patient_data_note = pf$note,
               covariates = cov_rows, averaging_population = if (K) avg else NULL),
          diag)
  cd <- cd[!vapply(cd, is.null, logical(1))]
  cov_text <- if (K) sprintf("; covariates %s with slopes shared by current and external patients, each slope ~ N(0, (%g / its sd)^2) per unit (%s per covariate sd); %s averaged over %s",
                             paste(labels, collapse = ", "), m, if (cont) sprintf("%g x sigma_ref", pr$covariate_prior_scale) else sprintf("%g on the log-odds scale", m),
                             if (cont) "control and treatment means" else "p_control, p_treatment and the risk difference", avg) else "; no covariates"
  studies <- sprintf("external controls from %d stud%s pooled into one cohort", n_hist, if (n_hist == 1) "y" else "ies")
  desc <- if (cont) {
    sprintf("commensurate prior (psborrow2): mu_c ~ N(mu_ext, 1/tau), tau ~ Gamma(shape %g, rate %g)%s; mu_ext ~ N(%g, %g^2); treatment effect ~ N(%g, %g^2), not borrowed; one outcome sd for all patients, estimated, prior half-Cauchy(%g, %g) (Cauchy density restricted to sd > 0)%s; %s",
            pr$tau_prior$shape, pr$tau_prior$rate, if (pr$tau_default) " (default: 0.001 and 0.001 x sigma_ref^2)" else "",
            pr$baseline_prior$mean, pr$baseline_prior$sd, pr$trt_prior$mean, pr$trt_prior$sd, pr$sd_prior$location, pr$sd_prior$scale, cov_text, studies)
  } else {
    sprintf("commensurate prior (psborrow2): alpha_c ~ N(alpha_ext, 1/tau), tau ~ Gamma(shape %g, rate %g); alpha_ext ~ N(%g, %g^2); treatment log odds ratio (conditional on the covariates) ~ N(%g, %g^2), not borrowed%s; %s",
            pr$tau_prior$shape, pr$tau_prior$rate, pr$baseline_prior$mean, pr$baseline_prior$sd, pr$trt_prior$mean, pr$trt_prior$sd, cov_text, studies)
  }
  note <- if (cont) sprintf("posterior median of the commensurability precision tau in 1 / outcome units^2 (90%% interval %.3g to %.3g); tau x sigma_ref^2 = %.3g current-control patients' worth of precision between mu_c and mu_ext; larger = more borrowing; not a 0-1 weight",
                            tau_q[1], tau_q[3], tau_q[2] * sref^2)
          else sprintf("posterior median of the commensurability precision tau (90%% interval %.3g to %.3g); larger = control log-odds pulled harder toward the external log-odds; not a 0-1 weight",
                       tau_q[1], tau_q[3])
  list(estimates = lapply(draws, draw_summary, level = level, basis = "mcmc"),
       decision_probabilities = decision_probs(rules, draws, basis = "mcmc", chains = attr(dr, "chains")),
       borrowing = list(weight = list(value = tau_q[2], definition = "commensurate_tau_posterior_median", note = note),
                        conflict_diagnostics = cd, prior_description = desc),
       mc_se_mean_rd = mcse_mean_chains(draws[[3]], attr(dr, "chains")))
}

# ---- binary reference engine 'rstan': our own Stan program (tests and benchmarks) ---------------------------------
# Compiled once per R session: a fresh stan_model() call per fit made rstan recompile ("recompiling to avoid crashing
# R session") every time, about a minute each. Across processes the rds written by auto_write is reused when its DSO
# still exists; a cold process pays one compile.
.commensurate_cache <- new.env(parent = emptyenv())
commensurate_stan_model <- function() {
  if (!is.null(.commensurate_cache$model)) return(.commensurate_cache$model)
  file <- file.path(engines_root(), "inst", "stan", "commensurate_logit.stan")
  if (!file.exists(file)) stop("Stan program not found: ", file)
  need_package("rstan")
  .commensurate_cache$model <- rstan::stan_model(file = file, model_name = "commensurate_logit", auto_write = TRUE)
  .commensurate_cache$model
}

commensurate_summarise <- function(draws, dataset, estimand, execution, rules, engine, tau_prior, tau_fixed, hc, extra_diag = list(), chain_draws = NULL) {
  # draws: data.frame with columns p_control, p_treatment, p_external, risk_difference, tau, alpha_c, alpha_ext, beta_trt.
  # chain_draws: p_control, p_treatment and risk_difference in chain order (extra_diag$chains chains stacked), for the
  # MCMC standard error of the decision probabilities; NULL when draws already are in chain order
  level <- execution$credible_level %||% 0.95
  est <- list(p_control = draw_summary(draws$p_control, level, basis = "mcmc"),
              p_treatment = draw_summary(draws$p_treatment, level, basis = "mcmc"),
              risk_difference = draw_summary(draws$risk_difference, level, basis = "mcmc"))
  cd <- chain_draws %||% draws
  dp <- decision_probs(rules, list(p_control = cd$p_control, p_treatment = cd$p_treatment, risk_difference = cd$risk_difference),
                       basis = "mcmc", chains = attr(chain_draws, "chains") %||% extra_diag$chains)
  tau_q <- stats::quantile(draws$tau, c(0.05, 0.5, 0.95))
  list(estimates = est, decision_probabilities = dp,
       borrowing = list(
         weight = list(value = unname(tau_q[[2]]), definition = "commensurate_tau_posterior_median",
                       note = sprintf("posterior median of the commensurability precision tau (90%% interval %.3g to %.3g); larger = control log-odds pulled harder toward the external log-odds; not a 0-1 weight",
                                      tau_q[[1]], tau_q[[3]])),
         conflict_diagnostics = c(list(tau_posterior_median = unname(tau_q[[2]]), tau_posterior_q05 = unname(tau_q[[1]]), tau_posterior_q95 = unname(tau_q[[3]]),
                                       tau_prior = if (tau_fixed > 0) list(fixed = tau_fixed) else tau_prior,
                                       logit_gap_posterior_mean = mean(draws$alpha_c - draws$alpha_ext),
                                       p_external_posterior_mean = mean(draws$p_external),
                                       n_external_pooled = sum(hc$n), n_historical_studies = hc$H), extra_diag),
         prior_description = sprintf("commensurate prior: alpha_c ~ N(alpha_ext, 1/tau), %s; external controls from %d stud%s pooled into one cohort; treatment effect not borrowed",
                                     if (tau_fixed > 0) sprintf("tau fixed at %g", tau_fixed) else sprintf("tau ~ Gamma(shape %g, rate %g)", tau_prior$shape, tau_prior$rate),
                                     hc$H, if (hc$H == 1) "y" else "ies")),
       mc_se_mean_rd = mcse_mean_chains(cd$risk_difference, attr(chain_draws, "chains") %||% extra_diag$chains),
       n_draws = if (!is.null(extra_diag$chains)) as.integer(extra_diag$chains * (extra_diag$iter - extra_diag$warmup)),
       engine = engine)
}

# Fit the Stan program on counts. Used by the reference engine and, with n_h = 0 or tau_fixed > 0, by the reference checks.
commensurate_fit_counts <- function(n_c, x_c, n_t, x_t, n_h, x_h, pr, seed) {
  mc <- pr$mcmc
  chains <- as.integer(mc$chains %||% 4); iter <- as.integer(mc$iter %||% 3000); warmup <- as.integer(mc$warmup %||% 1000)
  stan_data <- list(n_c = n_c, x_c = x_c, n_t = n_t, x_t = x_t, n_h = n_h, x_h = x_h,
                    mu0 = pr$baseline_prior$mean, sd0 = pr$baseline_prior$sd, sd_trt = pr$trt_prior$sd,
                    tau_a = pr$tau_prior$shape, tau_b = pr$tau_prior$rate, tau_fixed = pr$tau_fixed)
  mod <- commensurate_stan_model()
  fit <- suppressWarnings(rstan::sampling(mod, data = stan_data, chains = chains, iter = iter, warmup = warmup, seed = seed,
                                          refresh = 0, control = list(adapt_delta = mc$adapt_delta %||% 0.99, max_treedepth = mc$max_treedepth %||% 12)))
  pars <- c("p_control", "p_treatment", "p_external", "risk_difference", "tau", "alpha_c", "alpha_ext", "beta_trt")
  draws <- as.data.frame(rstan::extract(fit, pars = pars, permuted = TRUE))
  chain_draws <- stan_draws_by_chain(fit, c("p_control", "p_treatment", "risk_difference"))
  sm <- rstan::summary(fit, pars = c("alpha_c", "alpha_ext", "beta_trt", "tau"))$summary
  sp <- rstan::get_sampler_params(fit, inc_warmup = FALSE)
  diag <- list(max_rhat = max(sm[, "Rhat"], na.rm = TRUE), min_n_eff = min(sm[, "n_eff"], na.rm = TRUE),
               divergent_transitions = sum(sapply(sp, function(m) sum(m[, "divergent__"]))),
               max_treedepth_hits = sum(sapply(sp, function(m) sum(m[, "treedepth__"] >= (mc$max_treedepth %||% 12)))),
               chains = chains, iter = iter, warmup = warmup, draws_retained = as.integer(chains * (iter - warmup)))
  list(draws = draws, diag = diag, chain_draws = chain_draws)
}

# Draws of the scalar parameters `pars` in chain order (chain 1's iterations, then chain 2's, ...), with the number of
# chains as attribute "chains": extract(permuted = TRUE) shuffles them, and the MCMC standard error of a decision
# probability needs the order. Same draws, so the same shares.
stan_draws_by_chain <- function(fit, pars) {
  arr <- rstan::extract(fit, pars = pars, permuted = FALSE)
  structure(setNames(lapply(pars, function(p) as.vector(arr[, , p])), pars), chains = dim(arr)[2])
}

# drop_external = TRUE (COMMENSURATE 1.2, 2026-10-31): the same model and priors with the external likelihood removed
# (n_h = 0), the commensurate analysis's own no-borrowing reference (the zero-borrowing end of the Track-S ladder,
# docs/design/BENCHMARK_TRACK_S_BINARY.md). It is not the literal tau -> 0 limit, whose flat logit prior on the current
# control can leave the posterior improper when every control outcome is 0 or 1; with tau fixed the current control
# log-odds keeps the proper prior N(mu0, sd0^2 + 1 / tau).
engine_commensurate_rstan <- function(dataset, params, estimand, execution, rules = list()) {
  if (is_continuous(dataset)) return(engine_commensurate_normal(dataset, params, estimand, execution, rules))  # 23_engines_continuous_stage3.R
  eng <- params$engine %||% "psborrow2"
  if (identical(eng, "psborrow2")) return(engine_commensurate_psborrow2(dataset, params, estimand, execution, rules))  # the default engine
  if (!identical(eng, "rstan")) stop(sprintf("COMMENSURATE engine '%s' has no binary-endpoint path; use 'psborrow2' (the default) or 'rstan'", eng), call. = FALSE)
  hc <- hist_counts(dataset)
  if (hc$H == 0) stop("COMMENSURATE requires at least one historical study")
  pr <- commensurate_params(params)
  if (pr$trt_prior$mean != 0)
    stop(sprintf("engine 'rstan' (reference) centres the treatment prior at 0 (commensurate_logit.stan); trt_prior mean %g needs the default engine", pr$trt_prior$mean), call. = FALSE)
  drop <- pr$drop_external
  f <- commensurate_fit_counts(dataset$current$control$n, dataset$current$control$x, dataset$current$treatment$n, dataset$current$treatment$x,
                               if (drop) 0 else sum(hc$n), if (drop) 0 else sum(hc$x), pr, execution$seed)
  if (drop) f$diag$external_likelihood <- "dropped (drop_external): no borrowing, the external data are not used"
  out <- commensurate_summarise(f$draws, dataset, estimand, execution, rules,
                                engine_meta("rstan", "rstan", "sampling(commensurate_logit.stan)"), pr$tau_prior, pr$tau_fixed, hc, f$diag, f$chain_draws)
  if (drop) out$borrowing$prior_description <- paste0(out$borrowing$prior_description, "; external likelihood DROPPED (drop_external): no borrowing")
  out$warnings <- c(commensurate_zero_events_warning(dataset), commensurate_reference_warning(dataset, pr, "rstan"), mcmc_warnings(f$diag))
  out
}
