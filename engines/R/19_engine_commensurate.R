# Commensurate prior (psborrow2 formulation): one precision tau ties the current control log-odds to the external
# control log-odds; the treatment effect is never borrowed. Primary engine: our own Stan program via rstan
# (compiled once, cached next to the .stan file). Cross-check engine: psborrow2 (CmdStan; runs wherever CmdStan is installed, e.g. Rockfish).
# Continuous endpoint: engine_commensurate_normal (23_engines_continuous_stage3.R; quadrature over tau, or Stan).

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

commensurate_params <- function(params) {
  list(baseline_prior = params$baseline_prior %||% list(dist = "normal", mean = 0, sd = 10),
       trt_prior = params$trt_prior %||% list(dist = "normal", mean = 0, sd = 10),
       tau_prior = params$tau_prior %||% list(dist = "gamma", shape = 0.001, rate = 0.001),
       tau_fixed = params$tau_fixed %||% 0,
       mcmc = params$mcmc %||% list())
}

commensurate_summarise <- function(draws, dataset, estimand, execution, rules, engine, tau_prior, tau_fixed, hc, extra_diag = list(), chain_draws = NULL) {
  # draws: data.frame with columns p_control, p_treatment, p_external, risk_difference, tau, alpha_c, alpha_ext, beta_trt.
  # chain_draws: p_control, p_treatment and risk_difference in chain order (extra_diag$chains chains stacked), for the
  # MCMC standard error of the decision probabilities; NULL when draws already are in chain order (psborrow2)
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
       mc_se_mean_rd = stats::sd(draws$risk_difference) / sqrt(nrow(draws)),
       engine = engine)
}

# Fit the Stan program on counts. Used by the engine and, with n_h = 0 or tau_fixed > 0, by the reference checks.
commensurate_fit_counts <- function(n_c, x_c, n_t, x_t, n_h, x_h, pr, seed) {
  mc <- pr$mcmc
  chains <- as.integer(mc$chains %||% 4); iter <- as.integer(mc$iter %||% 3000); warmup <- as.integer(mc$warmup %||% 1000)
  stan_data <- list(n_c = n_c, x_c = x_c, n_t = n_t, x_t = x_t, n_h = n_h, x_h = x_h,
                    mu0 = pr$baseline_prior$mean, sd0 = pr$baseline_prior$sd, sd_trt = pr$trt_prior$sd,
                    tau_a = pr$tau_prior$shape, tau_b = pr$tau_prior$rate, tau_fixed = pr$tau_fixed)
  mod <- commensurate_stan_model()
  fit <- suppressWarnings(rstan::sampling(mod, data = stan_data, chains = chains, iter = iter, warmup = warmup, seed = seed,
                                          refresh = 0, control = list(adapt_delta = mc$adapt_delta %||% 0.95, max_treedepth = mc$max_treedepth %||% 12)))
  pars <- c("p_control", "p_treatment", "p_external", "risk_difference", "tau", "alpha_c", "alpha_ext", "beta_trt")
  draws <- as.data.frame(rstan::extract(fit, pars = pars, permuted = TRUE))
  chain_draws <- stan_draws_by_chain(fit, c("p_control", "p_treatment", "risk_difference"))
  sm <- rstan::summary(fit, pars = c("alpha_c", "alpha_ext", "beta_trt", "tau"))$summary
  sp <- rstan::get_sampler_params(fit, inc_warmup = FALSE)
  diag <- list(max_rhat = max(sm[, "Rhat"], na.rm = TRUE), min_n_eff = min(sm[, "n_eff"], na.rm = TRUE),
               divergent_transitions = sum(sapply(sp, function(m) sum(m[, "divergent__"]))),
               max_treedepth_hits = sum(sapply(sp, function(m) sum(m[, "treedepth__"] >= (mc$max_treedepth %||% 12)))),
               chains = chains, iter = iter, warmup = warmup)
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
  hc <- hist_counts(dataset)
  if (hc$H == 0) stop("COMMENSURATE requires at least one historical study")
  pr <- commensurate_params(params)
  drop <- isTRUE(params$drop_external)
  f <- commensurate_fit_counts(dataset$current$control$n, dataset$current$control$x, dataset$current$treatment$n, dataset$current$treatment$x,
                               if (drop) 0 else sum(hc$n), if (drop) 0 else sum(hc$x), pr, execution$seed)
  if (drop) f$diag$external_likelihood <- "dropped (drop_external): no borrowing, the external data are not used"
  out <- commensurate_summarise(f$draws, dataset, estimand, execution, rules,
                                engine_meta("rstan", "rstan", "sampling(commensurate_logit.stan)"), pr$tau_prior, pr$tau_fixed, hc, f$diag, f$chain_draws)
  if (drop) out$borrowing$prior_description <- paste0(out$borrowing$prior_description, "; external likelihood DROPPED (drop_external): no borrowing")
  warns <- character()
  if (is.finite(f$diag$max_rhat) && f$diag$max_rhat > 1.05) warns <- c(warns, sprintf("max Rhat %.3f > 1.05", f$diag$max_rhat))
  if (f$diag$divergent_transitions > 0) warns <- c(warns, sprintf("%d divergent transitions", f$diag$divergent_transitions))
  if (f$diag$max_treedepth_hits > 0) warns <- c(warns, sprintf("%d iterations hit max treedepth", f$diag$max_treedepth_hits))
  out$warnings <- warns
  out
}

# psborrow2 engine (CmdStan). Expands counts to one row per patient as psborrow2 expects.
engine_commensurate_psborrow2 <- function(dataset, params, estimand, execution, rules = list()) {
  if (is_continuous(dataset)) stop("the psborrow2 engine is binary only; use engine 'quadrature' or 'rstan' for a continuous endpoint", call. = FALSE)
  need_package("psborrow2"); need_package("cmdstanr")
  hc <- hist_counts(dataset)
  if (hc$H == 0) stop("COMMENSURATE requires at least one historical study")
  pr <- commensurate_params(params)
  if (pr$tau_fixed > 0) stop("psborrow2 estimates tau; tau_fixed is only supported by the rstan engine")
  if (isTRUE(params$drop_external)) stop("drop_external is only supported by the rstan engine")
  mc <- pr$mcmc
  chains <- as.integer(mc$chains %||% 4); iter <- as.integer(mc$iter %||% 3000); warmup <- as.integer(mc$warmup %||% 1000)
  rows <- function(n, x, trt, ext) if (n > 0) data.frame(y = c(rep(1L, x), rep(0L, n - x)), trt = trt, ext = ext) else NULL
  df <- rbind(rows(dataset$current$control$n, dataset$current$control$x, 0L, 0L),
              rows(dataset$current$treatment$n, dataset$current$treatment$x, 1L, 0L),
              rows(sum(hc$n), sum(hc$x), 0L, 1L))
  dm <- psborrow2::create_data_matrix(df, outcome = "y", trt_flag_col = "trt", ext_flag_col = "ext")
  an <- psborrow2::create_analysis_obj(
    data_matrix = dm,
    outcome = psborrow2::outcome_bin_logistic("y", baseline_prior = psborrow2::prior_normal(pr$baseline_prior$mean, pr$baseline_prior$sd)),
    borrowing = psborrow2::borrowing_hierarchical_commensurate("ext", tau_prior = psborrow2::prior_gamma(pr$tau_prior$shape, pr$tau_prior$rate)),
    treatment = psborrow2::treatment_details("trt", psborrow2::prior_normal(pr$trt_prior$mean, pr$trt_prior$sd)),
    quiet = TRUE)
  fit <- psborrow2::mcmc_sample(an, iter_warmup = warmup, iter_sampling = iter - warmup, chains = chains, seed = execution$seed, verbose = FALSE)
  dr <- posterior::as_draws_df(fit$draws(c("alpha[1]", "alpha[2]", "beta_trt", "tau")))
  alpha_c <- dr[["alpha[1]"]]; alpha_ext <- dr[["alpha[2]"]]; beta <- dr[["beta_trt"]]
  draws <- data.frame(alpha_c = alpha_c, alpha_ext = alpha_ext, beta_trt = beta, tau = dr[["tau"]],
                      p_control = stats::plogis(alpha_c), p_treatment = stats::plogis(alpha_c + beta), p_external = stats::plogis(alpha_ext))
  draws$risk_difference <- draws$p_treatment - draws$p_control
  sm <- posterior::summarise_draws(dr, "rhat", "ess_bulk")
  diag <- list(max_rhat = max(sm$rhat, na.rm = TRUE), min_ess_bulk = min(sm$ess_bulk, na.rm = TRUE), chains = chains, iter = iter, warmup = warmup,
               cmdstan_version = tryCatch(as.character(cmdstanr::cmdstan_version()), error = function(e) NA_character_))
  out <- commensurate_summarise(draws, dataset, estimand, execution, rules,
                                engine_meta("psborrow2", "psborrow2", "create_analysis_obj/borrowing_hierarchical_commensurate/mcmc_sample"), pr$tau_prior, 0, hc, diag)
  out$warnings <- if (is.finite(diag$max_rhat) && diag$max_rhat > 1.05) sprintf("max Rhat %.3f > 1.05", diag$max_rhat) else character()
  out
}
