# Bayesian discount prior on a survival endpoint (DISCOUNT_PRIOR 1.2): bayesDP 1.3.9 bdpsurvival(method = "fixed") on the
# dataset's time intervals and per-interval summaries, control arm only (the treatment arm is never borrowed).
#   comparison   per interval k, separate posteriors of the current and the pooled historical control hazard,
#                Gamma(a + r_k, b + E_k) and Gamma(a + r0_k, b + E0_k) with Gamma(a, b) = the plan's control vague prior;
#                contrast = sum_k w_k (log lambda0_k - log lambda_k), w_k proportional to 1 / (trigamma(a + r_k) +
#                trigamma(a + r0_k)); q = P(contrast > 0) by Monte Carlo (ties split), p_hat = 2 min(q, 1 - q)
#   alpha        alpha_max x W(p_hat), W = Weibull cdf (shape 3, scale 0.135 by default), scaled Weibull or identity
#                (fix_alpha: alpha = alpha_max)
#   control      lambda_k ~ Gamma(a + r_k + alpha r0_k, b + E_k + alpha E0_k), a power prior on the pooled history
#   treatment    lambda_tk ~ Gamma(treatment_prior + r_tk, E_tk)
#   log HR       bayesDP's two-arm effect: per draw, the interval differences log lambda_tk - log lambda_k averaged with
#                weights proportional to 1 / their variance across draws (no proportional-hazards model)
# Random numbers in bayesDP's order (treatment, then the control's current and historical comparison draws, then the
# control posterior) with its log-Gamma sampler, so that with number_mcmc = n_draws and the same priors the draws equal
# bdpsurvival's (checked in test-discount-survival.R against the 1.3.9 source).

discount_surv_params <- function(params) {
  p <- discount_params(params)
  if (!identical(params$p_hat_method %||% "monte_carlo", "monte_carlo"))
    stop("DISCOUNT_PRIOR on a survival endpoint computes p_hat by Monte Carlo (bayesDP's method = 'fixed'); p_hat_method must be monte_carlo", call. = FALSE)
  p$p_hat_method <- "monte_carlo"
  p$number_mcmc <- as.integer(params$number_mcmc %||% 100000L)
  if (!is.finite(p$number_mcmc) || p$number_mcmc < 1000) stop("number_mcmc must be at least 1000", call. = FALSE)
  if (!identical(params$engine %||% "analytic", "analytic")) stop("survival DISCOUNT_PRIOR has only the analytic engine", call. = FALSE)
  p
}

# bayesDP 1.3.9 bdp_log_gamma: log of Gamma(shape, rate) draws; for a shape below 1, Gamma(a) = Gamma(a + 1) U^(1/a)
discount_log_gamma <- function(n, shape, rate) {
  shape <- rep_len(shape, n); rate <- rep_len(rate, n); small <- shape < 1
  draws <- log(rgamma(n, shape + small, rate = 1)) - log(rate)
  draws[small] <- draws[small] + log(stats::runif(sum(small))) / shape[small]
  if (any(!is.finite(draws))) stop("log-Gamma draws exceed numerical precision; use a less extreme vague prior", call. = FALSE)
  draws
}
discount_log_gamma_matrix <- function(n, shape, rate) vapply(seq_along(shape), function(k) discount_log_gamma(n, shape[k], rate[k]), numeric(n))

# p_hat of bdpsurvival(method = "fixed") for one arm of a two-arm trial
discount_surv_p_hat <- function(cur, hist, n) {
  lc <- discount_log_gamma_matrix(n, cur$shape, cur$rate)
  lh <- discount_log_gamma_matrix(n, hist$shape, hist$rate)
  v <- trigamma(cur$shape) + trigamma(hist$shape)
  if (any(!is.finite(v) | v <= 0)) stop("log-hazard variances exceed numerical precision; use a less extreme vague prior", call. = FALSE)
  w <- min(v) / v; w <- w / sum(w)
  contrast <- drop((lh - lc) %*% w)
  q <- mean(contrast > 0) + 0.5 * mean(contrast == 0)
  list(p_hat = 2 * min(q, 1 - q), q = q, weights = w)
}

engine_discount_prior_survival <- function(dataset, params, estimand, execution, rules = list()) {
  pr <- discount_surv_params(params)
  hs <- hist_surv(dataset)
  if (hs$H == 0) stop("DISCOUNT_PRIOR requires at least one historical study", call. = FALSE)
  vague <- need_gamma_prior(estimand$control_vague_prior, "estimand.control_vague_prior")
  tp <- need_gamma_prior(estimand$treatment_prior, "estimand.treatment_prior")
  cc <- arm_surv(dataset$current$control); tt <- arm_surv(dataset$current$treatment)
  r0 <- colSums(hs$r); E0 <- colSums(hs$E); K <- hs$K
  nd <- execution$n_draws

  set.seed(execution$seed)
  log_lt <- discount_log_gamma_matrix(nd, tp$shape + tt$r, tp$rate + tt$E)
  cmp <- discount_surv_p_hat(list(shape = vague$shape + cc$r, rate = vague$rate + cc$E),
                             list(shape = vague$shape + r0, rate = vague$rate + E0), pr$number_mcmc)
  alpha <- if (pr$fix_alpha) pr$alpha_max else discount_alpha(cmp$p_hat, pr$discount_function, pr$alpha_max, pr$weibull_shape, pr$weibull_scale)
  prior <- list(shape = vague$shape + alpha * r0, rate = vague$rate + alpha * E0)
  log_lc <- discount_log_gamma_matrix(nd, prior$shape + cc$r, prior$rate + cc$E)

  lhr <- if (wants_log_hr(estimand, rules)) {
    d <- log_lt - log_lc
    v <- apply(d, 2, stats::var)
    if (any(!is.finite(v) | v <= 0)) stop("cannot weight the interval log hazard ratios: their variances must be positive and finite", call. = FALSE)
    w <- min(v) / v
    list(draws = drop(d %*% (w / sum(w))), basis = "monte_carlo")
  }
  out <- assemble_survival(exp(log_lc), dataset, estimand, execution, rules, log_hr = lhr, treatment_hazards = exp(log_lt))
  if (!is.null(lhr)) {
    out$survival$log_hr$definition <- "bayesDP's two-arm log hazard ratio: per draw, the interval log hazard ratios log(lambda_t / lambda_c) averaged with weights proportional to 1 / their posterior variance (no proportional-hazards model; the arms' interval hazards are estimated separately)"
    out$survival$log_hr$prior <- NULL
  }
  out$borrowing <- list(
    prior_ess = list(list(value = sum(prior$shape), definition = "gamma_shape_events",
                          note = "effective number of events of the control prior: the sum over intervals of the Gamma shapes (the ELIR ENE of a Gamma prior on the hazard)")),
    weight = list(value = alpha, definition = "discount_alpha",
                  note = sprintf("alpha = alpha_max x %s(p_hat); p_hat = 2 min(q, 1 - q) = %.4f, q = P(inverse-variance weighted mean of the interval log hazard differences, historical minus current, > 0) by Monte Carlo (%d draws, bayesDP 1.3.9 method = 'fixed'); data-dependent, not a prespecified a0%s",
                                 pr$discount_function, cmp$p_hat, pr$number_mcmc, if (pr$fix_alpha) " (fix_alpha: alpha held at alpha_max)" else "")),
    conflict_diagnostics = list(q = cmp$q, p_hat_two_sided = cmp$p_hat, interval_weights = I(cmp$weights),
                                discount_function = pr$discount_function, alpha_max = pr$alpha_max,
                                weibull_shape = pr$weibull_shape, weibull_scale = pr$weibull_scale, fix_alpha = pr$fix_alpha,
                                p_hat_method = "monte_carlo", number_mcmc = pr$number_mcmc,
                                historical_events = I(r0), historical_exposure = I(E0), n_historical_studies = hs$H),
    prior_description = sprintf("control hazard of each of %d intervals ~ Gamma(%g + alpha r0_k, %g + alpha E0_k), the pooled historical controls' Poisson likelihood raised to alpha = %.4f (p_hat = %.4f); bayesDP 1.3.9 bdpsurvival(method = 'fixed')",
                                K, vague$shape, vague$rate, alpha, cmp$p_hat),
    control_prior_mixture = lapply(seq_len(K), function(k) list(weight = 1, shape = prior$shape[k], rate = prior$rate[k], interval = k, component = "discount_power_prior")),
    survival_ene = list(posterior = prior$shape + cc$r, reference = vague$shape + cc$r,
                        reference_label = "no borrowing: the control vague prior and the current control data (closed form)"))
  out$warnings <- c(if (hs$H > 1) sprintf("%d historical studies are pooled into one historical control (bayesDP has one historical data set)", hs$H))
  out$engine <- engine_meta("analytic", "borrowengines", "engine_discount_prior_survival (bayesDP 1.3.9 bdpsurvival method = 'fixed')")
  out
}
