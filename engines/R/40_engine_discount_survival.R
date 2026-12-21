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
#   log HR       the platform's proportional-hazards working model with this control prior (as PP_FIXED with a0 = alpha),
#                so it means the same as every other method's log HR on the comparison page; bayesDP's own two-arm
#                effect (per draw, the interval log hazard ratios averaged with weights 1 / their variance across draws,
#                no PH model) is reported in conflict_diagnostics$bayesdp_log_hr
# Random numbers in bayesDP's order (treatment, then the control's current and historical comparison draws, then the
# control posterior) with its log-Gamma sampler, so that with number_mcmc = n_draws and the same priors the draws equal
# bdpsurvival's (discount_surv_draws; checked draw for draw in test-discount-survival.R against the 1.3.9 source).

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

# The draws of bdpsurvival(method = "fixed") for a two-arm trial: log hazards of both arms (nd x K), the comparison, alpha
# and bayesDP's weighted log HR draws.
discount_surv_draws <- function(pr, vague, tp, cc, tt, r0, E0, nd, seed) {
  set.seed(seed)
  log_lt <- discount_log_gamma_matrix(nd, tp$shape + tt$r, tp$rate + tt$E)
  cmp <- discount_surv_p_hat(list(shape = vague$shape + cc$r, rate = vague$rate + cc$E),
                             list(shape = vague$shape + r0, rate = vague$rate + E0), pr$number_mcmc)
  alpha <- if (pr$fix_alpha) pr$alpha_max else discount_alpha(cmp$p_hat, pr$discount_function, pr$alpha_max, pr$weibull_shape, pr$weibull_scale)
  prior <- list(shape = vague$shape + alpha * r0, rate = vague$rate + alpha * E0)
  log_lc <- discount_log_gamma_matrix(nd, prior$shape + cc$r, prior$rate + cc$E)
  d <- log_lt - log_lc
  v <- apply(d, 2, stats::var)
  bdp_lhr <- if (all(is.finite(v) & v > 0)) { w <- min(v) / v; drop(d %*% (w / sum(w))) }
  list(log_lt = log_lt, log_lc = log_lc, cmp = cmp, alpha = alpha, prior = prior, bayesdp_log_hr = bdp_lhr)
}

# RMST difference draws whose two RMSTs round to the same number (hazards so small that both equal t*, e.g. no events in
# either arm under a flat prior) are decided on the first-order term: RMST = t* - sum_k lambda_k c_k + O(lambda^2), with
# c_k = the integral over [0, t*] of the time spent in interval k, compared on the log scale.
discount_rmst_sign <- function(log_lt, log_lc, t, b) {
  d <- rmst_at(exp(log_lt), t, b) - rmst_at(exp(log_lc), t, b)
  tie <- which(d == 0)
  if (length(tie)) {
    lo <- head(b, -1); hi <- pmin(b[-1], t)
    c_k <- ifelse(t > lo, (hi - lo)^2 / 2 + (b[-1] - lo) * pmax(0, t - b[-1]), 0)
    keep <- c_k > 0
    lse <- function(m) { m <- m[, keep, drop = FALSE] + rep(log(c_k[keep]), each = nrow(m)); mx <- apply(m, 1, max); mx + log(rowSums(exp(m - mx))) }
    d[tie] <- lse(log_lc[tie, , drop = FALSE]) - lse(log_lt[tie, , drop = FALSE])
  }
  sign(d)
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
  dr <- discount_surv_draws(pr, vague, tp, cc, tt, r0, E0, nd, execution$seed)
  cmp <- dr$cmp; alpha <- dr$alpha; prior <- dr$prior
  lhr <- if (wants_log_hr(estimand, rules)) function() c(log_hr_gamma_quadrature(prior$shape, prior$rate, cc, tt, log_hr_prior(estimand), nd), list(basis = "quadrature")) else NULL
  out <- assemble_survival(exp(dr$log_lc), dataset, estimand, execution, rules, log_hr = lhr, treatment_hazards = exp(dr$log_lt))
  for (j in seq_along(rules)) {
    r <- rules[[j]]
    if (identical(as.character(r$quantity), "rmst_difference") && isTRUE(r$threshold == 0)) {
      sg <- discount_rmst_sign(dr$log_lt, dr$log_lc, out$survival$t_star, surv_breaks(dataset))
      hit <- if (identical(r$direction, "greater")) sg > 0 else sg < 0
      p <- mean(hit)
      out$decision_probabilities[[j]] <- decision_entry(r, p, "monte_carlo", draws_probability_se(hit, p))
    }
  }
  bl <- dr$bayesdp_log_hr
  level <- execution$credible_level %||% 0.95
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
                                historical_events = I(r0), historical_exposure = I(E0), n_historical_studies = hs$H,
                                bayesdp_log_hr = if (!is.null(bl)) list(mean = mean(bl), lower = unname(stats::quantile(bl, (1 - level) / 2)),
                                                                        upper = unname(stats::quantile(bl, 1 - (1 - level) / 2)), level = level,
                                                                        definition = "bayesDP's two-arm log hazard ratio: per draw, the interval log hazard ratios averaged with weights 1 / their variance across draws (no proportional-hazards model)")),
    prior_description = sprintf("control hazard of each of %d intervals ~ Gamma(%g + alpha r0_k, %g + alpha E0_k), the pooled historical controls' Poisson likelihood raised to alpha = %.4f (p_hat = %.4f); bayesDP 1.3.9 bdpsurvival(method = 'fixed')",
                                K, vague$shape, vague$rate, alpha, cmp$p_hat),
    control_prior_mixture = lapply(seq_len(K), function(k) list(weight = 1, shape = prior$shape[k], rate = prior$rate[k], interval = k, component = "discount_power_prior")),
    survival_ene = list(posterior = prior$shape + cc$r, reference = vague$shape + cc$r,
                        reference_label = "no borrowing: the control vague prior and the current control data (closed form)"))
  out$warnings <- c(if (hs$H > 1) sprintf("%d historical studies are pooled into one historical control (bayesDP has one historical data set)", hs$H))
  out$engine <- engine_meta("analytic", "borrowengines", "engine_discount_prior_survival (bayesDP 1.3.9 bdpsurvival method = 'fixed')")
  out
}
