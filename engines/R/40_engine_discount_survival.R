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
#   log HR       the platform's proportional-hazards working model with this control prior (as PP_FIXED's analytic engine with a0 = alpha),
#                so it means the same as every other method's log HR on the comparison page; bayesDP's own two-arm
#                effect (per draw, the interval log hazard ratios averaged with weights 1 / their variance across draws,
#                no PH model) is reported in conflict_diagnostics$bayesdp_log_hr
# The draws come from bayesDP 1.3.9 itself: its internal posterior_survival() (what bdpsurvival calls once per arm, treatment
# first) on one row per interval with the dataset's events and exposure, and bdp_survival_effect() for its log HR. With
# the same seed, priors and number_mcmc the draws equal bdpsurvival's on the patient-level data (test-discount-survival.R).
# Only bayesDP 1.3.9 is accepted: 1.3.8 adds the baseline prior alpha extra times in the survival posterior.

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

discount_bayesdp <- function() {
  if (!requireNamespace("bayesDP", quietly = TRUE)) stop("DISCOUNT_PRIOR on a survival endpoint needs the R package bayesDP 1.3.9", call. = FALSE)
  v <- as.character(utils::packageVersion("bayesDP"))
  if (!identical(v, "1.3.9")) stop(sprintf("DISCOUNT_PRIOR on a survival endpoint needs bayesDP 1.3.9 (installed: %s; 1.3.8's survival posterior is wrong)", v), call. = FALSE)
  asNamespace("bayesDP")
}

# One arm's interval summaries in the layout bayesDP's internal functions read (interval index, events, exposure)
discount_bdp_rows <- function(r, E) data.frame(interval = seq_along(r), status = r, exposure = E)

# bdpsurvival(method = "fixed") for a two-arm trial on interval summaries; returns the first nd draws of both arms' log
# hazards, the comparison, alpha and bayesDP's log HR draws.
discount_surv_draws <- function(pr, vague, tp, cc, tt, r0, E0, nd, seed, breaks) {
  ns <- discount_bayesdp()
  M <- as.integer(max(pr$number_mcmc, nd))
  arm <- function(S, S0, prior) ns$posterior_survival(S = S, S0 = S0, surv_time = NULL, discount_function = pr$discount_function,
                                                       alpha_max = pr$alpha_max, fix_alpha = pr$fix_alpha, a0 = prior$shape, b0 = prior$rate,
                                                       number_mcmc = M, weibull_shape = pr$weibull_shape, weibull_scale = pr$weibull_scale,
                                                       breaks = breaks, arm2 = TRUE, method = "fixed")
  set.seed(seed)
  trt <- arm(discount_bdp_rows(tt$r, tt$E), NULL, tp)
  ctl <- arm(discount_bdp_rows(cc$r, cc$E), discount_bdp_rows(r0, E0), vague)
  bl <- tryCatch(drop(ns$bdp_survival_effect(trt, ctl)), error = function(e) NULL)
  # the direction bayesDP's two-sided p_hat folds away, from the same comparison draws it used (no new draws):
  # q = P(weighted historical minus current log hazard > 0), interval weights proportional to 1 / log-Gamma variance
  v <- trigamma(vague$shape + cc$r) + trigamma(vague$shape + r0); w <- min(v) / v; w <- w / sum(w)
  contrast <- drop((ctl$prior_log_hazard - ctl$posterior_flat_log_hazard) %*% w)
  q <- mean(contrast > 0) + 0.5 * mean(contrast == 0)
  keep <- seq_len(nd)
  list(log_lt = trt$posterior_log_hazard[keep, , drop = FALSE], log_lc = ctl$posterior_log_hazard[keep, , drop = FALSE],
       cmp = list(p_hat = ctl$p_hat, q = q, weights = w), alpha = ctl$alpha_discount, number_mcmc = M,
       prior = list(shape = vague$shape + ctl$alpha_discount * r0, rate = vague$rate + ctl$alpha_discount * E0),
       bayesdp_log_hr = if (!is.null(bl)) bl[keep])
}

# One arm's survival or RMST at t* against a threshold, without the rounding of S = exp(-H) to 1 (or RMST to t*) when
# the cumulative hazard is tiny (no events under a flat prior). Gamma hazards are strictly positive, so 0 < S < 1 and
# 0 < RMST < t*: thresholds at or outside that support are decided exactly. Inside it, draws whose value rounds to the
# upper end are decided on the log scale: S < c  <=>  log H > log(-log c), and RMST < c  <=>  t* - RMST > t* - c with
# t* - RMST = sum_k lambda_k c_k to first order (c_k as in discount_rmst_sign).
discount_arm_rule <- function(log_l, quantity, threshold, direction, t, b) {
  rmst <- startsWith(quantity, "rmst_")
  top <- if (rmst) t else 1
  less <- identical(direction, "less")
  if (threshold >= top) return(rep(less, nrow(log_l)))
  if (threshold <= 0) return(rep(!less, nrow(log_l)))
  v <- if (rmst) rmst_at(exp(log_l), t, b) else surv_at(exp(log_l), t, b)
  hit <- if (less) v < threshold else v > threshold
  edge <- which(v >= top)
  if (length(edge)) {
    lo <- head(b, -1)
    w <- if (rmst) ifelse(t > lo, (pmin(b[-1], t) - lo)^2 / 2 + (b[-1] - lo) * pmax(0, t - b[-1]), 0) else pmax(0, pmin(b[-1], t) - lo)
    keep <- w > 0
    m <- log_l[edge, keep, drop = FALSE] + rep(log(w[keep]), each = length(edge)); mx <- apply(m, 1, max)
    lg <- ifelse(is.finite(mx), mx + log(rowSums(exp(m - mx))), -Inf)     # log H(t*), or log(t* - RMST) to first order;
                                                                          # -Inf where every Gamma draw underflowed to 0
    below <- lg > (if (rmst) log(t - threshold) else log(-log(threshold)))  # the value is below the threshold
    hit[edge] <- if (less) below else !below
  }
  hit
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
  b <- surv_breaks(dataset)
  dr <- discount_surv_draws(pr, vague, tp, cc, tt, r0, E0, nd, execution$seed, breaks = b[-c(1, length(b))])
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
    q <- as.character(r$quantity)
    if (q %in% c("survival_treatment", "survival_control", "rmst_treatment", "rmst_control")) {
      top <- if (startsWith(q, "rmst_")) out$survival$t_star else 1
      if (r$threshold >= top || r$threshold <= 0) {   # outside (0, top), where Gamma hazards put every value: known exactly
        out$decision_probabilities[[j]] <- decision_entry(r, as.numeric(identical(r$direction, "less") == (r$threshold >= top)), "exact")
      } else {
        hit <- discount_arm_rule(if (endsWith(q, "_treatment")) dr$log_lt else dr$log_lc, q, r$threshold, r$direction, out$survival$t_star, b)
        p <- mean(hit)
        out$decision_probabilities[[j]] <- decision_entry(r, p, "monte_carlo", draws_probability_se(hit, p))
      }
    }
  }
  bl <- dr$bayesdp_log_hr
  level <- execution$credible_level %||% 0.95
  out$borrowing <- list(
    prior_ess = list(list(value = sum(prior$shape), definition = "gamma_shape_events",
                          note = "effective number of events of the control prior: the sum over intervals of the Gamma shapes (the ELIR ENE of a Gamma prior on the hazard)")),
    weight = list(value = alpha, definition = "discount_alpha",
                  note = if (pr$fix_alpha) sprintf("fix_alpha: alpha is held at alpha_max = %g, a prespecified power prior a0 that does not depend on the data (p_hat = %.4f is reported but not used)", pr$alpha_max, cmp$p_hat)
                         else sprintf("alpha = alpha_max x %s(p_hat); p_hat = 2 min(q, 1 - q) = %.4f, q = P(inverse-variance weighted mean of the interval log hazard differences, historical minus current, > 0) by Monte Carlo (%d draws, bayesDP 1.3.9 method = 'fixed'); data-dependent, not a prespecified a0",
                                      pr$discount_function, cmp$p_hat, dr$number_mcmc)),
    conflict_diagnostics = list(q = cmp$q, p_hat_two_sided = cmp$p_hat, interval_weights = I(cmp$weights),
                                discount_function = pr$discount_function, alpha_max = pr$alpha_max,
                                weibull_shape = pr$weibull_shape, weibull_scale = pr$weibull_scale, fix_alpha = pr$fix_alpha,
                                p_hat_method = "monte_carlo", number_mcmc = dr$number_mcmc, bayesdp_version = "1.3.9",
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
  out$engine <- engine_meta("analytic", "borrowengines", "engine_discount_prior_survival (bayesDP 1.3.9 posterior_survival, as bdpsurvival method = 'fixed')")
  out
}
