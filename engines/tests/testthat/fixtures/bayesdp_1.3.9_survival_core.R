# bayesDP 1.3.9 (CRAN, 2026-11-24; GPL-3, authors Balcome, Musgrove, Haddad), R/bdpsurvival.R lines 594-740: the survival
# posterior, the method = 'fixed' / 'mc' comparison and the two-arm log hazard ratio, unchanged. The installed bayesDP is 1.3.8,
# whose survival code has the errors the maintainer fixed in 1.3.9 (upstream issues 16 and 17), so the tests source these
# functions into an environment whose parent is the installed namespace (alpha_discount is unchanged) and call them on
# per-interval summaries. Reference for test-discount-survival.R only; not sourced by the engines.

posterior_survival <- function(S, S0, surv_time, discount_function,
                               alpha_max, fix_alpha, a0, b0,
                               number_mcmc, weibull_shape, weibull_scale,
                               breaks, arm2, method) {
  nInt <- length(breaks) + 1L
  current <- bdp_survival_source(S, nInt, a0, b0, number_mcmc)
  historical <- bdp_survival_source(S0, nInt, a0, b0, number_mcmc)
  p_hat <- weight <- NULL

  if (!is.null(current) && !is.null(historical)) {
    p_hat <- bdp_survival_comparison(current, historical, surv_time, breaks, arm2, method)
    weight <- if (fix_alpha) alpha_max else alpha_discount(p_hat,
      discount_function = discount_function, alpha_max = alpha_max,
      weibull_shape = weibull_shape, weibull_scale = weibull_scale)

    posterior_log_hazard <- matrix(NA_real_, number_mcmc, nInt)
    for (j in seq_len(nInt)) {
      # Discount historical events and exposure; include the baseline prior once.
      posterior_log_hazard[, j] <- bdp_log_gamma(number_mcmc,
        a0 + current$events[j] + weight * historical$events[j],
        b0 + current$exposure[j] + weight * historical$exposure[j])
    }
  } else {
    source <- if (is.null(current)) historical else current
    posterior_log_hazard <- source$log_hazard
  }

  survival_draws <- function(log_hazard) {
    if (arm2 || is.null(log_hazard)) return(NULL)
    matrix(exp(-exp(bdp_log_cumulative_hazard(log_hazard, surv_time, breaks))), ncol = 1)
  }
  list(
    alpha_discount = weight,
    p_hat = p_hat,
    posterior_survival = survival_draws(posterior_log_hazard),
    posterior_flat_survival = survival_draws(current$log_hazard),
    prior_survival = survival_draws(historical$log_hazard),
    posterior_hazard = exp(posterior_log_hazard),
    posterior_flat_hazard = if (is.null(current)) NULL else exp(current$log_hazard),
    prior_hazard = if (is.null(historical)) NULL else exp(historical$log_hazard),
    posterior_log_hazard = posterior_log_hazard,
    posterior_flat_log_hazard = current$log_hazard,
    prior_log_hazard = historical$log_hazard
  )
}

# Separate Gamma posteriors for each source and interval.
bdp_survival_source <- function(data, nInt, a0, b0, n) {
  if (is.null(data)) return(NULL)
  events <- exposure <- shape <- rate <- numeric(nInt)
  log_hazard <- matrix(NA_real_, n, nInt)
  for (j in seq_len(nInt)) {
    rows <- as.integer(data$interval) == j
    events[j] <- sum(data$status[rows])
    exposure[j] <- sum(data$exposure[rows])
    shape[j] <- a0 + events[j]
    rate[j] <- b0 + exposure[j]
    log_hazard[, j] <- bdp_log_gamma(n, shape[j], rate[j])
  }
  list(events = events, exposure = exposure, shape = shape, rate = rate,
    log_hazard = log_hazard)
}

# For a < 1, Gamma(a, 1) = Gamma(a + 1, 1) * U^(1/a), independently.
# Work on the log scale so small hazards need no artificial positive offset.
bdp_log_gamma <- function(n, shape, rate) {
  if (any(!is.finite(shape) | shape <= 0) || any(!is.finite(rate) | rate <= 0)) {
    stop("Gamma shapes and rates must be positive and finite.", call. = FALSE)
  }
  shape <- rep_len(shape, n)
  rate <- rep_len(rate, n)
  small <- shape < 1
  draws <- log(rgamma(n, shape + small, rate = 1)) - log(rate)
  draws[small] <- draws[small] + log(stats::runif(sum(small))) / shape[small]
  if (any(!is.finite(draws))) {
    stop("Log-Gamma draws exceed numerical precision; use less extreme prior parameters.", call. = FALSE)
  }
  draws
}

# Sum positive quantities while retaining their logarithms.
bdp_log_sum_exp <- function(x) {
  if (!is.matrix(x)) x <- matrix(x, nrow = 1)
  largest <- apply(x, 1, max)
  largest + log(rowSums(exp(sweep(x, 1, largest, "-"))))
}

bdp_interval_lengths <- function(time, breaks) {
  pmax(0, pmin(time, c(breaks, Inf)) - c(0, breaks))
}

bdp_log_cumulative_hazard <- function(log_hazard, time, breaks) {
  lengths <- bdp_interval_lengths(time, breaks)
  active <- lengths > 0
  bdp_log_sum_exp(sweep(log_hazard[, active, drop = FALSE],
    2, log(lengths[active]), "+"))
}

# Comparisons use separate current and historical posteriors, within one arm.
bdp_survival_comparison <- function(current, historical, time, breaks, arm2, method) {
  if (arm2) {
    variance <- trigamma(current$shape) + trigamma(historical$shape)
    if (any(!is.finite(variance) | variance <= 0)) {
      stop("Log-hazard variances exceed numerical precision; use less extreme prior shapes.", call. = FALSE)
    }
    # Rescaling inverse variances avoids overflow without changing the weights.
    weights <- min(variance) / variance
    weights <- weights / sum(weights)
    contrast <- drop((historical$log_hazard - current$log_hazard) %*% weights)
    standard_error <- sqrt(min(variance) / sum(min(variance) / variance))
    Z <- abs(contrast) / standard_error
  } else {
    logH <- bdp_log_cumulative_hazard(current$log_hazard, time, breaks)
    logH0 <- bdp_log_cumulative_hazard(historical$log_hazard, time, breaks)
    # Survival is higher when cumulative hazard is smaller. Comparing log H
    # also distinguishes draws whose survival probabilities round to 0 or 1.
    contrast <- logH0 - logH
    lengths <- bdp_interval_lengths(time, breaks)
    active <- lengths > 0
    log_variance <- bdp_log_sum_exp(c(
      log(current$shape[active]) + 2 * (log(lengths[active]) - log(current$rate[active])),
      log(historical$shape[active]) + 2 * (log(lengths[active]) - log(historical$rate[active]))))
    Z <- abs(exp(logH - log_variance / 2) - exp(logH0 - log_variance / 2))
  }
  if (method == "fixed") {
    # Split numerical ties equally between the two directions.
    q <- mean(contrast > 0) + 0.5 * mean(contrast == 0)
    return(2 * min(q, 1 - q))
  }
  2 * pnorm(Z, lower.tail = FALSE)
}

# The augmented treatment effect still uses empirical variances across draws,
# since draw-specific borrowing produces a mixture rather than one Gamma law.
bdp_survival_effect <- function(treatment, control) {
  log_hazard <- function(arm) {
    if (!is.null(arm$posterior_log_hazard)) return(arm$posterior_log_hazard)
    log(arm$posterior_hazard) # Fits saved before log hazards were retained.
  }
  contrast <- log_hazard(treatment) - log_hazard(control)
  variance <- apply(contrast, 2, var)
  if (any(!is.finite(variance) | variance <= 0)) {
    stop("Cannot estimate the log hazard ratio: interval variances must be positive and finite.", call. = FALSE)
  }
  weights <- min(variance) / variance
  contrast %*% (weights / sum(weights))
}
