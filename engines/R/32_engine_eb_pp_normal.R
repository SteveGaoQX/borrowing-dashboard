# Gravestock & Held (2017), supplement A.3 equation (4), with A.1 posterior.
# One historical mean, known positive SEs, flat initial prior on the control mean.
eb_pp_normal_closed_form <- function(historical_mean, current_mean, historical_se, current_se) {
  inputs <- list(historical_mean, current_mean, historical_se, current_se)
  if (!all(vapply(inputs, function(x) is.numeric(x) && length(x) == 1L && is.finite(x), logical(1))))
    stop("Means and SEs must be finite numeric scalars")
  if (historical_se <= 0 || current_se <= 0)
    stop("SEs must be positive")
  vh <- historical_se^2
  vc <- current_se^2
  difference <- current_mean - historical_mean
  if (!all(is.finite(c(vh, vc, difference, difference^2, vh + vc))) || min(vh, vc) == 0)
    stop("Inputs exceed the supported floating-point range")
  delta <- if (difference^2 <= vh + vc) 1 else vh / (difference^2 - vc)
  historical_precision <- delta / vh
  current_precision <- 1 / vc
  posterior_variance <- 1 / (historical_precision + current_precision)
  historical_weight <- historical_precision / (historical_precision + current_precision)
  posterior_mean <- (1 - historical_weight) * current_mean + historical_weight * historical_mean
  if (!all(is.finite(c(delta, historical_precision, current_precision, posterior_variance, posterior_mean))) ||
      delta <= 0 || posterior_variance <= 0)
    stop("Inputs exceed the supported floating-point range")
  prior_sd <- sqrt(vh / delta)
  if (!is.finite(prior_sd) || prior_sd <= 0) stop("Prior SD exceeds the supported floating-point range")
  list(delta = delta, mean = posterior_mean, variance = posterior_variance,
       prior_mean = historical_mean, prior_sd = prior_sd)
}

engine_eb_pp_normal <- function(dataset, params, estimand, execution, rules = list()) {
  if (!is_continuous(dataset)) stop("Normal EB_PP requires a continuous endpoint")
  if (!identical(params$engine %||% "analytic", "analytic")) stop("Continuous EB_PP requires engine analytic")
  if (length(setdiff(names(params), c("engine", "initial_prior")))) stop("Unsupported continuous EB_PP parameter")
  if (!identical(params$initial_prior %||% "flat", "flat")) stop("Continuous EB_PP requires a flat initial prior")
  if (length(dataset$historical) != 1L) stop("Continuous EB_PP requires exactly one historical study")
  validation <- validate_dataset(dataset)
  if (!validation$ok) stop(paste(validation$errors, collapse = "; "))
  h <- hist_normal(dataset)
  cc <- arm_normal(dataset$current$control)
  fit <- eb_pp_normal_closed_form(h$mean, cc$mean, h$se, cc$se)
  out <- assemble_from_control_normal_mixture(1, fit$mean, sqrt(fit$variance),
      dataset, estimand, execution, rules, basis_control = "closed_form")
  # Flat baseline has zero precision. Do not subtract the plan's proper normal prior ESS.
  full_ess <- sigma_ref(dataset)^2 / h$se^2
  prior_ess <- fit$delta * full_ess
  predictive_sd <- sqrt(fit$prior_sd^2 + cc$se^2)
  lower <- pnorm(cc$mean, h$mean, predictive_sd)
  upper <- pnorm(cc$mean, h$mean, predictive_sd, lower.tail = FALSE)
  out$borrowing <- list(
    weight = list(value = fit$delta, definition = "eb_marginal_mle_delta"),
    prior_ess = list(list(value = prior_ess, definition = "normal_precision_sigma_ref")),
    prior_description = "Single-history normal EB power prior; flat initial control prior; equation (4) plug-in delta",
    control_prior_mixture = list(list(weight = 1, mean = fit$prior_mean, sd = fit$prior_sd, component = "eb_power_prior")),
    comparison = list(prior_ess_elir = prior_ess, vague_prior_ess_elir = 0,
      full_pooling_ess_elir = full_ess, borrowed_ess = prior_ess, borrowed_fraction = fit$delta,
      historical_n_total = h$n, sigma_ref = sigma_ref(dataset),
      prior_predictive = list(mean_control = cc$mean, se_control = cc$se, expected_mean = h$mean,
        p_lower = lower, p_upper = upper, p_two_sided = min(1, 2 * min(lower, upper)),
        definition = "Plug-in predictive tails after estimating delta from current data; not an independent conflict test")),
    conflict_diagnostics = list(delta_hat = fit$delta, initial_prior = "flat", historical_se = h$se, current_se = cc$se))
  out$warnings <- "Control initial prior is flat by method definition; estimand.control_vague_prior is not used. Delta estimation uncertainty is not propagated."
  out$engine <- engine_meta("analytic", "borrowengines", "engine_eb_pp_normal")
  out
}
