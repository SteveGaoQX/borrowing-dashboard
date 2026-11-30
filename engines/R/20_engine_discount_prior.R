# Bayesian discount prior (Haddad et al. 2017; bayesDP::bdpbinomial with method = "fixed").
# A power prior on the POOLED historical controls whose exponent alpha is chosen by a stochastic comparison of the
# current and historical control rates:
#   p_hat = 2 * min{ P(theta_c < theta_h), P(theta_c > theta_h) }   under independent Beta posteriors
#   alpha = alpha_max * F(p_hat),  F = Weibull cdf (shape 3, scale 0.135 by default), scaled Weibull, or identity
#   control posterior = Beta(a + x_c + alpha y0,  b + n_c - x_c + alpha (n0 - y0))
# The treatment arm is never borrowed. bayesDP's method = "mc" (one alpha per posterior draw) is a different estimator
# and is not implemented; the bayesDP engine below runs method = "fixed" and is the cross-check.
# Continuous endpoint: engine_discount_prior_normal (23_engines_continuous_stage3.R); bdpnormal is cross-checked in the tests.

discount_params <- function(params) {
  list(discount_function = params$discount_function %||% "weibull",
       alpha_max = params$alpha_max %||% 1,
       weibull_shape = params$weibull_shape %||% 3,
       weibull_scale = params$weibull_scale %||% 0.135,
       fix_alpha = isTRUE(params$fix_alpha),
       p_hat_method = params$p_hat_method %||% "exact",
       number_mcmc = as.integer(params$number_mcmc %||% 10000))
}

# P(theta_c < theta_h) for independent theta_c ~ Beta(a_c, b_c), theta_h ~ Beta(a_h, b_h), by quadrature.
discount_p_less_exact <- function(a_c, b_c, a_h, b_h) {
  integrate(function(t) pbeta(t, a_c, b_c) * dbeta(t, a_h, b_h), 0, 1, rel.tol = 1e-10, subdivisions = 1000L)$value
}

discount_alpha <- function(p_hat, discount_function, alpha_max, weibull_shape, weibull_scale) {
  switch(discount_function,
         weibull = alpha_max * pweibull(p_hat, shape = weibull_shape, scale = weibull_scale),
         scaledweibull = alpha_max * pweibull(p_hat, shape = weibull_shape, scale = weibull_scale) / pweibull(1, shape = weibull_shape, scale = weibull_scale),
         identity = alpha_max * p_hat,
         stop("discount_function must be weibull, scaledweibull or identity"))
}

discount_counts <- function(dataset, estimand) {
  hc <- hist_counts(dataset)
  if (hc$H == 0) stop("DISCOUNT_PRIOR requires at least one historical study")
  cp <- estimand$control_vague_prior
  list(hc = hc, cp = cp, xc = dataset$current$control$x, nc = dataset$current$control$n, y0 = sum(hc$x), n0 = sum(hc$n))
}

engine_discount_prior <- function(dataset, params, estimand, execution, rules = list()) {
  if (is_continuous(dataset)) return(engine_discount_prior_normal(dataset, params, estimand, execution, rules))  # 23_engines_continuous_stage3.R
  pr <- discount_params(params); d <- discount_counts(dataset, estimand); cp <- d$cp
  a_c <- cp$a + d$xc; b_c <- cp$b + d$nc - d$xc; a_h <- cp$a + d$y0; b_h <- cp$b + d$n0 - d$y0
  if (identical(pr$p_hat_method, "exact")) {
    p_less <- discount_p_less_exact(a_c, b_c, a_h, b_h)
  } else if (identical(pr$p_hat_method, "monte_carlo")) {
    set.seed(execution$seed)
    p_less <- mean(rbeta(pr$number_mcmc, a_c, b_c) < rbeta(pr$number_mcmc, a_h, b_h))
  } else stop("p_hat_method must be exact or monte_carlo")
  p_hat <- 2 * min(p_less, 1 - p_less)
  alpha <- if (pr$fix_alpha) pr$alpha_max else discount_alpha(p_hat, pr$discount_function, pr$alpha_max, pr$weibull_shape, pr$weibull_scale)
  a_prior <- cp$a + alpha * d$y0; b_prior <- cp$b + alpha * (d$n0 - d$y0)
  out <- assemble_from_control_mixture(1, a_prior + d$xc, b_prior + d$nc - d$xc, dataset, estimand, execution, rules)
  out$borrowing <- list(
    prior_ess = list(list(value = a_prior + b_prior, definition = "beta_a_plus_b",
                          note = "initial Beta(a,b) plus alpha-weighted pooled historical sample size")),
    weight = list(value = alpha, definition = "discount_alpha",
                  note = sprintf("alpha = alpha_max x %s(p_hat); p_hat = 2 min{P(theta_c < theta_h), P(theta_c > theta_h)} = %.4f under independent Beta posteriors; data-dependent, not a prespecified a0%s",
                                 pr$discount_function, p_hat, if (pr$fix_alpha) " (fix_alpha: alpha held at alpha_max)" else "")),
    conflict_diagnostics = list(p_less = p_less, p_hat_two_sided = p_hat, discount_function = pr$discount_function, alpha_max = pr$alpha_max,
                                weibull_shape = pr$weibull_shape, weibull_scale = pr$weibull_scale, fix_alpha = pr$fix_alpha, p_hat_method = pr$p_hat_method,
                                historical_pooled = list(x = d$y0, n = d$n0, studies = d$hc$H)),
    prior_description = sprintf("control prior Beta(%.4g, %.4g) = Beta(%g, %g) x pooled historical likelihood^alpha, alpha = %.4f from p_hat = %.4f",
                                a_prior, b_prior, cp$a, cp$b, alpha, p_hat),
    control_prior_mixture = list(list(weight = 1, a = a_prior, b = b_prior, component = "discount_power_prior")))
  out$warnings <- character()
  out$engine <- engine_meta("analytic", "borrowengines", "engine_discount_prior")
  out
}

# Cross-check engine: bayesDP's own implementation (Monte Carlo p_hat, method = "fixed"). Control draws only; the
# treatment arm is assembled from our estimand so both engines compare like with like.
engine_discount_prior_bayesdp <- function(dataset, params, estimand, execution, rules = list()) {
  if (is_continuous(dataset)) stop("the bayesDP engine is binary only; use engine 'analytic' for a continuous endpoint", call. = FALSE)
  need_package("bayesDP")
  pr <- discount_params(params); d <- discount_counts(dataset, estimand); cp <- d$cp
  set.seed(execution$seed)
  fit <- suppressWarnings(bayesDP::bdpbinomial(
    y_t = dataset$current$treatment$x, N_t = dataset$current$treatment$n, y_c = d$xc, N_c = d$nc, y0_c = d$y0, N0_c = d$n0,
    discount_function = pr$discount_function, alpha_max = pr$alpha_max, fix_alpha = pr$fix_alpha, a0 = cp$a, b0 = cp$b,
    number_mcmc = pr$number_mcmc, weibull_scale = pr$weibull_scale, weibull_shape = pr$weibull_shape, method = "fixed"))
  pc <- as.numeric(fit$posterior_control$posterior)
  alpha <- as.numeric(fit$posterior_control$alpha_discount); p_hat <- as.numeric(fit$posterior_control$p_hat)
  out <- assemble_from_control_draws(pc, dataset, estimand, execution, rules, basis = "monte_carlo")   # bayesDP draws the Beta posterior with rbeta()
  a_prior <- cp$a + alpha * d$y0; b_prior <- cp$b + alpha * (d$n0 - d$y0)
  out$borrowing <- list(
    prior_ess = list(list(value = a_prior + b_prior, definition = "beta_a_plus_b", note = "initial Beta(a,b) plus alpha-weighted pooled historical sample size")),
    weight = list(value = alpha, definition = "discount_alpha", note = sprintf("bayesDP bdpbinomial(method = 'fixed'): p_hat = %.4f (Monte Carlo, %d draws)", p_hat, pr$number_mcmc)),
    conflict_diagnostics = list(p_hat_two_sided = p_hat, discount_function = pr$discount_function, alpha_max = pr$alpha_max,
                                weibull_shape = pr$weibull_shape, weibull_scale = pr$weibull_scale, fix_alpha = pr$fix_alpha, p_hat_method = "monte_carlo",
                                historical_pooled = list(x = d$y0, n = d$n0, studies = d$hc$H)),
    prior_description = sprintf("bayesDP discount prior: control prior Beta(%.4g, %.4g), alpha = %.4f", a_prior, b_prior, alpha),
    control_prior_mixture = list(list(weight = 1, a = a_prior, b = b_prior, component = "discount_power_prior")))
  out$warnings <- character()
  out$engine <- engine_meta("bayesDP", "bayesDP", "bdpbinomial(method = 'fixed')")
  out
}
