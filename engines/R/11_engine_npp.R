# Normalized power prior with a0 ~ Beta(c, d), common a0 across historical studies.
# For binomial data the normalizing constant is analytic, so the a0 posterior is a 1-D density:
#   p(a0 | D) ∝ Beta(a0; c, d) * B(a + a0 Sx + xc, b + a0 Sf + nc - xc) / B(a + a0 Sx, b + a0 Sf)
# and p_c | a0, D ~ Beta(a + a0 Sx + xc, b + a0 Sf + nc - xc). We integrate on a midpoint grid.
engine_npp_quadrature <- function(dataset, params, estimand, execution, rules = list()) {
  if (is_continuous(dataset)) return(engine_npp_quadrature_normal(dataset, params, estimand, execution, rules))  # 23_engines_continuous_stage3.R
  hc <- hist_counts(dataset)
  if (hc$H == 0) stop("NPP requires at least one historical study")
  ap <- params$a0_prior %||% list(dist = "beta", a = 1, b = 1)
  G <- as.integer(params$grid_size %||% 2001)
  cp <- estimand$control_vague_prior
  Sx <- sum(hc$x); Sf <- sum(hc$n - hc$x)
  xc <- dataset$current$control$x; nc <- dataset$current$control$n
  grid <- (seq_len(G) - 0.5) / G
  lp <- dbeta(grid, ap$a, ap$b, log = TRUE) +
    lbeta(cp$a + grid * Sx + xc, cp$b + grid * Sf + nc - xc) -
    lbeta(cp$a + grid * Sx, cp$b + grid * Sf)
  w <- exp(lp - max(lp)); w <- w / sum(w)
  a_i <- cp$a + grid * Sx + xc
  b_i <- cp$b + grid * Sf + nc - xc
  a0_mean <- sum(w * grid)
  a0_sd <- sqrt(sum(w * grid^2) - a0_mean^2)
  a0_median <- grid[which(cumsum(w) >= 0.5)[1]]
  out <- assemble_from_control_mixture(w, a_i, b_i, dataset, estimand, execution, rules, basis_control = "quadrature")
  out$borrowing <- list(
    prior_ess = list(list(value = cp$a + cp$b + a0_mean * sum(hc$n), definition = "beta_a_plus_b",
                          note = "evaluated at the posterior mean of a0; approximation, the NPP prior is a continuous mixture")),
    weight = list(value = a0_mean, definition = "a0_posterior_mean",
                  note = sprintf("a0 ~ Beta(%g, %g) prior; posterior median %.4g, sd %.4g", ap$a, ap$b, a0_median, a0_sd)),
    conflict_diagnostics = list(a0_posterior_mean = a0_mean, a0_posterior_median = a0_median, a0_posterior_sd = a0_sd,
                                a0_prior_mean = ap$a / (ap$a + ap$b), grid_size = G),
    prior_description = sprintf("normalized power prior, a0 ~ Beta(%g, %g), initial Beta(%g, %g), %d historical studies pooled under a common a0",
                                ap$a, ap$b, cp$a, cp$b, hc$H),
    # effective control prior for the cross-method comparison: plug-in at the posterior mean of a0 (the exact NPP prior
    # is a continuous mixture over a0; the plug-in is what the ESS note above already uses)
    control_prior_mixture = list(list(weight = 1, a = cp$a + a0_mean * Sx, b = cp$b + a0_mean * Sf, component = "npp_plug_in_a0_posterior_mean")))
  out$engine <- engine_meta("quadrature", "borrowengines", "engine_npp_quadrature")
  out
}
