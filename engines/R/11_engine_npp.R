# Normalized power prior with a0 ~ Beta(c, d), common a0 across historical studies.
# For binomial data the normalizing constant is analytic, so the a0 posterior is a 1-D density:
#   p(a0 | D) ∝ Beta(a0; c, d) * B(a + a0 Sx + xc, b + a0 Sf + nc - xc) / B(a + a0 Sx, b + a0 Sf)
# and p_c | a0, D ~ Beta(a + a0 Sx + xc, b + a0 Sf + nc - xc). a0 is integrated on the logit scale in two passes
# (npp_a0_nodes below). Until 2026-10-27 this was a midpoint grid in a0 with 2001 nodes, whose first node, 1/4002, is far
# above the posterior of a0 when a large history conflicts with the current data, so the grid forced borrowing.

# Nodes on [0, 1] and their log weights for the posterior of a0, given the log likelihood factor llik(a0). Pass 1 adds
# nodes across the bulk of the Beta prior, so that a concentrated prior cannot fall between the uniform nodes.
npp_a0_nodes <- function(llik, a, b, G) {
  U <- -stats::qlogis(1e-15)
  lu <- function(u) a * stats::plogis(u, log.p = TRUE) + b * stats::plogis(-u, log.p = TRUE) - lbeta(a, b)   # Beta density x da0/du
  trap <- function(u) lu(u) + llik(stats::plogis(u)) + log((c(diff(u), 0) + c(0, diff(u))) / 2)        # trapezoid weights
  l_end <- c(stats::pbeta(stats::plogis(-U), a, b, log.p = TRUE) + llik(0),
             stats::pbeta(stats::plogis(U), a, b, lower.tail = FALSE, log.p = TRUE) + llik(1))
  qb <- pmin(U, pmax(-U, stats::qlogis(stats::qbeta(c(1e-12, 1 - 1e-12), a, b))))
  u <- sort(unique(c(seq(-U, U, length.out = G), seq(qb[1], qb[2], length.out = 201)))); l <- trap(u)
  top <- max(l, l_end)
  cdf <- cumsum(exp(l - top)) / (sum(exp(l - top)) + sum(exp(l_end - top)))
  n <- length(u)
  if (cdf[n] > 1e-14) {   # pass 2: a uniform grid over the region holding all but 1e-14 of the mass, widened by two nodes
    ia <- max(1L, which(cdf > 1e-14)[1] - 2L); ib <- min(n, which(cdf >= cdf[n] - 1e-14)[1] + 2L)
    u <- seq(u[ia], u[ib], length.out = G); l <- trap(u)
  }
  list(a0 = c(0, stats::plogis(u), 1), lw = c(l_end[1], l, l_end[2]))
}

engine_npp_quadrature <- function(dataset, params, estimand, execution, rules = list()) {
  if (is_survival(dataset)) return(engine_npp_quadrature_survival(dataset, params, estimand, execution, rules))
  if (is_continuous(dataset)) return(engine_npp_quadrature_normal(dataset, params, estimand, execution, rules))  # 23_engines_continuous_stage3.R
  npp_binary_settings_check(params, "quadrature")      # a setting of another engine is refused (35_engine_power_prior_hdbayes.R)
  hc <- hist_counts(dataset)
  if (hc$H == 0) stop("NPP requires at least one historical study")
  ap <- params$a0_prior %||% list(dist = "beta", a = 1, b = 1)
  G <- as.integer(params$grid_size %||% 2001)
  cp <- estimand$control_vague_prior
  Sx <- sum(hc$x); Sf <- sum(hc$n - hc$x)
  xc <- dataset$current$control$x; nc <- dataset$current$control$n
  llik <- function(a0) lbeta(cp$a + a0 * Sx + xc, cp$b + a0 * Sf + nc - xc) - lbeta(cp$a + a0 * Sx, cp$b + a0 * Sf)
  nodes <- npp_a0_nodes(llik, ap$a, ap$b, G)
  grid <- nodes$a0
  w <- exp(nodes$lw - max(nodes$lw)); w <- w / sum(w)
  a_i <- cp$a + grid * Sx + xc
  b_i <- cp$b + grid * Sf + nc - xc
  a0_mean <- sum(w * grid)
  a0_sd <- sqrt(max(sum(w * grid^2) - a0_mean^2, 0))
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
