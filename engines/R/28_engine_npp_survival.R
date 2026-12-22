# A2 survival NPP: independent piecewise-exponential hazards conditional on ONE
# a0 shared across intervals and historical studies. Proper Gamma(shape, rate)
# initial priors; independent censoring is assumed by the PWE likelihood.
# L_H(lambda) = prod_k lambda_k^D_Hk exp(-T_Hk lambda_k).
# C(a) = prod_k b^alpha/Gamma(alpha) * Gamma(alpha+a D_Hk)
#                              / (b+a T_Hk)^(alpha+a D_Hk).
# Historical likelihood constants cancel between L_H^a and C(a).
# After normalization the prior is Gamma(A_k(a), B_k(a)); hence the
# current-control marginal likelihood (up to constants independent of a) is
# prod_k B_k^A_k Gamma(A_k+D_Ck) / [Gamma(A_k)(B_k+T_Ck)^(A_k+D_Ck)].

npp_survival_prior <- function(a0, hs, vague) {
  list(shape = vague$shape + a0 * colSums(hs$r),
       rate = vague$rate + a0 * colSums(hs$E))
}

npp_survival_log_marginal <- function(a0, hs, cc, vague) {
  vapply(a0, function(a) {
    pr <- npp_survival_prior(a, hs, vague)
    # log1p avoids subtracting two large log-rate terms under heavy borrowing.
    sum(lgamma(pr$shape + cc$r) - lgamma(pr$shape) -
          cc$r * log(pr$rate) - (pr$shape + cc$r) * log1p(cc$E / pr$rate))
  }, numeric(1))
}

engine_npp_quadrature_survival <- function(dataset, params, estimand, execution, rules = list()) {
  if (!identical(params$engine %||% "quadrature", "quadrature"))
    stop("survival NPP has only the quadrature engine", call. = FALSE)
  hs <- hist_surv(dataset)
  if (hs$H == 0) stop("NPP requires at least one historical study", call. = FALSE)
  vague <- need_gamma_prior(estimand$control_vague_prior, "estimand.control_vague_prior")
  ap <- params$a0_prior %||% list(dist = "beta", a = 1, b = 1)
  if (!identical(ap$dist, "beta") || length(ap$a) != 1 || length(ap$b) != 1 ||
      !is.finite(ap$a) || !is.finite(ap$b) || ap$a <= 0 || ap$b <= 0)
    stop("a0_prior must be a beta prior with positive a and b", call. = FALSE)
  G <- params$grid_size %||% 2001
  if (length(G) != 1 || !is.finite(G) || G < 201 || G != as.integer(G))
    stop("grid_size must be an integer >= 201", call. = FALSE)
  cc <- arm_surv(dataset$current$control)
  nodes <- npp_a0_nodes(function(a) npp_survival_log_marginal(a, hs, cc, vague), ap$a, ap$b, as.integer(G))
  w <- exp(nodes$lw - max(nodes$lw)); w <- w / sum(w)
  am <- sum(w * nodes$a0)
  asd <- sqrt(max(0, sum(w * (nodes$a0 - am)^2)))
  med <- nodes$a0[which(cumsum(w) >= 0.5)[1]]
  nd <- execution$n_draws
  set.seed(execution$seed)
  a_draw <- sample(nodes$a0, nd, replace = TRUE, prob = w)
  # One a0 per ROW, shared by all intervals: marginal hazards are dependent.
  Lc <- vapply(seq_len(hs$K), function(k)
    rgamma(nd, vague$shape + a_draw * sum(hs$r[, k]) + cc$r[k],
               rate = vague$rate + a_draw * sum(hs$E[, k]) + cc$E[k]), numeric(nd))
  # log HR: the proportional-hazards working model of the closed-form engines (25_survival.R), its control prior the
  # mixture over the a0 nodes with their posterior weights (log_hr_gamma_mixture)
  tt <- arm_surv(dataset$current$treatment)
  lhr <- if (wants_log_hr(estimand, rules)) function() {
    prs <- lapply(nodes$a0, npp_survival_prior, hs = hs, vague = vague)
    c(log_hr_gamma_mixture(lapply(prs, `[[`, "shape"), lapply(prs, `[[`, "rate"), w, cc, tt, log_hr_prior(estimand), nd),
      list(basis = "quadrature"))
  } else NULL
  out <- assemble_survival(Lc, dataset, estimand, execution, rules, log_hr = lhr)
  pr <- npp_survival_prior(am, hs, vague)
  note <- "Gamma prior evaluated at posterior mean a0 for comparison only; plug-in ENE is not the ESS of the full NPP mixture"
  out$borrowing <- list(
    prior_ess = list(list(value = sum(pr$shape), definition = "gamma_shape_events", note = note)),
    weight = list(value = am, definition = "a0_posterior_mean", note = "common a0 across historical studies and time intervals"),
    conflict_diagnostics = list(a0_posterior_mean = am, a0_posterior_sd = asd,
                                a0_posterior_median = med, a0_prior_mean = ap$a / (ap$a + ap$b), grid_size = as.integer(G)),
    prior_description = sprintf("normalized Gamma-PWE power prior, a0 ~ Beta(%g,%g), initial Gamma(%g,%g) shape/rate; common a0 across %d studies and %d intervals; %s",
                                ap$a, ap$b, vague$shape, vague$rate, hs$H, hs$K, note),
    control_prior_mixture = lapply(seq_len(hs$K), function(k)
      list(weight = 1, shape = pr$shape[k], rate = pr$rate[k], interval = k, component = "npp_plug_in_a0_posterior_mean")),
    survival_ene = list(posterior = pr$shape + cc$r, reference = vague$shape + cc$r,
                        reference_label = "no borrowing Gamma posterior; NPP ENE uses plug-in a0"))
  out$warnings <- paste0("Survival NPP comparison ENE and prior-predictive metrics use a plug-in prior at posterior mean a0; survival/RMST estimates integrate over a0.",
                         if (!is.null(lhr)) " The log HR integrates over the same a0 posterior (from the current controls); the treatment arm does not inform a0." else "")
  out$engine <- engine_meta("quadrature", "borrowengines", "engine_npp_quadrature_survival")
  out
}
