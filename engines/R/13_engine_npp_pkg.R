# NPP package engine (Han, Ye, Wang): BerNPP_MCMC, normalized power prior with analytic normalizing constant,
# ONE historical dataset. With several studies we pool their counts (common a0, exchangeable within the pooled
# likelihood) and say so.
engine_npp_npp <- function(dataset, params, estimand, execution, rules = list()) {
  if (is_continuous(dataset)) stop("the NPP package engine is binary only; use engine 'quadrature' for a continuous endpoint", call. = FALSE)
  npp_binary_settings_check(params, "NPP")
  need_package("NPP")
  hc <- hist_counts(dataset)
  if (hc$H == 0) stop("NPP requires at least one historical study")
  ap <- params$a0_prior %||% list(dist = "beta", a = 1, b = 1)
  mc <- params$mcmc %||% list()
  nsample <- as.integer(mc$n_iter %||% execution$n_draws)
  burnin <- as.integer(mc$burnin %||% 2000)
  cp <- estimand$control_vague_prior
  xc <- dataset$current$control$x; nc <- dataset$current$control$n
  set.seed(execution$seed)
  fit <- NPP::BerNPP_MCMC(Data.Cur = c(nc, xc), Data.Hist = c(sum(hc$n), sum(hc$x)),
                          prior = list(p.alpha = cp$a, p.beta = cp$b, delta.alpha = ap$a, delta.beta = ap$b),
                          MCMCmethod = mc$method %||% "IND", nsample = nsample + burnin,
                          control.mcmc = list(delta.ini = NULL, burnin = burnin, thin = 1))
  p <- as.numeric(fit$p %||% fit$P %||% stop("NPP::BerNPP_MCMC returned no p samples"))
  d <- as.numeric(fit$delta %||% stop("NPP::BerNPP_MCMC returned no delta samples"))
  out <- assemble_from_control_draws(p, dataset, estimand, execution, rules, basis = "mcmc", chains = 1L)   # one Metropolis-Hastings chain
  out$borrowing <- list(
    prior_ess = list(list(value = cp$a + cp$b + mean(d) * sum(hc$n), definition = "beta_a_plus_b",
                          note = "evaluated at the posterior mean of delta (= a0); approximation")),
    weight = list(value = mean(d), definition = "a0_posterior_mean",
                  note = sprintf("delta ~ Beta(%g, %g); posterior median %.4g, sd %.4g; acceptance rate %s",
                                 ap$a, ap$b, median(d), sd(d), format(fit$acceptrate %||% NA, digits = 3))),
    conflict_diagnostics = list(a0_posterior_mean = mean(d), a0_posterior_median = median(d), a0_posterior_sd = sd(d),
                                historical_pooled = hc$H > 1, n_iter = nsample, burnin = burnin),
    prior_description = sprintf("NPP::BerNPP_MCMC, common a0 (delta), initial Beta(%g, %g), %d historical studies pooled into one dataset",
                                cp$a, cp$b, hc$H),
    control_prior_mixture = list(list(weight = 1, a = cp$a + mean(d) * sum(hc$x), b = cp$b + mean(d) * sum(hc$n - hc$x), component = "npp_plug_in_a0_posterior_mean")))
  out$warnings <- if (hc$H > 1) "NPP::BerNPP_MCMC takes one historical dataset; historical studies were pooled" else character()
  out$engine <- engine_meta("NPP", "NPP", "BerNPP_MCMC")
  out
}
