# Package engines from BayesPPD (Chen, Ibrahim et al.). Used as cross-checks of the reference engines.

a0_vector <- function(params, hc) {
  a0 <- as.numeric(unlist(params$a0))
  if (!length(a0)) stop("params$a0 required")
  if (any(a0 < 0 | a0 > 1)) stop("a0 must lie in [0, 1]")
  if (hc$H == 0) return(numeric(0))
  if (length(a0) == 1) rep(a0, hc$H) else if (length(a0) == hc$H) a0 else stop("a0 must be a scalar or have one value per historical study")
}

# Fixed a0: BayesPPD::two.grp.fixed.a0 returns the Beta posterior parameters (c1, c2) in closed form.
engine_pp_fixed_bayesppd <- function(dataset, params, estimand, execution, rules = list()) {
  need_package("BayesPPD")
  hc <- hist_counts(dataset)
  a0 <- a0_vector(params, hc)
  cp <- estimand$control_vague_prior
  xc <- dataset$current$control$x; nc <- dataset$current$control$n
  hist_mat <- if (hc$H) cbind(hc$x, hc$n, a0) else matrix(c(0, 0, 0), 1, 3)
  fit <- BayesPPD::two.grp.fixed.a0(data.type = "Bernoulli", y.c = xc, n.c = nc, historical = hist_mat,
                                    prior.mu.c.shape1 = cp$a, prior.mu.c.shape2 = cp$b)
  pp <- as.numeric(unlist(fit$posterior.params))
  if (length(pp) < 2 || any(!is.finite(pp[1:2]))) stop("BayesPPD::two.grp.fixed.a0 did not return Beta parameters")
  a_post <- pp[1]; b_post <- pp[2]
  out <- assemble_from_control_mixture(1, a_post, b_post, dataset, estimand, execution, rules)
  a_prior <- a_post - xc; b_prior <- b_post - (nc - xc)
  out$borrowing <- list(
    prior_ess = list(list(value = a_prior + b_prior, definition = "beta_a_plus_b", note = "recovered from the BayesPPD posterior parameters")),
    weight = list(value = if (hc$H) mean(a0) else 0, definition = "a0_fixed", note = "per-historical-dataset a0 passed to BayesPPD"),
    prior_description = sprintf("BayesPPD two.grp.fixed.a0, Bernoulli, initial Beta(%g, %g)", cp$a, cp$b),
    control_prior_mixture = list(list(weight = 1, a = a_prior, b = b_prior, component = "power_prior")))
  out$engine <- engine_meta("BayesPPD", "BayesPPD", "two.grp.fixed.a0")
  out
}

# Random a0: BayesPPD::two.grp.random.a0 puts an INDEPENDENT Beta prior on a0 for every historical dataset
# (a0 is K-dimensional). With one historical study this is the same model as the common-a0 quadrature
# reference; with several it is a different formulation and is labelled as such.
engine_npp_bayesppd <- function(dataset, params, estimand, execution, rules = list()) {
  if (is_continuous(dataset)) stop("the BayesPPD engine is binary only; use engine 'quadrature' for a continuous endpoint", call. = FALSE)
  npp_binary_settings_check(params, "BayesPPD")
  need_package("BayesPPD")
  hc <- hist_counts(dataset)
  if (hc$H == 0) stop("NPP requires at least one historical study")
  ap <- params$a0_prior %||% list(dist = "beta", a = 1, b = 1)
  mc <- params$mcmc %||% list()
  nMC <- as.integer(mc$n_iter %||% execution$n_draws)
  nBI <- as.integer(mc$burnin %||% 2000)
  cp <- estimand$control_vague_prior
  xc <- dataset$current$control$x; nc <- dataset$current$control$n
  set.seed(execution$seed)
  fit <- BayesPPD::two.grp.random.a0(data.type = "Bernoulli", y.c = xc, n.c = nc, historical = cbind(hc$x, hc$n),
                                     prior.mu.c.shape1 = cp$a, prior.mu.c.shape2 = cp$b,
                                     prior.a0.shape1 = rep(ap$a, hc$H), prior.a0.shape2 = rep(ap$b, hc$H),
                                     lower.limits = rep(0, hc$H), upper.limits = rep(1, hc$H), slice.widths = rep(0.1, hc$H),
                                     nMC = nMC, nBI = nBI)
  ps <- fit$posterior.samples
  mu_c <- as.numeric(ps[["posterior samples of mu_c"]])
  a0s <- ps[["posterior samples of a0"]]
  a0s <- if (is.null(dim(a0s))) matrix(as.numeric(a0s), ncol = 1) else as.matrix(a0s)
  if (!length(mu_c)) stop("BayesPPD::two.grp.random.a0 returned no mu_c samples")
  out <- assemble_from_control_draws(mu_c, dataset, estimand, execution, rules, basis = "mcmc", chains = 1L)   # one slice-sampler chain
  a0_mean <- colMeans(a0s)
  out$borrowing <- list(
    prior_ess = list(list(value = cp$a + cp$b + sum(a0_mean * hc$n), definition = "beta_a_plus_b",
                          note = "evaluated at the posterior means of the per-study a0; approximation")),
    weight = list(value = mean(a0_mean), definition = "a0_posterior_mean",
                  note = sprintf("independent a0_k ~ Beta(%g, %g) per historical study (K = %d); mean over studies of the posterior means: %s",
                                 ap$a, ap$b, hc$H, paste(signif(a0_mean, 4), collapse = ", "))),
    conflict_diagnostics = list(a0_posterior_mean_by_study = as.list(setNames(a0_mean, hc$id)),
                                a0_posterior_sd_by_study = as.list(setNames(apply(a0s, 2, sd), hc$id)),
                                formulation = "independent a0 per historical dataset (BayesPPD)", n_iter = nMC, burnin = nBI),
    prior_description = sprintf("BayesPPD two.grp.random.a0 (normalized power prior, independent a0_k), initial Beta(%g, %g)", cp$a, cp$b),
    control_prior_mixture = list(list(weight = 1, a = cp$a + sum(a0_mean * hc$x), b = cp$b + sum(a0_mean * (hc$n - hc$x)), component = "npp_plug_in_a0_posterior_means")))
  out$warnings <- if (hc$H > 1) "BayesPPD uses one independent a0 per historical dataset; not the same formulation as the common-a0 reference" else character()
  out$engine <- engine_meta("BayesPPD", "BayesPPD", "two.grp.random.a0")
  out
}
