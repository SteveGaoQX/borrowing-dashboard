# Continuous endpoint (docs/design/CONTINUOUS_ENDPOINT.md): arm summaries {n, mean, sd} with the arm SD treated as the
# known sampling SD (plug-in), normal priors on the arm means, and the common output block for control posteriors that
# are normal mixtures. Mirrors the binary helpers in 00_utils.R and 01_posterior_summaries.R.

endpoint_type <- function(dataset) dataset$endpoint$type %||% "binary"
is_continuous <- function(dataset) identical(endpoint_type(dataset), "continuous")

hist_normal <- function(dataset) {
  h <- dataset$historical %||% list()
  n <- vapply(h, function(s) as.numeric(s$n), numeric(1))
  sd <- vapply(h, function(s) as.numeric(s$sd), numeric(1))
  list(H = length(h), n = n, mean = vapply(h, function(s) as.numeric(s$mean), numeric(1)), sd = sd, se = sd / sqrt(n),
       id = vapply(h, function(s) as.character(s$study_id), character(1)))
}

arm_normal <- function(arm) {
  n <- as.numeric(arm$n); s <- as.numeric(arm$sd)
  list(n = n, mean = as.numeric(arm$mean), sd = s, se = s / sqrt(n))
}

# Reference SD of the cross-method comparison: the current-control sd, so that every continuous ESS in the comparison
# block counts current-control patients.
sigma_ref <- function(dataset) as.numeric(dataset$current$control$sd)

# RBesT's reference scale of a gaussian gMAP fit, sqrt(sum(n) / sum(1 / se^2)), here from the historical arms; RMAP and
# SAM keep RBesT's / SAMprior's convention of using it for the unit-information components and the method's own ESS.
hist_sigma_ref <- function(hn) sqrt(sum(hn$n) / sum(1 / hn$se^2))

need_normal_prior <- function(p, label) {
  if (is.null(p) || !identical(p$dist, "normal"))
    stop(sprintf("%s must be a normal prior {dist: normal, mean, sd} for a continuous endpoint", label), call. = FALSE)
  s <- as.numeric(p$sd)
  if (!is.finite(s) || s <= 0) stop(sprintf("%s: sd must be > 0", label), call. = FALSE)
  list(mean = as.numeric(p$mean), sd = s)
}

normal_summary <- function(m, s, level = 0.95, basis = "closed_form") {
  z <- qnorm(1 - (1 - level) / 2)
  list(mean = m, median = m, sd = s,
       interval = list(type = "equal_tailed_credible", level = level, lower = m - z * s, upper = m + z * s),
       basis = basis)
}

mixnorm_cdf <- function(q, w, m, s) sum(w * pnorm(q, m, s))

mixnorm_quantile <- function(p, w, m, s) {
  uniroot(function(q) mixnorm_cdf(q, w, m, s) - p, c(min(m - 12 * s), max(m + 12 * s)), tol = 1e-12)$root
}

mixnorm_summary <- function(w, m, s, level = 0.95, basis = "mixture_exact") {
  w <- w / sum(w)
  mu <- sum(w * m)
  v <- sum(w * (s^2 + m^2)) - mu^2
  list(mean = mu, median = mixnorm_quantile(0.5, w, m, s), sd = sqrt(v),
       interval = list(type = "equal_tailed_credible", level = level,
                       lower = mixnorm_quantile((1 - level) / 2, w, m, s), upper = mixnorm_quantile(1 - (1 - level) / 2, w, m, s)),
       basis = basis)
}

rmixnorm <- function(n, w, m, s) {
  k <- sample.int(length(w), n, replace = TRUE, prob = w)
  rnorm(n, m[k], s[k])
}

# Conjugate update of a N(m0, s0^2) prior on an arm mean with an observed mean of standard error se.
normal_update <- function(m0, s0, ybar, se) {
  prec <- 1 / s0^2 + 1 / se^2
  list(mean = (m0 / s0^2 + ybar / se^2) / prec, sd = sqrt(1 / prec))
}

# Treatment-arm posterior under the plan's convention: normal prior updated with the current treatment arm only.
treatment_posterior_normal <- function(dataset, estimand) {
  tp <- need_normal_prior(estimand$treatment_prior, "estimand.treatment_prior")
  a <- arm_normal(dataset$current$treatment)
  normal_update(tp$mean, tp$sd, a$mean, a$se)
}

# Common output block from a control posterior that is a normal mixture (w, m, s): mean_control, mean_treatment and
# mean_difference = treatment - control, plus the decision probabilities (same draws, same seed convention as binary).
assemble_from_control_normal_mixture <- function(w, m, s, dataset, estimand, execution, rules, basis_control = "mixture_exact") {
  level <- execution$credible_level %||% 0.95
  nd <- execution$n_draws
  set.seed(execution$seed)
  tpost <- treatment_posterior_normal(dataset, estimand)
  mc <- if (length(w) == 1) rnorm(nd, m, s) else rmixnorm(nd, w, m, s)
  mt <- rnorm(nd, tpost$mean, tpost$sd)
  d <- mt - mc
  mc_sum <- if (length(w) == 1) normal_summary(m, s, level, basis = basis_control) else mixnorm_summary(w, m, s, level, basis = basis_control)
  list(estimates = list(mean_control = mc_sum,
                        mean_treatment = normal_summary(tpost$mean, tpost$sd, level),
                        mean_difference = draw_summary(d, level)),
       decision_probabilities = decision_probs(rules, list(mean_control = mc, mean_treatment = mt, mean_difference = d)),
       mc_se_mean_rd = sd(d) / sqrt(nd))
}

# RBesT normMix -> control_prior_mixture components {weight, mean, sd}.
normal_components <- function(mix, label_informative = "map", label_robust = "robust", n_robust = 0) {
  K <- ncol(mix)
  lapply(seq_len(K), function(k) list(weight = unname(mix[1, k]), mean = unname(mix[2, k]), sd = unname(mix[3, k]),
                                      component = if (k > K - n_robust) label_robust else paste0(label_informative, "_", k)))
}

# elir / moment / morita ESS of a normal mixture in units of patients with SD `sigma` (RBesT::ess(sigma = )).
ess_all_normal <- function(mix, sigma) {
  if (isTRUE(getOption("borrowengines.skip_ess", FALSE))) return(list())
  lapply(c("elir", "moment", "morita"), function(meth) {
    v <- tryCatch(unname(suppressMessages(RBesT::ess(mix, method = meth, sigma = sigma))), error = function(e) NA_real_)
    list(value = v, definition = meth)
  })
}
