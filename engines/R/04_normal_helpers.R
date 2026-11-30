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
# SAM keep RBesT's / SAMprior's convention of using it for the unit-information components. Their prior ESS is
# reported in current-control patients like every other method's (prior_ess_normal below), with the values on this
# scale kept beside it.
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

# Exact decision probabilities when every quantity's posterior is a normal mixture {w, m, s}: P(X > threshold) or
# P(X < threshold) summed over the components (basis exact). Same fields as decision_probs() on draws.
decision_probs_mixture <- function(rules, mixes) {
  if (length(rules) == 0) return(list())
  lapply(rules, function(r) {
    x <- mixes[[r$quantity]]
    if (is.null(x)) stop(sprintf("decision rule quantity not available: %s", r$quantity), call. = FALSE)
    p <- sum(x$w / sum(x$w) * stats::pnorm(r$threshold, x$m, x$s, lower.tail = !identical(r$direction, "greater")))
    decision_entry(r, p, "exact")
  })
}

# Common output block from normal-mixture posteriors of mean_control, mean_treatment and mean_difference: summaries
# (closed form for one component, the mixture's moments and quantiles otherwise) and exact decision probabilities. No
# posterior draws, so there is no Monte Carlo error (mc_se_mean_rd = 0).
normal_mixture_block <- function(mixes, level, rules, basis) {
  est <- lapply(names(mixes), function(q) {
    x <- mixes[[q]]
    if (length(x$w) == 1) normal_summary(x$m, x$s, level, basis = basis[[q]]) else mixnorm_summary(x$w, x$m, x$s, level, basis = basis[[q]])
  })
  list(estimates = setNames(est, names(mixes)), decision_probabilities = decision_probs_mixture(rules, mixes), mc_se_mean_rd = 0)
}

# Common output block from a control posterior that is a normal mixture (w, m, s): mean_control, mean_treatment and
# mean_difference = treatment - control. The treatment posterior is normal and independent of the control's, so the mean
# difference is the normal mixture with means m_t - m_k and SDs sqrt(s_t^2 + s_k^2); everything is exact (2026-10-27;
# before, the mean difference and the decision probabilities came from n_draws posterior draws).
assemble_from_control_normal_mixture <- function(w, m, s, dataset, estimand, execution, rules, basis_control = "mixture_exact") {
  level <- execution$credible_level %||% 0.95
  tpost <- treatment_posterior_normal(dataset, estimand)
  w <- w / sum(w)
  normal_mixture_block(list(mean_control = list(w = w, m = m, s = s), mean_treatment = list(w = 1, m = tpost$mean, s = tpost$sd),
                            mean_difference = list(w = w, m = tpost$mean - m, s = sqrt(tpost$sd^2 + s^2))),
                       level, rules, list(mean_control = basis_control, mean_treatment = "closed_form",
                                          mean_difference = if (length(w) == 1) "closed_form" else "mixture_exact"))
}

# RBesT normMix -> control_prior_mixture components {weight, mean, sd}.
normal_components <- function(mix, label_informative = "map", label_robust = "robust", n_robust = 0) {
  K <- ncol(mix)
  lapply(seq_len(K), function(k) list(weight = unname(mix[1, k]), mean = unname(mix[2, k]), sd = unname(mix[3, k]),
                                      component = if (k > K - n_robust) label_robust else paste0(label_informative, "_", k)))
}

# The per-method prior ESS list of a normal-mixture prior (RMAP, SAM, PS-SAM): elir / moment / morita in current-control
# patients (sigma_ref), the unit of the power priors, the commensurate prior and the comparison block, so that one
# continuous result never counts patients with two different SDs. `own_scale` holds the same three on the method's own
# reference SD `sigma_own` (RBesT's sigma of the fit: what RBesT::ess() returns by default and the RBesT article
# quotes); an ESS scales with the square of the reference SD.
prior_ess_normal <- function(mix, sref, sigma_own, own_label) {
  note <- sprintf("current-control patients (sigma_ref = %.4g, the current-control sd); in patients with %s %.4g the same prior counts %.4g times as many (conflict_diagnostics$prior_ess_own_scale)",
                  sref, own_label, sigma_own, (sigma_own / sref)^2)
  list(prior_ess = lapply(ess_all_normal(mix, sref), function(e) c(e, list(note = note))),
       own_scale = list(sigma = sigma_own, sigma_label = own_label, values = ess_all_normal(mix, sigma_own)))
}

# elir / moment / morita ESS of a normal mixture in units of patients with SD `sigma` (RBesT::ess(sigma = )).
ess_all_normal <- function(mix, sigma) {
  if (isTRUE(getOption("borrowengines.skip_ess", FALSE))) return(list())
  lapply(c("elir", "moment", "morita"), function(meth) {
    v <- tryCatch(unname(suppressMessages(RBesT::ess(mix, method = meth, sigma = sigma))), error = function(e) NA_real_)
    list(value = v, definition = meth)
  })
}
