# Cross-method comparison metrics (2026-10-19, after Prof. Xu asked that every method report one common currency).
#
# Borrowing has no gold standard: power and type I error are functions of each method's own hyperparameters, and the
# weights (a0, mixture weight, tau, alpha, pooling indicator) are not comparable across methods. What every Bayesian
# engine CAN report is the *effective control prior*: the Beta mixture it applies to the current control data once any
# data-dependent weight or exponent has been set (fixed a0; the plug-in posterior-mean a0 for the normalized power
# prior; the SAM weight; the discount exponent alpha; the robust-MAP mixture; pooled-or-not for test-then-pool).
# Each engine puts it in borrowing$control_prior_mixture. From that one object, three quantities are computed the same
# way for every method:
#   1. prior_ess_elir   expected local-information-ratio effective sample size (Neuenschwander, Weber, Schmidli &
#                       O'Hagan 2020, Biometrics) of the effective control prior, via RBesT::ess(method = "elir");
#                       borrowed_ess = prior_ess_elir minus the ELIR ESS of the vague control prior alone;
#                       borrowed_fraction = borrowed_ess / (ELIR ESS of the full-pooling prior minus that of the vague prior): 0 = no
#                       borrowing, 1 = full pooling, on the ESS scale.
#   2. prior_predictive Box (1980) prior-predictive check of the observed current control count x_c under the effective
#                       control prior: P(X <= x_c), P(X >= x_c) for X ~ beta-binomial mixture(n_c), and the two-sided
#                       value 2 * min(tails) capped at 1. A small value flags prior-data conflict the method kept.
#   3. anchor position  computed at run level in Python (src/dynborrow/compare.py): where the method's control estimate,
#                       decision probability and ESS sit between the NO_BORROW and FULL_POOL anchors of the same run.
# Engines without a Beta-mixture effective prior (the commensurate model on either endpoint, covariate-aware routes) get
# no block; the Python side reports "not comparable on this metric" rather than a number.
# Continuous endpoint: comparison_block_normal() at the end of this file computes the same three quantities from a
# normal-mixture effective prior (docs/design/CONTINUOUS_ENDPOINT.md).

ESS_ELIR_DEFINITION <- "ELIR effective sample size (Neuenschwander et al. 2020) of the effective control prior, binomial likelihood; RBesT::ess(method = 'elir')"
PRIOR_PREDICTIVE_DEFINITION <- "Box (1980) prior-predictive tail probabilities of the observed current control count under the effective control prior; two-sided = min(1, 2 * min(lower, upper))"
EFFECTIVE_PRIOR_DEFINITION <- "the Beta mixture the method applies to the current control data after any data-dependent weight or exponent is set (see control_prior_mixture); plug-in at the posterior mean a0 for NPP engines"

mixture_from_components <- function(cpm) {
  w <- vapply(cpm, function(k) as.numeric(k$weight), numeric(1))
  a <- vapply(cpm, function(k) as.numeric(k$a), numeric(1))
  b <- vapply(cpm, function(k) as.numeric(k$b), numeric(1))
  keep <- is.finite(w) & w > 0 & is.finite(a) & is.finite(b) & a > 0 & b > 0
  if (!any(keep)) stop("control_prior_mixture has no usable component")
  list(w = w[keep] / sum(w[keep]), a = a[keep], b = b[keep])
}

# ELIR ESS of a Beta mixture (binomial likelihood). Returns NULL when RBesT is unavailable or the computation fails,
# including RBesT's failed integration that returns a negative value with a warning (seen on Beta(1, 1 + n*) components).
elir_ess <- function(w, a, b) {
  if (!requireNamespace("RBesT", quietly = TRUE)) return(NULL)
  mix <- tryCatch(do.call(RBesT::mixbeta, lapply(seq_along(w), function(k) c(w[k], a[k], b[k]))), error = function(e) NULL)
  if (is.null(mix)) return(NULL)
  v <- tryCatch(withCallingHandlers(unname(RBesT::ess(mix, method = "elir")),
                                    warning = function(w) if (grepl("Negative ESS", conditionMessage(w), fixed = TRUE)) invokeRestart("muffleWarning")),
                error = function(e) NULL)
  if (is.null(v) || !is.finite(v) || v < 0) NULL else v
}

# Beta-binomial mixture pmf on 0..n and the tails at x.
betabinom_tails <- function(w, a, b, x, n) {
  k <- 0:n
  pmf <- rowSums(sapply(seq_along(w), function(j) w[j] * exp(lchoose(n, k) + lbeta(k + a[j], n - k + b[j]) - lbeta(a[j], b[j]))))
  pmf <- pmf / sum(pmf)
  lower <- sum(pmf[k <= x]); upper <- sum(pmf[k >= x])
  list(p_lower = lower, p_upper = upper, p_two_sided = min(1, 2 * min(lower, upper)))
}

comparison_block <- function(borrowing, dataset, estimand) {
  cpm <- borrowing$control_prior_mixture
  if (is.null(cpm) || !length(cpm)) return(NULL)
  m <- mixture_from_components(cpm)
  cp <- estimand$control_vague_prior %||% list(a = 1, b = 1)
  hc <- hist_counts(dataset)
  xc <- as.numeric(dataset$current$control$x); nc <- as.numeric(dataset$current$control$n)
  Nh <- sum(hc$n)
  # ELIR of the vague prior alone and of the full-pooling prior (vague + every historical control at weight 1): the two
  # ends of the scale on which borrowed_fraction is read. Note ELIR(Beta(1, 1)) = 0 (a flat prior carries no local
  # information) while ELIR(Beta(a, b)) = a + b for a, b > 1, so the full-pooling end is Nh + a + b, not Nh.
  ess <- elir_ess(m$w, m$a, m$b)
  ess0 <- elir_ess(1, cp$a, cp$b)
  ess1 <- if (Nh > 0) elir_ess(1, cp$a + sum(hc$x), cp$b + sum(hc$n - hc$x)) else ess0
  tails <- betabinom_tails(m$w, m$a, m$b, xc, nc)
  out <- list(
    effective_control_prior_definition = EFFECTIVE_PRIOR_DEFINITION,
    historical_n_total = Nh,
    prior_predictive = c(list(x_control = xc, n_control = nc, expected_x = nc * sum(m$w * m$a / (m$a + m$b))), tails,
                         list(definition = PRIOR_PREDICTIVE_DEFINITION)),
    ess_definition = ESS_ELIR_DEFINITION)
  if (!is.null(ess) && !is.null(ess0) && !is.null(ess1)) {
    out$prior_ess_elir <- ess
    out$vague_prior_ess_elir <- ess0
    out$full_pooling_ess_elir <- ess1
    out$borrowed_ess <- ess - ess0
    if (ess1 - ess0 > 1e-9) out$borrowed_fraction <- (ess - ess0) / (ess1 - ess0)
  } else {
    out$note <- "ELIR ESS not computed (RBesT unavailable or the mixture could not be evaluated)"
  }
  out
}

# ---- continuous endpoint -----------------------------------------------------------------------------------------------
# Same quantities from the normal mixture {weight, mean, sd} each continuous engine reports. ESS: ELIR with the normal
# likelihood at sigma_ref = the current-control sd (RBesT::ess(sigma = sigma_ref)), so every ESS in this block counts
# current-control patients; for a single normal N(m, s^2) it is sigma_ref^2 / s^2. The two ends of the borrowed_fraction
# scale are the control vague prior and the a0 = 1 power prior (vague prior updated with every historical arm).
# Prior-predictive check: the observed current-control mean under ybar ~ sum_k w_k N(m_k, s_k^2 + se_c^2), se_c = sd_c / sqrt(n_c).

ESS_ELIR_DEFINITION_NORMAL <- "ELIR effective sample size (Neuenschwander et al. 2020) of the effective control prior, normal likelihood with known SD sigma_ref (the current-control sd); RBesT::ess(method = 'elir', sigma = sigma_ref)"
PRIOR_PREDICTIVE_DEFINITION_NORMAL <- "Box (1980) prior-predictive tail probabilities of the observed current control mean under the effective control prior, ybar ~ sum_k w_k N(m_k, s_k^2 + se_c^2) with se_c = sd_c / sqrt(n_c); two-sided = min(1, 2 * min(lower, upper))"
EFFECTIVE_PRIOR_DEFINITION_NORMAL <- "the normal mixture the method applies to the current control mean after any data-dependent weight is set (see control_prior_mixture)"

normal_mixture_from_components <- function(cpm) {
  w <- vapply(cpm, function(k) as.numeric(k$weight), numeric(1))
  m <- vapply(cpm, function(k) as.numeric(k$mean %||% NA_real_), numeric(1))
  s <- vapply(cpm, function(k) as.numeric(k$sd %||% NA_real_), numeric(1))
  keep <- is.finite(w) & w > 0 & is.finite(m) & is.finite(s) & s > 0
  if (!any(keep)) stop("control_prior_mixture has no usable normal component")
  list(w = w[keep] / sum(w[keep]), m = m[keep], s = s[keep])
}

# ELIR ESS of a normal mixture in patients with SD sigma. NULL when RBesT is unavailable or the computation fails.
elir_ess_normal <- function(w, m, s, sigma) {
  if (!requireNamespace("RBesT", quietly = TRUE)) return(NULL)
  mix <- tryCatch(do.call(RBesT::mixnorm, c(lapply(seq_along(w), function(k) c(w[k], m[k], s[k])), list(sigma = sigma))), error = function(e) NULL)
  if (is.null(mix)) return(NULL)
  v <- tryCatch(unname(suppressMessages(RBesT::ess(mix, method = "elir", sigma = sigma))), error = function(e) NULL)
  if (is.null(v) || !is.finite(v)) NULL else v
}

normal_tails <- function(w, m, s, ybar, se) {
  sp <- sqrt(s^2 + se^2)
  lower <- sum(w * pnorm(ybar, m, sp)); upper <- sum(w * pnorm(ybar, m, sp, lower.tail = FALSE))
  list(p_lower = lower, p_upper = upper, p_two_sided = min(1, 2 * min(lower, upper)))
}

comparison_block_normal <- function(borrowing, dataset, estimand) {
  cpm <- borrowing$control_prior_mixture
  if (is.null(cpm) || !length(cpm)) return(NULL)
  mx <- normal_mixture_from_components(cpm)
  vague <- need_normal_prior(estimand$control_vague_prior, "estimand.control_vague_prior")
  hn <- hist_normal(dataset)
  cc <- arm_normal(dataset$current$control)
  sref <- sigma_ref(dataset)
  full <- if (hn$H) pp_fixed_normal_prior(hn, rep(1, hn$H), vague) else vague
  ess <- elir_ess_normal(mx$w, mx$m, mx$s, sref)
  ess0 <- elir_ess_normal(1, vague$mean, vague$sd, sref)
  ess1 <- elir_ess_normal(1, full$mean, full$sd, sref)
  out <- list(
    effective_control_prior_definition = EFFECTIVE_PRIOR_DEFINITION_NORMAL,
    historical_n_total = sum(hn$n),
    sigma_ref = sref,
    prior_predictive = c(list(mean_control = cc$mean, se_control = cc$se, expected_mean = sum(mx$w * mx$m)),
                         normal_tails(mx$w, mx$m, mx$s, cc$mean, cc$se), list(definition = PRIOR_PREDICTIVE_DEFINITION_NORMAL)),
    ess_definition = ESS_ELIR_DEFINITION_NORMAL)
  if (!is.null(ess) && !is.null(ess0) && !is.null(ess1)) {
    out$prior_ess_elir <- ess
    out$vague_prior_ess_elir <- ess0
    out$full_pooling_ess_elir <- ess1
    out$borrowed_ess <- ess - ess0
    if (ess1 - ess0 > 1e-9) out$borrowed_fraction <- (ess - ess0) / (ess1 - ess0)
  } else {
    out$note <- "ELIR ESS not computed (RBesT unavailable or the mixture could not be evaluated)"
  }
  out
}
