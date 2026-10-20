# R/func/competitors/competitor_rmst_glm.R
#
# Shared marginal-RMST machinery for the power-prior competitors (freq_ppp,
# CWPP). Both fit a weighted piecewise-exponential Poisson GLM
#   event ~ <covs> + Z + interval + offset(log(expo)) - 1
# and both return that fit. This file turns such a fit into
#   (a) a marginal RMST-difference (treatment - control), standardized over
#       the RCT (E==0) covariate distribution - identical to fit_adaptive_ph()'s
#       own internal RMST computation (freq_ppp.R), reused here so CWPP (which
#       returns only a HR) gets the SAME RMST estimand; and
#   (b) a delta-method standard error for that RMST-difference, from the GLM's
#       own vcov(). This is each method's NATIVE asymptotic inference (freq_ppp
#       / CWPP already read their log-HR SE off vcov(fit_final)["Z","Z"]),
#       transported to the RMST scale - so it is faithful to how the methods'
#       authors quantify uncertainty, and avoids an expensive outer bootstrap.
#
# Requires calc_marginal_rmst() (defined in R/func/ppp_method/freq_ppp.R) to be
# sourced by the caller.

#' Marginal RMST-difference (treat - control) from a FULL named coefficient
#' vector of the weighted piecewise-exp Poisson GLM. Perturbable (used by the
#' delta-method gradient).
marginal_rmst_diff_from_coef <- function(beta, data, cov.names, cutpts, tau) {
  int_idx <- grep("^interval", names(beta))
  if (length(int_idx) == 0L) stop("no ^interval baseline coefficients in beta")
  interval_coefs <- beta[int_idx]
  other_coefs    <- beta[-int_idx]

  target <- data[data$E == 0, ]
  z_treat <- data$Z[data$E == 0 & data$Z == 1][1]
  z_ctrl  <- data$Z[data$E == 0 & data$Z == 0][1]
  dat_t <- target; dat_t$Z <- z_treat
  dat_c <- target; dat_c$Z <- z_ctrl

  rhs <- stats::as.formula(paste("~", paste(cov.names, collapse = "+"), "+ Z"))
  Xt <- stats::model.matrix(rhs, data = dat_t)
  Xc <- stats::model.matrix(rhs, data = dat_c)
  vc <- intersect(colnames(Xt), names(other_coefs))
  eta_t <- as.vector(Xt[, vc, drop = FALSE] %*% other_coefs[vc])
  eta_c <- as.vector(Xc[, vc, drop = FALSE] %*% other_coefs[vc])

  calc_marginal_rmst(eta_t, interval_coefs, cutpts, tau) -
    calc_marginal_rmst(eta_c, interval_coefs, cutpts, tau)
}

#' Convenience: marginal RMST-diff directly from a fitted GLM.
marginal_rmst_diff_from_glm <- function(fit, data, cov.names, cutpts, tau) {
  marginal_rmst_diff_from_coef(stats::coef(fit), data, cov.names, cutpts, tau)
}

#' Delta-method SE of the marginal RMST-difference from a fitted weighted
#' piecewise-exp Poisson GLM: numeric central-difference gradient of
#' `marginal_rmst_diff_from_coef` w.r.t. the coefficients, then
#' sqrt(g' V g) with V = vcov(fit). Returns NA (not an error) if vcov is
#' unavailable/singular or the gradient is not finite.
delta_rmst_se_from_glm <- function(fit, data, cov.names, cutpts, tau, h = 1e-4) {
  beta <- stats::coef(fit)
  V <- tryCatch(stats::vcov(fit), error = function(e) NULL)
  if (is.null(V) || any(!is.finite(V))) return(NA_real_)
  nm <- names(beta)
  if (!all(nm %in% rownames(V))) return(NA_real_)
  V <- V[nm, nm, drop = FALSE]

  g <- numeric(length(beta)); names(g) <- nm
  for (j in seq_along(beta)) {
    bp <- beta; bp[j] <- bp[j] + h
    bm <- beta; bm[j] <- bm[j] - h
    fp <- tryCatch(marginal_rmst_diff_from_coef(bp, data, cov.names, cutpts, tau),
                   error = function(e) NA_real_)
    fm <- tryCatch(marginal_rmst_diff_from_coef(bm, data, cov.names, cutpts, tau),
                   error = function(e) NA_real_)
    g[j] <- (fp - fm) / (2 * h)
  }
  if (any(!is.finite(g))) return(NA_real_)
  v <- as.numeric(t(g) %*% V %*% g)
  if (!is.finite(v) || v < 0) return(NA_real_)
  sqrt(v)
}
