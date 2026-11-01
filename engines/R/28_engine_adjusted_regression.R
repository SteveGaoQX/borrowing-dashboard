# Covariate-adjusted regression with g-computation (ADJ_REG): the modular reference estimator of the fair-start
# benchmark's participant-level track (docs/design/BENCHMARK_TRACK_P.md). Benchmark-only (register audience: benchmark).
# Each factor is a switch, so one estimator gives the matched references of the factorial ablation:
#   adjust            TRUE: arm + the observed covariates (main effects) in the outcome model; FALSE: arm only
#   external_weight   a0 in [0, 1]: 0 = current trial only (no external record is read); 1 = external controls appended
#                     with weight 1 and no study indicator (full pooling after adjustment); in between = a fixed power-
#                     likelihood weight on every external control
#   ps_weight         "none" | "odds": external controls weighted by e / (1 - e), e = P(current trial | x) from a main-
#                     effects logistic regression on all current and external records, rescaled to mean 1, times a0
#   covariate_slopes  optional fixed slopes for the observed covariates, used as an offset (only intercept and arm are
#                     fitted): with the generator's coefficients this is the "known structural slopes" diagnostic (on the
#                     logistic scale with a hidden covariate these are not the slopes of E[Y | x], so it is not an oracle)
#   interactions      covariates that also enter as arm-by-covariate terms (treatment-effect heterogeneity)
# Model: logistic (binary) or linear (continuous), fitted by (weighted) maximum likelihood. g-computation: p_a = mean over
# ALL current participants (both arms) of g(eta(x_i, arm = a)), effect = p_1 - p_0: the marginal effect in the current
# trial population. Standard errors: first-order influence-function (sandwich) variance with each record's contribution
#   c_j = 1{j current} (h_j - hbar) / n_cur + G' A^-1 w_j s_j,    A = sum_j w_j v_j x_j x_j',  s_j = x_j (y_j - mu_j),
# h_j the record's g-computation contrast, G its mean gradient; contributions are centred within the three sampling strata
# (current treated, current controls, external controls: fixed sample sizes), which removes between-source score means
# that pooling under drift creates and the design does not sample. Propensity weights and their normalisation are treated
# as fixed (their estimation uncertainty is not propagated). Decision: one-sided Wald z-test of each rule
# (frequentist_decisions), the same rule as PSCL's Wald form.

engine_adj_reg <- function(dataset, params, estimand, execution, rules = list()) {
  df <- read_participant_level(dataset)
  iss <- pl_issues(dataset, df)
  if (length(iss)) stop(paste(iss, collapse = "; "))
  af <- pl_analysis_frame(dataset, df)
  cont <- is_continuous(dataset)
  adjust <- params$adjust %||% TRUE
  a0 <- as.numeric(params$external_weight %||% 0)
  psw <- params$ps_weight %||% "none"
  slopes <- params$covariate_slopes
  inter <- as.character(unlist(params$interactions %||% list()))
  if (!is.logical(adjust) || length(adjust) != 1 || is.na(adjust)) stop("adjust must be TRUE or FALSE")
  if (length(a0) != 1 || !is.finite(a0) || a0 < 0 || a0 > 1) stop("external_weight must be a number in [0, 1]")
  if (!(psw %in% c("none", "odds"))) stop("ps_weight must be 'none' or 'odds'")
  if (psw != "none" && a0 == 0) stop("ps_weight needs external_weight > 0 (no external control enters the model)")
  if (!adjust && (!is.null(slopes) || length(inter))) stop("covariate_slopes and interactions need adjust = TRUE")
  if (!is.null(slopes) && length(inter)) stop("covariate_slopes (known slopes) and interactions cannot be combined")
  labels <- unname(af$labels); covs <- af$covariates
  bad <- setdiff(inter, labels)
  if (length(bad)) stop(sprintf("interactions: unknown covariate(s) %s (dataset covariates: %s)", paste(bad, collapse = ", "), paste(labels, collapse = ", ")))
  fr <- af$frame
  cur <- fr$grp == 1; ext <- !cur
  if (a0 > 0 && !any(ext)) stop("external_weight > 0 needs external control records")
  level <- execution$credible_level %||% 0.95
  w <- ifelse(cur, 1, a0)
  ps_diag <- NULL
  if (psw == "odds") {
    ps <- unname(stats::glm.fit(cbind(1, as.matrix(fr[covs])), as.numeric(cur), family = stats::binomial())$fitted.values)
    odds <- ps[ext] / (1 - ps[ext])
    wr <- odds / mean(odds)
    w[ext] <- a0 * wr
    smd <- lapply(seq_along(covs), function(k) {
      x <- fr[[covs[k]]]; sdp <- sqrt((stats::var(x[cur]) + stats::var(x[ext])) / 2)
      if (!is.finite(sdp) || sdp == 0) sdp <- NA_real_
      list(covariate = labels[k], before = (mean(x[ext]) - mean(x[cur])) / sdp, after_weighting = (sum(wr * x[ext]) / sum(wr) - mean(x[cur])) / sdp)
    })
    ps_diag <- list(ps_model = sprintf("logistic regression of current-trial membership on %s, main effects, all %d current and %d external records", paste(labels, collapse = ", "), sum(cur), sum(ext)),
                    trimming = list(n_external = sum(ext), n_trimmed = 0L, n_retained = sum(ext), note = "no trimming: every external control keeps its odds weight"),
                    weighting = list(definition = "external weight = external_weight x odds e / (1 - e) rescaled to mean 1 over the external controls",
                                     kish_ess = sum(wr)^2 / sum(wr^2), n_external = sum(ext), max_rescaled_weight = max(wr), weight_ratio_max_min = max(wr) / min(wr)),
                    smd = list(definition = "(external mean - current mean) / sqrt((var_current + var_external) / 2) over all current participants; after_weighting uses the odds-weighted external mean",
                               rows = smd))
  }
  use <- w > 0
  trt <- as.numeric(fr$arm == "treatment")
  Xc <- as.matrix(fr[covs]); colnames(Xc) <- labels
  design <- function(arm) {
    X <- cbind(intercept = 1, arm = arm)
    if (adjust && is.null(slopes)) X <- cbind(X, Xc)
    if (length(inter)) X <- cbind(X, Xc[, inter, drop = FALSE] * arm)
    if (length(inter)) colnames(X)[(ncol(X) - length(inter) + 1):ncol(X)] <- paste0("arm:", inter)
    X
  }
  off <- rep(0, nrow(fr))
  if (!is.null(slopes)) {
    sv <- unlist(slopes)
    if (!setequal(names(sv), labels) || any(!is.finite(as.numeric(sv))))
      stop(sprintf("covariate_slopes must give one finite slope for each covariate (%s)", paste(labels, collapse = ", ")))
    off <- drop(Xc %*% as.numeric(sv[labels]))
  }
  X <- design(trt); y <- fr$y
  if (cont) {
    fit <- stats::lm.wfit(X[use, , drop = FALSE], y[use] - off[use], w[use])
    if (fit$rank < ncol(X)) stop("the outcome model is rank deficient (a covariate is constant or collinear)")
    beta <- fit$coefficients
    ginv <- function(e) e; dg <- function(e) rep(1, length(e)); vfun <- function(m) rep(1, length(m))
  } else {
    fit <- suppressWarnings(stats::glm.fit(X[use, , drop = FALSE], y[use], weights = w[use], offset = off[use], family = stats::quasibinomial(),
                                           control = stats::glm.control(epsilon = 1e-12, maxit = 100)))
    if (!fit$converged) stop("the logistic outcome model did not converge")
    if (fit$rank < ncol(X)) stop("the outcome model is rank deficient (a covariate is constant or collinear)")
    beta <- fit$coefficients
    if (any(!is.finite(beta))) stop("the logistic outcome model has non-finite coefficients")
    mu_fit <- fit$fitted.values
    if (any(mu_fit < 1e-8 | mu_fit > 1 - 1e-8)) stop("the logistic outcome model separates the data (fitted probabilities 0 or 1): no Wald interval")
    ginv <- stats::plogis; dg <- function(e) stats::dlogis(e); vfun <- function(m) m * (1 - m)
  }
  eta <- drop(X %*% beta) + off; mu <- ginv(eta)
  # g-computation over every current participant
  X0 <- design(rep(0, nrow(fr))); X1 <- design(rep(1, nrow(fr)))
  e0 <- drop(X0 %*% beta) + off; e1 <- drop(X1 %*% beta) + off
  h <- cbind(control = ginv(e0), treatment = ginv(e1)); h <- cbind(h, effect = h[, "treatment"] - h[, "control"])
  n_cur <- sum(cur)
  est <- colMeans(h[cur, , drop = FALSE])
  G0 <- colMeans(dg(e0[cur]) * X0[cur, , drop = FALSE]); G1 <- colMeans(dg(e1[cur]) * X1[cur, , drop = FALSE])
  G <- cbind(control = G0, treatment = G1, effect = G1 - G0)
  A <- crossprod(X[use, , drop = FALSE] * (w[use] * vfun(mu[use])), X[use, , drop = FALSE])
  S <- X * (w * (y - mu)); S[!use, ] <- 0                       # weighted score of each record
  Ainv <- solve(A)
  contrib <- S %*% Ainv %*% G                                   # n x 3
  contrib[cur, ] <- contrib[cur, ] + sweep(h[cur, , drop = FALSE], 2, est) / n_cur
  stratum <- ifelse(cur, ifelse(trt == 1, "current_treatment", "current_control"), "external")
  keep <- cur | use
  cen <- contrib[keep, , drop = FALSE]
  for (g in unique(stratum[keep])) { i <- stratum[keep] == g; cen[i, ] <- sweep(cen[i, , drop = FALSE], 2, colMeans(cen[i, , drop = FALSE])) }
  se <- sqrt(colSums(cen^2))
  # coefficient sandwich (same centring) for the record
  sc <- S[keep, , drop = FALSE]
  for (g in unique(stratum[keep])) { i <- stratum[keep] == g; sc[i, ] <- sweep(sc[i, , drop = FALSE], 2, colMeans(sc[i, , drop = FALSE])) }
  vbeta <- Ainv %*% crossprod(sc) %*% Ainv
  z <- stats::qnorm(1 - (1 - level) / 2)
  q <- if (cont) c(control = "mean_control", treatment = "mean_treatment", effect = "mean_difference") else c(control = "p_control", treatment = "p_treatment", effect = "risk_difference")
  se_method <- "first-order influence-function (sandwich) variance, contributions centred within the sampling strata (current treated, current controls, external controls); includes the covariate-distribution term of the g-computation; propensity weights treated as fixed"
  basis <- if (a0 %in% c(0, 1) && psw == "none") "maximum_likelihood" else "weighted_likelihood"
  model_desc <- sprintf("%s regression of the outcome on arm%s%s%s, %s",
                        if (cont) "linear" else "logistic",
                        if (adjust && is.null(slopes)) paste0(" + ", paste(labels, collapse = " + ")) else "",
                        if (!is.null(slopes)) sprintf(" with the covariate slopes fixed (offset %s)", paste(sprintf("%g %s", as.numeric(unlist(slopes)[labels]), labels), collapse = " + ")) else "",
                        if (length(inter)) paste0(" + arm x (", paste(inter, collapse = ", "), ")") else "",
                        if (a0 == 0) "current trial only" else sprintf("current trial plus %d external controls with weight %s%s (no study indicator)", sum(ext), format(a0), if (psw == "odds") " x rescaled PS odds" else ""))
  summ <- function(k, note) {
    list(estimate = unname(est[k]), se = unname(se[k]), se_method = se_method,
         interval = list(type = "wald_confidence", level = level, lower = unname(est[k] - z * se[k]), upper = unname(est[k] + z * se[k])),
         basis = basis, note = note)
  }
  estimates <- stats::setNames(list(
    summ("control", "g-computation: mean over all current participants of the fitted control-arm outcome"),
    summ("treatment", "g-computation: mean over all current participants of the fitted treatment-arm outcome"),
    summ("effect", "g-computation: marginal effect in the current trial population (treatment minus control)")), unname(q))
  warns <- character()
  fdec <- list()
  for (r in rules) {
    k <- names(q)[match(r$quantity, q)]
    if (is.na(k)) next
    if (!(is.finite(se[k]) && se[k] > 0)) { warns <- c(warns, sprintf("no positive standard error for %s: decision rule '%s' not evaluated", r$quantity, r$name)); next }
    zz <- unname((est[k] - r$threshold) / se[k])
    p <- if (identical(r$direction, "greater")) stats::pnorm(zz, lower.tail = FALSE) else stats::pnorm(zz)
    fdec[[length(fdec) + 1]] <- list(name = r$name, quantity = r$quantity, direction = r$direction, threshold = r$threshold, p_value = p, statistic = zz,
                                     test = "one-sided Wald z-test, influence-function SE")
  }
  coef_tab <- lapply(seq_along(beta), function(i) list(term = colnames(X)[i], estimate = unname(beta[i]), se = sqrt(vbeta[i, i])))
  borrowing <- list(
         weight = list(value = a0, definition = "external_weight_fixed",
                       note = sprintf("fixed weight of each external control in the outcome model (0 = trial only, 1 = full pooling after adjustment)%s; not data-dependent",
                                      if (psw == "odds") ", multiplied by its rescaled PS odds" else "")),
         prior_description = sprintf("ADJ_REG: %s; g-computation over the current trial", model_desc),
         conflict_diagnostics = list(model = model_desc, coefficients = coef_tab, n_records = sum(use),
                                     coefficient_se = "sandwich, same centring as the estimates"),
         ps_diagnostics = ps_diag)
  list(estimates = estimates, decision_probabilities = list(), frequentist_decisions = fdec,
       borrowing = borrowing[!vapply(borrowing, is.null, logical(1))],
       warnings = warns,
       engine = engine_meta("analytic", "borrowengines", if (cont) "engine_adj_reg (lm.wfit, g-computation)" else "engine_adj_reg (glm.fit quasibinomial, g-computation)"))
}
