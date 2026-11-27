# A3a survival extension: normalized Gamma-PWE power prior, empirical-Bayes
# discounts (marginal MLE), one discount per study shared across intervals.
# This is an in-house extension, not an implementation supplied by StudyPrior.
eb_pp_survival_prior <- function(delta, hs, vague) {
  list(shape = vague$shape + drop(crossprod(delta, hs$r)),
       rate = vague$rate + drop(crossprod(delta, hs$E)))
}

eb_pp_survival_log_marginal <- function(delta, hs, cc, vague) {
  pr <- eb_pp_survival_prior(delta, hs, vague)
  sum(lgamma(pr$shape + cc$r) - lgamma(pr$shape) - cc$r * log(pr$rate) -
        (pr$shape + cc$r) * log1p(cc$E / pr$rate))
}

eb_pp_survival_gradient <- function(delta, hs, cc, vague) {
  pr <- eb_pp_survival_prior(delta, hs, vague)
  da <- digamma(pr$shape + cc$r) - digamma(pr$shape) - log1p(cc$E / pr$rate)
  db <- pr$shape / pr$rate - (pr$shape + cc$r) / (pr$rate + cc$E)
  drop(hs$r %*% da + hs$E %*% db)
}

eb_pp_survival_fit <- function(hs, cc, vague, weight_mode = "combined", grid_size = 257L) {
  if (hs$H < 1) stop("EB_PP requires at least one historical study", call. = FALSE)
  if (!(weight_mode %in% c("combined", "pooled"))) stop("weight_mode must be combined or pooled", call. = FALSE)
  if (length(grid_size) != 1 || !is.finite(grid_size) || grid_size < 65 ||
      grid_size > 4097 || grid_size != as.integer(grid_size))
    stop("grid_size must be an integer from 65 to 4097", call. = FALSE)
  if (any(!is.finite(c(hs$r, hs$E, cc$r, cc$E))) || any(c(hs$r, hs$E, cc$r, cc$E) < 0) ||
      any(hs$r > 0 & hs$E == 0) || any(cc$r > 0 & cc$E == 0))
    stop("events and exposure must be finite and nonnegative; positive events require positive exposure", call. = FALSE)
  expand <- function(d) if (weight_mode == "pooled") rep(d, hs$H) else d
  H <- if (weight_mode == "pooled") 1L else hs$H
  fn <- function(d) eb_pp_survival_log_marginal(expand(d), hs, cc, vague)
  gr <- function(d) {
    g <- eb_pp_survival_gradient(expand(d), hs, cc, vague)
    if (weight_mode == "pooled") sum(g) else g
  }
  # A flat objective supplies no evidence for borrowing: deterministic zero tie rule.
  if (sum(cc$E) == 0 || sum(hs$E) == 0)
    return(list(delta = rep(0, hs$H), log_marginal = fn(rep(0, H)), n_starts = 0L,
                n_failed = 0L, flat = TRUE, weight_mode = weight_mode))
  if (H == 1L) {
    # Scan boundaries and near-zero scales, then refine EVERY sampled local peak.
    # A single optimize() call would assume a unimodal objective.
    x <- sort(unique(c(0, 1, seq(0, 1, length.out = grid_size), 10^seq(-12, -2, length.out = 41))))
    y <- numeric(length(x))
    for (k in seq_len(hs$K)) {
      A <- vague$shape+x*sum(hs$r[, k]); B <- vague$rate+x*sum(hs$E[, k])
      y <- y+lgamma(A+cc$r[k])-lgamma(A)-cc$r[k]*log(B)-(A+cc$r[k])*log1p(cc$E[k]/B)
    }
    peaks <- which(y[2:(length(y)-1)] >= y[1:(length(y)-2)] &
                     y[2:(length(y)-1)] >= y[3:length(y)]) + 1L
    cand <- c(0, 1, x[which.max(y)])
    for (i in peaks) cand <- c(cand, optimize(fn, x[c(i-1, i+1)], maximum = TRUE, tol = 1e-10)$maximum)
    val <- vapply(cand, fn, 0)
    near <- which(val >= max(val) - 1e-10)
    d <- min(cand[near])
    return(list(delta = expand(d), log_marginal = fn(d), n_starts = length(peaks),
                n_failed = 0L, flat = diff(range(y)) < 1e-10, weight_mode = weight_mode))
  }
  starts <- if (H <= 3L) as.matrix(expand.grid(rep(list(c(0, .5, 1)), H))) else
    rbind(rep(0, H), rep(.1, H), rep(.5, H), rep(1, H), diag(H), 1-diag(H))
  starts <- unique(rbind(starts, rep(.005, H)))
  candidates <- lapply(seq_len(nrow(starts)), function(i) {
    tryCatch(optim(starts[i, ], fn, gr, method = "L-BFGS-B", lower = rep(0, H), upper = rep(1, H),
                   control = list(fnscale = -1, factr = 1e5, pgtol = 1e-9, maxit = 1000)),
             error = function(e) list(convergence = 99L))
  })
  good <- Filter(function(o) o$convergence == 0L && is.finite(o$value), candidates)
  if (!length(good)) stop("EB_PP optimization failed at every starting point", call. = FALSE)
  best <- good[[which.max(vapply(good, function(o) o$value, 0))]]
  list(delta = pmin(1, pmax(0, best$par)), log_marginal = best$value,
       n_starts = nrow(starts), n_failed = length(candidates)-length(good), flat = FALSE, weight_mode = weight_mode)
}

engine_eb_pp_survival <- function(dataset, params, estimand, execution, rules = list()) {
  if (!is_survival(dataset)) stop("EB_PP has no executable engine for this endpoint; survival only", call. = FALSE)
  if (!identical(params$engine %||% "marginal_mle", "marginal_mle"))
    stop("survival EB_PP has only the marginal_mle engine", call. = FALSE)
  mode <- params$weight_mode %||% "combined"
  grid <- params$grid_size %||% 257L
  hs <- hist_surv(dataset); cc <- arm_surv(dataset$current$control)
  vague <- need_gamma_prior(estimand$control_vague_prior, "estimand.control_vague_prior")
  fit <- eb_pp_survival_fit(hs, cc, vague, mode, grid)
  # Conditional on the estimated powers, reuse the tested conjugate engine.
  out <- engine_pp_fixed_survival(dataset, list(a0 = fit$delta), estimand, execution, rules)
  total <- sum(hs$E)
  fraction <- if (total > 0) sum(fit$delta * rowSums(hs$E)) / total else 0
  out$borrowing$weight <- list(value = fraction, definition = "eb_marginal_mle_exposure_fraction",
    note = "exposure-weighted mean of per-study marginal-MLE discounts; individual powers in conflict_diagnostics.delta_hat")
  out$borrowing$conflict_diagnostics <- c(fit, list(delta_hat = I(fit$delta), study_ids = I(hs$id),
    historical_events_borrowed = sum(fit$delta * rowSums(hs$r)),
    historical_exposure_borrowed = sum(fit$delta * rowSums(hs$E)), grid_size = grid))
  out$borrowing$prior_description <- paste("A3a in-house survival extension: normalized Gamma-PWE power prior;",
    mode, "marginal-MLE powers, shared across time intervals; plug-in inference conditional on estimated powers")
  out$warnings <- c(out$warnings,
    "Empirical-Bayes plug-in inference conditions on estimated discounts; discount uncertainty is not propagated.",
    if (fit$flat) "Marginal likelihood is uninformative about borrowing; zero discounts selected by the tie rule.",
    if (fit$n_failed) sprintf("%d optimizer starts failed; the best converged start was used", fit$n_failed))
  out$engine <- engine_meta("marginal_mle", "borrowengines", "engine_eb_pp_survival")
  out
}
