# R/func/competitors/competitor_decision.R
#
# Shared decision + resampling-variance helpers for the 4 competitor-method
# adapters (SrEC, TAN, freq_ppp, CWPP). All 4 competitors ultimately need to
# answer the SAME question our Bayesian method answers: is there a
# one-sided RMST-difference superiority signal for treatment over control
# at level alpha? This file turns "point estimate + standard error" into
# that decision, and (for methods whose native output does not carry a
# usable se for the RMST-difference) supplies a stratified bootstrap to get
# one.

#' One-sided RMST-difference superiority decision from a point estimate + se
#'
#' Mirrors the Bayesian method's decision rule
#' `P(RMST_diff > 0) > 1 - alpha` with its frequentist Wald analogue:
#' `z = rmst_diff / se`, `decision = 1{z > qnorm(1 - alpha)}`, reporting
#' `prob_positive = Phi(z)` as the frequentist stand-in for
#' `P(RMST_diff > 0)` under the usual asymptotic-normality approximation
#' for the point estimate.
#'
#' @param rmst_diff Point estimate of RMST(treatment) - RMST(control).
#' @param se        Standard error of `rmst_diff` (e.g. a bootstrap SE).
#' @param alpha     One-sided type-I error level. Default 0.05.
#'
#' @return `list(decision, prob_positive, z)`. If `rmst_diff`/`se` are not
#'   finite, or `se <= 0`, all three come back `NA` (`decision` as
#'   `NA_integer_`) rather than throwing, so one degenerate
#'   replicate/method does not halt a batch run.
rmst_decision_from_est <- function(rmst_diff, se, alpha = 0.05) {
  bad <- !is.finite(rmst_diff) || !is.finite(se) || se <= 0
  if (bad) {
    return(list(decision = NA_integer_, prob_positive = NA_real_, z = NA_real_))
  }
  z <- rmst_diff / se
  list(
    decision = as.integer(z > stats::qnorm(1 - alpha)),
    prob_positive = stats::pnorm(z),
    z = z
  )
}

#' Stratified-bootstrap standard error for an RMST-difference estimator
#'
#' Resamples rows WITH replacement WITHIN each stratum defined by the
#' `strata` columns (default `c("E","Z")` = external control / concurrent
#' control / concurrent treatment), preserving each stratum's original
#' sample size. This keeps the design (external n, concurrent-control n,
#' concurrent-treatment n) fixed across replicates - the same scheme
#' SrEC's own native bootstrap uses (`compute_SI_boot()` in
#' `R/func/Selective_integrate.R` resamples `idx_Z`/`idx_C`/`idx_E`
#' separately with `replace = TRUE`, each at its own original size).
#'
#' @param comp_data    Output of `build_competitor_data()`; must contain
#'   the `strata` columns.
#' @param estimator_fn Function `function(boot_df) -> scalar RMST-diff`.
#'   Wrapped in `tryCatch()` per replicate; a replicate that errors (or
#'   returns something that isn't a length-1 numeric) is recorded as `NA`
#'   and does not stop the loop.
#' @param B      Number of bootstrap replicates. Default 200.
#' @param strata Character vector of column names defining resampling
#'   strata. Default `c("E","Z")`.
#' @param seed   Optional integer. If supplied, the whole bootstrap loop
#'   runs on a private RNG stream seeded reproducibly (via
#'   `withr::with_seed()` when available, else a manual `.Random.seed`
#'   save/restore - mirrors `build_competitor_data.R`'s
#'   `.draw_null_covariate()`), and the caller's ambient `.Random.seed` is
#'   left untouched. If `NULL` (default), the ambient RNG stream is used
#'   directly and results are not reproducible across calls.
#'
#' @return `list(se, boot, n_ok, n_fail)`: `boot` is a length-`B` numeric
#'   vector (`NA_real_` for failed replicates); `se = sd(boot, na.rm =
#'   TRUE)` (`NA_real_` if fewer than 2 successful replicates); `n_ok` /
#'   `n_fail` count successes/failures out of `B`.
bootstrap_rmst_se <- function(comp_data, estimator_fn, B = 200,
                               strata = c("E", "Z"), seed = NULL) {
  stopifnot(all(strata %in% names(comp_data)))

  strat_key <- do.call(interaction, c(as.list(comp_data[strata]), list(drop = TRUE)))
  strat_idx <- split(seq_len(nrow(comp_data)), strat_key)
  # Drop any empty strata (interaction()/split() can retain unused levels
  # even with drop = TRUE in edge cases; an empty index set would make
  # sample() draw from 1:n instead of failing loudly).
  strat_idx <- strat_idx[vapply(strat_idx, length, integer(1)) > 0L]

  run_boot <- function() {
    vapply(seq_len(B), function(b) {
      boot_rows <- unlist(lapply(strat_idx, function(idx) {
        sample(idx, length(idx), replace = TRUE)
      }), use.names = FALSE)
      boot_df <- comp_data[boot_rows, , drop = FALSE]
      rownames(boot_df) <- NULL

      val <- tryCatch(estimator_fn(boot_df), error = function(e) NA_real_)
      val <- suppressWarnings(as.numeric(val))
      if (length(val) != 1L) val <- NA_real_
      val
    }, numeric(1))
  }

  if (!is.null(seed)) {
    if (requireNamespace("withr", quietly = TRUE)) {
      boot_vals <- withr::with_seed(seed, run_boot())
    } else {
      had_seed <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
      if (had_seed) {
        old_seed <- get(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
      }
      set.seed(seed)
      boot_vals <- run_boot()
      if (had_seed) {
        assign(".Random.seed", old_seed, envir = .GlobalEnv)
      } else if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) {
        rm(".Random.seed", envir = .GlobalEnv)
      }
    }
  } else {
    boot_vals <- run_boot()
  }

  n_ok <- sum(!is.na(boot_vals))
  se <- if (n_ok >= 2L) stats::sd(boot_vals, na.rm = TRUE) else NA_real_

  list(se = se, boot = boot_vals, n_ok = n_ok, n_fail = B - n_ok)
}
