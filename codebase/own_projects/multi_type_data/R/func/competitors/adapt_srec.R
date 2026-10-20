# R/func/competitors/adapt_srec.R
#
# Adapter: wraps SrEC / SelectiveIntegrative (R/func/Selective_integrate.R
# + R/func/SrEC_orginal_func.R) into the shared one-sided RMST-difference
# superiority decision used by every competitor in this directory.
#
# Which SrEC estimator is "the" point estimate
# ---------------------------------------------
# srEC_Surv() (R/func/SrEC_orginal_func.R) returns three AIPCW estimates:
#   - aipcw.RCT  ("RCT" column): RCT-only, ignores external data entirely.
#   - aipcw      ("ACW" column): RCT + FULL external-control pool, no
#                selection - naive covariate-adjusted pooling.
#   - aipcw_lasso ("LASSO" column): RCT + SELECTIVELY borrowed external
#                controls, via the adaptive-lasso subject-level
#                compatibility penalty that is SrEC's actual methodological
#                contribution (the function's own roxygen header literally
#                labels this "RCT with selective EC estimate").
# We use the LASSO column as our point estimate. This is SrEC's own
# headline estimator, not a naive or crippled substitute: the fallback
# logic in run_SelectiveIntegrative() (R/func/Selective_integrate.R) sets
# aipcw_lasso <- aipcw.RCT whenever no external subject survives selection
# (result$subset.idx is empty), i.e. the selective estimator is designed to
# degrade gracefully to RCT-only, not to naive full pooling - confirming
# LASSO/aipcw_lasso is the estimator the method's authors intend to be
# read off by default.
#
# Standard error: NATIVE bootstrap, not double-bootstrapped
# ------------------------------------------------------------
# compute_SI_boot() already performs a stratified bootstrap (resamples RCT
# treated / RCT control / external control separately, each at its own
# original size - see R/func/Selective_integrate.R) and returns the full
# B-replicate distribution of all three estimators. We take our SE directly
# from sd(boot_samples[, "LASSO"]) rather than wrapping run_srec() in this
# directory's generic bootstrap_rmst_se() - that would bootstrap on top of
# a bootstrap, inflating variance and wasting compute for no benefit.
#
# Dependencies this file assumes are ALREADY sourced by the caller (mirrors
# this repo's convention - see R/func/test_SrEC.R for the analogous
# standalone test):
#   library(SelectiveIntegrative); library(here); library(glmnet); library(survival)
#   source(here("R","func","Selective_integrate.R"))
#     # ^ Selective_integrate.R itself sources SrEC_orginal_func.R and binds
#     #   RMST/RMST.surv from the SelectiveIntegrative namespace, so it does
#     #   not need to be sourced separately.
#   source(here("R","func","competitors","competitor_decision.R"))  # rmst_decision_from_est

#' Run SrEC (Selective robust External-Control borrowing) and return a
#' one-sided RMST-difference superiority decision.
#'
#' @param comp_data Output of `build_competitor_data()`.
#' @param cutpts    Accepted only for call-signature uniformity with the
#'   other adapters (`run_all_competitors()` calls every adapter with the
#'   same argument list) - SrEC does NOT use it. Its own AIPCW evaluation
#'   grid `cutpts_acw` is a dense grid built from `rmst_tau` alone, mirroring
#'   `R/func/test_SrEC.R`'s `dense_grid <- seq(0, rmst_tau, by = 1)`.
#' @param rmst_tau  RMST truncation time tau.
#' @param alpha     One-sided type-I error level for the decision. Default 0.05.
#' @param B         Number of SrEC-native bootstrap replicates
#'   (`compute_SI_boot(..., B = B)`). Default 200.
#' @param seed      Optional integer seed for `compute_SI_boot()`.
#' @param covs      Covariate names passed to `run_SelectiveIntegrative()`
#'   (propensity/outcome/censoring model predictors). Default `c("X")`,
#'   the null covariate `build_competitor_data()` attaches.
#'
#' @return `list(method = "srec", decision, rmst_diff, se, prob_positive, extra)`.
#'   `extra` carries the Wald `z`, `borrow_num` (number of external controls
#'   selected by the adaptive-lasso penalty on the ORIGINAL data),
#'   `B_requested`, and `B_successful` (native-bootstrap replicates that did
#'   not error, after compute_SI_boot()'s own NA-row removal).
run_srec <- function(comp_data, cutpts, rmst_tau, alpha = 0.05, B = 50,
                      seed = NULL, covs = c("X"), cutpts_acw_by = 2) {
  # AIPCW evaluation grid. test_SrEC.R uses by = 1 (dense); we default to
  # by = 2 for cost (each SrEC bootstrap replicate refits the full AIPCW +
  # adaptive-lasso over EVERY grid point, ~30s/rep at by=1 vs ~half at by=2).
  # A grid-sensitivity check (by = 1 / 2 / 2.5) confirmed the point RMST-diff
  # moves negligibly; keep cutpts_acw_by = 1 if a faithful dense grid is wanted.
  cutpts_acw <- seq(0, rmst_tau, by = cutpts_acw_by)
  cutpts_acw <- cutpts_acw[cutpts_acw > 0 & cutpts_acw <= rmst_tau]

  boot <- tryCatch(
    compute_SI_boot(data = comp_data, cutpts_acw = cutpts_acw,
                    covs = covs, rmst_tau = rmst_tau, B = B, seed = seed),
    error = function(e) NULL)

  # compute_SI_boot() names the estimator columns "RCT.RMST" / "ACW.RMST" /
  # "LASSO.RMST" (the inner RMST() output carries a "RMST" name that c() nests
  # under the RCT/ACW/LASSO tag), so match by the "LASSO" prefix rather than an
  # exact "LASSO" key. LASSO = SrEC's selective-borrowing headline estimator.
  bad <- is.null(boot) || is.null(boot$point_est) ||
    length(grep("LASSO", names(boot$point_est))) == 0L
  if (bad) {
    return(list(method = "srec", decision = NA_integer_, rmst_diff = NA_real_,
                se = NA_real_, prob_positive = NA_real_,
                extra = list(note = "compute_SI_boot failed / no LASSO estimate",
                             B_requested = B, B_successful = 0L)))
  }
  lasso_nm  <- grep("LASSO", names(boot$point_est), value = TRUE)[1]
  rmst_diff <- unname(boot$point_est[[lasso_nm]])
  se <- unname(stats::sd(boot$boot_samples[, lasso_nm], na.rm = TRUE))

  dec <- rmst_decision_from_est(rmst_diff, se, alpha = alpha)

  list(
    method = "srec",
    decision = dec$decision,
    rmst_diff = rmst_diff,
    se = se,
    prob_positive = dec$prob_positive,
    extra = list(
      z = dec$z,
      borrow_num = boot$borrow_num,
      B_requested = boot$B_requested,
      B_successful = boot$B_successful
    )
  )
}
