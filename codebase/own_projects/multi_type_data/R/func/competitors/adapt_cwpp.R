# R/func/competitors/adapt_cwpp.R
#
# Adapter: CWPP (commensurate / case-weighted power-prior PWE borrowing) ->
# shared one-sided RMST-difference superiority decision.
#
# fit_comm_ppp() returns only a HR natively, but ALSO returns its fitted weighted
# PWE Poisson GLM ($fit). We compute the same marginal RMST-diff estimand from
# that GLM via marginal_rmst_diff_from_glm() (competitor_rmst_glm.R), reusing
# freq_ppp's own standardization (Z forced 1/0 over the RCT covariate dist).
#
# SE: STRATIFIED BOOTSTRAP of the WHOLE two-stage procedure — same reason as
# freq_ppp: the commensurate power-prior weights are ESTIMATED from the data and
# borrowing is data-adaptive, so a single-fit vcov delta method is anti-
# conservative. Bootstrap the full pipeline (resample -> re-estimate weights ->
# weighted fit -> marginal RMST-diff). Stan skipped (run_stan=FALSE).
#
# Assumes caller sourced: library(MASS); library(ks); library(survival);
#   freq_ppp.R (calc_marginal_rmst); commensurate_ppp.R; competitor_rmst_glm.R
#   (marginal_rmst_diff_from_glm); competitor_decision.R.

run_cwpp <- function(comp_data, cutpts, rmst_tau, alpha = 0.05, B = 50,
                      seed = NULL, cov.names = "X",
                      nsamp_param = 10, nrep = 1000, boot_nrep = 500,
                      p_star = 2, q = 20) {

  fail <- function(note) list(method = "cwpp", decision = NA_integer_,
                              rmst_diff = NA_real_, se = NA_real_, prob_positive = NA_real_,
                              extra = list(note = note, se_method = "bootstrap"))

  fit_once <- function(dat, this_nrep) {
    res <- tryCatch(
      fit_comm_ppp(data = dat, cutpts = cutpts, cov.names = cov.names, treat.flag = TRUE,
                   nsamp_param = nsamp_param, nrep = this_nrep, p_star = p_star, q = q,
                   run_stan = FALSE),
      error = function(e) NULL)
    if (is.null(res) || is.null(res$fit)) return(NULL)
    res
  }

  point_fit <- fit_once(comp_data, nrep)
  if (is.null(point_fit)) return(fail("point fit failed / NULL"))
  rmst_diff <- tryCatch(
    marginal_rmst_diff_from_glm(point_fit$fit, comp_data, cov.names, cutpts, rmst_tau),
    error = function(e) NA_real_)
  if (!is.finite(rmst_diff)) return(fail("rmst derivation failed"))

  estimator_fn <- function(boot_df) {
    f <- fit_once(boot_df, boot_nrep)
    if (is.null(f)) return(NA_real_)
    tryCatch(marginal_rmst_diff_from_glm(f$fit, boot_df, cov.names, cutpts, rmst_tau),
             error = function(e) NA_real_)
  }
  boot <- bootstrap_rmst_se(comp_data, estimator_fn, B = B, strata = c("E", "Z"), seed = seed)
  dec <- rmst_decision_from_est(rmst_diff, boot$se, alpha = alpha)

  list(
    method = "cwpp",
    decision = dec$decision,
    rmst_diff = rmst_diff,
    se = boot$se,
    prob_positive = dec$prob_positive,
    extra = list(z = dec$z, HR_freq = tryCatch(unname(point_fit$HR_freq), error = function(e) NA_real_),
                 se_method = "bootstrap", B_requested = B,
                 B_successful = boot$n_ok, n_fail = boot$n_fail)
  )
}
