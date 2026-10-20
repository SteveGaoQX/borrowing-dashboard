# R/func/competitors/adapt_tan.R
#
# Adapter: TAN (Tan weighted-Cox external-control borrowing, TAN_method) ->
# shared one-sided superiority decision, using the method's OWN NATIVE
# inference (option B).
#
# DECISION: TAN's native one-sided log-HR Wald test from its Cox vcov SE
# (TAN_method's own z_score; native decision = z_score < qnorm(1-power_eta)).
# We recompute a re-thresholdable superiority probability: z_hr = log_HR/se
# (negative = treatment better), prob = Phi(-z_hr), decision = prob > 1 - alpha
# — identical to TAN's native decision at the matching alpha. No bootstrap,
# no delta transport.
#
# POINT ESTIMATE for bias/RMSE: TAN's RMST-difference (est_diff, from
# survfit rmean at Z=1 minus Z=0), on the common RMST scale.
#
# c_adj_TAN = 10 (the median of TAN's own sweep {5,10,15,20}); power_eta only
# parameterizes the discarded native decision. (B/seed accepted, unused.)
# Assumes caller sourced: library(survival); library(dplyr); TAN_method.R.

run_tan <- function(comp_data, cutpts, rmst_tau, alpha = 0.05,
                     B = NULL, seed = NULL, c_adj_TAN = 10, power_eta = 0.975) {

  fail <- function(note) list(method = "tan", decision = NA_integer_,
                              rmst_diff = NA_real_, se = NA_real_, prob_positive = NA_real_,
                              extra = list(note = note, se_method = "native_HR_cox"))

  fit <- tryCatch(
    TAN_method(data = comp_data, c_adj_TAN = c_adj_TAN, rmst_tau = rmst_tau, power_eta = power_eta),
    error = function(e) NULL)
  if (is.null(fit) || !is.finite(fit$est_diff)) return(fail("fit failed"))
  rmst_diff <- unname(fit$est_diff)

  z_hr <- tryCatch(unname(fit$z_score), error = function(e) NA_real_)
  if (!is.finite(z_hr)) {
    z_hr <- tryCatch(unname(fit$estimate_mean) / unname(fit$estimate_se), error = function(e) NA_real_)
  }
  prob <- if (is.finite(z_hr)) stats::pnorm(-z_hr) else NA_real_
  dec  <- if (is.finite(prob)) as.integer(prob > 1 - alpha) else NA_integer_

  list(
    method = "tan",
    decision = dec,
    rmst_diff = rmst_diff,
    se = tryCatch(unname(fit$estimate_se), error = function(e) NA_real_),   # HR-scale SE (reference)
    prob_positive = prob,
    extra = list(z_hr = z_hr, c_adj_TAN = c_adj_TAN,
                 w_avg = tryCatch(mean(fit$w_TAN, na.rm = TRUE), error = function(e) NA_real_),
                 se_method = "native_HR_cox")
  )
}
