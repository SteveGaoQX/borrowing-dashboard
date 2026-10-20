# R/func/competitors/adapt_freq_ppp.R
#
# Adapter: freq_ppp (Kwiatkowski case-weighted power prior, fit_adaptive_ph)
# -> shared one-sided superiority decision, using the method's OWN NATIVE
# inference (option B).
#
# DECISION (type-I error / power): the method's native one-sided log-HR test
# from its OWN vcov(fit_final) SE — exactly what the Kwiatkowski code does
# (se_z = sqrt(vcov["Z","Z"]), decision = upper log-HR CI < 0). We do NOT
# bootstrap and do NOT delta-transport vcov to the RMST scale (that transport
# was the invalid step). log-HR z_hr = log_HR/se (negative = treatment better);
# one-sided superiority probability = Phi(-z_hr); decision = prob > 1 - alpha.
# Under PH data, "HR < 1" <=> "RMST-diff > 0", so this go/no-go is directly
# comparable to the RMST-diff decisions of our method and SrEC.
#
# POINT ESTIMATE for bias/RMSE: the method's marginal RMST-difference
# (fit$rmst$diff), on the common RMST scale.
#
# (B/seed accepted for signature uniformity; unused — no resampling here.)
# Assumes caller sourced: library(MASS); library(ks); library(survival); freq_ppp.R.

run_freq_ppp <- function(comp_data, cutpts, rmst_tau, alpha = 0.05,
                          B = NULL, seed = NULL, cov.names = "X",
                          nsamp_param = 10, nrep = 1000,
                          c_star = 0.5, p_star = 1, q = 20, power_eta = 0.975) {

  fail <- function(note) list(method = "freq_ppp", decision = NA_integer_,
                              rmst_diff = NA_real_, se = NA_real_, prob_positive = NA_real_,
                              extra = list(note = note, se_method = "native_HR_vcov"))

  fit <- tryCatch(
    fit_adaptive_ph(data = comp_data, cutpts = cutpts, cov.names = cov.names,
                    treat.flag = TRUE, nsamp_param = nsamp_param, nrep = nrep,
                    c_star = c_star, p_star = p_star, q = q,
                    rmst_tau = rmst_tau, power_eta = power_eta),
    error = function(e) NULL)
  if (is.null(fit) || is.null(fit$rmst) || !is.finite(fit$rmst$diff)) return(fail("point fit failed"))
  rmst_diff <- fit$rmst$diff

  z_hr <- tryCatch(unname(fit$z_score), error = function(e) NA_real_)     # log_HR / se
  if (!is.finite(z_hr)) {
    z_hr <- tryCatch(unname(fit$log_HR) / unname(fit$se), error = function(e) NA_real_)
  }
  prob <- if (is.finite(z_hr)) stats::pnorm(-z_hr) else NA_real_          # P(HR<1), one-sided
  dec  <- if (is.finite(prob)) as.integer(prob > 1 - alpha) else NA_integer_

  list(
    method = "freq_ppp",
    decision = dec,
    rmst_diff = rmst_diff,
    se = tryCatch(unname(fit$se), error = function(e) NA_real_),          # HR-scale SE (reference)
    prob_positive = prob,
    extra = list(z_hr = z_hr, HR = tryCatch(unname(fit$HR), error = function(e) NA_real_),
                 se_method = "native_HR_vcov")
  )
}
