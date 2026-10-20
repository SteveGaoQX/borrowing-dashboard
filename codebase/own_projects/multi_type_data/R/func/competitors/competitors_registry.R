# R/func/competitors/competitors_registry.R
#
# Single entry point the exp/7 harness calls: run every requested competitor
# on one competitor-data frame and return a tidy per-method table of
# one-sided RMST-difference decisions. Each method is tryCatch-wrapped so a
# single method's failure does not abort the others (failed -> decision NA).
#
# Assumes the caller has sourced build_competitor_data.R, competitor_decision.R,
# the four adapters (adapt_srec/tan/freq_ppp/cwpp), and the underlying method
# source files + their packages.

#' @param comp_data Output of build_competitor_data().
#' @param cutpts    Piecewise-exp cutpoints.
#' @param rmst_tau  RMST truncation time.
#' @param alpha     One-sided level. Default 0.05.
#' @param B         Bootstrap replicates (passed to every adapter). Default 50.
#' @param seed      Optional integer seed (each adapter gets the same seed).
#' @param which     Which competitors to run. Default all four.
#' @return data.frame(method, decision, rmst_diff, se, prob_positive), one row
#'   per requested method (order = `which`).
run_all_competitors <- function(comp_data, cutpts, rmst_tau, alpha = 0.05,
                                  B = 50, seed = NULL,
                                  which = c("srec", "tan", "freq_ppp", "cwpp")) {
  runners <- list(srec = run_srec, tan = run_tan,
                  freq_ppp = run_freq_ppp, cwpp = run_cwpp)
  which <- match.arg(which, choices = names(runners), several.ok = TRUE)

  rows <- lapply(which, function(m) {
    r <- tryCatch(
      runners[[m]](comp_data, cutpts = cutpts, rmst_tau = rmst_tau,
                   alpha = alpha, B = B, seed = seed),
      error = function(e) list(method = m, decision = NA_integer_,
                               rmst_diff = NA_real_, se = NA_real_, prob_positive = NA_real_,
                               extra = list(note = conditionMessage(e))))
    data.frame(method = r$method, decision = r$decision, rmst_diff = r$rmst_diff,
               se = r$se, prob_positive = r$prob_positive, stringsAsFactors = FALSE)
  })
  do.call(rbind, rows)
}
