# srEC_Surv (SelectiveIntegrative 2.0) with a bootstrap SE and Wald interval for the RMST difference at the last point of
# k_grid, for the trial-only AIPW, full-borrowing ACW and selective estimators. The package returns no SE (the paper
# bootstraps, B = 50). Each bootstrap sample resamples the trial and the external controls separately (each keeps its
# size) and redoes the whole fit, selection included; this is runs/4's bootstrap (run_figure2.R, boot_se).
#   source("srec_surv_boot.R"); srec_surv_boot(data_rt, data_ec, k_grid, X.pred.R, X.pred.A, X.pred.c, X.pred.f, B = 50)
srec_surv_boot <- function(data_rt, data_ec, k_grid, X.pred.R, X.pred.A, X.pred.c, X.pred.f, B = 50, level = 0.95,
                           seed = NULL) {
  warned <- character()                                # warnings of the fits (glm / Cox), kept rather than printed
  fit <- function(rt, ec) {
    o <- withCallingHandlers(suppressMessages(SelectiveIntegrative::srEC_Surv(data_rt = rt, data_ec = ec, k_grid = k_grid,
           X.pred.R = X.pred.R, X.pred.A = X.pred.A, X.pred.c = X.pred.c, X.pred.f = X.pred.f)),
           warning = function(cnd) { warned <<- c(warned, conditionMessage(cnd)); invokeRestart("muffleWarning") })
    last <- function(x) unname(x$est[nrow(x$est), "RMST"])
    list(est = c(aipw = last(o$aipcw.RCT), acw = last(o$aipcw), adapt = last(o$aipcw_lasso)), n_borrowed = length(o$subset.idx))
  }
  point <- fit(data_rt, data_ec)                       # the point fit comes first, before any seeding
  point_warnings <- warned; warned <- character()
  if (!is.null(seed)) set.seed(seed)
  why <- character(B)                                  # why a resample failed ("" when it was fitted)
  boot <- t(vapply(seq_len(B), function(b) {
    rt <- data_rt[sample.int(nrow(data_rt), replace = TRUE), , drop = FALSE]
    ec <- data_ec[sample.int(nrow(data_ec), replace = TRUE), , drop = FALSE]
    if (k_grid[1] < min(c(rt$Y, ec$Y))) {             # srEC_Surv's findInterval would give index 0 (see the engine)
      why[b] <<- "first grid point before the earliest follow-up time"
      return(c(aipw = NA_real_, acw = NA_real_, adapt = NA_real_))
    }
    tryCatch(fit(rt, ec)$est, error = function(e) { why[b] <<- conditionMessage(e); c(aipw = NA_real_, acw = NA_real_, adapt = NA_real_) })
  }, numeric(3)))
  se <- apply(boot, 2, sd, na.rm = TRUE); zq <- qnorm(1 - (1 - level) / 2)
  errors <- as.list(table(why[nzchar(why)]))           # reason -> number of resamples
  list(est = point$est, se = se, lower = point$est - zq * se, upper = point$est + zq * se,
       boot_ok = sum(stats::complete.cases(boot)), errors = errors, n_borrowed = point$n_borrowed, B = B, level = level,
       point_warnings = point_warnings, boot_warnings = warned)
}
