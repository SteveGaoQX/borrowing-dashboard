# B2 runs/8: jk against cjk standard errors on the same replicates (binary PSCL, distance allocation, 5 strata).
#   Rscript cjk_cell.R <cell> [first_rep last_rep]     writes results/<cell>_<first>-<last>.csv
# cjk leaves each participant out and refits everything (PS model, strata, trimming, overlaps, borrowing); jk holds the
# PS model and strata fixed. Per replicate and total_borrow: the RD estimate (the same for both) and the two SEs.
args <- commandArgs(TRUE); cell <- args[1]
suppressPackageStartupMessages({ library(psrwe); library(jsonlite) })
spec <- fromJSON(file.path("cells", paste0(cell, ".spec.json")))
d <- read.csv(file.path("cells", paste0(cell, ".reps.csv")), stringsAsFactors = FALSE)
r1 <- if (length(args) > 1) as.integer(args[2]) else 1; r2 <- if (length(args) > 2) as.integer(args[3]) else spec$reps
dir.create("results", showWarnings = FALSE); out <- file.path("results", sprintf("%s_%04d-%04d.csv", cell, r1, r2))
covs <- c("x1", "x2", "x3", "x4"); rows <- list()
for (r in r1:r2) {
  x <- d[d$rep == r, ]
  fr <- data.frame(grp = as.integer(x$source == "current"), arm = x$arm, y = x$outcome, x[covs])
  ps <- suppressWarnings(psrwe_est(fr, v_covs = covs, v_grp = "grp", cur_grp_level = 1, v_arm = "arm", ctl_arm_level = "control",
                                   ps_method = "logistic", nstrata = spec$n_strata, trim_ab = "both", stra_ctl_only = TRUE))
  for (A in spec$total_borrow) {
    b <- psrwe_borrow(ps, total_borrow = A, method = spec$allocation)
    jk <- suppressWarnings(psrwe_compl(b, v_outcome = "y", outcome_type = "binary", stderr_method = "jk"))$Effect$Overall_Estimate
    t0 <- proc.time()[3]
    cj <- suppressWarnings(psrwe_compl(b, v_outcome = "y", outcome_type = "binary", stderr_method = "cjk"))$Effect$Overall_Estimate
    rows[[length(rows) + 1]] <- data.frame(rep = r, total_borrow = A, rd = jk$Mean, se_jk = jk$StdErr, rd_cjk = cj$Mean, se_cjk = cj$StdErr,
                                           seconds_cjk = proc.time()[3] - t0)
  }
  if (r %% 10 == 0) { write.csv(do.call(rbind, rows), out, row.names = FALSE); cat(cell, r, "\n") }
}
write.csv(do.call(rbind, rows), out, row.names = FALSE)
