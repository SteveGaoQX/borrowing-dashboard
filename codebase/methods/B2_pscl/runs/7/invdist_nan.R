# B2 runs/7, diagnostic for the inverse_distance cells: how many replicates give an undefined (NaN) SE, and the rejection
# rate and coverage over the others.   Rscript invdist_nan.R <cell>    (writes results/<cell>.invdist_nan.json)
# Cause (see CHECK.md): with allocation inverse_distance a stratum whose overlap is 0 (fewer than 10 external
# controls) still gets the share 1 / (1 - 0); with a single external control there, N_borrow = 1 and the within-stratum
# jackknife that leaves it out has no external data left, so that stratum's SE, and the overall SE, are NaN.
suppressPackageStartupMessages({ library(psrwe); library(jsonlite) })
cell <- commandArgs(TRUE)[1]
spec <- fromJSON(file.path("cells", paste0(cell, ".spec.json"))); reps <- read.csv(file.path("cells", paste0(cell, ".reps.csv")))
covs <- c("x1", "x2", "x3", "x4"); A_grid <- c(25, 50, 100); z <- qnorm(0.975); truth <- spec$truth$risk_difference
res <- array(NA_real_, c(spec$reps, length(A_grid), 3))
for (r in seq_len(spec$reps)) {
  d <- reps[reps$rep == r, ]
  fr <- data.frame(grp = as.integer(d$source == "current"), arm = d$arm, y = d$outcome, d[covs])
  ps <- tryCatch(suppressWarnings(psrwe_est(fr, v_covs = covs, v_grp = "grp", cur_grp_level = 1, v_arm = "arm", ctl_arm_level = "control",
                                            ps_method = "logistic", nstrata = 5, trim_ab = "both", stra_ctl_only = TRUE)), error = function(e) NULL)
  if (is.null(ps)) next
  for (k in seq_along(A_grid)) {
    f <- tryCatch(suppressWarnings(psrwe_compl(psrwe_borrow(ps, total_borrow = A_grid[k], method = "inverse_distance"), v_outcome = "y",
                                               outcome_type = "binary", stderr_method = "jk")), error = function(e) NULL)
    if (!is.null(f)) res[r, k, ] <- c(f$Effect$Overall_Estimate$Mean, f$Effect$Overall_Estimate$StdErr, sum(f$Borrow$N_RWD == 1 & f$Borrow$N_Borrow > 0))
  }
}
out <- lapply(seq_along(A_grid), function(k) {
  m <- res[, k, ]; ok <- is.finite(m[, 2])
  list(total_borrow = A_grid[k], replicates = nrow(m), nan_se = sum(!ok), with_a_one_external_stratum_borrowing = sum(m[, 3] > 0, na.rm = TRUE),
       rejection_rate_finite = mean(m[ok, 1] - z * m[ok, 2] > 0), coverage_finite = mean(m[ok, 1] - z * m[ok, 2] <= truth & truth <= m[ok, 1] + z * m[ok, 2]))
})
write_json(list(cell = cell, by_total_borrow = out), file.path("results", paste0(cell, ".invdist_nan.json")), auto_unbox = TRUE, digits = NA, pretty = TRUE)
for (o in out) cat(sprintf("%s A=%d: NaN SE in %d of %d; rejection %.3f coverage %.3f (finite)\n", cell, o$total_borrow, o$nan_se, o$replicates, o$rejection_rate_finite, o$coverage_finite))
