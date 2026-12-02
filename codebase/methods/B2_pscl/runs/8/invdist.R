# B2 runs/8 (decision 1): what psrwe_borrow does with strata that have few external controls.
# summary.PSRWE_DTA sets the overlap r_s of a stratum with fewer than min_n0 = 10 external controls to 0 and warns
# "External data ignored". get_aborrow then splits total_borrow A by
#   distance:          share_s = r_s / sum(r)                -> 0 for those strata
#   inverse_distance:  share_s = 1/(1 - r_s) / sum(1/(1 - r)) -> 1/sum(...) > 0, the same share as any r_s = 0 stratum
# and caps N_Borrow_s = min(n0_s, A share_s), Alpha_s = N_Borrow_s / n0_s (0/0 = NaN in an empty stratum).
# Here: every example dataset x 5 and 10 strata, A = 40, both allocations, straight from psrwe.
#   Rscript invdist.R [root]      writes invdist.csv
suppressPackageStartupMessages(library(psrwe))
args <- commandArgs(TRUE)  # optional: folder that holds examples/datasets (default: the repository root)
root <- if (length(args)) args[1] else file.path("..", "..", "..", "..", "..")
rows <- list()
for (nm in c("balanced", "imbalanced", "imbalanced_drift_neg", "poor_overlap")) {
  d <- read.csv(file.path(root, "examples", "datasets", sprintf("synthetic_pscl_%s_v1.participants.csv", nm)))
  d$grp <- as.integer(d$source == "current"); d$arm <- as.integer(d$arm == "treatment")
  for (ns in c(5, 10)) {
    ps <- suppressWarnings(psrwe_est(d, v_covs = c("x1", "x2", "x3", "x4"), v_grp = "grp", cur_grp_level = 1, v_arm = "arm",
                                     ctl_arm_level = 0, nstrata = ns))
    for (m in c("distance", "inverse_distance")) {
      b <- suppressWarnings(psrwe_borrow(ps, total_borrow = 40, method = m))$Borrow
      ign <- b$N_RWD_CTL < 10
      rows[[length(rows) + 1]] <- data.frame(dataset = nm, n_strata = ns, allocation = m,
        n_external = paste(b$N_RWD_CTL, collapse = " "), alpha = paste(sprintf("%.2f", b$Alpha), collapse = " "),
        ignored_strata = sum(ign), ignored_borrowing = sum(b$N_Borrow[ign]), ignored_max_alpha = if (any(ign & b$N_RWD_CTL > 0)) max(b$Alpha[ign & b$N_RWD_CTL > 0]) else NA,
        realised = sum(b$N_Borrow))
    }
  }
}
d <- do.call(rbind, rows); print(d, row.names = FALSE)
write.csv(d, "invdist.csv", row.names = FALSE)
