# R/func/competitors/test_build_competitor_data.R
#
# Standalone smoke test for build_competitor_data(). Not a testthat suite -
# just stopifnot() assertions with clear labels, meant to be run directly
# with Rscript. Exits non-zero (via stopifnot) on first failure.

library(here)

# Order matters: v2 sim_data.R sources v1's primitives internally, but we
# also source v1 explicitly first per the calling convention used elsewhere
# in this repo.
source(here("R", "func", "exp_sim_data", "1", "sim_data.R"))
source(here("R", "func", "exp_sim_data", "2", "sim_data.R"))
source(here("R", "func", "competitors", "build_competitor_data.R"))

cat("== Generating target-regime dataset (truncated Type I + long-term Type II) ==\n")

cutpts <- c(0, 3, 10)
base_lh <- c(-1.5, -1.5)

sim_lst <- sim_mixed_data(
  seed = 2026, nc = 100, nt = 100, cutpts = cutpts,
  current_log_hazards   = base_lh,
  treatment_log_hazards = base_lh + log(0.8),
  current_followup = 10,
  typeI_studies  = list(list(study_id = "hist_typeI_1", nh = 200L, followup_max = 4, y_shift_mag = 0)),
  typeII_studies = list(
    list(study_id = "hist_typeII_1", nh = 200L, report_times = c(3, 10), y_shift_mag = 0),
    list(study_id = "hist_typeII_2", nh = 200L, report_times = c(3, 10), y_shift_mag = 0)),
  typeI_baseline_log_hazards  = base_lh,
  typeII_baseline_log_hazards = base_lh,
  truth_tau = 10, calc_truth = TRUE)

d <- build_competitor_data(sim_lst, cov_sd = 0.5, cov_seed = 99)

cat("\n== 1. Required columns present ==\n")
stopifnot(all(c("time", "event", "Z", "E", "C", "X", "w") %in% names(d)))

cat("== 2. Row count == 400 (100 control + 100 treatment + 200 Type I), zero Type II leaked ==\n")
stopifnot(nrow(d) == 400L)

cat("== 3. Every E==1 row has Z==0 ==\n")
stopifnot(all(d$Z[d$E == 1L] == 0L))

cat("== 4. C is the concurrent-control indicator ==\n")
stopifnot(sum(d$C) == 100L)
stopifnot(all(d$C == as.integer(d$E == 0L & d$Z == 0L)))

cat("== 5. Group counts: concurrent control 100, treatment 100, external 200 ==\n")
stopifnot(sum(d$E == 0L & d$Z == 0L) == 100L)
stopifnot(sum(d$E == 0L & d$Z == 1L) == 100L)
stopifnot(sum(d$E == 1L) == 200L)

cat("== 6. event in {0,1}, time > 0 ==\n")
stopifnot(all(d$event %in% c(0, 1)))
stopifnot(all(d$time > 0))

cat("== 7. Type I truncation honored (followup_max = 4) ==\n")
stopifnot(max(d$time[d$E == 1L]) <= 4 + 1e-8)

cat("== 8. X is a valid null covariate ==\n")
stopifnot(abs(mean(d$X)) < 0.2)
cat(sprintf("  mean(X[E==1]) = %.4f, mean(X[E==0]) = %.4f (informational only, no hard check)\n",
            mean(d$X[d$E == 1L]), mean(d$X[d$E == 0L])))

cat("== 9. Reproducibility: same cov_seed -> identical X ==\n")
d_repeat <- build_competitor_data(sim_lst, cov_sd = 0.5, cov_seed = 99)
stopifnot(identical(d_repeat$X, d$X))

cat("== 10. RNG non-perturbation: .Random.seed unchanged by a cov_seed-seeded call ==\n")
if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) {
  seed_before <- get(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  invisible(build_competitor_data(sim_lst, cov_sd = 0.5, cov_seed = 12345))
  seed_after <- get(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  stopifnot(identical(seed_before, seed_after))
} else {
  cat("  (.Random.seed not present in .GlobalEnv; skipping this check)\n")
}

cat("\nALL SMOKE ASSERTIONS PASSED\n")

cat("\n== str(d) ==\n")
str(d)

cat("\n== head(d) ==\n")
print(head(d))

cat("\n== counts by (E, Z) ==\n")
print(table(E = d$E, Z = d$Z))
