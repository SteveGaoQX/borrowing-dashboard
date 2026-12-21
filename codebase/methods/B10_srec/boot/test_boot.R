# Test of srec_surv_boot.R: runs/4, Figure 2, Setting One, N0 = 50, replicates 1-2, B = 50, with run_figure2.R's seeds
# (data seed 100000 * setting + 1000 * N0 / 50 + r, bootstrap seed + 5e7). Estimates and SEs must equal the stored ones.
#   cd codebase/methods/B10_srec/boot && Rscript test_boot.R        (102 srEC_Surv fits, 10-25 minutes on one core)
# The stored values depend on the installed SelectiveIntegrative. runs/4 was computed with the original package 2.0. The
# Studio's snapshot 2.0.1 changes srEC_Surv's Cox risk reference (SOURCE.md), so its values are stored separately in
# expected_2.0.1.csv (this script's computation, Skipjack job 3004911, 2026-12-20); they differ from 2.0's by up to 0.006.
here <- getwd(); source(file.path(here, "..", "runs", "4", "sim_b10.R")); source(file.path(here, "srec_surv_boot.R"))
v <- as.character(utils::packageVersion("SelectiveIntegrative"))
stored <- switch(v,
  "2.0" = readRDS(file.path(here, "..", "runs", "4", "results_fig2", "fig2_setting1_N0_50_reps500_B50.rds")),
  "2.0.1" = utils::read.csv(file.path(here, "expected_2.0.1.csv")),
  stop(sprintf("no stored values for SelectiveIntegrative %s (2.0: runs/4; 2.0.1: expected_2.0.1.csv)", v)))
cat("SelectiveIntegrative", v, "\n")
xs <- c("X1", "X2", "X3"); worst <- 0
for (r in 1:2) {
  s0 <- 100000 * 1 + 1000 * (50 / 50) + r; set.seed(s0); d <- gen_data(1, N0 = 50)
  o <- srec_surv_boot(d$data_rt, d$data_ec, k_grid = 1:2, X.pred.R = xs, X.pred.A = xs, X.pred.c = xs,
                      X.pred.f = c("A", xs), B = 50, seed = s0 + 50000000)
  st <- stored[stored$rep == r, ]
  diff <- max(abs(c(o$est - unlist(st[c("aipw", "acw", "adapt")]), o$se - unlist(st[c("se_aipw", "se_acw", "se_adapt")]))))
  cat(sprintf("rep %d: max |difference| %.2e, boot_ok %d\n", r, diff, o$boot_ok)); worst <- max(worst, diff)
}
cat(if (worst < 1e-10) "PASS" else "FAIL", sprintf("(max %.2e, tolerance 1e-10)\n", worst))
