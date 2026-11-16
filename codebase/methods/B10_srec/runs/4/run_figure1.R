# B10 runs/4: reproduce Figure 1 of Gao et al. (ICML 2025), Settings One-Three, with the authors' srEC_Surv.
#   Rscript codebase/methods/B10_srec/runs/4/run_figure1.R [reps] [cores]
#   B10_CELL=k Rscript ... runs only cell k of the 15 (setting x N0), as each task of the Slurm array does (fig1_cannon.slurm)
# Default 500 replications (as the paper) on all but one core. Every (setting, N0) cell is saved to results/ as soon as it
# finishes, so the script can be stopped and restarted: finished cells are skipped. summarise_figure1.R makes the table.
args <- commandArgs(FALSE); here <- dirname(normalizePath(sub("^--file=", "", args[grepl("^--file=", args)])))
source(file.path(here, "sim_b10.R"))
library(parallel)
a <- commandArgs(TRUE)
REPS <- if (length(a) >= 1) as.integer(a[1]) else 500L
CORES <- if (length(a) >= 2) as.integer(a[2]) else max(1L, detectCores() - 1L)
N0S <- c(50, 100, 200, 300, 400)
out_dir <- file.path(here, "results"); dir.create(out_dir, showWarnings = FALSE)
cat(sprintf("Figure 1: %d replications per cell, %d cores, %s\n", REPS, CORES, format(Sys.time())))
cells <- expand.grid(N0 = N0S, setting = 1:3)
only <- Sys.getenv("B10_CELL")
todo <- if (nzchar(only)) as.integer(only) else seq_len(nrow(cells))
for (k in todo) {
  setting <- cells$setting[k]; N0 <- cells$N0[k]
  f <- file.path(out_dir, sprintf("fig1_setting%d_N0_%d_reps%d.rds", setting, N0, REPS))
  if (file.exists(f)) { cat("done already:", basename(f), "\n"); next }
  t0 <- Sys.time()
  res <- mclapply(seq_len(REPS), function(r) {
    set.seed(100000 * setting + 1000 * (N0 / 50) + r)          # one seed per (setting, N0, replicate)
    d <- gen_data(setting, N0 = N0)
    tryCatch(c(rep = r, cens = 1 - mean(d$data_rt$D), fit_one(d)), error = function(e) c(rep = r, cens = NA, aipw = NA, acw = NA, adapt = NA, n_borrowed = NA, n_ec = NA))
  }, mc.cores = CORES, mc.preschedule = FALSE)
  r <- as.data.frame(do.call(rbind, res)); r$setting <- setting; r$N0 <- N0
  saveRDS(r, f)
  cat(sprintf("setting %d, N0 %d: %d fits in %.1f min, %d failed\n", setting, N0, REPS,
              as.numeric(difftime(Sys.time(), t0, units = "mins")), sum(is.na(r$adapt))))
}
cat("finished", format(Sys.time()), "\n")
