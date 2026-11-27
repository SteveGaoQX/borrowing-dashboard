# B10 runs/4: reproduce Figure 2 of Gao et al. (ICML 2025): type I error, coverage and power of 95% Wald intervals whose
# SE is a bootstrap with B = 50, Settings One-Three, N0 = 50..400, 500 replicates, with the authors' srEC_Surv.
#   Rscript codebase/methods/B10_srec/runs/4/run_figure2.R [reps] [cores] [B]
#   B10_TASK=k runs only task k of 15 cells x 32 chunks (16 replicates each), as each task of fig2_cannon.slurm does.
# Each replicate uses the same seed as Figure 1 (run_figure1.R), so its point estimates are the Figure 1 ones; the
# bootstrap then uses its own seed. Every chunk is saved to results_fig2/ as soon as it finishes; finished chunks are skipped.
# After a full run, consolidate_figure2.R merges each cell's chunks into one file; cells merged that way are skipped too.
args <- commandArgs(FALSE); here <- dirname(normalizePath(sub("^--file=", "", args[grepl("^--file=", args)])))
source(file.path(here, "sim_b10.R"))
library(parallel)
a <- commandArgs(TRUE)
REPS <- if (length(a) >= 1) as.integer(a[1]) else 500L
CORES <- if (length(a) >= 2) as.integer(a[2]) else max(1L, detectCores() - 1L)
B <- if (length(a) >= 3) as.integer(a[3]) else 50L
CHUNK <- 16L
N0S <- c(50, 100, 200, 300, 400)
out_dir <- file.path(here, "results_fig2"); dir.create(out_dir, showWarnings = FALSE)
cells <- expand.grid(N0 = N0S, setting = 1:3)
nchunk <- ceiling(REPS / CHUNK)
tasks <- expand.grid(chunk = seq_len(nchunk), cell = seq_len(nrow(cells)))
only <- Sys.getenv("B10_TASK")
todo <- if (nzchar(only)) as.integer(only) else seq_len(nrow(tasks))

# nonparametric bootstrap, resampling the trial and the external controls separately (each keeps its size)
boot_se <- function(d, B) {
  est <- t(vapply(seq_len(B), function(b) {
    db <- list(data_rt = d$data_rt[sample.int(nrow(d$data_rt), replace = TRUE), , drop = FALSE],
               data_ec = d$data_ec[sample.int(nrow(d$data_ec), replace = TRUE), , drop = FALSE])
    tryCatch(fit_one(db)[c("aipw", "acw", "adapt")], error = function(e) c(aipw = NA_real_, acw = NA_real_, adapt = NA_real_))
  }, numeric(3)))
  c(se_aipw = sd(est[, "aipw"], na.rm = TRUE), se_acw = sd(est[, "acw"], na.rm = TRUE),
    se_adapt = sd(est[, "adapt"], na.rm = TRUE), boot_ok = sum(stats::complete.cases(est)))
}

cat(sprintf("Figure 2: %d replications, B = %d, %d cores, %d task(s), %s\n", REPS, B, CORES, length(todo), format(Sys.time())))
for (k in todo) {
  setting <- cells$setting[tasks$cell[k]]; N0 <- cells$N0[tasks$cell[k]]; ch <- tasks$chunk[k]
  reps <- intersect(((ch - 1) * CHUNK + 1):(ch * CHUNK), seq_len(REPS))
  fc <- file.path(out_dir, sprintf("fig2_setting%d_N0_%d_reps%d_B%d.rds", setting, N0, REPS, B))   # merged cell
  if (file.exists(fc)) { cat("done already:", basename(fc), "\n"); next }
  f <- file.path(out_dir, sprintf("fig2_setting%d_N0_%d_chunk%02d_reps%d_B%d.rds", setting, N0, ch, REPS, B))
  if (file.exists(f)) { cat("done already:", basename(f), "\n"); next }
  t0 <- Sys.time()
  res <- mclapply(reps, function(r) {
    s0 <- 100000 * setting + 1000 * (N0 / 50) + r
    set.seed(s0)                                   # the Figure 1 seed: same data, same point estimates
    d <- gen_data(setting, N0 = N0)
    est <- tryCatch(fit_one(d), error = function(e) c(aipw = NA, acw = NA, adapt = NA, n_borrowed = NA, n_ec = NA))
    set.seed(s0 + 50000000)                        # bootstrap stream
    se <- tryCatch(boot_se(d, B), error = function(e) c(se_aipw = NA, se_acw = NA, se_adapt = NA, boot_ok = 0))
    c(rep = r, est, se)
  }, mc.cores = CORES, mc.preschedule = FALSE)
  r <- as.data.frame(do.call(rbind, res)); r$setting <- setting; r$N0 <- N0
  saveRDS(r, f)
  cat(sprintf("setting %d, N0 %d, chunk %d: %d replicates in %.1f min\n", setting, N0, ch, length(reps),
              as.numeric(difftime(Sys.time(), t0, units = "mins"))))
}
cat("finished", format(Sys.time()), "\n")
