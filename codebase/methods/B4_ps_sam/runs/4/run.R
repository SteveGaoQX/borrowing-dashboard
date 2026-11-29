# B4 runs/4: reproduce the simulation study of Zhao et al. (2025), section 3 (settings in sim.R and params.json).
#   cd codebase/methods/B4_ps_sam/runs/4
#   Rscript run.R calib binary 10000      # cutoff C at phi = 0 under the null (Table A1)
#   Rscript run.R calib normal 10000
#   Rscript run.R scen S1 2000            # scenario S1 at phi = 0.25 and 1, with and without the unmeasured confounder
#   ... S2, S3, S4
#   Rscript run.R cpcalib binary 10000; Rscript run.R cpcalib normal 10000; Rscript run.R cpscen S1 2000 ... S4
#                                         # PS-CP (both readings of its tau prior) on the same simulated data
#   Rscript compare.R                     # takes PS-CP from the cp runs only (ignores any PS-CP rows in the main files)
# Raw per-replicate results go to raw/<part>.rds (not committed; the seeds below regenerate them exactly).
# Replicate r of a cell uses set.seed(cell_seed + r), so the results do not depend on the number of cores.
source("sim.R")
args <- commandArgs(trailingOnly = TRUE)
part <- args[1]; what <- args[2]; nrep <- as.integer(args[3])
cores <- as.integer(Sys.getenv("B4_CORES", "2"))
dir.create("raw", showWarnings = FALSE)
only_cp <- part %in% c("cpcalib", "cpscen")
prefix <- if (only_cp) "cp_" else ""
run_cell <- function(endpoint, hist, phi, lambda, seed, models) {
  res <- parallel::mclapply(seq_len(nrep), function(r) {
    set.seed(seed + r); x <- suppressMessages(suppressWarnings(one_rep(endpoint, hist, phi, lambda, models, if (only_cp) "cp" else "main"))); x$rep <- r; x
  }, mc.cores = cores, mc.preschedule = TRUE)
  bad <- vapply(res, inherits, TRUE, "try-error"); if (any(bad)) stop("replicates failed: ", paste(which(bad), collapse = " "))
  out <- do.call(rbind, res); out$phi <- phi; out
}
t0 <- Sys.time()
if (part %in% c("calib", "cpcalib")) {
  # phi = 0: historical covariates from (4) as well, so S1 = S2 (binary) and S3 = S4 (normal); PS model correct
  seed <- c(binary = 1e6, normal = 2e6)[[what]]
  out <- run_cell(what, if (what == "binary") "S1" else "S3", 0, 0, seed, list(noU = c("X1", "X2", "X3")))
  saveRDS(out, file.path("raw", paste0(prefix, "calib_", what, ".rds")))
} else {
  sc <- SCENARIOS[[what]]; lam <- if (sc$alt) SETTINGS[[sc$endpoint]]$lambda_alt else 0
  base <- c(S1 = 11e6, S2 = 12e6, S3 = 13e6, S4 = 14e6)[[what]]
  out <- rbind(run_cell(sc$endpoint, sc$hist, 0.25, lam, base, list(noU = c("X1", "X2", "X3"), U = c("X1", "X2"))),
               run_cell(sc$endpoint, sc$hist, 1, lam, base + 5e5, list(noU = c("X1", "X2", "X3"), U = c("X1", "X2"))))
  saveRDS(out, file.path("raw", paste0(prefix, "scen_", what, ".rds")))
}
cat(part, what, nrep, "reps:", format(Sys.time() - t0), "\n")
