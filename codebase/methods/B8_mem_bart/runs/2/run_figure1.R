# B8 runs/2: reproduce Figure 1 (Simulation Part 1) of Boatman, Vock & Koopmeiners (2021, Stat Med 40:5115-5130;
# arXiv 2003.09680) with the authors' own simulation function main_sim() (../../code/authors_sim/R/functions.R, unchanged).
#   Rscript codebase/methods/B8_mem_bart/runs/2/run_figure1.R [reps] [cores]
#   B8_CELL=k Rscript ...   runs only cell k of the 33 (paper scenario x delta), as each Slurm array task does
# Paper scenarios 1, 2, 3 are the code's scenarios 1, 3, 4 (checked in a pilot: weights and biases match Figure 1).
# n = 100 per source, sigma = 1, ndpost = 100, delta = -2.5, -2, ..., 2.5, 1,000 replicates (as the paper).
args <- commandArgs(FALSE); here <- dirname(normalizePath(sub("^--file=", "", args[grepl("^--file=", args)])))
suppressPackageStartupMessages(library(borrowr)); library(parallel)
source(file.path(here, "..", "..", "code", "authors_sim", "R", "functions.R"))
a <- commandArgs(TRUE)
REPS <- if (length(a) >= 1) as.integer(a[1]) else 1000L
CORES <- if (length(a) >= 2) as.integer(a[2]) else max(1L, detectCores() - 1L)
cells <- expand.grid(offset = seq(-2.5, 2.5, 0.5), paper_scenario = 1:3)
cells$code_scenario <- c(1, 3, 4)[cells$paper_scenario]
only <- Sys.getenv("B8_CELL")
todo <- if (nzchar(only)) as.integer(only) else seq_len(nrow(cells))
out_dir <- file.path(here, "results"); dir.create(out_dir, showWarnings = FALSE)
cat(sprintf("B8 Figure 1: %d replicates per cell, %d cores, %s\n", REPS, CORES, format(Sys.time())))
for (k in todo) {
  s <- cells$paper_scenario[k]; d <- cells$offset[k]
  f <- file.path(out_dir, sprintf("fig1_scenario%d_delta_%+.1f_reps%d.rds", s, d, REPS))
  if (file.exists(f)) { cat("done already:", basename(f), "\n"); next }
  t0 <- Sys.time()
  res <- mclapply(seq_len(REPS), function(r) {
    set.seed(1e6 * s + 1e4 * k + r)        # the authors seeded parallel streams per server; we seed each replicate
    suppressWarnings(capture.output(o <- main_sim(r, 100, 100, 1, cells$code_scenario[k], d, 100)))
    o
  }, mc.cores = CORES, mc.preschedule = FALSE)
  ok <- !vapply(res, is.null, TRUE)
  r <- do.call(rbind, res[ok]); r$paper_scenario <- s
  saveRDS(r, f)
  cat(sprintf("scenario %d, delta %+.1f: %d replicates in %.1f min, %d failed\n", s, d, REPS,
              as.numeric(difftime(Sys.time(), t0, units = "mins")), sum(!ok)))
}
cat("finished", format(Sys.time()), "\n")
