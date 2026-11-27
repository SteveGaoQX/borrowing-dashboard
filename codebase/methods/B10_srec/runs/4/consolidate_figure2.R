# B10 runs/4: merge each (setting, N0) cell's chunk files in results_fig2/ into one file per cell, then delete the chunks.
#   Rscript codebase/methods/B10_srec/runs/4/consolidate_figure2.R [reps] [B]
# run_figure2.R saves 32 chunks of 16 replicates per cell (one Cannon array task each); this keeps one file per cell,
# fig2_setting<s>_N0_<n>_reps<reps>_B<B>.rds, holding the chunks' rows in chunk order. summarise_figure2.R reads either
# layout. Nothing is changed if any cell already has a per-cell file. A cell is merged only when its chunks hold exactly
# replicates 1..reps once each; an incomplete cell (a failed or unfinished array task) keeps its chunk files, so that
# run_figure2.R can still fill the gap.
args <- commandArgs(FALSE); here <- dirname(normalizePath(sub("^--file=", "", args[grepl("^--file=", args)])))
a <- commandArgs(TRUE); REPS <- if (length(a)) as.integer(a[1]) else 500L; B <- if (length(a) >= 2) as.integer(a[2]) else 50L
dir <- file.path(here, "results_fig2")
chunks <- list.files(dir, pattern = sprintf("_chunk[0-9]+_reps%d_B%d\\.rds$", REPS, B), full.names = TRUE)
if (!length(chunks)) { cat("no chunk files in results_fig2/\n"); quit(save = "no") }
cell <- sub("_chunk[0-9]+", "", basename(chunks))
exist <- file.exists(file.path(dir, unique(cell)))
if (any(exist)) stop("a per-cell file exists already for: ", paste(unique(cell)[exist], collapse = ", "))
for (k in unique(cell)) {
  f <- sort(chunks[cell == k])                     # chunk01, chunk02, ...: zero-padded, so sorted = run order
  x <- do.call(rbind, lapply(f, readRDS))
  if (nrow(x) != REPS || anyDuplicated(x$rep) || !setequal(x$rep, seq_len(REPS))) {
    cat(sprintf("%s: incomplete (%d rows, %d distinct of %d replicates), chunk files left as they are\n",
                k, nrow(x), length(unique(x$rep)), REPS))
    next
  }
  out <- file.path(dir, k)
  saveRDS(x, out)
  if (!identical(readRDS(out), x)) stop("the merged file ", k, " does not read back identical")
  file.remove(f)
  cat(sprintf("%s: %d chunk files, %d replicates\n", k, length(f), nrow(x)))
}
