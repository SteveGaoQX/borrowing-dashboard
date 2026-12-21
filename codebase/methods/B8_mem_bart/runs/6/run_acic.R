# B8 runs/6: Simulation Part 2 of Boatman, Vock & Koopmeiners (arXiv 2003.09680, Figure 2): the 77 ACIC 2016
# data-generating scenarios, 50 replicates each, delta = 0, with the authors' own acic_sim() (code/authors_sim,
# commit f17300f, not edited).   Rscript run_acic.R <scenario 1-77> <out_dir> [seeds = 50]
# One call = one scenario; seeds 1..50 as in the authors' driver (R/sim.R: expand.grid(scenario = 1:77, seed = 1:50,
# delta = ...)). The authors ran on parallel workers seeded with clusterSetRNGStream(), i.e. with the L'Ecuyer-CMRG
# generator, and acic_sim() calls set.seed(seed) itself; the same generator is set here, so each replicate is the
# draw the authors' code makes for that seed with the packages installed here (borrowr 0.2.0 instead of their
# 0.1.1.9999; aciccomp2016 0.1-0 as theirs).
args <- commandArgs(trailingOnly = TRUE)
scenario <- as.integer(args[1]); out_dir <- args[2]; nseed <- if (length(args) > 2) as.integer(args[3]) else 50L
suppressPackageStartupMessages({ library(borrowr); library(aciccomp2016); library(glmnet) })
sample_posterior <- borrowr:::sample_posterior          # the authors exported it to their workers (R/sim.R)
here <- normalizePath(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))))
source(file.path(here, "..", "..", "code", "authors_sim", "R", "functions.R"))
RNGkind("L'Ecuyer-CMRG")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
work <- tempfile("acic"); dir.create(file.path(work, "w"), recursive = TRUE); dir.create(file.path(work, "outfiles", "acic"), recursive = TRUE)
old <- setwd(file.path(work, "w"))                      # acic_sim() also appends to ../outfiles/acic/
res <- lapply(seq_len(nseed), function(s) {
  t0 <- proc.time()[3]
  o <- tryCatch(suppressWarnings(acic_sim(scenario = scenario, seed = s, delta = 0, varying = "treatment")), error = function(e) NULL)
  if (is.null(o) || !nrow(o)) return(data.frame(scenario = scenario, seed = s, failed = TRUE))
  cbind(o, failed = FALSE, seconds = unname(proc.time()[3] - t0))
})
setwd(old)
tab <- do.call(dplyr::bind_rows, res)
write.csv(tab, file.path(out_dir, sprintf("acic_scenario_%02d.csv", scenario)), row.names = FALSE)
cat(sprintf("scenario %d: %d replicates, %d failed\n", scenario, nrow(tab), sum(tab$failed)))
