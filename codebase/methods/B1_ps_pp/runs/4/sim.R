# B1 runs/4: one chunk of replicates of one configuration (configs.R) of Wang et al. (2019) Tables 1-2.
#   Rscript sim.R <config 1-16> <chunk> <reps per chunk>      writes results/<name>_c<chunk>.csv
# Seed 20261203 + 100000 config + replicate.
suppressPackageStartupMessages({ library(psrwe); library(jsonlite) }); source("dgp.R"); source("strategies.R"); source("configs.R")
a <- as.integer(commandArgs(TRUE)); cf <- CONFIGS[a[1], ]; R <- a[3]; tr <- fromJSON("truth.json")[[paste0("p", cf$p)]]
dir.create("results", showWarnings = FALSE); rows <- list()
for (r in (a[2] - 1) * R + seq_len(R)) {
  seed <- 20261203 + 100000 * a[1] + r; set.seed(seed)
  d <- gen_wang(cf$scen, cf$p, cf$N1, cf$outcome, b0 = tr$b0_binary)
  res <- tryCatch(suppressWarnings(analyse(d, cf$outcome, c(cf$A1, cf$A2), cf$p)), error = function(e) { message("rep ", r, ": ", conditionMessage(e)); NULL })
  if (!is.null(res)) rows[[length(rows) + 1]] <- cbind(config = cf$name, rep = r, seed = seed, res)
}
write.csv(do.call(rbind, rows), sprintf("results/%s_c%02d.csv", cf$name, a[2]), row.names = FALSE)
cat(cf$name, "chunk", a[2], ":", length(rows), "of", R, "replicates\n")
