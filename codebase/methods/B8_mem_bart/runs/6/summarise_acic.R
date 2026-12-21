# B8 runs/6: summarise results/acic_scenario_*.csv (run_acic.R, 77 scenarios x 50 replicates) the way the authors did
# (R/summary-ACIC.R: error = estimate - SATE; per scenario bias = mean error, root MSE = sqrt(mean error^2)) and compare
# the box plots over the 77 scenarios with Figure 2 (expected.json).   Rscript summarise_acic.R [results]
# A box is R's boxplot.stats(): whisker ends, hinges, median. Its Monte Carlo SE comes from 1,000 bootstrap resamples of
# the replicates within each scenario. A statistic agrees when |ours - paper| <= 3 sqrt(2 SE^2 + reading error^2) (the
# paper's own Monte Carlo error taken equal to ours; reading error 0.006).
suppressPackageStartupMessages(library(jsonlite))
dir <- if (length(commandArgs(TRUE))) commandArgs(TRUE)[1] else "results"
tab <- do.call(rbind, lapply(sort(list.files(dir, "^acic_scenario_\\d+\\.csv$", full.names = TRUE)), function(f) {
  x <- read.csv(f); x[, intersect(c("scenario", "seed", "failed", "SATE", "nbbart_est", "bart_est", "bartlogp_est", "bartp2_est", "blmp_est",
                                     "bart_weight", "bartlogp_weight", "bartp2_weight", "blmp_weight", "seconds"), names(x)), drop = FALSE] }))
ests <- c("BART_NB (nbbart)" = "nbbart_est", "BART (bart)" = "bart_est", "BART_log2r (bartlogp)" = "bartlogp_est",
          "BART_r2 (bartp2)" = "bartp2_est", "BLM_r (blmp)" = "blmp_est")
ok <- !tab$failed
counts <- list(scenarios = length(unique(tab$scenario)), replicates = nrow(tab), failed = sum(tab$failed),
               missing_estimates = sapply(ests, function(e) sum(is.na(tab[ok, e]))))
per_scen <- function(t) do.call(rbind, lapply(split(t, t$scenario), function(g) {
  e <- sapply(ests, function(v) g[[v]] - g$SATE)
  data.frame(scenario = g$scenario[1], t(c(setNames(colMeans(e, na.rm = TRUE), paste0("bias.", names(ests))),
                                           setNames(sqrt(colMeans(e^2, na.rm = TRUE)), paste0("rmse.", names(ests))))), check.names = FALSE)
}))
box <- function(ps) { o <- list(); for (p in c("bias", "rmse")) for (nm in names(ests)) {
  st <- boxplot.stats(ps[[paste0(p, ".", nm)]])$stats; o[[p]][[nm]] <- setNames(st, c("whisker_low", "q1", "median", "q3", "whisker_high")) }; o }
ps <- per_scen(tab[ok, ]); ours <- box(ps)
set.seed(20261128)
boots <- replicate(1000, { bt <- do.call(rbind, lapply(split(tab[ok, ], tab$scenario[ok]), function(g) g[sample(nrow(g), replace = TRUE), ]))
                           unlist(box(per_scen(bt))) })
se <- apply(boots, 1, sd)
ex <- fromJSON("expected.json"); rd <- ex$reading_error
rows <- list()
for (p in c("bias", "rmse")) for (nm in names(ests)) for (k in names(ours[[p]][[nm]])) {
  o <- unname(ours[[p]][[nm]][k]); e <- ex$panels[[p]][[nm]][[k]]; s <- unname(se[paste(p, nm, k, sep = ".")])
  rows[[length(rows) + 1]] <- data.frame(panel = p, estimator = nm, statistic = k, ours = o, paper = e, mc_se = s,
                                         z = (o - e) / sqrt(2 * s^2 + rd^2))
}
cmpt <- do.call(rbind, rows); cmpt$agrees <- abs(cmpt$z) <= 3
print(cmpt, digits = 3, row.names = FALSE)
cat(sprintf("%d of %d box statistics agree (hinges and medians: %d of %d)\n", sum(cmpt$agrees), nrow(cmpt),
            sum(cmpt$agrees[cmpt$statistic %in% c("q1", "median", "q3")]), sum(cmpt$statistic %in% c("q1", "median", "q3"))))
complete <- counts$scenarios == 77 && counts$replicates == 3850 && counts$failed == 0 && all(unlist(counts$missing_estimates) == 0)
pass_all <- all(cmpt$agrees) && complete
cat(sprintf("all replicates complete: %s -> %s\n", complete, if (pass_all) "PASS" else "NOT PASSED"))
write.csv(ps, "acic_per_scenario.csv", row.names = FALSE)
write_json(list(versions = list(R = R.version.string, borrowr = as.character(packageVersion("borrowr")),
                                aciccomp2016 = tryCatch(as.character(packageVersion("aciccomp2016")), error = function(e) NA)),
                counts = counts, comparison = cmpt,
                n_checks = nrow(cmpt) + 1, n_passed = sum(cmpt$agrees) + complete,
                n_agree = sum(cmpt$agrees), n = nrow(cmpt), all_replicates_complete = complete,
                simulation = "Harvard Cannon, R 4.5.1 (acic_cannon.slurm, job 64621799)",
                verdict = if (pass_all) "reproduced" else if (any(cmpt$agrees)) "partially reproduced" else "not reproduced", pass = pass_all,
                mean_seconds_per_replicate = mean(tab$seconds, na.rm = TRUE)),
           "actual.json", auto_unbox = TRUE, digits = 6, pretty = TRUE, na = "null")
