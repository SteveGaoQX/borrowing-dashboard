# Summarise runs/4 against Figure 1 of the paper.  Rscript codebase/methods/B10_srec/runs/4/summarise_figure1.R [reps]
# Metrics are multiplied by 10 to match the scale of Figure 1 (the pilot's SEs agree with the plotted values at x 10).
args <- commandArgs(FALSE); here <- dirname(normalizePath(sub("^--file=", "", args[grepl("^--file=", args)])))
source(file.path(here, "sim_b10.R")); suppressMessages(library(jsonlite))
if (packageVersion("SelectiveIntegrative") < "2.0") stop("runs/4 used SelectiveIntegrative 2.0 (codebase/packages/SelectiveIntegrative_Gaochenyin)")
a <- commandArgs(TRUE); REPS <- if (length(a)) as.integer(a[1]) else 500L
files <- list.files(file.path(here, "results"), pattern = sprintf("^fig1_.*_reps%d\\.rds$", REPS), full.names = TRUE)
if (!length(files)) stop("no results for ", REPS, " replications in results/")
r <- do.call(rbind, lapply(files, readRDS))
exp <- fromJSON(file.path(here, "expected.json"))
set.seed(20261116)
rows <- list()
for (s in sort(unique(r$setting))) for (n0 in sort(unique(r$N0[r$setting == s]))) {
  x <- r[r$setting == s & r$N0 == n0 & !is.na(r$adapt), ]
  th <- unname(true_theta_grid(s, n0)["trapezoid"])
  for (m in c("aipw", "acw", "adapt")) {
    v <- x[[m]]; b <- mean(v) - th; se <- sd(v)
    paper <- exp$figure1[[sprintf("setting%d", s)]][[m]]
    i <- match(n0, exp$N0)
    rows[[length(rows) + 1]] <- data.frame(setting = s, N0 = n0, method = m, n = nrow(x), truth = th,
      abs_bias_x10 = 10 * abs(b), mcse_bias_x10 = 10 * se / sqrt(nrow(x)), se_x10 = 10 * se, rmse_x10 = 10 * sqrt(b^2 + se^2),
      paper_bias_x10 = paper$bias[i], paper_se_x10 = paper$se[i], paper_rmse_x10 = paper$rmse[i],
      borrowed = if (m == "adapt") mean(x$n_borrowed / x$n_ec) else NA, censoring = mean(x$cens))
  }
}
tab <- do.call(rbind, rows)
write.csv(tab, file.path(here, "figure1_comparison.csv"), row.names = FALSE)
write_json(list(reps = REPS, table = tab, R = R.version.string, SelectiveIntegrative = as.character(packageVersion("SelectiveIntegrative")),
                run_at = format(Sys.time(), tz = "UTC", usetz = TRUE)), file.path(here, "actual.json"), auto_unbox = TRUE, digits = 6, pretty = TRUE)
print(format(tab[, c("setting", "N0", "method", "abs_bias_x10", "paper_bias_x10", "se_x10", "paper_se_x10", "rmse_x10", "paper_rmse_x10", "borrowed")], digits = 3), row.names = FALSE)
