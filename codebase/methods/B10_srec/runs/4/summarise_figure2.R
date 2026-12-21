# Summarise runs/4 Figure 2 against the paper.  Rscript codebase/methods/B10_srec/runs/4/summarise_figure2.R [reps] [B]
# 95% Wald interval: estimate +- 1.96 x bootstrap SE (B = 50). Coverage of the true RMST difference; type I error = rejection
# of H0: theta = true theta (= 1 - coverage, which is what the paper's plot shows); power for "detecting theta > -0.3"
# (paper, page 13) computed three ways, since the paper does not give the test: two-sided |est + 0.3| / SE > 1.96
# (power_twosided, the one that matches the plot best), one-sided z = (est + 0.3) / SE > 1.645, and two-sided against 0.
args <- commandArgs(FALSE); here <- dirname(normalizePath(sub("^--file=", "", args[grepl("^--file=", args)])))
source(file.path(here, "sim_b10.R")); suppressMessages(library(jsonlite))
if (packageVersion("SelectiveIntegrative") < "2.0") stop("runs/4 used SelectiveIntegrative 2.0 (codebase/packages/SelectiveIntegrative_Gaochenyin)")
a <- commandArgs(TRUE); REPS <- if (length(a)) as.integer(a[1]) else 500L; B <- if (length(a) >= 2) as.integer(a[2]) else 50L
files <- list.files(file.path(here, "results_fig2"), pattern = sprintf("_reps%d_B%d\\.rds$", REPS, B), full.names = TRUE)
if (!length(files)) stop("no Figure 2 results in results_fig2/")
# one file per cell (consolidate_figure2.R) or the run's chunk files; never both for the same cell
cell <- sub("_chunk[0-9]+", "", basename(files)); chunked <- grepl("_chunk[0-9]+_", basename(files))
dup <- intersect(cell[chunked], cell[!chunked])
if (length(dup)) stop("results_fig2/ has a merged file and chunk files for the same cell: ", paste(dup, collapse = ", "))
r <- do.call(rbind, lapply(files, readRDS))
exp <- fromJSON(file.path(here, "expected_figure2.json"))
set.seed(20261116)
rows <- list()
for (s in sort(unique(r$setting))) for (n0 in sort(unique(r$N0[r$setting == s]))) {
  x <- r[r$setting == s & r$N0 == n0, ]
  th <- unname(true_theta_grid(s, n0)["trapezoid"])
  for (m in c("aipw", "acw", "adapt")) {
    est <- x[[m]]; se <- x[[paste0("se_", m)]]; ok <- is.finite(est) & is.finite(se) & se > 0
    est <- est[ok]; se <- se[ok]
    cover <- mean(abs(est - th) <= qnorm(0.975) * se)
    p <- exp$figure2[[sprintf("setting%d", s)]][[m]]; i <- match(n0, exp$N0)
    rows[[length(rows) + 1]] <- data.frame(setting = s, N0 = n0, method = m, n = length(est), truth = th,
      coverage = cover, type1 = 1 - cover,
      power_onesided = mean((est + 0.3) / se > qnorm(0.95)),
      power_twosided = mean(abs(est + 0.3) / se > qnorm(0.975)),
      power_vs0 = mean(abs(est) / se > qnorm(0.975)),
      mean_boot_se_x10 = 10 * mean(se), mc_sd_x10 = 10 * sd(est),
      paper_type1 = p$type1[i], paper_coverage = p$coverage[i], paper_power = p$power[i],
      boot_ok = mean(x$boot_ok[ok]))
  }
}
tab <- do.call(rbind, rows)
write.csv(tab, file.path(here, "figure2_comparison.csv"), row.names = FALSE)
write_json(list(reps = REPS, B = B, table = tab, R = R.version.string,
                SelectiveIntegrative = as.character(packageVersion("SelectiveIntegrative")),
                run_at = format(Sys.time(), tz = "UTC", usetz = TRUE)),
           file.path(here, "actual_figure2.json"), auto_unbox = TRUE, digits = 6, pretty = TRUE)
print(format(tab[, c("setting", "N0", "method", "n", "coverage", "paper_coverage", "type1", "paper_type1",
                     "power_twosided", "power_onesided", "power_vs0", "paper_power", "mean_boot_se_x10", "mc_sd_x10")], digits = 3), row.names = FALSE)
