# Summarise runs/2 the way the authors' summary-main.R does (bias = mean error, rmse = sqrt(mean error^2), weight = mean
# posterior weight in favour of borrowing), draw the three panels of Figure 1 per scenario, and compare every value read
# from Figure 1 (expected.json; verdict and pass count all of them).
#   Rscript codebase/methods/B8_mem_bart/runs/2/summarise_figure1.R [reps]
args <- commandArgs(FALSE); here <- dirname(normalizePath(sub("^--file=", "", args[grepl("^--file=", args)])))
suppressMessages(library(jsonlite))
a <- commandArgs(TRUE); REPS <- if (length(a)) as.integer(a[1]) else 1000L
files <- list.files(file.path(here, "results"), pattern = sprintf("_reps%d\\.rds$", REPS), full.names = TRUE)
r <- do.call(rbind, lapply(files, readRDS))
ests <- c(nbblm = "BLM_NB", bart = "BART", bartp = "BART_r", blm = "BLM", blmp = "BLM_r")
rows <- list()
for (s in sort(unique(r$paper_scenario))) for (d in sort(unique(r$offset))) for (e in names(ests)) {
  x <- r[r$paper_scenario == s & r$offset == d, ]
  err <- x[[paste0(e, "_error")]]; w <- if (e == "nbblm") NA else x[[paste0(e, "_weight")]]
  rows[[length(rows) + 1]] <- data.frame(scenario = s, delta = d, estimator = ests[[e]], n = sum(!is.na(err)),
    bias = mean(err, na.rm = TRUE), mcse_bias = sd(err, na.rm = TRUE) / sqrt(sum(!is.na(err))),
    rmse = sqrt(mean(err^2, na.rm = TRUE)), mcse_rmse = sd(err^2, na.rm = TRUE) / (2 * sqrt(mean(err^2, na.rm = TRUE)) * sqrt(sum(!is.na(err)))),
    weight = if (all(is.na(w))) NA else mean(w, na.rm = TRUE), mcse_weight = if (all(is.na(w))) NA else sd(w, na.rm = TRUE) / sqrt(sum(!is.na(w))))
}
tab <- do.call(rbind, rows)
write.csv(tab, file.path(here, "figure1_ours.csv"), row.names = FALSE)
pdf(file.path(here, "figure1_ours.pdf"), width = 11, height = 10)
par(mfrow = c(3, 3), mar = c(4, 4, 2.5, 1))
cols <- c(BLM_NB = "grey60", BART = "#7ac143", BART_r = "#7ac143", BLM = "#3f8fd2", BLM_r = "#3f8fd2")
ltys <- c(BLM_NB = 1, BART = 1, BART_r = 6, BLM = 1, BLM_r = 6)
for (s in sort(unique(tab$scenario))) for (m in c("weight", "bias", "rmse")) {
  x <- tab[tab$scenario == s, ]
  rng <- switch(m, weight = c(0, 1), bias = range(c(-0.4, 0.4, x$bias)), rmse = c(0, max(x$rmse)))
  plot(NA, xlim = c(-2.5, 2.5), ylim = rng, xlab = expression(delta), ylab = m,
       main = sprintf("Scenario %d: %s", s, c(weight = "posterior weight for borrowing", bias = "bias", rmse = "root MSE")[m]))
  for (e in unique(x$estimator)) { y <- x[x$estimator == e, ]; if (!all(is.na(y[[m]]))) lines(y$delta, y[[m]], col = cols[e], lty = ltys[e], lwd = 2) }
  if (m == "bias") legend("topleft", names(cols), col = cols, lty = ltys, lwd = 2, bty = "n", cex = 0.8)
}
dev.off()
## comparison with the values read from Figure 1 (expected.json): a point agrees when
## |ours - paper| <= 3 sqrt(2 MCSE^2 + reading error^2) (the paper's MCSE taken equal to ours, 1,000 replicates each)
ex <- fromJSON(file.path(here, "expected.json"), simplifyVector = FALSE)
cmp <- list()
for (sk in names(ex$figure1)) for (e in names(ex$figure1[[sk]])) for (m in names(ex$figure1[[sk]][[e]])) {
  s <- as.integer(sub("scenario", "", sk)); pv <- unlist(ex$figure1[[sk]][[e]][[m]])
  for (i in seq_along(pv)) { d <- unlist(ex$delta)[i]; y <- tab[tab$scenario == s & abs(tab$delta - d) < 1e-9 & tab$estimator == e, ]
    se <- y[[c(weight = "mcse_weight", bias = "mcse_bias", rmse = "mcse_rmse")[[m]]]]; rd <- ex$reading_error[[m]]
    lim <- 3 * sqrt(2 * se^2 + rd^2)
    cmp[[length(cmp) + 1]] <- data.frame(scenario = s, estimator = e, metric = m, delta = d, paper = pv[i], ours = y[[m]],
                                         diff = y[[m]] - pv[i], limit = lim, agrees = abs(y[[m]] - pv[i]) <= lim) } }
cmp <- do.call(rbind, cmp)
n_ag <- sum(cmp$agrees); ok <- n_ag == nrow(cmp)
write_json(list(reps = REPS, n_checks = nrow(cmp), n_passed = n_ag, n_agree = n_ag, n = nrow(cmp), verdict = if (ok) "reproduced" else if (n_ag) "partially reproduced" else "not reproduced",
                pass = ok, max_abs_diff = max(abs(cmp$diff)), comparison = cmp, table = tab, simulation = "Harvard Cannon, R 4.5.1 (fig1_cannon.slurm, job 61201860)", R = R.version.string, borrowr = as.character(packageVersion("borrowr")),
                run_at = format(Sys.time(), tz = "UTC", usetz = TRUE)), file.path(here, "actual.json"), auto_unbox = TRUE, digits = 6, pretty = TRUE)
cat(sprintf("%d of %d read points agree with Figure 1 (largest |difference| %.3f) -> %s\n", n_ag, nrow(cmp), max(abs(cmp$diff)),
            if (ok) "PASS" else toupper(if (n_ag) "partially reproduced" else "not reproduced")))
for (i in which(!cmp$agrees)) with(cmp[i, ], cat(sprintf("  not agreeing: scenario %d %s %s delta %+.1f: ours %.3f paper %.3f (limit %.3f)\n",
                                                         scenario, estimator, metric, delta, ours, paper, limit)))
cat("wrote figure1_ours.csv, figure1_ours.pdf, actual.json\n")
