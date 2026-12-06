# B5 runs/3, one design cell: Rscript sim.R <cell> [replicates]   (writes out/cell_<cell>.csv.gz)
# The authors' data generation (02A-data-gen.R) for their cell; on every data set cwpp() with the authors' censoring
# count and with the last-row count, on the same draws. Weights kept: no borrowing (0), 0.5, pooling (1), raw case
# weights (a0), transformed (p = 3, t = 0), discounted (p = 3, t = 0.99).
source("../common.R")
a <- commandArgs(TRUE); k <- as.integer(a[1]); R <- if (length(a) >= 2) as.integer(a[2]) else 2000L
W <- list(nb = 0, half = 0.5, pool = 1, a0 = "a0", trans = c(3, 0), disc = c(3, 0.99))
E <- cell_env(k)
rows <- vector("list", R)
t0 <- Sys.time()
for (r in seq_len(R)) {
  set.seed(20261204L + 10000L * k + r)
  g <- gen_data(E)
  rows[[r]] <- do.call(rbind, lapply(c("authors", "last_row"), function(rule) {
    set.seed(20261204L + 10000L * k + 5000L + r)
    m <- suppressWarnings(cwpp(g$d, COVS, censoring = rule, weights = W))
    f <- m$fits
    disc <- rotate3(m$a0, 3) * g_disc(2 * mean(m$a0_draws), 0.99)
    q1 <- quantile(m$a0, c(0.1, 0.25, 0.5, 0.75, 0.9)); q2 <- quantile(disc, c(0.1, 0.25, 0.5, 0.75, 0.9))
    data.frame(cell = k, rep = r, rule = rule, true_HR = g$true_HR,
               setNames(as.list(signif(f$HR, 7)), paste0("HR_", f$weight)),
               setNames(as.list(as.integer(f$upper < 1)), paste0("rej_", f$weight)),
               mean_a0 = signif(mean(m$a0_draws), 6),
               setNames(as.list(signif(q1, 5)), paste0("a0_q", c(10, 25, 50, 75, 90))),
               setNames(as.list(signif(q2, 5)), paste0("disc_q", c(10, 25, 50, 75, 90))),
               tau = round(m$tau, 3), kappa = round(m$kappa, 3), cens_pooled = m$cens$pooled)
  }))
}
dir.create("out", showWarnings = FALSE)
x <- do.call(rbind, rows)
con <- gzfile(sprintf("out/cell_%02d.csv.gz", k), "w"); write.csv(x, con, row.names = FALSE); close(con)
cat(sprintf("cell %d: %d data sets in %.0f s\n", k, R, as.numeric(difftime(Sys.time(), t0, units = "secs"))))
