# B5 runs/3: Kwiatkowski et al. (2024) Section 3 with cwpp(), against the paper's text and Figures 1-3.
#   cd codebase/methods/B5_case_weighted_pp/runs/3 && Rscript run.R
# Needs the per-cell output of sim.R (out/cell_<k>.csv.gz, 60 cells x 2,000 data sets, run_cannon.slurm); packs it
# into replicates.csv.gz (HRs to 5 significant digits, weight quantiles to 4 decimals) and writes cells.csv and
# actual.json. With replicates.csv.gz already there, out/ is not needed.
# Both censoring counts are judged against the paper: "authors" (the published code) and "last_row" (the default).
source("../common.R")
if (dir.exists("out") && length(list.files("out", "^cell_.*csv.gz$"))) {
  x <- do.call(rbind, lapply(sort(list.files("out", "^cell_.*csv.gz$", full.names = TRUE)), read.csv))
  hr <- grep("^HR_", names(x)); q <- grep("_q[0-9]+$", names(x))      # rounded to keep the file small
  x[hr] <- lapply(x[hr], signif, 5); x[q] <- lapply(x[q], round, 4)
  x$mean_a0 <- round(x$mean_a0, 4); x$tau <- round(x$tau, 1); x$kappa <- round(x$kappa, 1); x$true_HR <- round(x$true_HR, 6)
  x$cens_pooled <- as.integer(as.logical(x$cens_pooled))
  con <- gzfile("replicates.csv.gz", "w"); write.csv(x, con, row.names = FALSE); close(con)
} else x <- read.csv("replicates.csv.gz")
ex <- fromJSON("expected.json", simplifyVector = FALSE)

# the authors' design grid (01A): what each cell is
E <- cell_env(1)
design <- data.frame(cell = seq_along(E$scale_list), beta3 = round(E$scale_list, 4), null = E$T1E_vec, X3 = E$X3_vec,
                     cen = E$cen_vec, delay = E$x_t_vec, h_n = E$h_n_vec)
W <- c("nb", "half", "pool", "a0", "trans", "disc")
agg <- do.call(rbind, lapply(split(x, list(x$cell, x$rule), drop = TRUE), function(d) {
  data.frame(cell = d$cell[1], rule = d$rule[1], R = nrow(d),
             setNames(as.list(colMeans(d[paste0("rej_", W)])), paste0("rej_", W)),
             setNames(as.list(colMeans((d[paste0("HR_", W)] - d$true_HR)^2)), paste0("mse_", W)),
             setNames(as.list(colMeans(log(d[paste0("HR_", W)]))), paste0("mean_logHR_", W)),
             mean_a0 = mean(d$mean_a0), cens_pooled = mean(d$cens_pooled))
}))
cells <- merge(design, agg); cells <- cells[order(cells$rule, cells$cell), ]
write.csv(cells, "cells.csv", row.names = FALSE)

lim_rate <- function(p, q, R, e) 3 * sqrt(p * (1 - p) / 10000 + q * (1 - q) / R + e^2)
judge <- function(rule) {
  ck <- list()
  add <- function(name, ours, paper, lim, pass = abs(ours - paper) <= lim, gap = abs(ours - paper) - lim) {
    z <- list(check = name, ours = round(ours, 4), paper = paper, limit = round(lim, 4), pass = pass)
    if (!pass) z$gap <- round(gap, 4)
    ck[[length(ck) + 1]] <<- z
  }
  cr <- cells[cells$rule == rule, ]
  for (t in ex$text) {
    r <- cr[cr$cell == t$cell, ]; v <- unlist(r[paste0("rej_", c("nb", "half", "pool", "trans", "disc"))])
    add(sprintf("text: %s (ours: %s)", t$what, sub("rej_", "", names(v)[which.max(v)])), max(v), t$value, lim_rate(t$value, max(v), r$R, 0.005))
  }
  for (p in ex$figures_2_3) {
    r <- cr[cr$X3 == as.numeric(p$figure) - 2 & cr$null == (p$metric == "type_I") & cr$cen == (p$censoring == "high") &
              cr$delay == 0 & cr$h_n == 100 & abs(cr$beta3 - p$beta3) < 1e-3, ]
    stopifnot(nrow(r) == 1)
    q <- r[[paste0("rej_", p$curve)]]
    nm <- sprintf("Figure %s, %s, %s censoring, %s, beta3 %+.2f", p$figure, p$metric, p$censoring, p$curve, p$beta3)
    if (is.character(p$value)) {
      l <- lim_rate(p$bound, q, r$R, 0)
      g <- if (p$value == "above") p$bound - l - q else q - p$bound - l
      add(sprintf("%s (paper: %s %.2f, off the panel)", nm, p$value, p$bound), q, p$value, l, g <= 0, g)
    } else add(nm, q, p$value, lim_rate(p$value, q, r$R, p$reading_error))
  }
  for (p in ex$figure_1) {
    ks <- design$cell[design$X3 == (p$scenario == "shift") & design$cen == 0 & design$delay == 0 & design$h_n == 100 &
                      abs(design$beta3 - p$beta3) < 1e-3]
    d <- x[x$rule == rule & x$cell %in% ks, ]
    v <- d[[paste0(if (p$weights == "untransformed") "a0_q" else "disc_q", p$quantile)]]
    add(sprintf("Figure 1, %s weights, %s, beta3 %+.2f, %d %%", p$weights, p$scenario, p$beta3, p$quantile),
        mean(v), p$value, 3 * sqrt(var(v) / length(v) + var(v) / 10000 + p$reading_error^2))
  }
  np <- sum(vapply(ck, `[[`, TRUE, "pass"))
  list(n_checks = length(ck), n_passed = np, verdict = if (np == length(ck)) "reproduced" else if (np > 0) "partly reproduced" else "not reproduced",
       pass = np == length(ck), checks = ck)
}
res <- list(authors = judge("authors"), last_row = judge("last_row"))
main <- res$authors
write_json(c(list(versions = versions(), n_checks = main$n_checks, n_passed = main$n_passed, verdict = main$verdict, pass = main$pass,
                  judged = "censoring = \"authors\" (the published code); censoring = \"last_row\" under by_rule", rule = ex$pass_rule,
                  replicates_per_cell = unique(cells$R)),
             list(by_rule = lapply(res, function(z) z[c("n_checks", "n_passed", "verdict")]), checks = main$checks,
                  checks_last_row = res$last_row$checks)),
           "actual.json", auto_unbox = TRUE, digits = NA, pretty = TRUE)
for (nm in names(res)) {
  cat(sprintf("B5 runs/3, censoring = %s: %d/%d -> %s\n", nm, res[[nm]]$n_passed, res[[nm]]$n_checks, res[[nm]]$verdict))
  for (z in res[[nm]]$checks) if (!z$pass) cat(sprintf("  not passed: %s: ours %.4f, paper %s, limit %.4f\n", z$check, z$ours, format(z$paper), z$limit))
}
