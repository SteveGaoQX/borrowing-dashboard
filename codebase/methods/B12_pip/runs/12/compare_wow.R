# B12 runs/12 (part A): WOW's continuous PIP (code/steve_waic_gated/PIP_functions.R::get_psi_normal, Monte Carlo
# S = 2000 with a kernel density estimate) against the platform's exact p-value (engines/R/29_engine_pip.R), same inputs.
# Inputs: the homog3 history (informative N(49.99998, 0.57735^2)), sigma 10, n_c 20 and 50, weak N(0, 1000^2) (the
# platform's) and N(0, 100^2) (WOW's default), alpha 0.05, psi grid 0.01; current mean = 50 + k SE, k = 0 ... 6.
# WOW is run with 20 seeds per case. Writes wow_vs_exact.csv and wow_check.json.
args <- commandArgs(FALSE); here <- dirname(normalizePath(sub("^--file=", "", args[grepl("^--file=", args)])))
root <- file.path(here, "..", "..", "..", "..", "..")
`%||%` <- function(a, b) if (is.null(a)) b else a
source(file.path(root, "engines", "R", "29_engine_pip.R"))
src <- new.env(); sys.source(file.path(here, "..", "..", "code", "steve_waic_gated", "PIP_functions.R"), envir = src)
inf <- c(49.99998333333889, 0.5773501729646049); grid <- round(seq(0, 1, by = 0.01), 10)
rows <- list()
for (nc in c(20, 50)) for (tw in c(1000, 100)) for (k in c(0, 1, 2, 2.5, 3, 4, 6)) {
  se <- 10 / sqrt(nc); ybar <- inf[1] + k * se
  pc <- vapply(grid, function(s) pip_pvalue_normal(ybar, se, inf, c(0, tw), s), numeric(1))
  ex <- pip_select(pc, grid, 0.05)$psi
  w <- vapply(1:20, function(seed) { set.seed(seed)
    src$get_psi_normal(ybar, nc, 10, inf[1], inf[2], 0, tw, threshold = 0.05)$psi }, numeric(1))
  set.seed(1); p0w <- src$get_psi_normal(ybar, nc, 10, inf[1], inf[2], 0, tw, threshold = 0.05)$p_values[1]
  rows[[length(rows) + 1]] <- data.frame(n_control = nc, weak_sd = tw, k_se = k, ybar = ybar, p0_exact = pc[1], p0_wow_seed1 = p0w,
                                         psi_exact = ex, psi_wow_median = median(w), psi_wow_min = min(w), psi_wow_max = max(w),
                                         wow_equal_exact = mean(abs(w - ex) < 1e-9))
  cat(sprintf("nc %d weak sd %g k %.1f: exact psi %.2f (p0 %.4f); WOW median %.2f [%.2f, %.2f], equal %d/20\n", nc, tw, k, ex, pc[1],
              median(w), min(w), max(w), round(20 * mean(abs(w - ex) < 1e-9))))
}
d <- do.call(rbind, rows)
write.csv(d, file.path(here, "wow_vs_exact.csv"), row.names = FALSE)
jsonlite::write_json(list(cases = nrow(d), seeds = 20, share_equal = mean(d$wow_equal_exact),
                          max_abs_p0_difference = max(abs(d$p0_wow_seed1 - d$p0_exact))),
                     file.path(here, "wow_check.json"), auto_unbox = TRUE, digits = NA, pretty = TRUE)
