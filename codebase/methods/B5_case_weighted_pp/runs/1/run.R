# B5 runs/1: cwpp(censoring = "authors") against the authors' own script, draw for draw.
#   cd codebase/methods/B5_case_weighted_pp/runs/1 && Rscript run.R      (about a minute)
# For each case the authors' 02-full-sims.R runs in its own R process (authors_cell.R); then the same data set is drawn
# again with the authors' seed and 02A-data-gen.R, and cwpp() continues from the same random-number state.
source("../common.R")
CASES <- data.frame(cell = c(4, 18, 21, 30, 46, 64, 88, 130, 172, 214, 18, 64), n_imp = c(rep(1, 10), 2, 2), n_a0 = c(rep(1, 10), 3, 3))
W <- list(a0 = "a0", "0" = 0, "0.25" = 0.25, "0.5" = 0.5, "0.75" = 0.75, "1" = 1, "p3.0_t_0.990" = c(3, 0.99), "p3.0_t_0.000" = c(3, 0))
info <- list()
for (i in seq_len(nrow(CASES))) {
  k <- CASES$cell[i]; ni <- CASES$n_imp[i]; na <- CASES$n_a0[i]
  f <- tempfile(fileext = ".rds")
  stopifnot(system2("Rscript", c("authors_cell.R", k, ni, na, f)) == 0)
  au <- readRDS(f)
  E <- cell_env(k)
  set.seed(23 * as.integer(mod(k, 800) * 500 + 1))           # the authors' seed for idx_outer = 1
  g <- gen_data(E)
  m <- suppressWarnings(cwpp(g$d, COVS, censoring = "authors", n_imp = ni, n_a0 = na, weights = W))
  lab <- sprintf("cell %d (idx_n %d, idx_a0_n %d)", k, ni, na)
  cmp(paste(lab, "case weights a0"), m$a0_draws, au$a0_draws, 0)
  cmp(paste(lab, "HR, lower, upper of the 8 weightings"), c(m$fits$HR, m$fits$lower, m$fits$upper),
      au$o[c(paste0("HR_", m$fits$weight), paste0("lower_", m$fits$weight), paste0("upper_", m$fits$weight))], 1e-12)
  info[[i]] <- list(cell = k, idx_n = ni, idx_a0_n = na, external_rows = length(m$a0), mean_a0 = mean(m$a0),
                    HR_a0 = m$fits$HR[1], tau = m$tau, kappa = m$kappa)
}
finish(list(cases = info))
