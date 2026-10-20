# B3 PSKM: Steve's T-RECS implementation (code/steve_rwd_survival/PSKM.R :: pskm_core) vs psrwe's own RMST route
# (psrwe_est -> psrwe_borrow -> psrwe_survrmst) on the same simulated data; point estimate of the RMST difference at tau.
#   Rscript codebase/methods/B3_pskm/compare_pskm_vs_psrwe.R
source(file.path(dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)[1]))), "..", "..", "smoke_env.R"))
suppressPackageStartupMessages({ library(dplyr); library(survival); library(psrwe) })
pk <- new.env(); sys.source(file.path(SMOKE_DIR, "code", "steve_rwd_survival", "PSKM.R"), envir = pk)

sim <- function(seed, n_c = 120, n_t = 120, n_e = 240, x_shift = 0.5, y_shift = 0, tau_admin = 10) {
  set.seed(seed)
  X <- c(rnorm(n_c + n_t, 0, 0.5), rnorm(n_e, x_shift, 0.5))
  E <- c(rep(0, n_c + n_t), rep(1, n_e)); Z <- c(rep(0, n_c), rep(1, n_t), rep(0, n_e))
  rate <- exp(-1.6 + 0.3 * X - 0.4 * Z + y_shift * E)
  t_ev <- rexp(length(X), rate); t_cen <- runif(length(X), 6, tau_admin)
  d <- data.frame(time = pmin(t_ev, t_cen), event = as.integer(t_ev <= t_cen), Z = Z, E = E, X = X)
  d$C <- as.integer(d$E == 0 & d$Z == 0)
  d$group <- factor(ifelse(d$E == 0, "current", "rwd")); d$arm <- factor(ifelse(d$Z == 0, "control", "treatment"))
  d
}
psrwe_effect <- function(d, prop, tau) {
  ps <- psrwe_est(d, ps_method = "logistic", v_covs = "X", v_grp = "group", cur_grp_level = "current", v_arm = "arm", ctl_arm_level = "control")
  bor <- suppressWarnings(psrwe_borrow(ps, total_borrow = round(prop * sum(d$E == 1)), method = "distance"))
  r <- psrwe_survrmst(bor, pred_tp = tau, stderr_method = "none")
  oe <- r$Effect$Overall_Estimate
  unname(oe[which.min(abs(oe$T - tau)), "Mean"])
}
grid <- expand.grid(seed = 1:3, prop = c(0, 0.5, 1), x_shift = c(0, 0.5))
tau <- 5
res <- do.call(rbind, lapply(seq_len(nrow(grid)), function(i) {
  g <- grid[i, ]; d <- sim(g$seed, x_shift = g$x_shift)
  mine <- pk$pskm_core(d, prop_borrow = g$prop, tau = tau, covariates = "X")$phi_hat
  theirs <- psrwe_effect(d, g$prop, tau)
  data.frame(seed = g$seed, prop = g$prop, x_shift = g$x_shift, pskm_core = mine, psrwe_survrmst = theirs, diff = mine - theirs)
}))
print(format(res, digits = 6), row.names = FALSE)
cat(sprintf("max |PSKM.R - psrwe_survrmst| over %d datasets: %.3g (tau = %g, psrwe %s)\n", nrow(res), max(abs(res$diff)), tau, packageVersion("psrwe")))
jsonlite::write_json(list(date = format(Sys.time(), "%Y-%m-%d %H:%M %Z"), tau = tau, psrwe = as.character(packageVersion("psrwe")),
                          max_abs_diff = max(abs(res$diff)), table = res), file.path(SMOKE_DIR, "compare_result.json"), auto_unbox = TRUE, pretty = TRUE, digits = 10)
