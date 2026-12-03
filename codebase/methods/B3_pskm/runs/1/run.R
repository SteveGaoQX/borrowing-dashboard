# B3 runs/1: with one stratum and no borrowing, psrwe must reduce to standard survival analysis of the current trial.
#   cd codebase/methods/B3_pskm/runs/1 && Rscript run.R      (about 1 min)
# 20 data sets from the smoke-test data (seed 20261019 + s), tau = 12; psrwe_est(nstrata = 1), psrwe_borrow(total_borrow = 0).
# References (survival package): survfit KM and Greenwood SE per arm; survdiff on the data cut at tau (O - E of the
# treated arm and its variance); survfit rmean up to tau per arm (RMST difference, and SE = sqrt of the two arms' se^2).
# The RMST SE of psrwe (stderr_method = "naive") is compared twice: with survfit, and with the same variance formula
# whose integral runs to the first event time after tau instead of tau (what rwe_rmst() in R/psrwe_survrmst.R does).
source("../common.R")
TAU <- 12; S <- 20
rmst_var_next <- function(dd, grid) {        # survfit's rmean variance, integral to the grid point after tau
  sm <- summary(survfit(Surv(time, event) ~ 1, data = dd), time = grid, extend = TRUE)
  n <- length(grid); j <- which(abs(grid - TAU) < 1e-9)
  area <- sm$surv * diff(c(grid, grid[n]))          # S(t_k) (t_{k+1} - t_k)
  h <- ifelse(sm$n.risk - sm$n.event == 0, 0, sm$n.event / (sm$n.risk * (sm$n.risk - sm$n.event)))
  sum(rev(cumsum(rev(area[1:j])))^2 * h[1:j])
}
res <- list()
for (s in seq_len(S)) {
  set.seed(20261019 + s); d <- sim_smoke()
  ps <- psrwe_est(d, v_covs = c("x1", "x2", "x3"), v_grp = "grp", cur_grp_level = 1, v_arm = "arm",
                  ctl_arm_level = "control", nstrata = 1, stra_ctl_only = FALSE)
  b0 <- psrwe_borrow(ps, total_borrow = 0)
  km <- psrwe_survkm(b0, pred_tp = TAU, v_time = "time", v_event = "event", stderr_method = "naive")
  lr <- psrwe_survlrk(b0, pred_tp = TAU, v_time = "time", v_event = "event", stderr_method = "naive")
  rm <- psrwe_survrmst(b0, pred_tp = TAU, v_time = "time", v_event = "event", stderr_method = "naive")
  cur <- d[d$grp == 1, ]
  sf <- survfit(Surv(time, event) ~ arm, data = cur); sk <- summary(sf, times = TAU)       # control, treatment
  sdf <- survdiff(Surv(pmin(time, TAU), event * (time <= TAU)) ~ arm, data = cur)
  rmt <- summary(sf, rmean = TAU)$table
  kc <- at(km$Control$Overall_Estimate, TAU); kt <- at(km$Treatment$Overall_Estimate, TAU)
  l <- at(lr$Effect$Overall_Estimate, TAU); r <- at(rm$Effect$Overall_Estimate, TAU)
  grid <- sort(unique(c(TAU, d$time[d$event == 1])))
  se_next <- sqrt(sum(vapply(c("control", "treatment"), function(a) rmst_var_next(cur[cur$arm == a, ], grid), 0)))
  res[[s]] <- data.frame(seed = 20261019 + s,
    km = max(abs(c(kc$Mean, kt$Mean) - sk$surv)), km_se = max(abs(c(kc$StdErr, kt$StdErr) - sk$std.err)),
    lrk = abs(l$Mean - (sdf$obs - sdf$exp)[2]), lrk_se = abs(l$StdErr - sqrt(sdf$var[2, 2])),
    rmst = abs(r$Mean - (rmt[2, "rmean"] - rmt[1, "rmean"])),
    rmst_se_psrwe = r$StdErr, rmst_se_survfit = sqrt(sum(rmt[, "se(rmean)"]^2)), rmst_se_next = se_next)
}
tab <- do.call(rbind, res)
cmp("KM survival at tau, both arms = survfit", tab$km, 0, 1e-10)
cmp("KM Greenwood SE at tau, both arms = survfit", tab$km_se, 0, 1e-10)
cmp("log-rank O - E at tau = survdiff", tab$lrk, 0, 1e-10)
cmp("log-rank SD at tau = sqrt(survdiff variance)", tab$lrk_se, 0, 1e-10)
cmp("RMST difference at tau = survfit rmean", tab$rmst, 0, 1e-10)
cmp("RMST SE (naive) = survfit se(rmean) of the two arms", tab$rmst_se_psrwe, tab$rmst_se_survfit, 1e-10)
cmp("RMST SE (naive) = the same formula integrated to the first event time after tau", tab$rmst_se_psrwe, tab$rmst_se_next, 1e-10)
rel <- tab$rmst_se_psrwe / tab$rmst_se_survfit - 1
cat(sprintf("RMST SE psrwe / survfit - 1: median %.4f, range %.4f to %.4f\n", median(rel), min(rel), max(rel)))
finish(list(tau = TAU, data_sets = S, rmst_se_ratio_minus_1 = list(median = median(rel), min = min(rel), max = max(rel)), per_data_set = tab))
