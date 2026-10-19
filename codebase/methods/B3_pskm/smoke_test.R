source(file.path(dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)[1]))), "..", "..", "smoke_env.R"))
# B3 PSKM smoke test (psrwe_est -> psrwe_borrow -> psrwe_survkm / psrwe_survlrk / psrwe_survrmst -> psrwe_outana).
#  (1) Borrowing run on simulated data: 75 treated + 75 control current, 200 external controls; covariates x1 ~ N(0|0.5, 1),
#      x2 ~ Bern(0.4|0.55), x3 ~ N(0, 1); exponential event times, hazard 0.05 exp(0.3 x1 + 0.4 x2 + 0.2 x3 - 0.4 trt);
#      administrative censoring uniform on 18-30 months. 5 PS strata cut on the whole current trial (stra_ctl_only = FALSE,
#      as in the paper and MDS-1 M7), total_borrow A = 50, tau = 12, simple jackknife SE (sjk).
#  (2) Degenerate check (platform_todo_detail T3-6): nstrata = 1 and total_borrow = 0 must reduce to plain Kaplan-Meier
#      (survival::survfit, with Greenwood SE), the log-rank O - E and variance (survival::survdiff) and the RMST
#      difference (survival::survfit rmean).
#  (3) If the MDS-1 master dataset is present next to this repository (../../stat_ai/master_dataset), replicate 1 of
#      the `null` setting is rerun with the M7_PSKM pinned settings and compared with reference/answers/M7_PSKM.csv,
#      which was produced with psrwe 3.2 built from the author snapshot (here: CRAN psrwe 3.2-2). Skipped otherwise.
ROW <- "B3"; CHOSEN <- "psrwe::psrwe_survkm / psrwe_survlrk / psrwe_survrmst"
set.seed(20261019)
num <- list(); errs <- character(); parts <- c()
suppressPackageStartupMessages({library(psrwe); library(survival)})
at <- function(df, t) df[abs(df$T - t) < 1e-9, , drop = FALSE]
sim <- function(n, trt, ext) {
  x1 <- stats::rnorm(n, if (ext) 0.5 else 0); x2 <- stats::rbinom(n, 1, if (ext) 0.55 else 0.4); x3 <- stats::rnorm(n)
  haz <- 0.05 * exp(0.3 * x1 + 0.4 * x2 + 0.2 * x3 - 0.4 * trt)
  t_ev <- stats::rexp(n, haz); cens <- stats::runif(n, 18, 30)
  data.frame(x1, x2, x3, time = pmin(t_ev, cens), event = as.integer(t_ev <= cens),
             grp = as.integer(!ext), arm = ifelse(trt == 1, "treatment", "control"))
}
d <- rbind(sim(75, 1, FALSE), sim(75, 0, FALSE), sim(200, 0, TRUE))
covs <- c("x1", "x2", "x3"); TAU <- 12

## ---- (1) borrowing run --------------------------------------------------------------------------
parts["borrowing_run"] <- tryCatch({
  ps  <- psrwe_est(d, v_covs = covs, v_grp = "grp", cur_grp_level = 1, v_arm = "arm", ctl_arm_level = "control",
                   ps_method = "logistic", nstrata = 5, stra_ctl_only = FALSE, trim_ab = "both")
  bor <- psrwe_borrow(ps, total_borrow = 50, method = "distance")
  km  <- psrwe_survkm(bor, pred_tp = TAU, v_time = "time", v_event = "event", stderr_method = "sjk")
  oa  <- psrwe_outana(km, method_ci = "wald", alternative = "two_sided")
  ov  <- at(oa$OUTANA$Analysis_Summary, TAU); ov <- ov[ov$Stratum == "Overall", ]
  lr  <- psrwe_survlrk(bor, pred_tp = TAU, v_time = "time", v_event = "event", stderr_method = "naive")
  rm  <- psrwe_survrmst(bor, pred_tp = TAU, v_time = "time", v_event = "event", stderr_method = "naive")
  lrk <- at(lr$Effect$Overall_Estimate, TAU); rmst <- at(rm$Effect$Overall_Estimate, TAU)
  num$A50_n_trimmed_external <- sum(ps$data[["_grp_"]] == 0 & is.na(ps$data[["_strata_"]]))
  num$A50_overlap_s <- bor$Borrow$Distance; num$A50_n_borrow_s <- bor$Borrow$N_Borrow; num$A50_alpha_s <- bor$Borrow$Alpha
  num$A50_km_diff_S12 <- ov$Mean; num$A50_km_diff_S12_se_sjk <- ov$StdErr; num$A50_km_diff_S12_ci <- c(ov$Lower, ov$Upper)
  num$A50_km_diff_S12_p_two_sided <- ov$p.value
  num$A50_logrank_o_minus_e_tau <- lrk$Mean; num$A50_logrank_sd_tau <- lrk$StdErr
  num$A50_rmst_diff_tau <- rmst$Mean; num$A50_rmst_diff_tau_se <- rmst$StdErr
  if (!all(is.finite(c(ov$Mean, ov$StdErr, lrk$Mean, rmst$Mean)))) stop("non-finite estimate")
  "ok"
}, error = function(e) { errs <<- c(errs, paste("borrowing run:", conditionMessage(e))); "failed" })

## ---- (2) degenerate check: one stratum, no borrowing -------------------------------------------------
parts["degenerate_check"] <- tryCatch({
  ps1 <- psrwe_est(d, v_covs = covs, v_grp = "grp", cur_grp_level = 1, v_arm = "arm", ctl_arm_level = "control",
                   nstrata = 1, stra_ctl_only = FALSE)
  b0 <- psrwe_borrow(ps1, total_borrow = 0)
  km0 <- psrwe_survkm(b0, pred_tp = TAU, v_time = "time", v_event = "event", stderr_method = "naive")
  lr0 <- psrwe_survlrk(b0, pred_tp = TAU, v_time = "time", v_event = "event", stderr_method = "naive")
  rm0 <- psrwe_survrmst(b0, pred_tp = TAU, v_time = "time", v_event = "event", stderr_method = "naive")
  cur <- d[d$grp == 1, ]
  sf <- survival::survfit(Surv(time, event) ~ arm, data = cur)          # strata order: control, treatment
  s <- summary(sf, times = TAU)
  km_diff <- max(abs(c(at(km0$Control$Overall_Estimate, TAU)$Mean, at(km0$Treatment$Overall_Estimate, TAU)$Mean) - s$surv),
                 abs(c(at(km0$Control$Overall_Estimate, TAU)$StdErr, at(km0$Treatment$Overall_Estimate, TAU)$StdErr) - s$std.err))
  sdf <- survival::survdiff(Surv(pmin(time, TAU), event * (time <= TAU)) ~ arm, data = cur)   # log-rank up to tau
  lr_t <- at(lr0$Effect$Overall_Estimate, TAU)
  lr_diff <- max(abs(lr_t$Mean - (sdf$obs - sdf$exp)[2]), abs(lr_t$StdErr - sqrt(sdf$var[2, 2])))
  rmt <- summary(sf, rmean = TAU)$table
  rm_t <- at(rm0$Effect$Overall_Estimate, TAU)
  rm_diff <- abs(rm_t$Mean - (rmt[2, "rmean"] - rmt[1, "rmean"]))
  num$deg_km_maxabs_vs_survfit <- km_diff
  num$deg_logrank_maxabs_vs_survdiff <- lr_diff
  num$deg_logrank_chisq_psrwe <- (lr_t$Mean / lr_t$StdErr)^2; num$deg_logrank_chisq_survdiff <- sdf$chisq
  num$deg_rmst_diff_absdiff_vs_survfit <- rm_diff
  num$deg_rmst_se_psrwe <- rm_t$StdErr
  num$deg_rmst_se_survfit_independent_arms <- sqrt(sum(rmt[, "se(rmean)"]^2))
  if (km_diff > 1e-10 || lr_diff > 1e-8 || rm_diff > 1e-8) stop(sprintf("degenerate case does not reduce: KM %.2g, log-rank %.2g, RMST %.2g", km_diff, lr_diff, rm_diff))
  "ok"
}, error = function(e) { errs <<- c(errs, paste("degenerate check:", conditionMessage(e))); "failed" })

## ---- (3) optional: MDS-1 replicate 1 (null) against reference/answers/M7_PSKM.csv ----------------------
mds <- normalizePath(file.path(SMOKE_ROOT, "..", "..", "stat_ai", "master_dataset"), mustWork = FALSE)
parts["mds1_m7_rep1"] <- if (!file.exists(file.path(mds, "data", "mds1_ipd_null.rds"))) { num$mds1_m7_rep1 <- "skipped: MDS-1 not found"; "skipped" } else tryCatch({
  ipd <- readRDS(file.path(mds, "data", "mds1_ipd_null.rds")); x <- ipd[ipd$rep == 1, ]; rm(ipd)
  x <- x[order(x$pid), ]
  dm <- data.frame(Group = factor(ifelse(x$E == 0, "current", "external"), levels = c("external", "current")),
                   Arm = factor(ifelse(x$A == 1, "treatment", "control"), levels = c("control", "treatment")),
                   time = as.numeric(x$time), event = as.integer(x$event), x[c("X1", "X2", "X3", "X4", "X5")])
  ps <- psrwe_est(dm, v_covs = paste0("X", 1:5), v_grp = "Group", cur_grp_level = "current", v_arm = "Arm",
                  ctl_arm_level = "control", ps_method = "logistic", nstrata = 5, stra_ctl_only = FALSE, trim_ab = "both")
  bor <- psrwe_borrow(ps, total_borrow = 100, method = "distance", metric = "ovl", min_n0 = 10)
  pick <- function(se) { r <- psrwe_survkm(bor, pred_tp = 12, v_time = "time", v_event = "event", stderr_method = se)
    o <- at(psrwe_outana(r, method_ci = "wald", alternative = "two_sided")$OUTANA$Analysis_Summary, 12); o[o$Stratum == "Overall", ] }
  o_s <- pick("sjk"); o_n <- pick("naive")
  ans <- utils::read.csv(file.path(mds, "reference", "answers", "M7_PSKM.csv"))
  a1 <- ans[ans$rep == 1 & ans$setting == "null", ]
  diffs <- c(theta_hat = o_s$Mean - a1$theta_hat, se_jk = o_s$StdErr - a1$se_jk, se_naive = o_n$StdErr - a1$se_naive,
             distance = max(abs(bor$Borrow$Distance - unlist(a1[paste0("Distance_", 1:5)]))),
             n_borrow = max(abs(bor$Borrow$N_Borrow - unlist(a1[paste0("N_Borrow_", 1:5)]))))
  num$mds1_m7_rep1_theta_hat <- o_s$Mean; num$mds1_m7_rep1_theta_hat_reference <- a1$theta_hat
  num$mds1_m7_rep1_maxabs_diff <- max(abs(diffs)); num$mds1_m7_rep1_diffs <- as.list(diffs)
  if (max(abs(diffs)) > 1e-12) stop(sprintf("psrwe %s differs from the M7 reference answers by %.3g", packageVersion("psrwe"), max(abs(diffs))))
  "ok"
}, error = function(e) { errs <<- c(errs, paste("MDS-1 M7 rep 1:", conditionMessage(e))); "failed" })

num$parts <- as.list(parts)
status <- if (all(parts %in% c("ok", "skipped"))) "ok" else "failed"
summary <- if (status == "ok") sprintf(paste0(
  "A=50, 5 strata: S_T(12)-S_C(12) %.4f (sjk SE %.4f); log-rank O-E %.2f, RMST diff %.3f; ",
  "nstrata=1/A=0 reduces to survfit/survdiff/rmean (max diff %.1e); MDS-1 M7 rep 1: %s"),
  num$A50_km_diff_S12, num$A50_km_diff_S12_se_sjk, num$A50_logrank_o_minus_e_tau, num$A50_rmst_diff_tau,
  max(num$deg_km_maxabs_vs_survfit, num$deg_logrank_maxabs_vs_survdiff, num$deg_rmst_diff_absdiff_vs_survfit),
  if (parts[["mds1_m7_rep1"]] == "ok") sprintf("reproduced to %.1e", num$mds1_m7_rep1_maxabs_diff) else "skipped") else
  paste("failed parts:", paste(names(parts)[parts == "failed"], collapse = ", "))
smoke_write(ROW, CHOSEN, "psrwe", status, summary, numbers = num, error = if (length(errs)) paste(errs, collapse = " | ") else NULL)
