# B2 runs/6: psrwe's other standard-error methods for PSCL (sjk, cjk, sbs, cbs) against independent computations.
#   cd codebase/methods/B2_pscl/runs/6 && Rscript run.R      (about 15 minutes; psrwe, jsonlite)
# The platform's PSCL engine exposes only stderr_method = "jk" (within-stratum jackknife, runs/1 and 5). psrwe 3.2-2
# also has, in psrwe_compl():
#   sjk  simple jackknife: each participant in a stratum left out once, with the strata, the borrowed amounts N_borrow,s
#        and the overall weights (stratum counts) held at their full-data values;
#        SE = sqrt((n - 1) / n * sum_i (theta_-i - theta)^2), deviations from the full-data estimate.
#   cjk  complex jackknife: each participant (all rows, trimmed ones included) left out once and the whole chain refitted
#        (PS, strata, trimming, overlaps, allocation, estimate); a refit that fails is dropped; same SE formula.
#   sbs  simple bootstrap: resampling with replacement within each (source, arm, stratum) cell, strata and N_borrow,s
#        held fixed; SE = sqrt(mean_b (theta_b - theta)^2) (around the full-data estimate, divided by B).
#   cbs  complex bootstrap: the same resampling, then the whole chain refitted; failed refits dropped.
# References, written here from those definitions with no psrwe code:
#   sjk: leave-one-out of the closed-form estimator in common.R terms (stratum control rate
#        (sum y1 + N_borrow mean y0) / (n1 + N_borrow), treated rate mean y, overall = weighted by the full-data counts);
#        must equal psrwe to 1e-12.
#   cjk: leave-one-out refits of pscl_reference() (engines/R/17_reference_pscl.R), (a) with psrwe's own overlaps of each
#        refit plugged in: must equal psrwe to 1e-10; (b) fully independent (the reference's own kernel-density overlap):
#        reported, the overlap integration differs from psrwe's by up to about 1e-3.
#   sbs, cbs: psrwe's resampling (within each source x arm x stratum cell, cells in order of first appearance) replayed
#        on the same random stream (set.seed before the psrwe call and before ours; psrwe_est and psrwe_borrow draw no
#        random numbers), each resample evaluated with our own estimator (sbs) or refitted with pscl_reference() (cbs,
#        with psrwe's overlaps of that refit, and with its own); B = 4000 (sbs), 1000 (cbs). Must equal psrwe to 1e-12 /
#        1e-10, and cbs's undefined treatment / effect SEs (a refit stratum with no treated patient) must be undefined in
#        the reference too.
# Data: synthetic_pscl_imbalanced_v1 (binary) and synthetic_pscl_continuous_imbalanced_v1, 5 strata, distance
# allocation, total_borrow A = 40.
source(file.path("..", "common.R"))
B_SBS <- 4000; B_CBS <- 1000; A <- 40; S <- 5; alloc <- "distance"
psrwe_chain <- function(frame, covs, se_method, nb = 200, cont = FALSE) {
  ps <- psrwe_est(frame, v_covs = covs, v_grp = "grp", cur_grp_level = 1, v_arm = "arm", ctl_arm_level = "control", nstrata = S)
  bor <- psrwe_borrow(ps, total_borrow = A, method = alloc)
  fit <- psrwe_compl(bor, v_outcome = "y", outcome_type = if (cont) "continuous" else "binary", stderr_method = se_method, n_bootstrap = nb)
  list(bor = bor, est = c(control = fit$Control$Overall_Estimate$Mean, treatment = fit$Treatment$Overall_Estimate$Mean, effect = fit$Effect$Overall_Estimate$Mean),
       se = c(control = fit$Control$Overall_Estimate$StdErr, treatment = fit$Treatment$Overall_Estimate$StdErr, effect = fit$Effect$Overall_Estimate$StdErr))
}
# the estimator with strata, N_borrow and weights given (no psrwe): used by sjk and sbs references
est_fixed <- function(y, st, cur, ctl, nb, w_cc, w_ct, w_all) {
  th_c <- th_t <- numeric(S)
  for (k in seq_len(S)) {
    y1 <- y[cur & ctl & st == k]; y0 <- y[!cur & st == k]; yt <- y[cur & !ctl & st == k]
    th_c[k] <- if (nb[k] == 0 || length(y0) == 0) mean(y1) else (sum(y1) + nb[k] * mean(y0)) / (length(y1) + nb[k])
    th_t[k] <- mean(yt)
  }
  c(control = sum(w_cc * th_c) / sum(w_cc), treatment = sum(w_ct * th_t) / sum(w_ct), effect = sum(w_all * (th_t - th_c)) / sum(w_all))
}
setup_fixed <- function(bor) {
  d <- bor$data; d <- d[!is.na(d[["_strata_"]]), ]
  st <- as.integer(d[["_strata_"]]); cur <- d[["_grp_"]] == 1; ctl <- d[["_arm_"]] == 0
  b <- bor$Borrow
  list(d = d, st = st, cur = cur, ctl = ctl, nb = b$N_Borrow, w_cc = b$N_Cur_CTL, w_ct = b$N_Cur_TRT, w_all = b$N_Current)
}
results <- list()
for (case in list(list(name = "binary", file = "synthetic_pscl_imbalanced_v1.json", cont = FALSE),
                  list(name = "continuous", file = "synthetic_pscl_continuous_imbalanced_v1.json", cont = TRUE))) {
  ds <- dataset(case$file); af <- pl_analysis_frame(ds, read_participant_level(ds)); fr <- af$frame; covs <- af$covariates
  out <- list()
  ## sjk
  set.seed(1); p <- psrwe_chain(fr, covs, "sjk", cont = case$cont); f <- setup_fixed(p$bor)
  th <- est_fixed(f$d$y, f$st, f$cur, f$ctl, f$nb, f$w_cc, f$w_ct, f$w_all); n <- nrow(f$d)
  loo <- t(vapply(seq_len(n), function(i) est_fixed(f$d$y[-i], f$st[-i], f$cur[-i], f$ctl[-i], f$nb, f$w_cc, f$w_ct, f$w_all), numeric(3)))
  se_ref <- sqrt((n - 1) / n * colSums(sweep(loo, 2, th)^2))
  out$sjk <- list(psrwe_se = as.list(p$se), reference_se = as.list(se_ref), estimate_diff = max(abs(p$est - th)),
                  max_abs_diff = max(abs(p$se - se_ref)), tolerance = 1e-12, pass = max(abs(p$se - se_ref)) <= 1e-12 && max(abs(p$est - th)) <= 1e-12)
  ## cjk
  p <- psrwe_chain(fr, covs, "cjk", cont = case$cont)
  ot <- if (case$cont) "continuous" else "binary"; qn <- if (case$cont) c("mean_control", "mean_treatment", "mean_difference") else c("p_control", "p_treatment", "risk_difference")
  ref_est <- function(r) c(control = r[[qn[1]]]$estimate, treatment = r[[qn[2]]]$estimate, effect = r[[qn[3]]]$estimate)
  full_ovl <- p$bor$Borrow$Distance
  th_a <- ref_est(pscl_reference(fr, covs, S, A, alloc, ovl = full_ovl, outcome_type = ot))
  th_b <- ref_est(pscl_reference(fr, covs, S, A, alloc, outcome_type = ot))
  la <- lb <- NULL; failed <- 0
  for (i in seq_len(nrow(fr))) {
    fi <- fr[-i, ]
    ov <- tryCatch(psrwe_borrow(psrwe_est(fi, v_covs = covs, v_grp = "grp", cur_grp_level = 1, v_arm = "arm", ctl_arm_level = "control", nstrata = S),
                                total_borrow = A, method = alloc)$Borrow$Distance, error = function(e) NULL)
    if (is.null(ov)) { failed <- failed + 1; next }
    la <- rbind(la, ref_est(pscl_reference(fi, covs, S, A, alloc, ovl = ov, outcome_type = ot)))
    lb <- rbind(lb, ref_est(pscl_reference(fi, covs, S, A, alloc, outcome_type = ot)))
  }
  m <- nrow(la)
  se_a <- sqrt((m - 1) / m * colSums(sweep(la, 2, th_a)^2)); se_b <- sqrt((m - 1) / m * colSums(sweep(lb, 2, th_b)^2))
  out$cjk <- list(psrwe_se = as.list(p$se), reference_se_psrwe_overlaps = as.list(se_a), reference_se_own_overlaps = as.list(se_b),
                  failed_refits = failed, max_abs_diff = max(abs(p$se - se_a)), tolerance = 1e-10,
                  max_rel_diff_own_overlaps = max(abs(p$se - se_b) / p$se), pass = max(abs(p$se - se_a)) <= 1e-10)
  ## sbs: psrwe's resampling replayed on the same random stream (psrwe_est / psrwe_borrow draw no random numbers), each
  ## resample evaluated with our own estimator
  seed <- 20261127; set.seed(seed); p <- psrwe_chain(fr, covs, "sbs", nb = B_SBS, cont = case$cont); f <- setup_fixed(p$bor)
  th <- est_fixed(f$d$y, f$st, f$cur, f$ctl, f$nb, f$w_cc, f$w_ct, f$w_all)
  u <- unique(f$d[, c("_grp_", "_arm_", "_strata_")])
  ids <- lapply(seq_len(nrow(u)), function(i) which(f$d[["_grp_"]] == u[i, 1] & f$d[["_arm_"]] == u[i, 2] & f$d[["_strata_"]] == u[i, 3]))
  set.seed(seed)
  bs <- t(vapply(seq_len(B_SBS), function(b) { j <- seq_len(nrow(f$d)); for (ii in ids) j[ii] <- sample(ii, replace = TRUE)
                                               est_fixed(f$d$y[j], f$st, f$cur, f$ctl, f$nb, f$w_cc, f$w_ct, f$w_all) }, numeric(3)))
  se_ref <- sqrt(colMeans(sweep(bs, 2, th)^2))
  out$sbs <- list(B = B_SBS, seed = seed, psrwe_se = as.list(p$se), reference_se = as.list(se_ref), max_abs_diff = max(abs(p$se - se_ref)),
                  tolerance = 1e-12, smallest_cell = min(lengths(ids)), pass = max(abs(p$se - se_ref)) <= 1e-12)
  ## cbs: the same replay; each resample refitted by pscl_reference() with (a) psrwe's overlaps of that refit, (b) its own
  seed <- 20261128; set.seed(seed); p <- psrwe_chain(fr, covs, "cbs", nb = B_CBS, cont = case$cont)
  d0 <- p$bor$data; d0 <- d0[!is.na(d0[["_strata_"]]), ]
  u <- unique(d0[, c("_grp_", "_arm_", "_strata_")])
  ids <- lapply(seq_len(nrow(u)), function(i) which(d0[["_grp_"]] == u[i, 1] & d0[["_arm_"]] == u[i, 2] & d0[["_strata_"]] == u[i, 3]))
  th <- ref_est(pscl_reference(fr, covs, S, A, alloc, ovl = p$bor$Borrow$Distance, outcome_type = ot))
  set.seed(seed); ba <- bb <- NULL; failed <- 0
  for (b in seq_len(B_CBS)) {
    j <- seq_len(nrow(d0)); for (ii in ids) j[ii] <- sample(ii, replace = TRUE)
    fb <- d0[j, names(fr)]; rownames(fb) <- NULL
    ov <- tryCatch(psrwe_borrow(psrwe_est(fb, v_covs = covs, v_grp = "grp", cur_grp_level = 1, v_arm = "arm", ctl_arm_level = "control", nstrata = S),
                                total_borrow = A, method = alloc)$Borrow$Distance, error = function(e) NULL)
    if (is.null(ov)) { failed <- failed + 1; next }
    ba <- rbind(ba, ref_est(pscl_reference(fb, covs, S, A, alloc, ovl = ov, outcome_type = ot)))
    bb <- rbind(bb, ref_est(pscl_reference(fb, covs, S, A, alloc, outcome_type = ot)))
  }
  se_a <- sqrt(colMeans(sweep(ba, 2, th)^2)); se_b <- sqrt(colMeans(sweep(bb, 2, th)^2))
  nan_trt <- sum(!is.finite(ba[, "treatment"]))
  ok_c <- abs(p$se["control"] - se_a["control"]) <= 1e-10
  ok_na <- identical(is.na(p$se[c("treatment", "effect")]), is.na(se_a[c("treatment", "effect")]))
  out$cbs <- list(B = B_CBS, seed = seed, failed_refits = failed, psrwe_se = as.list(p$se), reference_se_psrwe_overlaps = as.list(se_a),
                  reference_se_own_overlaps = as.list(se_b), resamples_with_a_stratum_without_treated = nan_trt,
                  control_abs_diff = unname(abs(p$se["control"] - se_a["control"])), tolerance = 1e-10,
                  control_rel_diff_own_overlaps = unname(abs(p$se["control"] - se_b["control"]) / p$se["control"]),
                  pass = unname(ok_c && ok_na))
  ## for comparison: the exposed jk
  pj <- psrwe_chain(fr, covs, "jk", cont = case$cont); out$jk_for_comparison <- as.list(pj$se)
  results[[case$name]] <- out
  for (k in c("sjk", "cjk", "sbs", "cbs")) cat(sprintf("%-10s %-3s psrwe %s | reference %s | pass %s\n", case$name, k,
      paste(sprintf("%.5f", unlist(out[[k]]$psrwe_se)), collapse = " "),
      paste(sprintf("%.5f", unlist(out[[k]][[grep("reference_se", names(out[[k]]))[1]]])), collapse = " "), out[[k]]$pass))
  cat(sprintf("%-10s jk  psrwe %s\n", case$name, paste(sprintf("%.5f", unlist(out$jk_for_comparison)), collapse = " ")))
}
ok <- all(vapply(results, function(r) all(vapply(r[c("sjk", "cjk", "sbs", "cbs")], `[[`, TRUE, "pass")), TRUE))
finish(c(list(versions = versions()), results), ok)
