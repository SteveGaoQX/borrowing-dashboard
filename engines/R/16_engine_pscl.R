# PS-integrated composite likelihood (PSCL; Chen et al. 2020) for control-arm augmentation via psrwe:
# psrwe_est -> psrwe_borrow -> psrwe_compl -> psrwe_ci. Frequentist: point estimate, SE and Wald confidence interval.
# The oracle is pscl_reference() (17_reference_pscl.R); the diagnostics below are computed here, not by psrwe.
# Binary and continuous outcomes share the code: psrwe_compl(outcome_type = ...) changes only the within-stratum SE
# without borrowing (binomial Wald vs sample sd / sqrt(n)); the estimates are reported as p_* or mean_*.

PSCL_THRESHOLDS <- list(abs_smd = 0.1, stratum_overlap = 0.5, trimmed_fraction = 0.2, min_external_per_stratum = 10)

engine_pscl_psrwe <- function(dataset, params, estimand, execution, rules = list()) {
  need_package("psrwe")
  df <- read_participant_level(dataset)
  iss <- pl_issues(dataset, df)
  if (length(iss)) stop(paste(iss, collapse = "; "))
  af <- pl_analysis_frame(dataset, df)
  A <- params$total_borrow
  if (is.null(A)) stop("PSCL requires params$total_borrow (number of external controls' worth of information)")
  A <- as.numeric(A)
  if (A < 0) stop("total_borrow must be >= 0")
  S <- as.integer(params$n_strata %||% 5)
  alloc <- params$allocation %||% "distance"
  if (!identical(alloc, "distance"))
    stop("PSCL allocation must be 'distance' (overlap r_s / sum(r)); other psrwe allocations are not offered")
  se_m <- params$stderr_method %||% "jk"
  level <- execution$credible_level %||% 0.95
  cont <- is_continuous(dataset)
  wald0 <- if (cont) "sample sd / sqrt(n)" else "binomial Wald"
  q <- if (cont) c("mean_control", "mean_treatment", "mean_difference") else c("p_control", "p_treatment", "risk_difference")
  set.seed(execution$seed)
  ps_obj <- psrwe::psrwe_est(af$frame, v_covs = af$covariates, v_grp = "grp", cur_grp_level = 1, v_arm = "arm",
                             ctl_arm_level = "control", ps_method = "logistic", nstrata = S, trim_ab = "both", stra_ctl_only = FALSE)
  pscl_check_strata(ps_obj, S, continuous = cont)
  bor <- psrwe::psrwe_borrow(ps_obj, total_borrow = A, method = alloc)
  fit <- psrwe::psrwe_compl(bor, v_outcome = "y", outcome_type = if (cont) "continuous" else "binary", stderr_method = se_m)
  fit <- psrwe::psrwe_ci(fit, method_ci = "wald", conf_int = level)
  tb <- fit$Borrow
  borrowed <- tb$N_Borrow > 0
  se_desc <- if (!any(borrowed)) sprintf("%s within stratum (no external information borrowed)", wald0) else
    sprintf("%s within stratum where external controls are borrowed (PS model, strata and borrowing amounts held fixed), %s elsewhere; strata combined as independent", se_m, wald0)
  fsum <- function(part, se_method, note) {
    o <- fit[[part]]$Overall_Estimate; ci <- fit$CI[[part]]$Overall_Estimate
    list(estimate = o$Mean, se = o$StdErr, se_method = se_method,
         interval = list(type = "wald_confidence", level = level, lower = ci$Lower, upper = ci$Upper),
         basis = "composite_likelihood", note = note)
  }
  est <- setNames(list(
    fsum("Control", se_desc, "stratum composite-likelihood estimates weighted by current-control counts per stratum"),
    fsum("Treatment", paste(wald0, "within stratum"), sprintf("current treatment arm only; stratum %s weighted by current-treatment counts", if (cont) "means" else "rates")),
    fsum("Effect", paste("stratum treatment-minus-control; SE", se_desc), "stratum differences weighted by current-trial counts per stratum")), q)
  diag <- pscl_diagnostics(ps_obj, fit, af$labels, A, alloc, level, cont)
  warns <- diag$flags
  gap <- est[[q[3]]]$estimate - (est[[q[2]]]$estimate - est[[q[1]]]$estimate)
  if (abs(gap) > 1e-12 * max(1, abs(est[[q[3]]]$estimate)))
    warns <- c(warns, sprintf("PSCL weights strata differently for %s (current controls), %s (current treated) and %s (all current); the reported %s differs from %s - %s by %.4g",
                              q[1], q[2], q[3], q[3], q[2], q[1], gap))
  if (length(rules))
    warns <- c(warns, "decision rules are posterior probabilities; PSCL is frequentist, so none were computed")
  realised <- sum(tb$N_Borrow)
  list(estimates = est,
       decision_probabilities = list(),
       borrowing = list(
         weight = list(value = realised, definition = "ps_borrow_total",
                       note = sprintf("requested total_borrow = %g, realised %.4g external controls' worth of information; allocation '%s'; per-stratum lambda_s = N_borrow,s / n_ext,s in ps_diagnostics; not a power-prior a0", A, realised, alloc)),
         prior_description = sprintf("PSCL: %d PS strata from quantiles of the PS of all current participants; external likelihood in stratum s raised to lambda_s; total borrowing %g split by '%s'", S, A, alloc),
         ps_diagnostics = diag$table),
       warnings = warns,
       engine = engine_meta("psrwe", "psrwe", "psrwe_est -> psrwe_borrow -> psrwe_compl -> psrwe_ci(wald)"))
}

# Strata are cut on all current participants, so a stratum can hold very few current controls. psrwe computes a
# stratum's overlap from its current controls (a kernel density, which needs at least 2) whenever the stratum has at
# least min_n0 external controls; a continuous outcome needs 2 for the sample SD; a stratum without current controls
# has no control estimate. Stop with a clear message instead of inside psrwe or with an undefined SE.
# Shared with exec/simulate_pscl.R so that simulated replicates fail exactly when the engine would.
pscl_check_strata <- function(ps_obj, S, continuous = FALSE, min_n0 = PSCL_THRESHOLDS$min_external_per_stratum) {
  d <- ps_obj$data; st <- as.integer(d[["_strata_"]])
  n_cc <- tabulate(st[d[["_grp_"]] == 1 & d[["_arm_"]] == 0], S)
  n_ex <- tabulate(st[d[["_grp_"]] == 0], S)
  bad <- which(n_cc == 0 | (n_cc == 1 & (continuous | n_ex >= min_n0)))
  if (length(bad))
    stop(sprintf("PSCL: stratum %s has too few current controls (%s; at least %s). Use fewer strata (n_strata = %d now)",
                 paste(bad, collapse = ", "), paste(n_cc[bad], collapse = ", "),
                 if (continuous) "2 for a continuous outcome" else sprintf("1, and 2 when the stratum has %d or more external controls", min_n0), S))
  invisible(TRUE)
}

# Diagnostics required before a PSCL result is read: per-stratum table, trimming, PS overlap,
# standardized mean differences (before trimming, after trimming, within strata) and a PS histogram.
pscl_diagnostics <- function(ps_obj, fit, labels, total_borrow, allocation, level, continuous = FALSE) {
  d <- ps_obj$data
  ps <- d[["_ps_"]]; grp <- d[["_grp_"]]; arm <- d[["_arm_"]]; st <- as.integer(d[["_strata_"]])
  S <- ps_obj$nstrata
  cc <- grp == 1 & arm == 0; ct <- grp == 1 & arm == 1; ex <- grp == 0; kept <- ex & !is.na(st)
  cuts <- stats::quantile(ps[grp == 1], seq(0, 1, length.out = S + 1), names = FALSE)
  tb <- fit$Borrow
  se <- function(part) fit[[part]]$Stratum_Estimate
  strata <- lapply(seq_len(S), function(k) list(
    stratum = k, ps_lower = cuts[k], ps_upper = cuts[k + 1],
    n_external = tb$N_RWD[k], n_current_control = tb$N_Cur_CTL[k], n_current_treatment = tb$N_Cur_TRT[k],
    overlap = tb$Distance[k], external_ignored = tb$N_RWD[k] < PSCL_THRESHOLDS$min_external_per_stratum,
    proportion = tb$Proportion[k], n_borrow = tb$N_Borrow[k], lambda = tb$Alpha[k],
    external = list(estimate = if (any(kept & st == k)) mean(d[["y"]][kept & st == k]) else NA_real_,
                    note = "mean outcome of the retained external controls in this stratum"),
    control = list(estimate = se("Control")$Mean[k], se = se("Control")$StdErr[k]),
    treatment = list(estimate = se("Treatment")$Mean[k], se = se("Treatment")$StdErr[k]),
    effect = list(estimate = se("Effect")$Mean[k], se = se("Effect")$StdErr[k])))
  smd <- lapply(names(labels), function(v) {
    x <- d[[v]]
    s <- sqrt((stats::var(x[cc]) + stats::var(x[ex])) / 2)
    if (!is.finite(s) || s == 0) s <- NA_real_
    ws <- tabulate(st[cc], S); has <- tabulate(st[kept], S) > 0
    within <- vapply(seq_len(S), function(k) if (has[k]) mean(x[kept & st == k]) - mean(x[cc & st == k]) else NA_real_, numeric(1))
    list(covariate = unname(labels[v]),
         before = (mean(x[ex]) - mean(x[cc])) / s,
         after_trimming = (mean(x[kept]) - mean(x[cc])) / s,
         within_strata = sum((ws * within)[has]) / sum(ws[has]) / s)
  })
  br <- seq(min(ps), max(ps), length.out = 26)
  h <- function(m) as.integer(graphics::hist(ps[m], breaks = br, plot = FALSE, include.lowest = TRUE)$counts)
  n_trim <- sum(ex & is.na(st)); n_ext <- sum(ex)
  thr <- PSCL_THRESHOLDS
  flags <- character()
  if (n_trim > 0) flags <- c(flags, sprintf("%d of %d external controls trimmed (PS outside the range of the current trial [%.4g, %.4g])", n_trim, n_ext, cuts[1], cuts[S + 1]))
  if (n_trim / n_ext > thr$trimmed_fraction) flags <- c(flags, sprintf("poor overlap: %.0f%% of external controls trimmed (heuristic threshold %.0f%%)", 100 * n_trim / n_ext, 100 * thr$trimmed_fraction))
  ign <- which(tb$N_RWD < thr$min_external_per_stratum)
  if (length(ign)) flags <- c(flags, sprintf("stratum %s: fewer than %d external controls; psrwe sets its overlap to 0 and borrows nothing there", paste(ign, collapse = ", "), thr$min_external_per_stratum))
  low <- which(tb$Distance < thr$stratum_overlap & tb$N_RWD >= thr$min_external_per_stratum)
  if (length(low)) flags <- c(flags, sprintf("low PS overlap in stratum %s (overlapping coefficient %s; heuristic threshold %.2f)", paste(low, collapse = ", "), paste(sprintf("%.2f", tb$Distance[low]), collapse = ", "), thr$stratum_overlap))
  realised <- sum(tb$N_Borrow)
  if (realised < total_borrow - 1e-9) flags <- c(flags, sprintf("realised borrowing %.4g is below the requested %g: a stratum's share exceeded its external controls and psrwe caps it without redistribution", realised, total_borrow))
  bad <- Filter(function(r) is.finite(r$within_strata) && abs(r$within_strata) > thr$abs_smd, smd)
  if (length(bad)) flags <- c(flags, sprintf("residual imbalance within strata: %s (|SMD| > %.1f)", paste(vapply(bad, function(r) sprintf("%s %.2f", r$covariate, r$within_strata), ""), collapse = ", "), thr$abs_smd))
  zero <- which(tb$N_Borrow == 0 & (se("Control")$StdErr == 0))
  if (length(zero)) flags <- c(flags, sprintf("stratum %s: %s without borrowing, so its SE is 0", paste(zero, collapse = ", "),
                                              if (continuous) "all current-control outcomes equal" else "control rate 0 or 1, binomial Wald"))
  zt <- which(se("Treatment")$StdErr == 0)
  if (length(zt)) flags <- c(flags, sprintf("stratum %s: %s, so its treatment SE is 0 and the effect SE there reflects the control side only",
                                            paste(zt, collapse = ", "),
                                            if (continuous) "all current-treatment outcomes equal" else "treatment rate 0 or 1, binomial Wald"))
  list(flags = flags, table = list(
    ps_model = sprintf("logistic regression of current-trial membership on %s (psrwe ps_method = logistic)", paste(unname(labels), collapse = ", ")),
    stratification = sprintf("%d strata at quantiles of the PS of all current participants (psrwe stra_ctl_only = FALSE, as in Chen et al. 2020); trim_ab = both", S),
    allocation = list(method = allocation, total_borrow_requested = total_borrow, total_borrow_realised = realised,
                      rule = "proportion_s = overlap_s / sum(overlap)"),
    overlap_metric = "overlapping coefficient of current-control and external-control PS densities within stratum (psrwe calls it 'Distance'; higher = more similar)",
    overlap_overall = summary(ps_obj)$Overall$Distance,
    trimming = list(n_external = n_ext, n_trimmed = n_trim, n_retained = n_ext - n_trim,
                    n_trimmed_below = sum(ex & ps <= cuts[1]), n_trimmed_above = sum(ex & ps > cuts[S + 1])),
    strata = strata,
    smd = list(definition = "(external mean - current-control mean) / sqrt((var_current_control + var_external) / 2), denominator from untrimmed data; within_strata averages stratum differences with current-control stratum shares",
               rows = smd),
    ps_histogram = list(breaks = br, current_control = h(cc), current_treatment = h(ct), external_retained = h(kept), external_trimmed = h(ex & is.na(st))),
    thresholds = thr))
}
