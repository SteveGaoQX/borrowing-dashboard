# PSKM: propensity-score-stratified Kaplan-Meier borrowing of external controls (Chen et al. 2024, Pharm Stat
# 23:645-661; single-arm version Chen et al. 2022, J Biopharm Stat 32:400-413). docs/design/PSKM.md lists every choice
# below with its source.
#
# Strata and borrowing amounts come from the authors' package psrwe (psrwe_est with the strata cut on all current
# participants, stra_ctl_only = FALSE as in the paper; psrwe_borrow with the 'distance' allocation). Within stratum k the
# control curve is the Kaplan-Meier estimate of the current controls (weight 1) and the retained external controls
# (weight N_borrow,k / n_ext,k each); the treated curve uses the current treated only. At the analyst's time point tau:
#   survival difference S_T(tau) - S_C(tau), RMST difference int_0^tau {S_T - S_C}, and the stratified log-rank
#   O - E of the treated arm up to tau; strata combined with weights n_k / n (current participants, the paper's eq. 4).
# SE: the paper's simple jackknife (Appendix A; psrwe stderr_method "sjk"): delete one patient at a time, strata and
# N_borrow,k held fixed. Computed with the vectorised form of codebase/methods/B3_pskm/runs/3/fastjk.R, which equals
# psrwe's "sjk" (tests/testthat/test-pskm.R checks it against psrwe on every run of the suite).

PSKM_THRESHOLDS <- list(min_external_per_stratum = 10)
PSKM_SIDES <- c(one_sided = "one-sided", two_sided = "two-sided")

# Participant records of a survival dataset as an analysis frame: grp (1 = current trial), arm, time, event, cov_1..cov_k.
# Refuses what PSKM cannot use; agreement of the records with the aggregate view is checked by the Python gate
# (survival.records_issues) and again here for the counts that decide the strata.
# a number written to full precision (shortest form that reads back the same), so two different time points never print alike
pskm_num <- function(x) {
  for (d in 1:17) { s <- formatC(x, digits = d, format = "g"); if (as.numeric(s) == x) return(trimws(s)) }
  format(x, digits = 17)
}

pskm_frame <- function(dataset) survival_records_frame(dataset)

# The same frame for any method that fits a model to the survival records with covariates (also the power priors' hdbayes
# route, 35_engine_power_prior_survival.R): `who` names the method in the messages, `use` says what the covariates are for.
survival_records_frame <- function(dataset, who = "PSKM", use = "the propensity score", need_n = TRUE) {
  pl <- dataset$participant_level
  if (is.null(pl)) stop(sprintf("%s needs participant-level records (dataset.participant_level)", who), call. = FALSE)
  cols <- pl$columns
  labels <- unlist(cols$covariates)
  if (!length(labels)) stop(sprintf("%s needs at least one covariate in the participant-level records (participant_level.columns.covariates): %s is fitted on them", who, use), call. = FALSE)
  hist <- dataset$historical %||% list()
  if (!length(hist)) stop(sprintf("%s needs external (historical) controls", who), call. = FALSE)
  agg <- vapply(hist, function(h) !identical(h$format, "participant_level"), logical(1))
  if (any(agg)) stop(sprintf("%s needs every external study as participant-level records with covariates; study %s has interval summaries only",
                             who, paste(vapply(hist[agg], function(h) as.character(h$study_id), ""), collapse = ", ")), call. = FALSE)
  mapped <- unlist(cols[intersect(c("id", "source", "arm", "study", "time", "event"), names(cols))])
  clash <- intersect(labels, mapped)
  if (length(clash)) stop(sprintf("%s: covariate %s is also a record column (time, event, arm, source, study or id); %s must not be fitted on the outcome or the design columns",
                                  who, paste(clash, collapse = ", "), use), call. = FALSE)
  df <- read_participant_level(dataset)
  need <- c(cols$source, cols$arm, cols$time, cols$event, labels)
  miss <- setdiff(need, names(df))
  if (length(miss)) stop(sprintf("participant_level: missing column(s): %s", paste(miss, collapse = ", ")), call. = FALSE)
  src <- df[[cols$source]]; arm <- df[[cols$arm]]
  tm <- suppressWarnings(as.numeric(df[[cols$time]])); ev <- suppressWarnings(as.numeric(df[[cols$event]]))
  err <- character()
  if (!all(src %in% c("current", "historical"))) err <- c(err, "source must be 'current' or 'historical'")
  if (!all(arm %in% c("treatment", "control"))) err <- c(err, "arm must be 'treatment' or 'control'")
  if (any(src == "historical" & arm != "control")) err <- c(err, "historical rows must be control arm")
  if (anyNA(tm) || any(tm < 0)) err <- c(err, "time must be numeric, >= 0, with no missing values")
  if (anyNA(ev) || !all(ev %in% c(0, 1))) err <- c(err, "event must be 0 (censored) or 1 (event)")
  for (v in labels) {
    x <- df[[v]]
    if (!is.numeric(x)) err <- c(err, sprintf("covariate '%s' must be numeric (code categories as 0/1 indicators)", v))
    else if (anyNA(x)) err <- c(err, sprintf("covariate '%s' has %d missing value(s)", v, sum(is.na(x))))
  }
  if (length(err)) stop(paste0("participant_level: ", err, collapse = "; "), call. = FALSE)
  chk <- function(mask, n, label) if (sum(mask) != n) stop(sprintf("participant_level: %s has %d records but the aggregate view says n = %d", label, sum(mask), n), call. = FALSE)
  chk(src == "current" & arm == "treatment", as.numeric(dataset$current$treatment$n), "current treatment")
  chk(src == "current" & arm == "control", as.numeric(dataset$current$control$n), "current control")
  # an external study's n is optional on a survival endpoint: PSKM needs it (need_n); the power priors check the records
  # against the events and exposure per interval instead, so without n the record count of the external studies is
  # not checked
  no_n <- vapply(hist, function(h) is.null(h$n) || !is.finite(as.numeric(h$n)), TRUE)
  if (any(no_n) && need_n) stop(sprintf("participant_level: external study %s has no n (number of patients); %s needs it",
                                        paste(vapply(hist[no_n], function(h) as.character(h$study_id), ""), collapse = ", "), who), call. = FALSE)
  if (!any(no_n)) chk(src == "historical", sum(vapply(hist, function(h) as.numeric(h$n), 0)), "historical (all studies)")
  out <- data.frame(grp = as.integer(src == "current"), arm = arm, time = tm, event = as.integer(ev))
  covs <- sprintf("cov_%d", seq_along(labels))
  for (i in seq_along(labels)) out[[covs[i]]] <- as.numeric(df[[labels[i]]])
  list(frame = out, covariates = covs, labels = setNames(labels, covs))
}

# Stratum statistics at tau from the control pool (weights wc) and the treated arm: survival at tau, RMST up to tau for
# each arm, and the log-rank O - E of the treated arm. Kaplan-Meier with weighted counts at the distinct event times
# u <= tau of either arm; RMST integrates the step functions to tau (fastjk.R stat3, extended to the arm values).
pskm_stratum <- function(tc, ec, wc, tt, et, tau) {
  ev <- c(tc[ec == 1 & tc <= tau], tt[et == 1 & tt <= tau])
  if (!length(ev)) return(c(st = 1, sc = 1, rt = tau, rc = tau, lrk = 0))
  ut <- sort(unique(ev)); dk <- diff(c(0, ut, tau))
  risk <- function(t, w) { o <- order(t); cw <- rev(cumsum(rev(w[o]))); c(cw, 0)[findInterval(ut, t[o], left.open = TRUE) + 1] }
  at <- function(t, k, w) { k <- k & t <= tau & t %in% ut; out <- numeric(length(ut)); if (!any(k)) return(out)
    g <- match(t[k], ut); s <- rowsum(w[k], g); out[as.integer(rownames(s))] <- s; out }      # by index: no time printed as a row name
  dead <- function(t, e, w) at(t, e == 1, w)
  # the weight still alive after each event time: later times plus those censored at it, summed on their own so that a
  # risk set used up by tied deaths gives a factor of exactly 0 (1 - d / Y can miss 0 by rounding)
  alive <- function(t, e, w) { o <- order(t); cw <- rev(cumsum(rev(w[o]))); c(cw, 0)[findInterval(ut, t[o]) + 1] + at(t, e == 0, w) }
  Yc <- risk(tc, wc); Yt <- risk(tt, rep(1, length(tt))); dc <- dead(tc, ec, wc); dt <- dead(tt, et, rep(1, length(tt)))
  # no death at a time: factor exactly 1; deaths: the weight still alive over the weight at risk
  fac <- function(Yr, dr, al) ifelse(Yr > 0 & dr > 0, al / Yr, 1)
  Sc <- cumprod(fac(Yc, dc, alive(tc, ec, wc))); St <- cumprod(fac(Yt, dt, alive(tt, et, rep(1, length(tt)))))
  Y <- Yc + Yt; d <- dc + dt
  c(st = St[length(St)], sc = Sc[length(Sc)], rt = sum(c(1, St) * dk), rc = sum(c(1, Sc) * dk),
    lrk = sum(dt - ifelse(Y > 0, Yt * d / Y, 0)))
}

# Estimates and jackknife SEs of the seven quantities from psrwe's stratified data (pd = psrwe_borrow()$data) and the
# borrowed numbers per stratum (nb). Weights n_k / n over current participants; the jackknife deletes each retained
# patient in turn, keeping the strata and N_borrow,k (an external control's weight becomes N_borrow,k / (n_ext,k - 1)).
pskm_estimates <- function(pd, nb, tau) {
  pd <- pd[!is.na(pd[["_strata_"]]), ]
  s <- as.integer(pd[["_strata_"]]); K <- nlevels(pd[["_strata_"]])
  wa <- tabulate(s[pd[["_grp_"]] == 1], K); wa <- wa / sum(wa)
  q <- c("st", "sc", "rt", "rc", "lrk")
  full <- matrix(0, K, 5, dimnames = list(NULL, q)); dev <- vector("list", K); se_k <- matrix(0, K, 5, dimnames = list(NULL, q))
  for (k in seq_len(K)) {
    z <- pd[s == k, ]; cur <- z[["_grp_"]] == 1; trt <- z[["_arm_"]] == 1; ctl <- !trt; tm <- z$time; ev <- z$event
    f <- function(drop) {
      keep <- setdiff(seq_len(nrow(z)), drop); cc <- keep[ctl[keep]]
      if (nb[k] <= 0) cc <- cc[cur[cc]]
      n0 <- sum(!cur[cc]); w <- ifelse(cur[cc], 1, if (n0 > 0) nb[k] / n0 else 0); tk <- keep[trt[keep]]
      pskm_stratum(tm[cc], ev[cc], w, tm[tk], ev[tk], tau)
    }
    full[k, ] <- f(integer(0))
    jk <- t(vapply(seq_len(nrow(z)), function(i) f(i), numeric(5))) - matrix(full[k, ], nrow(z), 5, byrow = TRUE)
    se_k[k, ] <- sqrt((nrow(z) - 1) / nrow(z) * colSums(jk^2))
    dev[[k]] <- wa[k] * jk
  }
  dv <- do.call(rbind, dev); n <- nrow(dv)
  # the differences as their own columns, so their jackknife SE keeps the covariance of the two arms
  dv <- cbind(dv, km = dv[, "st"] - dv[, "sc"], rmst = dv[, "rt"] - dv[, "rc"])
  est <- colSums(full * wa); est <- c(est, km = est[["st"]] - est[["sc"]], rmst = est[["rt"]] - est[["rc"]])
  list(estimate = est, se = sqrt((n - 1) / n * colSums(dv^2))[names(est)], n = n, weights = wa, stratum = full, stratum_se = se_k)
}

# A stratum needs at least two current treated and two current controls: one for each curve, and one more so that the
# jackknife never deletes a curve's last patient.
pskm_check_strata <- function(d, K) {
  st <- as.integer(d[["_strata_"]])
  n_cc <- tabulate(st[d[["_grp_"]] == 1 & d[["_arm_"]] == 0], K)
  n_ct <- tabulate(st[d[["_grp_"]] == 1 & d[["_arm_"]] == 1], K)
  bad <- which(n_cc < 2 | n_ct < 2)
  if (length(bad))
    stop(sprintf("PSKM: stratum %s has fewer than 2 current %s (the curve and its jackknife need at least 2). Use fewer strata (n_strata = %d now)",
                 paste(bad, collapse = ", "), paste(ifelse(n_cc[bad] < 2, "controls", "treated"), collapse = ", "), K), call. = FALSE)
  invisible(TRUE)
}

engine_pskm_psrwe <- function(dataset, params, estimand, execution, rules = list()) {
  need_package("psrwe")
  A <- params$total_borrow
  if (is.null(A)) stop("PSKM requires params$total_borrow (A: number of external controls' worth of information)", call. = FALSE)
  A <- as.numeric(A); if (!is.finite(A) || A < 0) stop("total_borrow must be a number >= 0", call. = FALSE)
  tau <- params$tau
  if (is.null(tau)) stop("PSKM requires params$tau, the time point of the survival and RMST comparison; it has no default: the analyst sets it from the estimand", call. = FALSE)
  tau <- as.numeric(tau)
  K <- as.integer(params$n_strata %||% 5)
  sides <- params$test_sides %||% "one_sided"
  if (!sides %in% names(PSKM_SIDES)) stop("test_sides must be 'one_sided' or 'two_sided'", call. = FALSE)
  level <- execution$credible_level %||% 0.95
  af <- pskm_frame(dataset)
  fr <- af$frame
  mf <- min(max(fr$time[fr$grp == 1 & fr$arm == "treatment"]), max(fr$time[fr$grp == 1 & fr$arm == "control"]))
  if (!is.finite(tau) || tau <= 0) stop("tau must be a number > 0", call. = FALSE)
  if (tau > mf) stop(sprintf("tau = %g is beyond the follow-up of the current trial (the shorter of the two arms' longest follow-up is %.4g): the Kaplan-Meier curves are not estimated there", tau, mf), call. = FALSE)
  set.seed(execution$seed)
  ps_obj <- psrwe::psrwe_est(fr, v_covs = af$covariates, v_grp = "grp", cur_grp_level = 1, v_arm = "arm",
                             ctl_arm_level = "control", ps_method = "logistic", nstrata = K, trim_ab = "both", stra_ctl_only = FALSE)
  pskm_check_strata(ps_obj$data, K)
  # psrwe measures the overlap only in strata with at least 10 retained external controls; with none, A has nowhere to go
  # (psrwe divides by a zero sum of overlaps)
  # with 0 or 1 external control left after trimming, psrwe cannot measure any overlap (its summary fits a density to
  # the retained external controls and fails): nothing can be borrowed, so A = 0 runs without borrowing and A > 0 stops
  pdat <- ps_obj$data; pst <- as.integer(pdat[["_strata_"]])
  n_kept <- sum(pdat[["_grp_"]] == 0 & !is.na(pst))
  few <- n_kept < 2
  if (few && A > 0)
    stop(sprintf("PSKM: after trimming to the current trial's propensity-score range, %d external control%s left, so nothing can be borrowed. Use total_borrow = 0",
                 n_kept, if (n_kept == 1) " is" else "s are"), call. = FALSE)
  if (!few) {
    sm <- summary(ps_obj)$Summary[seq_len(K), ]
    if (A > 0 && all(sm$Distance == 0)) {
      if (all(sm$N_RWD < 10))
        stop("PSKM: no stratum has at least 10 retained external controls, the minimum psrwe needs to measure the overlap, so the external controls cannot be borrowed. Use fewer strata, or total_borrow = 0", call. = FALSE)
      stop("PSKM: the measured overlap of current and external controls is 0 in every stratum, so the external controls cannot be borrowed (their propensity scores do not overlap the current trial's). Use total_borrow = 0", call. = FALSE)
    }
    bor <- if (A > 0) psrwe::psrwe_borrow(ps_obj, total_borrow = A, method = "distance") else
      suppressWarnings(psrwe::psrwe_borrow(ps_obj, total_borrow = 0, method = "distance"))
  } else {
    cnt <- function(m) tabulate(pst[m & !is.na(pst)], K)
    bor <- list(data = pdat, Borrow = data.frame(Stratum = seq_len(K), N_RWD = cnt(pdat[["_grp_"]] == 0),
                                                 N_Cur_CTL = cnt(pdat[["_grp_"]] == 1 & pdat[["_arm_"]] == 0),
                                                 N_Cur_TRT = cnt(pdat[["_grp_"]] == 1 & pdat[["_arm_"]] == 1),
                                                 Distance = 0, Proportion = 0, N_Borrow = 0, Alpha = 0))
  }
  tb <- bor$Borrow
  if (A == 0) {                                                      # nothing borrowed, whatever the overlaps
    tb$N_Borrow <- 0; tb$Alpha <- 0
    if (any(!is.finite(tb$Proportion))) tb$Proportion <- 0           # psrwe's 0 / 0 when no overlap was measured
  }
  if (any(!is.finite(tb$N_Borrow))) stop("PSKM: psrwe returned undefined borrowed amounts (no measurable overlap)", call. = FALSE)
  e <- pskm_estimates(bor$data, tb$N_Borrow, tau)
  z_ci <- stats::qnorm(1 - (1 - level) / 2)
  se_desc <- "simple jackknife over all retained patients, strata and borrowed amounts held fixed (Chen et al. 2024, Appendix A; psrwe stderr_method 'sjk')"
  fs <- function(key, note) list(estimate = unname(e$estimate[[key]]), se = unname(e$se[[key]]), se_method = se_desc,
                                 interval = list(type = "jackknife_confidence", level = level,
                                                 lower = unname(e$estimate[[key]] - z_ci * e$se[[key]]),
                                                 upper = unname(e$estimate[[key]] + z_ci * e$se[[key]])),
                                 basis = "ps_stratified_km", note = note)
  wnote <- "strata combined with weights n_k / n (current participants per stratum, Chen et al. 2024 eq. 4)"
  est <- list(
    rmst_control = fs("rc", paste("PS-stratified weighted Kaplan-Meier of current and borrowed external controls, integrated to tau;", wnote)),
    rmst_treatment = fs("rt", paste("Kaplan-Meier of the current treated, integrated to tau;", wnote)),
    rmst_difference = fs("rmst", paste("treatment minus control;", wnote)),
    survival_control = fs("sc", paste("survival at tau of the PS-stratified weighted Kaplan-Meier of the controls;", wnote)),
    survival_treatment = fs("st", paste("survival at tau of the current treated;", wnote)),
    survival_difference = fs("km", paste("treatment minus control at tau;", wnote)))
  higher <- !identical(dataset$endpoint$direction, "lower_is_better")
  # the paper's three tests at tau, all from the same strata and weights; 'favourable' = treatment better
  test <- function(name, key, fav_sign, what) {
    se <- unname(e$se[[key]])
    out <- list(statistic = name, definition = what, estimate = unname(e$estimate[[key]]), se = se,
                favourable_direction = if (fav_sign > 0) "positive" else "negative", sides = PSKM_SIDES[[sides]],
                alpha = if (sides == "one_sided") 0.025 else 0.05)
    if (!is.finite(se) || se <= 0)                                     # e.g. tau before the first event: nothing to test
      return(c(out, list(rejects = FALSE, note = "not tested: the jackknife SE is 0 (no events up to tau that move the statistic)")))
    z <- unname(e$estimate[[key]] / se); zf <- fav_sign * z
    p <- if (sides == "one_sided") stats::pnorm(zf, lower.tail = FALSE) else 2 * stats::pnorm(-abs(z))
    c(out, list(z = z, p_value = unname(p),
                rejects = unname(if (sides == "one_sided") zf > stats::qnorm(0.975) else abs(z) > stats::qnorm(0.975)),
                favourable = unname(zf > 0)))
  }
  s_rmst <- if (higher) 1 else -1
  tests <- list(
    test("rmst_difference", "rmst", s_rmst, "RMST difference up to tau (treatment minus control), Wald z with the jackknife SE (2.3.3)"),
    test("survival_difference", "km", s_rmst, "difference of survival at tau (treatment minus control), Wald z with the jackknife SE (2.3.1)"),
    test("logrank", "lrk", -s_rmst, "stratified log-rank: observed minus expected events of the treated arm up to tau, G / SE(G) (2.3.2); negative = fewer treated events than expected"))
  # the plan's decision rules on the quantities PSKM estimates: Wald tests from the estimate and its jackknife SE
  fdec <- list(); skipped <- character(); flat <- character()
  for (r in rules) {
    qn <- as.character(r$quantity)
    if (!qn %in% names(est)) { skipped <- c(skipped, qn); next }
    x <- est[[qn]]; thr <- as.numeric(r$threshold %||% 0)
    if (!is.finite(x$se) || x$se <= 0) { flat <- c(flat, qn); next }
    z <- (x$estimate - thr) / x$se
    zf <- if (identical(r$direction, "greater")) z else -z
    p <- if (sides == "one_sided") stats::pnorm(zf, lower.tail = FALSE) else 2 * stats::pnorm(-abs(z))
    fdec[[length(fdec) + 1]] <- list(name = r$name, quantity = qn, direction = r$direction, threshold = thr, p_value = p, statistic = z,
                                     test = sprintf("%s Wald z-test with the jackknife SE", PSKM_SIDES[[sides]]),
                                     sides = PSKM_SIDES[[sides]])
  }
  warns <- character()
  if (length(flat))
    warns <- c(warns, sprintf("decision rule quantity %s: its jackknife SE is 0 (no events up to tau that move it), so no test computed", paste(unique(flat), collapse = ", ")))
  if (length(skipped))
    warns <- c(warns, sprintf("decision rule quantity %s: PSKM does not estimate it (no hazard model, so no hazard ratio); no test computed", paste(unique(skipped), collapse = ", ")))
  # per-stratum follow-up: a stratum's curve is flat after its last follow-up time
  st <- as.integer(bor$data[["_strata_"]]); keep <- !is.na(st)
  # (the control curve uses every control with weight > 0: the current controls and, where something is borrowed, the
  # stratum's external controls)
  fu <- t(vapply(seq_len(K), function(k) {
    m <- keep & st == k; g <- bor$data[["_grp_"]]; a <- bor$data[["_arm_"]]; tm <- bor$data$time
    mx <- function(x) if (length(x)) max(x) else -Inf
    c(trt = mx(tm[m & g == 1 & a == 1]), cc = mx(tm[m & g == 1 & a == 0]), ext = if (tb$N_Borrow[k] > 0) mx(tm[m & g == 0]) else -Inf)
  }, numeric(3)))
  short <- pmin(fu[, "trt"], pmax(fu[, "cc"], fu[, "ext"]))
  if (any(short < tau)) warns <- c(warns, sprintf("stratum %s: an arm is followed only to %s, before tau = %s; its Kaplan-Meier curve is held flat to tau",
                                                  paste(which(short < tau), collapse = ", "), paste(vapply(short[short < tau], pskm_num, ""), collapse = ", "), pskm_num(tau)))
  ext_only <- which(fu[, "cc"] < pmin(tau, fu[, "ext"]))
  for (k in ext_only)
    warns <- c(warns, sprintf("stratum %d: the last current control is at %s; from there to %s the control curve rests on the borrowed external controls only",
                              k, pskm_num(fu[k, "cc"]), pskm_num(min(tau, fu[k, "ext"]))))
  # the other survival methods of the plan report RMST and survival at t* (the plan's, or its default)
  ts <- tryCatch(survival_t_star(dataset, estimand), error = function(e) NULL)
  if (!is.null(ts) && ts$value != tau)
    warns <- c(warns, sprintf("PSKM compares at tau = %s but the other survival methods of this plan report RMST and survival at t* = %s (%s): their rows are at a different time point",
                              pskm_num(tau), pskm_num(ts$value), ts$source))
  # the PS diagnostics shared with PSCL, with the RMST per stratum in the effect columns
  ses <- function(a, b = NULL) data.frame(Mean = if (is.null(b)) e$stratum[, a] else e$stratum[, a] - e$stratum[, b],
                                          StdErr = if (is.null(b)) e$stratum_se[, a] else NA_real_)
  fit_like <- list(Borrow = tb, Control = list(Stratum_Estimate = ses("rc")), Treatment = list(Stratum_Estimate = ses("rt")),
                   Effect = list(Stratum_Estimate = ses("rt", "rc")))
  if (few) {
    n_ext <- sum(pdat[["_grp_"]] == 0)
    # what can still be shown: the PS histogram and the covariate differences before and after trimming
    ps <- pdat[["_ps_"]]; g <- pdat[["_grp_"]]; a <- pdat[["_arm_"]]
    cc <- g == 1 & a == 0; ex <- g == 0; kept <- ex & !is.na(pst)
    smd <- lapply(names(af$labels), function(v) {
      x <- pdat[[v]]; s <- sqrt((stats::var(x[cc]) + stats::var(x[ex])) / 2)
      if (!is.finite(s) || s == 0) s <- NA_real_
      list(covariate = unname(af$labels[v]), before = (mean(x[ex]) - mean(x[cc])) / s,
           after_trimming = if (any(kept)) (mean(x[kept]) - mean(x[cc])) / s else NA_real_, within_strata = NA_real_)
    })
    br <- seq(min(ps), max(ps), length.out = 26)
    h <- function(m) as.integer(graphics::hist(ps[m], breaks = br, plot = FALSE, include.lowest = TRUE)$counts)
    cuts <- stats::quantile(ps[g == 1], seq(0, 1, length.out = K + 1), names = FALSE)
    strata <- lapply(seq_len(K), function(k) list(stratum = k, ps_lower = cuts[k], ps_upper = cuts[k + 1], n_external = tb$N_RWD[k], n_current_control = tb$N_Cur_CTL[k],
                                                  n_current_treatment = tb$N_Cur_TRT[k], overlap = NULL, proportion = 0, n_borrow = 0, lambda = 0))
    diag <- list(table = list(note = sprintf("%d of %d external controls inside the current trial's propensity-score range: no overlap can be measured and nothing is borrowed", n_kept, n_ext),
                              overlap_measured = FALSE,
                              trimming = list(n_external = n_ext, n_trimmed = n_ext - n_kept, n_retained = n_kept),
                              strata = strata, thresholds = PSCL_THRESHOLDS,
                              smd = list(definition = "(external mean - current-control mean) / sqrt((var_current_control + var_external) / 2); within_strata undefined: too few external controls remain after trimming (fewer than 2) to compare within strata",
                                         rows = smd),
                              ps_histogram = list(breaks = br, current_control = h(cc), current_treatment = h(g == 1 & a == 1),
                                                  external_retained = h(kept), external_trimmed = h(ex & is.na(pst)))), flags = character())
    warns <- c(warns, sprintf("only %d external control%s left after trimming to the current trial's propensity-score range: run without borrowing (total_borrow = 0)", n_kept, if (n_kept == 1) " is" else "s are"))
  } else {
    diag <- pscl_diagnostics(ps_obj, fit_like, af$labels, A, "distance", level)
    diag$table$stratification <- sprintf("%d strata at quantiles of the PS of all current participants (psrwe stra_ctl_only = FALSE, as in Chen et al. 2024); trim_ab = both", K)
    diag$table$stratum_quantity <- sprintf("control / treatment / effect columns of the strata table: RMST up to tau = %g (control, treated, difference)", tau)
    diag$table$overlap_measured <- TRUE
  }
  warns <- c(warns, grep("SE is 0", diag$flags, invert = TRUE, value = TRUE))
  realised <- sum(tb$N_Borrow)
  list(estimates = est,
       decision_probabilities = list(),
       frequentist_decisions = fdec,
       borrowing = list(
         weight = list(value = realised, definition = "ps_borrow_total",
                       note = sprintf("requested total_borrow A = %g, realised %.4g external controls' worth of information; per-stratum lambda_k = N_borrow,k / n_ext,k in ps_diagnostics", A, realised)),
         prior_description = sprintf("PSKM: %d PS strata cut on all current participants; external controls weighted lambda_k in the stratum control Kaplan-Meier curves; total borrowing %g split by PS overlap", K, A),
         ps_diagnostics = diag$table),
       survival = list(t_star = tau, t_star_source = "PSKM parameter tau (set by the analyst; no default)",
                       time_unit = dataset$endpoint$time_unit %||% "unspecified",
                       time_breaks = surv_breaks(dataset),
                       log_hr = list(computed = FALSE, label = "marginal", definition = "PSKM fits no hazard model and gives no hazard ratio"),
                       tests = tests),
       warnings = warns,
       engine = engine_meta("psrwe", "psrwe", "psrwe_est(stra_ctl_only = FALSE) -> psrwe_borrow(distance) -> PS-stratified weighted Kaplan-Meier at tau with the simple jackknife (pskm_estimates, equal to psrwe_survkm / psrwe_survrmst / psrwe_survlrk stderr_method 'sjk')"))
}
