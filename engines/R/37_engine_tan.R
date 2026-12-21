# Tan two-step (Tan, Segal, Curtis et al. 2022, Contemporary Clinical Trials Communications): a frequentist hybrid control
# arm with one data-dependent weight for all external controls. The engine calls TAN_method() from
# codebase/methods/B9_tan_two_step/code/TAN_method.R as written (Cox in both steps; the authors released no code):
#   step 1, controls only:  coxph(Surv(time, event) ~ E), w = exp(-c |beta_ext|)   (E = 1: external control)
#   step 2, all records:    coxph(Surv(time, event) ~ Z, weights = w on external controls, 1 otherwise)
# The log HR of treatment vs control is step 2's coefficient with coxph's robust (sandwich) SE, the default with
# non-integer weights; w is treated as fixed. TAN_method() also returns the RMST difference at t* from survfit() on the
# step-2 fit, without an SE; its SE is a bootstrap (n_boot resamples, 39_rmst_bootstrap.R: the three groups resampled
# separately, both steps redone). No covariates (the paper leaves covariate balancing to the analyst, before the two
# steps). Survival only (the paper has no other endpoint).

TAN_CACHE <- new.env()
tan_load <- function() {
  if (!is.null(TAN_CACHE$e)) return(TAN_CACHE$e)
  for (p in c("survival", "dplyr")) need_package(p)
  repo <- normalizePath(file.path(Sys.getenv("BORROWENGINES_ROOT", "."), ".."), mustWork = FALSE)
  f <- file.path(repo, "codebase", "methods", "B9_tan_two_step", "code", "TAN_method.R")
  if (!file.exists(f)) stop("TAN_method.R not found: ", f, call. = FALSE)
  # TAN_method.R calls library() / require() on dplyr and survival, which would attach them in the engine process (dplyr
  # masks filter, lag, setdiff, union, ... for every engine run after it). The file is used as written; it is sourced into
  # an environment whose parent holds the functions it uses, with library() and require() there doing nothing.
  imp <- new.env(parent = globalenv())
  imp$library <- function(...) invisible(NULL); imp$require <- function(...) invisible(TRUE)
  imp$`%>%` <- dplyr::`%>%`; imp$filter <- dplyr::filter
  for (fn in c("coxph", "Surv", "survfit")) assign(fn, getExportedValue("survival", fn), envir = imp)
  e <- new.env(parent = imp)
  sys.source(f, envir = e)
  TAN_CACHE$e <- e
  e
}

# The records TAN_method() needs, as its columns time, event, Z (1 = current treatment) and E (1 = external control).
# The same rules as tan_data_issues() in src/dynborrow/register. Every external study must be participant-level (the
# Cox fits need each patient's time); they are pooled into one external group, with one weight, as in the paper.
tan_records <- function(dataset) {
  if (is.null(dataset$participant_level)) stop("Tan two-step needs participant-level records", call. = FALSE)
  hist <- dataset$historical %||% list()
  if (!length(hist)) stop("Tan two-step needs external (historical) controls", call. = FALSE)
  agg <- vapply(hist, function(h) !identical(h$format, "participant_level"), logical(1))
  if (any(agg)) stop(sprintf("Tan two-step needs every external study as participant-level records (its Cox fits use each patient's time); interval summaries only: %s",
                             paste(vapply(hist[agg], function(h) as.character(h$study_id), ""), collapse = ", ")), call. = FALSE)
  cols <- dataset$participant_level$columns
  df <- read_participant_level(dataset)
  miss <- setdiff(c(cols$source, cols$arm, cols$time, cols$event), names(df))
  if (length(miss)) stop(sprintf("participant_level: missing column(s): %s", paste(miss, collapse = ", ")), call. = FALSE)
  src <- df[[cols$source]]; arm <- df[[cols$arm]]
  tm <- suppressWarnings(as.numeric(df[[cols$time]])); ev <- suppressWarnings(as.numeric(df[[cols$event]]))
  err <- character()
  if (!all(src %in% c("current", "historical"))) err <- c(err, "source must be 'current' or 'historical'")
  if (!all(arm %in% c("treatment", "control"))) err <- c(err, "arm must be 'treatment' or 'control'")
  if (anyNA(tm) || any(tm < 0)) err <- c(err, "time must be numeric, >= 0, with no missing values")
  if (anyNA(ev) || !all(ev %in% c(0, 1))) err <- c(err, "event must be 0 (censored) or 1 (event)")
  if (any(src == "historical" & arm != "control")) err <- c(err, "historical rows must be control arm")
  if (length(err)) stop(paste0("participant_level: ", err, collapse = "; "), call. = FALSE)
  d <- data.frame(time = tm, event = ev, Z = as.integer(src == "current" & arm == "treatment"), E = as.integer(src == "historical"))
  n <- c(treated = sum(d$Z == 1), trial_control = sum(d$Z == 0 & d$E == 0), external = sum(d$E == 1))
  if (any(n == 0)) stop("Tan two-step needs records of current treated patients, current controls and external controls", call. = FALSE)
  chk <- function(m, k, label) if (!is.null(k) && m != as.numeric(k))
    stop(sprintf("participant_level: %s has %d records but the aggregate view says n = %s", label, m, format(k)), call. = FALSE)
  chk(n[["treated"]], dataset$current$treatment$n, "current treatment")
  chk(n[["trial_control"]], dataset$current$control$n, "current control")
  last <- tail(surv_breaks(dataset), 1)
  list(d = d, n = n, n_beyond = sum(tm > last), last_break = last)
}

engine_tan <- function(dataset, params, estimand, execution, rules = list()) {
  if (!is_survival(dataset)) stop("Tan two-step has a survival version only (the paper and TAN_method.R)", call. = FALSE)
  e <- tan_load()
  recs <- tan_records(dataset); d <- recs$d
  c_adj <- as.numeric(params$c %||% 8.25)
  if (length(c_adj) != 1 || !is.finite(c_adj) || c_adj < 0) stop("Tan two-step: c must be a number >= 0", call. = FALSE)
  hs <- survival_t_star(dataset, estimand)
  # t* within the current trial's follow-up, as PSKM and srEC: TAN_method's RMST reads the fitted curves up to t*
  mf <- min(max(d$time[d$Z == 1]), max(d$time[d$Z == 0 & d$E == 0]))
  if (hs$value > mf)
    stop(sprintf("Tan two-step: t* = %g is beyond the follow-up of the current trial (the shorter of the two arms' longest follow-up is %.4g)", hs$value, mf), call. = FALSE)
  # Not estimable (Steve 2026-12-20: report with a warning, these are corner cases, not refuse): coxph stops at a large
  # finite coefficient with a finite SE, and TAN_method() itself does not check. The signs looked for:
  #   - a group without events: trial or external controls (step 1 undefined, the weight looks normal; smoke test of
  #     B9) or the treated (step 2);
  #   - coxph's "coefficient may be infinite" / no convergence in either step;
  #   - separation that only the nearly-zero-weight external rows keep finite (edge sweep 2026-12-20: w = 9e-6, step-2
  #     log HR -6.5 with no coxph warning): with w below 1e-3 the trial-only fit (external weight 0) warns; with a
  #     larger weight the external event times can make the pooled fit estimable although the trial alone is
  #     separated, so only the weighted fit itself is judged. Or the model-based SE is more than 5 times the robust one.
  # A log HR like that is reported with estimable = FALSE and no rule is judged on it.
  # A bootstrap resample with any of these (strict) fails and is left out of the RMST SE.
  # With c = 0 the weight is 1 whatever step 1 gives, so a step 1 without events does not touch the pooled fit
  # (Codex review of PR 77): only the treated, and the pooled fit itself, are judged.
  no_events <- function(dd) {
    ev <- c(`trial control` = sum(dd$event[dd$Z == 0 & dd$E == 0]), external = sum(dd$event[dd$E == 1]))
    c(if (c_adj > 0 && any(ev == 0)) sprintf("step 1 is undefined: the %s patients have no event", paste(names(ev)[ev == 0], collapse = " and ")),
      if (sum(dd$event[dd$Z == 1]) == 0) "the treated patients have no event")
  }
  grab <- function(expr) {
    ww <- character()
    v <- withCallingHandlers(expr, warning = function(cnd) { ww <<- c(ww, conditionMessage(cnd)); invokeRestart("muffleWarning") })
    list(v = v, w = ww)
  }
  diverges <- function(ww) grep("infinite|converge", ww, value = TRUE, ignore.case = TRUE)
  # TAN_method()'s step 2 with every weight 1, line for line: used when c = 0 and step 1 has no coefficient (every
  # external control censored before the first trial-control event, or no control events), where TAN_method()
  # computes exp(-0 * NA) = NA and coxph would drop the external rows (Codex review of PR 86)
  pooled_fit <- function(dd) {
    data2 <- dd; data2$w <- 1
    hm <- survival::coxph(survival::Surv(time, event) ~ Z, data = data2, weights = w)
    tab <- summary(survival::survfit(hm, newdata = data.frame(Z = c(0, 1))), rmean = hs$value)$table
    rv <- tab[, grep("rmean", colnames(tab))]
    list(est_diff = rv[2] - rv[1], estimate_mean = stats::coef(hm)["Z"], estimate_se = sqrt(stats::vcov(hm)["Z", "Z"]), w_TAN = 1)
  }
  # drop one copy of each of drop's warnings from ww
  minus <- function(ww, drop) { for (x in drop) { i <- match(x, ww); if (!is.na(i)) ww <- ww[-i] }; ww }
  tan_fit <- function(dd, strict = FALSE) {
    why <- no_events(dd)
    if (length(why) && strict) stop(paste(why, collapse = "; "), call. = FALSE)
    # step 1, the same Cox fit as TAN_method()'s: its coefficient for the checks below and the diagnostics, its warnings
    # to tell them apart from step 2's (TAN_method() passes up both together)
    s1 <- grab(survival::coxph(survival::Surv(time, event) ~ E, data = dd[dd$Z == 0, ]))
    b <- unname(stats::coef(s1$v)[1])
    if (!is.finite(b) && c_adj > 0)
      stop(sprintf("Tan two-step: step 1 (external vs trial controls) has no log HR on these data%s, so the weight exp(-c |b|) is undefined; c = 0 pools the external controls with weight 1",
                   if (length(why)) paste0(" (", paste(why, collapse = "; "), ")") else " (no external control is at risk at a trial-control event)"), call. = FALSE)
    # exp(-c |b|) is exactly 0 in floating point when c |b| > about 745 (c = 100 with a diverging step 1): coxph
    # refuses zero case weights, so TAN_method() cannot run
    if (is.finite(b) && exp(-c_adj * abs(b)) == 0)
      stop(sprintf("Tan two-step: the external weight exp(-c |b|) is 0 to machine precision (c = %g, step-1 log HR of external vs trial controls %.3g%s), and coxph cannot fit zero weights; use a smaller c",
                   c_adj, b, if (length(why)) paste0("; ", paste(why, collapse = "; ")) else ""), call. = FALSE)
    g <- if (is.finite(b)) grab(e$TAN_method(dd, c_adj_TAN = c_adj, rmst_tau = hs$value, power_eta = 0.975)) else grab(pooled_fit(dd))
    out <- g$v
    # step 2 refitted (the same data and weights) for its own warnings and model-based variance. Step 1 counts only
    # when c > 0: with c = 0 the weight is 1 whatever it gives, so its warnings are left out of what is reported
    dw <- dd; dw$w <- ifelse(dw$E == 1, out$w_TAN, 1)
    f2 <- grab(survival::coxph(survival::Surv(time, event) ~ Z, data = dw, weights = w))
    bad2 <- diverges(f2$w)
    bad1 <- if (c_adj > 0) diverges(s1$w) else character()
    if (c_adj == 0 && is.finite(b)) g$w <- minus(g$w, s1$w)
    if (length(bad1)) why <- c(why, sprintf("coxph, step 1: %s", trimws(bad1[1])))
    if (length(bad2)) why <- c(why, sprintf("coxph: %s", trimws(bad2[1])))
    if (!length(why) && out$w_TAN < 1e-3) {
      tr <- grab(survival::coxph(survival::Surv(time, event) ~ Z, data = dd[dd$E == 0, ]))
      if (length(diverges(tr$w)))
        why <- c(why, sprintf("the trial-only Cox fit's coefficient may be infinite (separation in the trial) and the external weight %.2g is negligible", out$w_TAN))
    }
    if (!length(why) && out$w_TAN != round(out$w_TAN)) {
      naive <- sqrt(f2$v$naive.var[1, 1])
      if (is.finite(naive) && naive > 5 * out$estimate_se)
        why <- c(why, sprintf("the model-based SE %.3g is more than 5 times the robust SE %.3g", naive, out$estimate_se))
    }
    if (length(why) && strict) stop(paste(why, collapse = "; "), call. = FALSE)
    if (!is.finite(out$estimate_mean) || !is.finite(out$estimate_se) || out$estimate_se <= 0)
      stop("Tan two-step: the weighted Cox fit gave no finite log HR or SE", call. = FALSE)
    attr(out, "warnings") <- g$w; attr(out, "not_estimable") <- why; attr(out, "step1") <- b; attr(out, "step1_diverges") <- diverges(s1$w)
    out
  }
  ev_ctl <- c(trial = sum(d$event[d$Z == 0 & d$E == 0]), external = sum(d$event[d$E == 1]))
  B <- as.integer(params$n_boot %||% 100)
  if (length(B) != 1 || is.na(B) || B < 2) stop("Tan two-step: n_boot must be at least 2", call. = FALSE)
  level <- execution$credible_level %||% 0.95
  z <- stats::qnorm(1 - (1 - level) / 2)
  r <- tan_fit(d); w <- attr(r, "warnings")
  est <- unname(r$estimate_mean); se <- unname(r$estimate_se); wt <- unname(r$w_TAN)
  # coxph's variance: robust (sandwich) by default when a weight is not a whole number; with w = 1 (c = 0, or no
  # difference in step 1) every weight is 1 and it is the usual model-based (information) variance
  robust <- wt != round(wt)
  # the step-1 coefficient itself, for the diagnostics (from the weight it is lost when c = 0). Null when step 1 has none,
  # or when its coxph warns that it may be infinite (no external events while they stay at risk gives about -21): a
  # number like that is not a log HR to read or explain (Codex review of PR 86). The pooled estimate is unaffected at c = 0.
  b1 <- attr(r, "step1"); s1_bad <- attr(r, "step1_diverges")
  b1_note <- if (!is.finite(b1)) "step 1 has no log HR on these data (no external control at risk at a trial-control event)"
             else if (length(s1_bad)) sprintf("step 1's Cox coefficient %.3g is not reported: %s", b1, trimws(s1_bad[1]))
  if (!is.null(b1_note)) b1 <- NULL
  estimates <- list(log_hr = list(estimate = est, se = se,
    se_method = if (robust) "robust (sandwich) SE of the weighted Cox fit (coxph's default with non-integer weights); the weight w is treated as fixed"
                else "model-based (information) SE of the Cox fit: with w = 1 every weight is 1 and coxph uses its usual variance",
    interval = list(type = "wald_confidence", level = level, lower = est - z * se, upper = est + z * se),
    basis = "weighted_likelihood",
    note = sprintf("log hazard ratio, treatment vs control, from the Cox partial likelihood of all records with the external controls weighted w = %.4g (c = %g); no covariates", wt, c_adj)))
  warns <- if (length(w)) sprintf("Tan two-step (coxph): %s", unique(w)) else character()
  ne <- attr(r, "not_estimable")
  if (length(ne)) {
    estimates$log_hr$estimable <- FALSE
    estimates$log_hr$not_estimable <- paste(ne, collapse = "; ")
  }
  if (length(ne))
    warns <- c(sprintf("Tan two-step: the log HR of treatment vs control is probably not estimable on these data (%s); its estimate, interval and test are not meaningful",
                       paste(ne, collapse = "; ")), warns)
  if (recs$n_beyond > 0)
    warns <- c(warns, sprintf("Tan two-step: %d record(s) are followed beyond the last time break %g; the Cox fits use each record's own follow-up", recs$n_beyond, recs$last_break))
  rm <- unname(r$est_diff)
  bb <- rmst_boot_draws(d, function(dd) unname(tan_fit(dd, strict = TRUE)$est_diff),
                        B = B, seed = execution$seed)
  rb <- rmst_boot_estimate(rm, bb, B, level, "Tan two-step", "weighted_likelihood",
                           sprintf("RMST difference at t* = %g (treatment minus control) from survfit() on the weighted Cox fit (TAN_method); SE by bootstrap", hs$value))
  if (!is.null(rb$entry)) estimates$rmst_difference <- rb$entry
  warns <- c(warns, rb$warnings)
  wr <- wald_rule_decisions(estimates, rules, "Tan two-step")
  fdec <- wr$decisions; warns <- c(warns, wr$warnings)
  diag <- list(c = c_adj, log_hr_external_vs_trial_control = b1, abs_log_hr_external_vs_trial_control = if (is.null(b1)) NULL else abs(b1),
               log_hr_external_vs_trial_control_note = b1_note,
               n_treated = recs$n[["treated"]], n_trial_control = recs$n[["trial_control"]], n_external = recs$n[["external"]],
               events_trial_control = ev_ctl[["trial"]], events_external = ev_ctl[["external"]],
               bootstrap = list(n_boot = B, n_ok = bb$n_ok, errors = bb$errors))
  list(estimates = estimates, decision_probabilities = list(), frequentist_decisions = fdec,
    borrowing = list(
      weight = list(value = wt, definition = "tan_two_step_weight",
                    note = sprintf("every external control enters the step-2 Cox partial likelihood with weight w = exp(-c |log HR of external vs trial controls|) = %.4g (c = %g); 1 = pooled, 0 = not borrowed", wt, c_adj)),
      prior_description = sprintf("Tan two-step: %d external controls pooled with the trial controls in a Cox model of treatment vs control, weighted w = %.4g; no covariates", recs$n[["external"]], wt),
      conflict_diagnostics = diag),
    survival = list(t_star = hs$value, t_star_source = hs$source, time_unit = dataset$endpoint$time_unit %||% "unspecified",
                    time_breaks = surv_breaks(dataset),
                    log_hr = list(computed = TRUE, label = "marginal",
                                  definition = "Cox proportional-hazards coefficient of treatment vs control, no covariates; external controls weighted w")),
    warnings = warns,
    engine = engine_meta("TAN_method", "survival", "TAN_method(data, c_adj_TAN, rmst_tau = t*, power_eta) from codebase/methods/B9_tan_two_step/code/TAN_method.R"))
}
