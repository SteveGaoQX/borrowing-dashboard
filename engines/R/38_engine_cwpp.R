# Case-weighted power prior, survival (Kwiatkowski, Zhu, Li, Pang, Lieberman, Psioda 2024, Biometrics). The engine calls
# fit_adaptive_ph() from codebase/methods/B5_case_weighted_pp/code/freq_ppp_repaired.R as written (Steve's RWD_survival
# rewrite, with censoring counted once per person and the stops for intervals without external censoring; how it differs
# from the authors' supplement scripts is in the B5 README):
#   piecewise-exponential proportional-hazards model (Poisson GLM on the split records) with the covariates; every
#   external control row gets a Box p-value against the trial's predictive distribution of its observed time (events and
#   censoring), averaged over n_param_draws parameter draws; shrunk towards 0.5 (p_star) and multiplied by one overall
#   discount g(mean p; c_star, q); the weighted Poisson GLM of all records gives the log HR of treatment vs control,
#   conditional on the covariates, with its model-based SE. fit_adaptive_ph() also gives the RMST of both arms at t*,
#   standardised over the trial's patients, without an SE; the RMST difference gets a bootstrap SE (n_boot resamples,
#   39_rmst_bootstrap.R: the three groups resampled separately, the whole fit redone with the same cut points).
# Cut points: fit_adaptive_ph() uses one set of cut points for the event and the censoring model, and stops when an
# interval has no external censoring. By default one cut at the median external censoring time, the authors' cut of
# their separate censoring model (supplement 02A1-fit-initial-models.R; they cut the event model at the median event
# time): with administrative censoring, which comes late, a cut at the median event time leaves the first interval
# without external censoring. The analyst can set other cut points. The paper and its code are survival only; the
# continuous version (RWD_lang code) is in 38_engine_cwpp_continuous.R; no binary version.

CWPP_CACHE <- new.env()
cwpp_load <- function() {
  if (!is.null(CWPP_CACHE$e)) return(CWPP_CACHE$e)
  for (p in c("survival", "MASS", "ks")) need_package(p)
  repo <- normalizePath(file.path(Sys.getenv("BORROWENGINES_ROOT", "."), ".."), mustWork = FALSE)
  f <- file.path(repo, "codebase", "methods", "B5_case_weighted_pp", "code", "freq_ppp_repaired.R")
  if (!file.exists(f)) stop("freq_ppp_repaired.R not found: ", f, call. = FALSE)
  # fit_adaptive_ph() calls require() on MASS, ks and survival, which would attach them in the engine process. The file is
  # used as written; it is sourced into an environment whose parent holds survSplit (its one unqualified call into
  # those packages) and where require() does nothing.
  imp <- new.env(parent = globalenv())
  imp$require <- function(...) invisible(TRUE)
  imp$survSplit <- survival::survSplit
  e <- new.env(parent = imp)
  sys.source(f, envir = e)
  CWPP_CACHE$e <- e
  e
}

# The records fit_adaptive_ph() needs: time, event, Z (1 = current treatment), E (1 = external control) and the
# covariates, renamed x1..xp (the code builds formulas from the names). The same rules as cwpp_data_issues() in
# src/dynborrow/register.
cwpp_records <- function(dataset) {
  if (is.null(dataset$participant_level)) stop("CWPP needs participant-level records with covariates", call. = FALSE)
  cols <- dataset$participant_level$columns
  labels <- unlist(cols$covariates)
  if (!length(labels)) stop("CWPP needs at least one covariate in the participant-level records", call. = FALSE)
  clash <- intersect(labels, unlist(cols[intersect(c("id", "source", "arm", "study", "time", "event"), names(cols))]))
  if (length(clash)) stop(sprintf("CWPP: covariate %s is also a record column (time, event, arm, source, study or id)", paste(clash, collapse = ", ")), call. = FALSE)
  hist <- dataset$historical %||% list()
  if (!length(hist)) stop("CWPP needs external (historical) controls", call. = FALSE)
  agg <- vapply(hist, function(h) !identical(h$format, "participant_level"), logical(1))
  if (any(agg)) stop(sprintf("CWPP needs every external study as participant-level records with covariates; interval summaries only: %s",
                             paste(vapply(hist[agg], function(h) as.character(h$study_id), ""), collapse = ", ")), call. = FALSE)
  df <- read_participant_level(dataset)
  miss <- setdiff(c(cols$source, cols$arm, cols$time, cols$event, labels), names(df))
  if (length(miss)) stop(sprintf("participant_level: missing column(s): %s", paste(miss, collapse = ", ")), call. = FALSE)
  src <- df[[cols$source]]; arm <- df[[cols$arm]]
  tm <- suppressWarnings(as.numeric(df[[cols$time]])); ev <- suppressWarnings(as.numeric(df[[cols$event]]))
  err <- character()
  if (!all(src %in% c("current", "historical"))) err <- c(err, "source must be 'current' or 'historical'")
  if (!all(arm %in% c("treatment", "control"))) err <- c(err, "arm must be 'treatment' or 'control'")
  if (anyNA(tm) || any(tm <= 0)) err <- c(err, "time must be numeric, > 0, with no missing values")
  if (anyNA(ev) || !all(ev %in% c(0, 1))) err <- c(err, "event must be 0 (censored) or 1 (event)")
  if (any(src == "historical" & arm != "control")) err <- c(err, "historical rows must be control arm")
  for (v in labels) {
    x <- df[[v]]
    if (!is.numeric(x)) err <- c(err, sprintf("covariate '%s' must be numeric (code categories as 0/1 indicators)", v))
    else if (anyNA(x)) err <- c(err, sprintf("covariate '%s' has %d missing value(s)", v, sum(is.na(x))))
  }
  if (length(err)) stop(paste0("participant_level: ", err, collapse = "; "), call. = FALSE)
  d <- data.frame(time = tm, event = ev, Z = as.integer(src == "current" & arm == "treatment"), E = as.integer(src == "historical"))
  xs <- paste0("x", seq_along(labels))
  for (j in seq_along(labels)) d[[xs[j]]] <- as.numeric(df[[labels[j]]])
  n <- c(treated = sum(d$Z == 1), trial_control = sum(d$Z == 0 & d$E == 0), external = sum(d$E == 1))
  if (any(n == 0)) stop("CWPP needs records of current treated patients, current controls and external controls", call. = FALSE)
  chk <- function(m, k, label) if (!is.null(k) && m != as.numeric(k))
    stop(sprintf("participant_level: %s has %d records but the aggregate view says n = %s", label, m, format(k)), call. = FALSE)
  chk(n[["treated"]], dataset$current$treatment$n, "current treatment")
  chk(n[["trial_control"]], dataset$current$control$n, "current control")
  last <- tail(surv_breaks(dataset), 1)
  list(d = d, xs = xs, labels = labels, n = n, n_beyond = sum(tm > last), last_break = last)
}

# One cut at the median external censoring time (the authors' censoring cut, supplement 02A1-fit-initial-models.R).
cwpp_default_cuts <- function(d) {
  ce <- d$time[d$E == 1 & d$event == 0]
  if (!length(ce)) stop("CWPP needs censored external controls (the censoring model is fitted on them)", call. = FALSE)
  stats::median(ce)
}

engine_cwpp <- function(dataset, params, estimand, execution, rules = list()) {
  if (is_continuous(dataset)) return(engine_cwpp_continuous(dataset, params, estimand, execution, rules))   # 38_engine_cwpp_continuous.R
  if (!is_survival(dataset)) stop("CWPP has no binary version (the paper, the authors' code and the RWD_lang code have none)", call. = FALSE)
  e <- cwpp_load()
  recs <- cwpp_records(dataset); d <- recs$d
  cuts <- if (length(params$cut_points)) sort(unique(as.numeric(unlist(params$cut_points)))) else cwpp_default_cuts(d)
  if (!length(cuts) || any(!is.finite(cuts)) || any(cuts <= 0) || any(cuts >= max(d$time)))
    stop(sprintf("CWPP: cut points must lie strictly between 0 and the longest follow-up (%.4g)", max(d$time)), call. = FALSE)
  # fit_adaptive_ph() fits the trial's event model on the trial rows alone: an interval the trial does not reach has
  # no rows there (one level only: glm cannot fit it)
  if (any(cuts >= max(d$time[d$E == 0])))
    stop(sprintf("CWPP: cut points must lie before the end of the current trial's follow-up (%.4g): the trial's event model is fitted on the trial's records alone", max(d$time[d$E == 0])), call. = FALSE)
  hs <- survival_t_star(dataset, estimand)
  mf <- min(max(d$time[d$Z == 1]), max(d$time[d$Z == 0 & d$E == 0]))
  if (hs$value > mf)
    stop(sprintf("CWPP: t* = %g is beyond the follow-up of the current trial (the shorter of the two arms' longest follow-up is %.4g)", hs$value, mf), call. = FALSE)
  p_star <- as.numeric(params$p_star %||% 1.5); c_star <- as.numeric(params$c_star %||% 0.5)
  q <- as.numeric(params$q %||% 20); nsamp <- as.integer(params$n_param_draws %||% 5)
  B <- as.integer(params$n_boot %||% 100)
  if (length(B) != 1 || is.na(B) || B < 2) stop("CWPP: n_boot must be at least 2", call. = FALSE)
  level <- execution$credible_level %||% 0.95
  z <- stats::qnorm(1 - (1 - level) / 2)
  # An arm of the trial without events makes the treatment coefficient minus or plus infinity: glm stops at a large
  # finite value with a finite SE, without a warning; a weighted fit that did not converge is no better.
  # fit_adaptive_ph() itself checks neither. Steve 2026-12-20: report the result with a warning (corner cases), not
  # refuse it. A bootstrap resample like that (strict) fails and is left out of the RMST SE.
  # glm can report converged with the coefficient at minus 19 and SE about 1100 (treated without events, edge sweep
  # 2026-12-20), so a log HR beyond +-10 or an SE above 100 is taken as not estimable too.
  not_estimable <- function(dd, fit = NULL) {
    ev <- c(treated = sum(dd$event[dd$Z == 1]), `trial control` = sum(dd$event[dd$Z == 0 & dd$E == 0]))
    c(if (any(ev == 0)) sprintf("the %s patients have no event", paste(names(ev)[ev == 0], collapse = " and ")),
      if (!is.null(fit) && !isTRUE(fit$fit$converged)) "the weighted Poisson fit did not converge",
      if (!is.null(fit) && !any(ev == 0) && is.finite(fit$log_HR) && is.finite(fit$se) && (abs(fit$log_HR) > 10 || fit$se > 100))
        sprintf("log HR %.3g with SE %.3g", fit$log_HR, fit$se))
  }
  strict_fit <- function(dd) {
    why <- not_estimable(dd)
    if (length(why)) stop(why, call. = FALSE)
    fit <- e$fit_adaptive_ph(dd, cutpts = cuts, cov.names = recs$xs, nsamp_param = nsamp, c_star = c_star,
                             p_star = p_star, q = q, rmst_tau = hs$value, power_eta = 0.975)
    why <- not_estimable(dd, fit)
    if (length(why)) stop(why, call. = FALSE)
    fit
  }
  msgs <- character(); w <- character()
  set.seed(execution$seed)
  # The trial controls without events stop fit_adaptive_ph() with an R error about a sequence ("'from' must be a finite
  # number"); the message then says why.
  r <- tryCatch(withCallingHandlers(
    e$fit_adaptive_ph(d, cutpts = cuts, cov.names = recs$xs, nsamp_param = nsamp, c_star = c_star, p_star = p_star, q = q,
                      rmst_tau = hs$value, power_eta = 0.975),
    message = function(cnd) { msgs <<- c(msgs, trimws(conditionMessage(cnd))); invokeRestart("muffleMessage") },
    warning = function(cnd) { w <<- c(w, conditionMessage(cnd)); invokeRestart("muffleWarning") }),
    error = function(err) {
      why <- not_estimable(d)
      if (!length(why)) stop(err)
      stop(sprintf("CWPP: %s, so fit_adaptive_ph() cannot fit the trial's event model (%s)", paste(why, collapse = "; "),
                   conditionMessage(err)), call. = FALSE)
    })
  ne <- not_estimable(d, r)
  est <- unname(r$log_HR); se <- unname(r$se)
  if (!is.finite(est) || !is.finite(se) || se <= 0) stop("CWPP: the weighted Poisson fit gave no finite log HR or SE", call. = FALSE)
  covs <- paste(recs$labels, collapse = ", ")
  estimates <- list(log_hr = list(estimate = est, se = se,
    se_method = "model-based SE of the weighted Poisson GLM; the case weights are treated as fixed",
    interval = list(type = "wald_confidence", level = level, lower = est - z * se, upper = est + z * se),
    basis = "weighted_likelihood",
    note = sprintf("log hazard ratio, treatment vs control, conditional on %s, from the piecewise-exponential model with cut points %s and the external control rows case-weighted", covs, paste(format(cuts), collapse = ", "))))
  warns <- if (length(w)) sprintf("CWPP (glm): %s", unique(w)) else character()
  if (length(ne)) {   # reported, but no rule is judged on it
    estimates$log_hr$estimable <- FALSE
    estimates$log_hr$not_estimable <- paste(ne, collapse = "; ")
  }
  if (length(ne))
    warns <- c(sprintf("CWPP: the log HR of treatment vs control is probably not estimable on these data (%s); its estimate, interval and test are not meaningful",
                       paste(ne, collapse = "; ")), warns)
  if (recs$n_beyond > 0)
    warns <- c(warns, sprintf("CWPP: %d record(s) are followed beyond the last time break %g; the fits use each record's own follow-up", recs$n_beyond, recs$last_break))
  bb <- rmst_boot_draws(d, function(dd) strict_fit(dd)$rmst$diff,
                        B = B, seed = execution$seed)
  rb <- rmst_boot_estimate(r$rmst$diff, bb, B, level, "CWPP", "weighted_likelihood",
                           sprintf("RMST difference at t* = %g (treatment minus control) of the weighted model, standardised over the trial's patients (fit_adaptive_ph); SE by bootstrap with the same cut points", hs$value))
  if (!is.null(rb$entry)) estimates$rmst_difference <- rb$entry
  warns <- c(warns, rb$warnings)
  wr <- wald_rule_decisions(estimates, rules, "CWPP")
  fdec <- wr$decisions; warns <- c(warns, wr$warnings)
  h <- r$h_vec; a0 <- r$a0_raw
  g <- 1 / (1 + exp(-q * (mean(a0) - c_star)))   # g_c() of the code, for the diagnostics
  diag <- list(cut_points = cuts, cut_points_source = if (length(params$cut_points)) "analyst" else "default: the median external censoring time (the authors' censoring cut)",
               p_star = p_star, c_star = c_star, q = q, n_param_draws = nsamp, covariates = recs$labels,
               n_treated = recs$n[["treated"]], n_trial_control = recs$n[["trial_control"]], n_external = recs$n[["external"]],
               n_external_rows = length(h), box_p_mean = mean(a0), overall_discount = g,
               case_weight = list(min = min(h), mean = mean(h), max = max(h)),
               rmst = list(t_star = hs$value, treatment = r$rmst$treat, control = r$rmst$control, difference = r$rmst$diff,
                           note = "fit_adaptive_ph's RMST at t* of the weighted model, standardised over the trial's patients (treatment minus control for the difference); the difference is also an estimate, with a bootstrap SE"),
               bootstrap = list(n_boot = B, n_ok = bb$n_ok, errors = bb$errors),
               fit_messages = msgs)
  list(estimates = estimates, decision_probabilities = list(), frequentist_decisions = fdec,
    borrowing = list(
      weight = list(value = mean(h), definition = "cwpp_mean_case_weight",
                    note = sprintf("mean case weight of the %d external control rows (one row per patient and interval reached): Box p-values shrunk towards 0.5 (p_star = %g) times the overall discount %.4g (c_star = %g, q = %g); 1 = counted fully, 0 = not borrowed", length(h), p_star, g, c_star, q)),
      prior_description = sprintf("CWPP: %d external controls case-weighted by Box p-values against the trial's predictive distribution, piecewise-exponential PH model with covariates %s", recs$n[["external"]], covs),
      conflict_diagnostics = diag),
    survival = list(t_star = hs$value, t_star_source = hs$source, time_unit = dataset$endpoint$time_unit %||% "unspecified",
                    time_breaks = surv_breaks(dataset),
                    log_hr = list(computed = TRUE, label = "conditional",
                                  definition = sprintf("piecewise-exponential PH coefficient of treatment vs control, conditional on %s; external control rows case-weighted", covs))),
    warnings = warns,
    engine = engine_meta("fit_adaptive_ph", "ks", "fit_adaptive_ph(data, cutpts, cov.names, ...) from codebase/methods/B5_case_weighted_pp/code/freq_ppp_repaired.R"))
}
