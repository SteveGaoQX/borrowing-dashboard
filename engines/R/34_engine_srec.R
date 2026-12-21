# srEC: selective borrowing of external controls (Gao, Yang, Shan, Ye, Lipkovich, Faries 2025, Biometrika, continuous;
# same authors, ICML 2025, survival), through the authors' package SelectiveIntegrative 2.0 (Gaochenyin/SelectiveIntegrative,
# snapshot in codebase/packages/SelectiveIntegrative_Gaochenyin). Frequentist: point estimate, SE and Wald interval.
#
# The trial-only doubly robust estimator (AIPW) is augmented with external controls; the package estimates for every
# external control a bias term, sets the bias of comparable ones to zero by an adaptive lasso, and only those enter the
# calibration-weighting estimator (ACW). The reported effect is the package's final selective estimator.
#   Continuous: srEC(method = "glm"), mean difference = ACW.final. SE: the paper's Eq. (4) (se_method = "eq4", default;
#               codebase/methods/B10_srec/eq4_se/srec_eq4.R, which puts back the share of external controls kept where the
#               package has 1) or a bootstrap (se_method = "bootstrap"; codebase/methods/B10_srec/bootstrap_bc/srec_bc_boot.R:
#               treated, trial controls and external controls resampled separately, the whole fit redone). Both use the
#               same fit, so the estimate is the same.
#   Survival:   srEC_Surv(), RMST difference at t* from the selective estimator (aipcw_lasso). The package returns no SE;
#               the SE is the paper's bootstrap (codebase/methods/B10_srec/boot/srec_surv_boot.R: trial and external
#               controls resampled separately, the whole fit redone). srEC_Surv's RMST is the trapezoid rule on
#               c(0, k_grid) with k_grid n_grid equal steps up to t*.
#   Binary:     none (neither paper nor package has a binary version).
# The wrappers are sourced from codebase/methods/B10_srec, where they are checked against Sijia's runs (runs/4, runs/5).
# All listed covariates enter every model (main effects); the outcome learner is glm (the package default "gbm" is not
# installed and is slow).

SREC_CACHE <- new.env()
srec_load <- function() {
  if (!is.null(SREC_CACHE$e)) return(SREC_CACHE$e)
  need_package("SelectiveIntegrative")
  if (!("data_rt" %in% names(formals(SelectiveIntegrative::srEC))))
    stop("srEC needs SelectiveIntegrative 2.0 (Gaochenyin/SelectiveIntegrative); another version is installed", call. = FALSE)
  for (p in c("caret", "glmnet", "nleqslv", "survival")) need_package(p)
  repo <- normalizePath(file.path(Sys.getenv("BORROWENGINES_ROOT", "."), ".."), mustWork = FALSE)
  b10 <- file.path(repo, "codebase", "methods", "B10_srec")
  files <- file.path(b10, c("eq4_se/srec_eq4.R", "bootstrap_bc/srec_bc_boot.R", "boot/srec_surv_boot.R"))
  if (!all(file.exists(files))) stop("srEC wrappers not found under ", b10, call. = FALSE)
  e <- new.env(parent = globalenv())
  for (f in files) sys.source(f, envir = e)
  e$srec_fun <- e$srec_eq4_build(file.path(repo, "codebase", "packages", "SelectiveIntegrative_Gaochenyin", "R"))
  SREC_CACHE$e <- e
  e
}

# The records srEC needs (the same rules as srec_data_issues() in src/dynborrow/register): survival records are checked
# here (pl_issues covers binary and continuous only).
srec_records <- function(dataset) {
  if (is.null(dataset$participant_level)) stop("srEC needs participant-level records with covariates", call. = FALSE)
  cols <- dataset$participant_level$columns
  labels <- unlist(cols$covariates)
  surv <- is_survival(dataset)
  if (!length(labels)) stop("srEC needs at least one covariate in the participant-level records", call. = FALSE)
  # srEC_Surv takes dat[, setdiff(X.pred.f, "A")] without drop = FALSE: with one covariate the column loses its name and
  # the Cox prediction fails. The package is used as written, so one covariate is refused.
  if (surv && length(labels) < 2)
    stop("srEC on a survival endpoint needs at least two covariates: with one, the package's srEC_Surv drops the covariate from its prediction data and the Cox prediction fails", call. = FALSE)
  keys <- c("id", "source", "arm", "study", if (surv) c("time", "event") else "outcome")
  clash <- intersect(labels, unlist(cols[intersect(keys, names(cols))]))
  if (length(clash))
    stop(sprintf("srEC: covariate %s is also a record column (outcome, time, event, arm, source, study or id); the outcome and the design columns must not enter the treatment, membership and outcome models", paste(clash, collapse = ", ")), call. = FALSE)
  hist <- dataset$historical %||% list()
  if (!length(hist)) stop("srEC needs external (historical) controls", call. = FALSE)
  if (!surv && length(hist) != 1)
    stop(sprintf("srEC on a continuous endpoint takes exactly one external study (the dataset has %d): the package calibrates each external source separately, and our Eq. (4) SE and bootstrap are written for one source", length(hist)), call. = FALSE)
  if (surv) {
    agg <- vapply(hist, function(h) !identical(h$format, "participant_level"), logical(1))
    if (any(agg)) stop(sprintf("srEC needs every external study as participant-level records with covariates; interval summaries only: %s",
                               paste(vapply(hist[agg], function(h) as.character(h$study_id), ""), collapse = ", ")), call. = FALSE)
  }
  df <- read_participant_level(dataset)
  if (!is_survival(dataset)) {
    iss <- pl_issues(dataset, df)
    if (length(iss)) stop(paste(iss, collapse = "; "), call. = FALSE)
    return(list(df = df, labels = labels, y = as.numeric(df[[cols$outcome]])))
  }
  miss <- setdiff(c(cols$source, cols$arm, cols$time, cols$event, labels), names(df))
  if (length(miss)) stop(sprintf("participant_level: missing column(s): %s", paste(miss, collapse = ", ")), call. = FALSE)
  src <- df[[cols$source]]; arm <- df[[cols$arm]]
  tm <- suppressWarnings(as.numeric(df[[cols$time]])); ev <- suppressWarnings(as.numeric(df[[cols$event]]))
  err <- character()
  if (!all(src %in% c("current", "historical"))) err <- c(err, "source must be 'current' or 'historical'")
  if (!all(arm %in% c("treatment", "control"))) err <- c(err, "arm must be 'treatment' or 'control'")
  if (anyNA(tm) || any(tm < 0)) err <- c(err, "time must be numeric, >= 0, with no missing values")
  if (anyNA(ev) || !all(ev %in% c(0, 1))) err <- c(err, "event must be 0 (censored) or 1 (event)")
  for (v in labels) {
    x <- df[[v]]
    if (!is.numeric(x)) err <- c(err, sprintf("covariate '%s' must be numeric (code categories as 0/1 indicators)", v))
    else if (anyNA(x)) err <- c(err, sprintf("covariate '%s' has %d missing value(s)", v, sum(is.na(x))))
  }
  if (length(err)) stop(paste0("participant_level: ", err, collapse = "; "), call. = FALSE)
  chk <- function(mask, n, label) if (!is.null(n) && sum(mask) != as.numeric(n))
    stop(sprintf("participant_level: %s has %d records but the aggregate view says n = %s", label, sum(mask), format(n)), call. = FALSE)
  chk(src == "current" & arm == "treatment", dataset$current$treatment$n, "current treatment")
  chk(src == "current" & arm == "control", dataset$current$control$n, "current control")
  # Records followed beyond the last time break keep their own follow-up (the other survival engines cut them there,
  # 25_survival.R). srEC_Surv fits its event and censoring Cox models on all follow-up; cut records would enter its
  # censoring model, Surv(Y, D == 0), as censorings at the cut, a block of tied censorings that changes the covariate
  # coefficients and so the inverse-censoring weights before t*. The estimate itself uses times up to t* only (t* is at
  # most the last break): the augmentation stops at t* and the censoring survival is read at t*.
  last <- tail(surv_breaks(dataset), 1)
  list(df = df, labels = labels, time = tm, event = ev, n_beyond = sum(tm > last), last_break = last)
}

# Run expr and keep its warnings (glm separation, non-convergence, rank deficiency, ...) instead of printing them.
srec_capture <- function(expr) {
  w <- character()
  v <- withCallingHandlers(expr, warning = function(cnd) { w <<- c(w, conditionMessage(cnd)); invokeRestart("muffleWarning") })
  list(value = v, warnings = w)
}
# The warnings of the point fit, one line each; the bootstrap's summed up by kind (numbers in a message do not make a new
# kind) in one line.
srec_warning_lines <- function(point, boot) {
  out <- if (length(point)) sprintf("srEC point fit: %s", unique(point)) else character()
  if (length(boot)) {
    kind <- gsub("[-+]?[0-9]*\\.?[0-9]+([eE][-+]?[0-9]+)?", "#", boot)
    n <- sort(table(kind), decreasing = TRUE)
    out <- c(out, sprintf("srEC bootstrap: warnings in the resamples, by kind: %s",
                          paste(sprintf("%s (%d)", names(n), as.integer(n)), collapse = "; ")))
  }
  out
}

engine_srec <- function(dataset, params, estimand, execution, rules = list()) {
  if (!(is_continuous(dataset) || is_survival(dataset)))
    stop("srEC has no binary version (neither the papers nor the package); use it on a continuous or survival endpoint", call. = FALSE)
  e <- srec_load()
  recs <- srec_records(dataset)
  df <- recs$df; labels <- recs$labels
  cols <- dataset$participant_level$columns
  cur <- df[[cols$source]] == "current"
  A <- as.integer(df[[cols$arm]] == "treatment")
  X <- sapply(labels, function(l) as.numeric(df[[l]]))
  X <- matrix(X, ncol = length(labels), dimnames = list(NULL, paste0("X", seq_along(labels))))
  if (any(!cur & A == 1)) stop("participant_level: historical rows must be control arm", call. = FALSE)
  level <- execution$credible_level %||% 0.95
  z <- stats::qnorm(1 - (1 - level) / 2)
  n_ext <- sum(!cur)
  if (!n_ext || !any(cur & A == 0) || !any(cur & A == 1)) stop("srEC needs records of current treated patients, current controls and external controls", call. = FALSE)
  set.seed(execution$seed)
  srec_warn <- character()

  if (is_continuous(dataset)) {
    se_m <- params$se_method %||% "eq4"
    if (!(se_m %in% c("eq4", "bootstrap"))) stop("srEC se_method must be 'eq4' or 'bootstrap'", call. = FALSE)
    B <- as.integer(params$n_boot %||% 100)
    if (identical(se_m, "bootstrap") && B < 2) stop("srEC n_boot must be at least 2", call. = FALSE)
    Y <- recs$y
    rt <- list(X = cbind(1, X[cur, , drop = FALSE]), A = A[cur], Y = Y[cur])
    ec <- list(X = cbind(1, X[!cur, , drop = FALSE]), Y = Y[!cur])
    ec_l <- list(list(X = ec$X, A = 0, Y = ec$Y))
    pf <- srec_capture(e$srec_eq4_finish(e$srec_fun(data_rt = rt, data_ec = ec_l, method = "glm")))
    fit <- pf$value; point_w <- pf$warnings; boot_w <- character()
    one <- function(v) { v <- unname(as.numeric(unlist(v))); if (length(v) && is.finite(v[1])) v[1] else NA_real_ }
    est <- one(fit$est$ACW.final); n_b <- fit$n_borrowed
    aipw <- c(est = one(fit$est$AIPW), se = one(fit$sd$AIPW))
    acw <- c(est = one(fit$est$ACW), se = one(fit$sd$ACW))
    if (!is.finite(acw[["est"]])) {
      # none kept: the selective fit returns no ACW; srEC(selective = FALSE) computes the same full-borrowing ACW before any
      # selection (as srec_bc_fit() does)
      ff <- srec_capture(e$srec_fun(data_rt = rt, data_ec = ec_l, method = "glm", selective = FALSE))
      full <- ff$value; point_w <- c(point_w, ff$warnings)
      acw <- c(est = one(full$est$ACW), se = one(full$sd$ACW))
    }
    if (identical(se_m, "eq4")) {
      se <- one(fit$sd$ACW.final)
      se_desc <- if (fit$borrowed) "the paper's Eq. (4) influence-function variance (share of external controls kept in place of the package's 1); selection treated as fixed"
                 else "no external control kept: the trial-only AIPW standard error"
      boot_note <- NULL
    } else {
      set.seed(execution$seed)
      bf <- srec_capture(e$srec_bc_boot(rt, ec, B = B, seed = execution$seed, method = "glm", srec_fun = e$srec_fun))
      bb <- bf$value; boot_w <- bf$warnings
      if (abs(bb$est[["ACW.final"]] - est) > 1e-8 * max(1, abs(est))) stop("srEC bootstrap: point fit differs from the main fit", call. = FALSE)
      se <- unname(bb$se[["ACW.final"]])
      n_ok <- as.integer(bb$B_by_estimator[["ACW.final"]])   # resamples with a finite selective estimate: those enter the SE
      se_desc <- sprintf("bootstrap SD of the selective estimate, %d of %d resamples with an estimate (treated, trial controls and external controls resampled separately; selection redone in each)", n_ok, B)
      boot_note <- list(n_boot = B, n_ok = n_ok, errors = bb$errors)
      if (n_ok < B) srec_warn <- sprintf("srEC bootstrap: %d of %d resamples gave no selective estimate and are left out of the SE (%s)", B - n_ok, B,
        if (length(bb$errors)) paste(unique(bb$errors), collapse = "; ") else "the fit returned no finite ACW.final")
    }
    q <- "mean_difference"
    effect_note <- sprintf("srEC selective estimator (ACW.final): %d of %d external controls borrowed directly (adaptive lasso)", n_b, n_ext)
    engine_fn <- "srEC(method = 'glm') with estimate_hc's Eq. (4) term (codebase/methods/B10_srec/eq4_se)"
  } else {
    hs <- survival_t_star(dataset, estimand)
    ng <- as.integer(params$n_grid %||% 10)
    if (ng < 2) stop("srEC n_grid must be at least 2", call. = FALSE)
    B <- as.integer(params$n_boot %||% 50)
    if (B < 2) stop("srEC n_boot must be at least 2", call. = FALSE)
    tm <- recs$time; ev <- recs$event
    # t* within the current trial's follow-up, as PSKM: the shorter of the two arms' longest follow-up in the records
    mf <- min(max(tm[cur & A == 1]), max(tm[cur & A == 0]))
    if (hs$value > mf)
      stop(sprintf("srEC: t* = %g is beyond the follow-up of the current trial (the shorter of the two arms' longest follow-up is %.4g): the survival curves are not estimated there", hs$value, mf), call. = FALSE)
    if (utils::packageVersion("SelectiveIntegrative") < "2.0.1")
      stop("srEC survival needs SelectiveIntegrative 2.0.1, the Studio's snapshot (codebase/packages/SelectiveIntegrative_Gaochenyin: Cox risk with reference = 'zero', as its baseline hazard); 2.0 is installed: run renv::restore() in engines/", call. = FALSE)
    # srEC_Surv multiplies its augmentation term by the gap between consecutive follow-up times, so its result depends on
    # the time unit. The package's formula is kept (removing that factor gave a larger SD and selective bias in simulation,
    # B10 README); the time is given to it in units of t* (t* = 1) and the RMST converted back, so the result is the same
    # whatever unit the data use.
    u <- hs$value
    k_unit <- seq_len(ng) / ng; k_unit[ng] <- 1             # grid t* * (1..n_grid) / n_grid, last point exactly t*
    yu <- tm / u
    # The times and the grid are divided by t* separately, so a time equal to a grid point in the data's unit could land
    # a rounding error to either side of it (a tied death moved across the grid point, or the earliest time just after
    # the first grid point). Times within SREC_TIME_TOL (survival.py) of a grid point are put on it.
    for (g in k_unit) yu[abs(yu - g) <= 1e-9] <- g
    # srEC_Surv looks up the baseline cumulative hazard with findInterval(k_grid, times); a grid point before the earliest
    # follow-up time gives index 0 and the fit fails (subscript out of bounds). Refused here, in the units the package
    # gets, as the planning checks (survival.srec_survival_issues); a bootstrap resample where this happens is counted and
    # reported by srec_surv_boot().
    if (k_unit[1] < min(yu))
      stop(sprintf("srEC: the first time-grid point t*/n_grid = %.4g is before the earliest follow-up time in the data (%.4g); use a larger t* or a smaller n_grid", u / ng, min(tm)), call. = FALSE)
    # Covariates centred at their mean over trial and external records: with reference = 'zero' (2.0.1) the Cox risk is
    # exp(x'beta) at the covariates as given, which overflows when they are far from 0 (a year 2020 with a coefficient
    # 0.4 is exp(808)). The result is the same either way (test-srec.R: x1 + 60 and x1 + 2000).
    Xc <- sweep(X, 2, colMeans(X))
    rt <- data.frame(Y = yu[cur], D = ev[cur], Xc[cur, , drop = FALSE], A = A[cur])
    ec <- data.frame(Y = yu[!cur], D = ev[!cur], Xc[!cur, , drop = FALSE])
    xs <- colnames(X)
    bb <- e$srec_surv_boot(rt, ec, k_grid = k_unit, X.pred.R = xs, X.pred.A = xs, X.pred.c = xs, X.pred.f = c("A", xs),
                           B = B, level = level, seed = execution$seed)
    bb$est <- bb$est * u; bb$se <- bb$se * u                # RMST back in the data's time unit
    point_w <- bb$point_warnings; boot_w <- bb$boot_warnings
    est <- unname(bb$est[["adapt"]]); se <- unname(bb$se[["adapt"]]); n_b <- bb$n_borrowed
    aipw <- c(est = unname(bb$est[["aipw"]]), se = unname(bb$se[["aipw"]]))
    acw <- c(est = unname(bb$est[["acw"]]), se = unname(bb$se[["acw"]]))
    se_desc <- sprintf("bootstrap SD, %d of %d resamples fitted (trial and external controls resampled separately; selection redone in each)", bb$boot_ok, B)
    boot_note <- list(n_boot = B, n_ok = bb$boot_ok, errors = bb$errors)
    if (bb$boot_ok < B) srec_warn <- sprintf("srEC bootstrap: %d of %d resamples failed and are left out of the SE (%s)", B - bb$boot_ok, B,
      if (length(bb$errors)) paste(sprintf("%s: %d", names(bb$errors), unlist(bb$errors)), collapse = "; ") else "the fit returned no estimate")
    q <- "rmst_difference"
    effect_note <- sprintf("srEC_Surv selective estimator (aipcw_lasso): RMST difference at t* = %g, trapezoid rule on %d equal steps, time given to the package in units of t*; %d of %d external controls borrowed directly", hs$value, ng, n_b, n_ext)
    engine_fn <- "srEC_Surv + bootstrap (codebase/methods/B10_srec/boot)"
  }
  if (!is.finite(est) || !is.finite(se) || se <= 0) stop("srEC returned no finite estimate or standard error", call. = FALSE)
  estimates <- stats::setNames(list(list(estimate = est, se = se, se_method = se_desc,
    interval = list(type = "wald_confidence", level = level, lower = est - z * se, upper = est + z * se),
    basis = "estimating_equation", note = effect_note)), q)
  warns <- c(srec_warn, srec_warning_lines(point_w, boot_w))
  # an arm of the current trial without events (edge sweep 2026-12-20): the RMST difference stays finite and close to
  # PSKM's, but the Cox models inside srEC have no event in that arm, so this comes first (a warning, not a refusal)
  if (is_survival(dataset)) {
    cols <- dataset$participant_level$columns
    cur <- recs$df[[cols$source]] == "current"; arm <- recs$df[[cols$arm]]
    zero <- c(treatment = sum(recs$event[cur & arm == "treatment"]), control = sum(recs$event[cur & arm == "control"])) == 0
    if (any(zero))
      warns <- c(sprintf("srEC: the current %s %s 0 events: the Cox models inside srEC have no event there (a coefficient may diverge); the RMST difference stays finite, read it with care",
                         paste(names(zero)[zero], collapse = " and "), if (sum(zero) > 1) "arms have" else "arm has"), warns)
  }
  if (isTRUE(recs$n_beyond > 0))
    warns <- c(warns, sprintf("srEC: %d record(s) are followed beyond the last time break %g; srEC keeps their own follow-up in its event and censoring models (the estimate uses times up to t* only)", recs$n_beyond, recs$last_break))
  fdec <- list()
  for (r in rules) {
    if (!identical(r$quantity, q)) { warns <- c(warns, sprintf("srEC reports only %s: decision rule '%s' on %s not evaluated", q, r$name, r$quantity)); next }
    zz <- (est - r$threshold) / se
    p <- if (identical(r$direction, "greater")) stats::pnorm(zz, lower.tail = FALSE) else stats::pnorm(zz)
    fdec[[length(fdec) + 1]] <- list(name = r$name, quantity = r$quantity, direction = r$direction, threshold = r$threshold,
                                     p_value = p, statistic = zz, test = "one-sided Wald z-test")
  }
  diag <- list(n_external = n_ext, n_borrowed = n_b,
               trial_only_aipw = list(estimate = unname(aipw["est"]), se = unname(aipw["se"])),
               full_borrowing_acw = list(estimate = unname(acw["est"]), se = unname(acw["se"])))
  diag$bootstrap <- boot_note
  out <- list(estimates = estimates, decision_probabilities = list(), frequentist_decisions = fdec,
    borrowing = list(
      weight = list(value = n_b, definition = "selected_external_count",
                    note = sprintf("%d of %d external controls borrowed directly: the adaptive lasso sets their bias term to zero, so they enter the effect estimate. %s", n_b, n_ext,
                                   if (is_survival(dataset)) "Every record, borrowed or not, enters the trial-membership model and the Cox models for events and for censoring (one model each on trial and external records, with a source term); the propensity score uses the trial records. The selective estimate reuses these fits and adds one model, fitted on the external records: which of them are borrowed, given the covariates"
                                   else "Every external record, borrowed or not, enters the calibration weights and the external outcome model (fitted on the external records only); the trial outcome model and the propensity score use the trial records")),
      prior_description = sprintf("srEC: trial-only AIPW augmented with the external controls whose estimated bias is zero (adaptive lasso); covariates %s; glm / Cox nuisance models", paste(labels, collapse = ", ")),
      conflict_diagnostics = diag),
    warnings = warns,
    engine = engine_meta("SelectiveIntegrative", "SelectiveIntegrative", engine_fn))
  if (is_survival(dataset))
    out$survival <- list(t_star = hs$value, t_star_source = hs$source, time_breaks = surv_breaks(dataset),
                         log_hr = list(computed = FALSE, label = "marginal", definition = "srEC_Surv estimates no hazard ratio"))
  out
}
