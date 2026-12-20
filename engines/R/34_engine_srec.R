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

# The records srEC needs: survival records are checked here (pl_issues covers binary and continuous only).
srec_records <- function(dataset) {
  cols <- dataset$participant_level$columns
  labels <- unlist(cols$covariates)
  if (!length(labels)) stop("srEC needs at least one covariate in the participant-level records", call. = FALSE)
  if (!length(dataset$historical %||% list())) stop("srEC needs external (historical) controls", call. = FALSE)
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
  list(df = df, labels = labels, time = tm, event = ev)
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

  if (is_continuous(dataset)) {
    se_m <- params$se_method %||% "eq4"
    if (!(se_m %in% c("eq4", "bootstrap"))) stop("srEC se_method must be 'eq4' or 'bootstrap'", call. = FALSE)
    B <- as.integer(params$n_boot %||% 100)
    if (identical(se_m, "bootstrap") && B < 2) stop("srEC n_boot must be at least 2", call. = FALSE)
    Y <- recs$y
    rt <- list(X = cbind(1, X[cur, , drop = FALSE]), A = A[cur], Y = Y[cur])
    ec <- list(X = cbind(1, X[!cur, , drop = FALSE]), Y = Y[!cur])
    fit <- suppressWarnings(e$srec_eq4_finish(e$srec_fun(data_rt = rt, data_ec = list(list(X = ec$X, A = 0, Y = ec$Y)), method = "glm")))
    one <- function(v) { v <- unname(as.numeric(unlist(v))); if (length(v) && is.finite(v[1])) v[1] else NA_real_ }
    est <- one(fit$est$ACW.final); n_b <- fit$n_borrowed
    aipw <- c(est = one(fit$est$AIPW), se = one(fit$sd$AIPW))
    acw <- c(est = one(fit$est$ACW), se = one(fit$sd$ACW))
    if (identical(se_m, "eq4")) {
      se <- one(fit$sd$ACW.final)
      se_desc <- if (fit$borrowed) "the paper's Eq. (4) influence-function variance (share of external controls kept in place of the package's 1); selection treated as fixed"
                 else "no external control kept: the trial-only AIPW standard error"
      boot_note <- NULL
    } else {
      set.seed(execution$seed)
      bb <- suppressWarnings(e$srec_bc_boot(rt, ec, B = B, seed = execution$seed, method = "glm", srec_fun = e$srec_fun))
      if (abs(bb$est[["ACW.final"]] - est) > 1e-8 * max(1, abs(est))) stop("srEC bootstrap: point fit differs from the main fit", call. = FALSE)
      se <- unname(bb$se[["ACW.final"]])
      se_desc <- sprintf("bootstrap SD of the selective estimate, %d of %d resamples fitted (treated, trial controls and external controls resampled separately; selection redone in each)", bb$B_ok, B)
      boot_note <- list(n_boot = B, n_ok = bb$B_ok, errors = bb$errors)
    }
    q <- "mean_difference"
    effect_note <- sprintf("srEC selective estimator (ACW.final): %d of %d external controls kept by the adaptive lasso", n_b, n_ext)
    engine_fn <- "srEC(method = 'glm') with estimate_hc's Eq. (4) term (codebase/methods/B10_srec/eq4_se)"
  } else {
    hs <- survival_t_star(dataset, estimand)
    ng <- as.integer(params$n_grid %||% 10)
    if (ng < 2) stop("srEC n_grid must be at least 2", call. = FALSE)
    B <- as.integer(params$n_boot %||% 50)
    if (B < 2) stop("srEC n_boot must be at least 2", call. = FALSE)
    k_grid <- hs$value * seq_len(ng) / ng
    tm <- recs$time; ev <- recs$event
    rt <- data.frame(Y = tm[cur], D = ev[cur], X[cur, , drop = FALSE], A = A[cur])
    ec <- data.frame(Y = tm[!cur], D = ev[!cur], X[!cur, , drop = FALSE])
    xs <- colnames(X)
    bb <- e$srec_surv_boot(rt, ec, k_grid = k_grid, X.pred.R = xs, X.pred.A = xs, X.pred.c = xs, X.pred.f = c("A", xs),
                           B = B, level = level, seed = execution$seed)
    est <- unname(bb$est[["adapt"]]); se <- unname(bb$se[["adapt"]]); n_b <- bb$n_borrowed
    aipw <- c(est = unname(bb$est[["aipw"]]), se = unname(bb$se[["aipw"]]))
    acw <- c(est = unname(bb$est[["acw"]]), se = unname(bb$se[["acw"]]))
    se_desc <- sprintf("bootstrap SD, %d of %d resamples fitted (trial and external controls resampled separately; selection redone in each)", bb$boot_ok, B)
    boot_note <- list(n_boot = B, n_ok = bb$boot_ok)
    q <- "rmst_difference"
    effect_note <- sprintf("srEC_Surv selective estimator (aipcw_lasso): RMST difference at t* = %g, trapezoid rule on %d equal steps; %d of %d external controls kept", hs$value, ng, n_b, n_ext)
    engine_fn <- "srEC_Surv + bootstrap (codebase/methods/B10_srec/boot)"
  }
  if (!is.finite(est) || !is.finite(se) || se <= 0) stop("srEC returned no finite estimate or standard error", call. = FALSE)
  estimates <- stats::setNames(list(list(estimate = est, se = se, se_method = se_desc,
    interval = list(type = "wald_confidence", level = level, lower = est - z * se, upper = est + z * se),
    basis = "estimating_equation", note = effect_note)), q)
  warns <- character()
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
                    note = sprintf("%d of %d external controls kept by srEC's adaptive lasso (bias term set to zero); the others are not used", n_b, n_ext)),
      prior_description = sprintf("srEC: trial-only AIPW augmented with the external controls whose estimated bias is zero (adaptive lasso); covariates %s; glm / Cox nuisance models", paste(labels, collapse = ", ")),
      conflict_diagnostics = diag),
    warnings = warns,
    engine = engine_meta("SelectiveIntegrative", "SelectiveIntegrative", engine_fn))
  if (is_survival(dataset))
    out$survival <- list(t_star = hs$value, t_star_source = hs$source, time_breaks = surv_breaks(dataset),
                         log_hr = list(computed = FALSE, label = "marginal", definition = "srEC_Surv estimates no hazard ratio"))
  out
}
