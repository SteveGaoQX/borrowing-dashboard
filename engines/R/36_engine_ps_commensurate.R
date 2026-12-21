# PS commensurate prior (PS_COMMENSURATE; Wang et al. 2022, binary). Step 1, the propensity score of current-trial
# membership (logistic regression on the listed covariates, all current patients against the external controls), brings
# the external controls in either by weighting (default) or by matching; step 2 is psborrow2's hierarchical commensurate
# prior with no covariates in the outcome model, the same wrapper as COMMENSURATE (19_engine_commensurate.R), with each
# external control's log-likelihood multiplied by its weight (psborrow2 weight_var).
#   weighting: w = e / (1 - e) for an external control (e = its PS), rescaled so that the weights add up to the number of
#              external controls (Wang 2022, section 2.2.1), or to their Kish effective sample size (option).
#   matching:  as the authors' code (AugRCT psmatch): optimal 1:1 matching (MatchIt, method "optimal") of all current
#              patients to external controls, then N_E - N_CD of the matched external controls kept at random (seed from
#              the plan); each kept one has weight 1, the others 0.
# Defaults follow the paper: tau ~ Gamma(1, 1) on the precision (sigma^2 ~ IG(1, 1)); external intercept N(0, 100^2).

PS_COMMENSURATE_DEFAULTS <- list(tau_prior = list(dist = "gamma", shape = 1, rate = 1),
                                 baseline_prior = list(dist = "normal", mean = 0, sd = 100),
                                 trt_prior = list(dist = "normal", mean = 0, sd = 100))

engine_ps_commensurate <- function(dataset, params, estimand, execution, rules = list()) {
  need_package("psborrow2")
  if (is_continuous(dataset))
    stop("PS commensurate prior: binary and survival outcomes only (the paper has the binary model; the survival version wraps psborrow2's survival models)", call. = FALSE)
  if (is_survival(dataset)) return(engine_ps_commensurate_survival(dataset, params, estimand, execution, rules))
  route <- params$route %||% "weighting"
  if (!route %in% c("weighting", "matching")) stop("route must be 'weighting' or 'matching'", call. = FALSE)
  scale <- params$weight_scale %||% "n_external"
  if (!scale %in% c("n_external", "kish")) stop("weight_scale must be 'n_external' or 'kish'", call. = FALSE)
  df <- read_participant_level(dataset)
  iss <- pl_issues(dataset, df)
  if (length(iss)) stop(paste(iss, collapse = "; "), call. = FALSE)
  cols <- dataset$participant_level$columns
  if (!length(unlist(cols$covariates)))
    stop("PS commensurate prior needs at least one covariate in the participant-level records (the propensity score is fitted on them)", call. = FALSE)
  mapped <- unlist(cols[intersect(c("id", "source", "arm", "study", "outcome"), names(cols))])
  clash <- intersect(unlist(cols$covariates), mapped)
  if (length(clash))
    stop(sprintf("PS commensurate prior: covariate %s is also a record column (outcome, arm, source, study or id); the propensity score must not be fitted on the outcome or the design columns",
                 paste(clash, collapse = ", ")), call. = FALSE)
  af <- pl_analysis_frame(dataset, df)
  fr <- af$frame
  if (!any(fr$grp == 0L)) stop("PS commensurate prior needs at least one external control", call. = FALSE)
  ps <- ps_commensurate_ps(fr, af$covariates)
  set.seed(execution$seed)
  w <- if (route == "weighting") ps_commensurate_weights(ps, fr$grp, scale) else ps_commensurate_match(fr, af$covariates, execution$seed)
  # step 2: the outcome model has no covariates (as the paper); the frame keeps only outcome, arm and source
  pf <- list(data = data.frame(y = fr$y, trt = as.integer(fr$arm == "treatment"), ext = as.integer(fr$grp == 0L)),
             covariates = character(), labels = character(), source = "participant_level",
             n_current = sum(fr$grp == 1L), n_external = sum(fr$grp == 0L & w > 0), warnings = character(),   # in the fit: weight > 0
             note = sprintf("participant-level records: %d current-trial patients and %d external controls; external controls %s",
                            sum(fr$grp == 1L), sum(fr$grp == 0L), if (route == "weighting") "weighted by the propensity score" else "matched on the propensity score"))
  pr <- commensurate_params(list(tau_prior = params$tau_prior %||% PS_COMMENSURATE_DEFAULTS$tau_prior,
                                 baseline_prior = params$baseline_prior %||% PS_COMMENSURATE_DEFAULTS$baseline_prior,
                                 trt_prior = params$trt_prior %||% PS_COMMENSURATE_DEFAULTS$trt_prior,
                                 adjust = FALSE, mcmc = params$mcmc))
  f <- commensurate_psborrow2_fit(dataset, pr, execution, pf = pf, weights = w)
  out <- commensurate_psborrow2_summary(f, dataset, pr, execution, rules)
  ext_w <- w[fr$grp == 0L]
  # the propensity-score diagnostics in the structure Studio's balance and overlap checks read (as PS-SAM and ADJ_REG)
  out$borrowing$ps_diagnostics <- ps_commensurate_diagnostics(fr, af$covariates, af$labels, ps, w, route, scale)
  out$borrowing$conflict_diagnostics$n_external_cohort <- sum(fr$grp == 0L)   # all external controls with records; n_external_pooled = those with weight > 0
  out$borrowing$prior_description <- paste0(
    sprintf("PS commensurate prior: step 1 %s (propensity score of current-trial membership by logistic regression on %s); step 2 ",
            if (route == "weighting") sprintf("weights e/(1 - e) on the external controls, adding up to %s (%.4g)",
                                              if (scale == "kish") "their Kish effective sample size" else "the number of external controls", sum(ext_w))
            else sprintf("optimal 1:1 matching of all current patients to external controls, %d matched external controls kept", sum(ext_w > 0)),
            paste(af$labels, collapse = ", ")),
    sub(" (conditional on the covariates)", "", out$borrowing$prior_description, fixed = TRUE), "; the outcome model has no covariates (as the paper)")
  out$warnings <- c(f$frame$warnings, mcmc_warnings(f$diag), out$borrowing$ps_diagnostics$flags)
  out$n_draws <- f$diag$draws_retained   # the draws actually kept, not execution$n_draws
  out$engine <- engine_meta("psborrow2", "psborrow2",
                            sprintf("glm PS -> %s -> create_analysis_obj(borrowing_hierarchical_commensurate, weight_var) + mcmc_sample", route))
  out
}

# Propensity score of current-trial membership (both current arms against the external controls), main effects.
# Refused before the PS is used: no convergence, non-finite coefficients, or (quasi-)complete separation, which
# glm.fit can report as converged: the PS ranges of current and external patients do not overlap, or fitted values
# sit at 0 or 1. Weights normalised to a fixed total would otherwise borrow fully from external controls with no overlap.
ps_commensurate_ps <- function(fr, covs) {
  x <- as.matrix(fr[covs]); cur <- fr$grp == 1L
  fit <- suppressWarnings(stats::glm.fit(cbind(1, x), as.numeric(cur), family = stats::binomial()))
  ps <- as.numeric(fit$fitted.values)
  if (!isTRUE(fit$converged) || any(!is.finite(fit$coefficients[!is.na(fit$coefficients)])))
    stop("PS commensurate prior: the propensity-score logistic regression did not converge", call. = FALSE)
  eps <- 1e-8
  # everyone sharing one PS (a constant covariate leaves only the intercept) is full overlap; otherwise ranges that
  # only touch at an endpoint are quasi-complete separation (a subgroup with no external patients) and are refused
  same <- diff(range(ps)) <= 1e-12
  apart <- !same && (max(ps[!cur]) <= min(ps[cur]) || max(ps[cur]) <= min(ps[!cur]))
  if (apart || any(ps < eps | ps > 1 - eps))
    stop("PS commensurate prior: the covariates separate current and external patients (the propensity scores of the two groups do not overlap, or some are 0 or 1), so the external controls cannot be weighted or matched to the current patients",
         call. = FALSE)
  ps
}

# External weights e / (1 - e), rescaled to add up to the number of external controls (Wang 2022, 2.2.1) or to their Kish
# effective sample size; current patients 1.
ps_commensurate_weights <- function(ps, grp, scale) {
  ext <- grp == 0L
  r <- ps[ext] / (1 - ps[ext])
  target <- if (scale == "kish") sum(r)^2 / sum(r^2) else sum(ext)
  w <- rep(1, length(ps)); w[ext] <- r * target / sum(r)
  w
}

# The authors' matching (AugRCT psmatch): optimal 1:1 matching of all current patients to external controls on the
# propensity score (MatchIt, distance "glm"), then N_E - N_CD of the matched external controls kept at random.
ps_commensurate_match <- function(fr, covs, seed) {
  need_package("MatchIt"); need_package("optmatch")
  d <- data.frame(cur = as.integer(fr$grp == 1L), fr[covs])
  n_e <- sum(fr$grp == 1L & fr$arm == "treatment"); n_cd <- sum(fr$grp == 1L & fr$arm == "control")
  keep_n <- n_e - n_cd
  if (keep_n <= 0) stop(sprintf("PS commensurate prior (matching): the current trial has %d treated and %d controls, so N_E - N_CD = %d external controls are kept (the authors' rule): nothing to borrow. Use the weighting route", n_e, n_cd, keep_n), call. = FALSE)
  if (sum(d$cur == 0L) < sum(d$cur == 1L))
    stop(sprintf("PS commensurate prior (matching): %d current patients but only %d external controls; 1:1 matching of every current patient needs at least as many external controls. Use the weighting route",
                 sum(d$cur == 1L), sum(d$cur == 0L)), call. = FALSE)
  m <- MatchIt::matchit(stats::reformulate(covs, "cur"), data = d, method = "optimal", distance = "glm", ratio = 1)
  matched_ext <- which(d$cur == 0L & m$weights > 0)
  set.seed(seed)
  kept <- if (length(matched_ext) > keep_n) sort(sample(matched_ext, keep_n)) else matched_ext
  w <- as.numeric(d$cur == 1L); w[kept] <- 1
  w
}

# Propensity-score diagnostics in the shared structure (borrowing.ps_diagnostics): PS model, what was kept, the weights,
# standardized mean differences (external - current) / pooled sd before and after step 1 (after = the weighted, or for
# matching the kept, external controls), a PS histogram and the thresholds Studio's checks use.
ps_commensurate_diagnostics <- function(fr, covs, labels, ps, w, route, scale) {
  cur <- fr$grp == 1L; ext <- !cur; cc <- cur & fr$arm == "control"; ct <- cur & fr$arm == "treatment"
  we <- w[ext]; kept <- ext & w > 0
  thr <- PSCL_THRESHOLDS
  smd <- lapply(seq_along(covs), function(k) {
    x <- fr[[covs[k]]]; s <- sqrt((stats::var(x[cur]) + stats::var(x[ext])) / 2)
    if (!is.finite(s) || s == 0) s <- NA_real_
    list(covariate = unname(labels[k]), before = (mean(x[ext]) - mean(x[cur])) / s,
         after_weighting = if (sum(we) > 0) (sum(we * x[ext]) / sum(we) - mean(x[cur])) / s else NA_real_)
  })
  flags <- character()
  bad <- Filter(function(r) is.finite(r$after_weighting) && abs(r$after_weighting) > thr$abs_smd, smd)
  if (length(bad)) flags <- sprintf("residual imbalance after PS %s: %s (|SMD| > %.1f)", if (route == "weighting") "weighting" else "matching",
                                    paste(vapply(bad, function(r) sprintf("%s %.2f", r$covariate, r$after_weighting), ""), collapse = ", "), thr$abs_smd)
  br <- seq(0, 1, by = 0.05); h <- function(m) as.integer(graphics::hist(ps[m], breaks = br, plot = FALSE)$counts)
  kish <- if (sum(we^2) > 0) sum(we)^2 / sum(we^2) else 0
  list(route = route,
       ps_model = sprintf("logistic regression of current-trial membership on %s, main effects, all %d current and %d external records",
                          paste(unname(labels), collapse = ", "), sum(cur), sum(ext)),
       trimming = list(n_external = sum(ext), n_trimmed = 0L, n_retained = sum(kept),
                       note = if (route == "weighting") "no trimming: every external control keeps its weight"
                              else sprintf("matching keeps %d matched external controls (N_E - N_CD); the others are not used, which is the design, not a trimming for poor overlap", sum(kept))),
       weighting = list(definition = if (route == "weighting") sprintf("external weight = e / (1 - e), rescaled to add up to %s", if (scale == "kish") "the Kish effective sample size" else "the number of external controls")
                                     else "external weight 1 for each kept matched control, 0 otherwise",
                        weight_scale = if (route == "weighting") scale, weight_total = sum(we), kish_ess = kish,
                        n_external = sum(ext), n_kept = sum(kept),
                        max_rescaled_weight = max(we), weight_ratio_max_min = if (min(we[we > 0]) > 0) max(we) / min(we[we > 0]) else NA_real_),
       smd = list(definition = "(external mean - current mean) / sqrt((var_current + var_external) / 2) over all current participants; after_weighting uses the PS-weighted (weighting) or the kept (matching) external controls",
                  reference = "all current participants", after_label = if (route == "weighting") "after PS weighting" else "after PS matching",
                  rows = smd),
       ps_histogram = c(list(breaks = br, current_control = h(cc), current_treatment = h(ct), external_retained = h(kept)),
                        if (route == "matching") list(external_not_kept = h(ext & !kept))),
       overlap = list(ps_current_range = range(ps[cur]), ps_external_range = range(ps[ext]),
                      n_external_outside_current_range = sum(ext & (ps < min(ps[cur]) | ps > max(ps[cur])))),
       thresholds = thr, flags = flags)
}
