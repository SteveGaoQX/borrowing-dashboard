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
  if (is_continuous(dataset) || is_survival(dataset))
    stop("PS commensurate prior: binary outcomes only (the paper has the binary model only)", call. = FALSE)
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
             n_current = sum(fr$grp == 1L), n_external = sum(fr$grp == 0L), warnings = character(),
             note = sprintf("participant-level records: %d current-trial patients and %d external controls; external controls %s",
                            sum(fr$grp == 1L), sum(fr$grp == 0L), if (route == "weighting") "weighted by the propensity score" else "matched on the propensity score"))
  pr <- commensurate_params(list(tau_prior = params$tau_prior %||% PS_COMMENSURATE_DEFAULTS$tau_prior,
                                 baseline_prior = params$baseline_prior %||% PS_COMMENSURATE_DEFAULTS$baseline_prior,
                                 trt_prior = params$trt_prior %||% PS_COMMENSURATE_DEFAULTS$trt_prior,
                                 adjust = FALSE, mcmc = params$mcmc))
  f <- commensurate_psborrow2_fit(dataset, pr, execution, pf = pf, weights = w)
  out <- commensurate_psborrow2_summary(f, dataset, pr, execution, rules)
  ext_w <- w[fr$grp == 0L]
  step1 <- list(route = route, weight_scale = if (route == "weighting") scale,
                external_weight_total = sum(ext_w), external_kish_size = if (sum(ext_w^2) > 0) sum(ext_w)^2 / sum(ext_w^2) else 0,
                external_kept = sum(ext_w > 0), n_external = length(ext_w),
                ps_external = stats::quantile(ps[fr$grp == 0L], c(0, 0.25, 0.5, 0.75, 1), names = FALSE),
                ps_current = stats::quantile(ps[fr$grp == 1L], c(0, 0.25, 0.5, 0.75, 1), names = FALSE),
                smd = ps_commensurate_smd(fr, af$covariates, af$labels, w))
  out$borrowing$conflict_diagnostics$ps_step <- step1
  out$borrowing$prior_description <- paste0(
    sprintf("PS commensurate prior: step 1 %s (propensity score of current-trial membership by logistic regression on %s); step 2 ",
            if (route == "weighting") sprintf("weights e/(1 - e) on the external controls, adding up to %s (%.4g)",
                                              if (scale == "kish") "their Kish effective sample size" else "the number of external controls", sum(ext_w))
            else sprintf("optimal 1:1 matching of all current patients to external controls, %d matched external controls kept", sum(ext_w > 0)),
            paste(af$labels, collapse = ", ")),
    sub(" (conditional on the covariates)", "", out$borrowing$prior_description, fixed = TRUE), "; the outcome model has no covariates (as the paper)")
  out$warnings <- c(out$warnings, f$frame$warnings)
  out$engine <- engine_meta("psborrow2", "psborrow2",
                            sprintf("glm PS -> %s -> create_analysis_obj(borrowing_hierarchical_commensurate, weight_var) + mcmc_sample", route))
  out
}

# Propensity score of current-trial membership (both current arms against the external controls), main effects.
ps_commensurate_ps <- function(fr, covs) {
  x <- as.matrix(fr[covs])
  fit <- suppressWarnings(stats::glm.fit(cbind(1, x), as.numeric(fr$grp == 1L), family = stats::binomial()))
  if (!isTRUE(fit$converged)) stop("PS commensurate prior: the propensity-score logistic regression did not converge (complete separation of current and external patients?)", call. = FALSE)
  as.numeric(fit$fitted.values)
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

# Standardized mean differences of the covariates, current vs external controls, before and after step 1.
ps_commensurate_smd <- function(fr, covs, labels, w) {
  cur <- fr$grp == 1L; ext <- !cur
  lapply(seq_along(covs), function(k) {
    x <- fr[[covs[k]]]
    s <- sqrt((stats::var(x[cur]) + stats::var(x[ext])) / 2)
    mw <- if (sum(w[ext]) > 0) sum(w[ext] * x[ext]) / sum(w[ext]) else NA_real_
    list(name = labels[k], before = (mean(x[cur]) - mean(x[ext])) / s, after = (mean(x[cur]) - mw) / s)
  })
}
