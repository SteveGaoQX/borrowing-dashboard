# Power priors in regression form with hdbayes (Alt, Chen, Carvalho, Ibrahim; CRAN 0.2.0), the default engine of
# PP_FIXED 2.0 (binary and continuous) and NPP 2.0 (continuous); docs/design/POWER_PRIOR_HDBAYES.md.
#
# Both fit one row per patient (patient_frame(..., by_study = TRUE), 05_wrapper_helpers.R): the participant-level
# records with their covariates when the dataset has usable ones, otherwise rows rebuilt from the summary data without
# covariates (binary: one row per patient from the counts; continuous: pseudo-patients with each arm's and each
# historical study's exact mean and sd). Linear predictor: intercept + beta_trt x treatment + covariate slopes. External
# rows are controls (trt = 0), so only the current trial has treated patients; the intercept, the covariate slopes and
# (continuous) the variance are shared by current and external patients, and through them the external data also move
# the treatment coefficient. Each historical
# study is its own data set with its own discount a0_h.
#   PP_FIXED: hdbayes glm.pp. Binary: logistic; continuous: gaussian with one variance shared by current and external
#     patients, estimated. Fixed a0_h, one per historical study.
#   NPP (continuous): hdbayes lm.npp, the normal linear model with the exact normalizing constant (normal-inverse-gamma
#     conjugacy) and one variance shared by current and external patients; a0_h ~ Beta(a, b), independent per study.
# hdbayes' Stan programs: the executables built when hdbayes was installed, else compiled once into the shared CmdStan
# cache (pp_hdbayes_model).
# We call them the way glm.pp() and lm.npp() do, keeping the CmdStan fit so the shared helpers can check every chain,
# read the sampler diagnostics and remove the CSV files: glm.pp's own data builder (hdbayes:::get.stan.data.pp) and,
# for lm.npp, the same data built here (npp_lm_standat) because lm.npp() fails when a column of the design is zero in a
# historical data set, which the treatment flag always is (the fix is described there).
#
# Units and priors. Continuous fits run on y / s with s = sigma_ref (the current-control sd) and the draws are scaled
# back, so hdbayes' default priors are unit-free: intercept ~ N(m0 / s, (s0 / s)^2) from the plan's control_vague_prior
# N(m0, s0^2) (hdbayes' own default N(0, 10^2) is centred at 0, which in outcome units is a real statement when the
# outcome's mean is far from 0); treatment and slopes ~ N(0, 10^2) (hdbayes' default); glm.pp: variance ~ half-normal
# (0, 10^2) (hdbayes' default; in units of sigma_ref^2); lm.npp: beta | variance ~ N(mean, variance x sd^2) and variance ~
# inverse-gamma(2.1, 1.1) (hdbayes' defaults, the latter in units of sigma_ref^2). Binary: every coefficient ~ N(0, 10^2)
# on the logit scale (hdbayes' default), so the control rate's no-borrowing prior is logit-normal, not the plan's Beta.
# Covariates enter centred and divided by their sd over the records used (the current trial and, for PP_FIXED, the
# studies with a0 > 0), so the slope prior N(0, 10^2) is per covariate
# sd and the intercept is the control value at the covariate means.
#
# Output as COMMENSURATE 2.0: control and treatment means (binary: rates) and their difference averaged over all
# current-trial participants draw by draw (gcomp_draws; without covariates plogis(alpha) / alpha and plogis(alpha + beta)
# / alpha + beta); decision probabilities from the draws with MCMC standard errors; sampler diagnostics.

# ---- settings -------------------------------------------------------------------------------------------------------
pp_hdbayes_mcmc <- function(mc) {
  mc <- mc %||% list()
  out <- list(chains = as.integer(mc$chains %||% 4), iter = as.integer(mc$iter %||% 3000), warmup = as.integer(mc$warmup %||% 1000),
              adapt_delta = as.numeric(mc$adapt_delta %||% 0.95), max_treedepth = as.integer(mc$max_treedepth %||% 10))
  if (!(out$chains >= 1 && out$warmup >= 0 && out$iter > out$warmup)) stop("mcmc: need chains >= 1 and iter > warmup >= 0 (iter counts warmup)", call. = FALSE)
  if (!(out$adapt_delta > 0 && out$adapt_delta < 1)) stop("mcmc: adapt_delta must lie in (0, 1)", call. = FALSE)
  out
}

pp_hdbayes_adjust <- function(params) {
  adj <- params$adjust %||% TRUE
  if (!is.logical(adj) || length(adj) != 1 || is.na(adj)) stop("adjust must be true or false", call. = FALSE)
  adj
}

# a0 as one value per historical study (a scalar is repeated), each in [0, 1]
pp_hdbayes_a0 <- function(a0, H) {
  if (is.null(a0)) stop("PP_FIXED requires params$a0", call. = FALSE)
  a0 <- as.numeric(unlist(a0))
  if (!length(a0) || any(!is.finite(a0)) || any(a0 < 0 | a0 > 1)) stop("a0 must lie in [0, 1]", call. = FALSE)
  if (length(a0) == 1) rep(a0, H) else if (length(a0) == H) a0 else stop("a0 must be a scalar or have one value per historical study", call. = FALSE)
}

# The engine each method runs when the configuration names none: hdbayes for PP_FIXED (every endpoint) and NPP
# (continuous, survival); quadrature for binary NPP. Survival fits go through engine_power_prior_survival()
# (35_engine_power_prior_survival.R); this file holds the binary and continuous ones.
pp_default_engine <- function(method_id, dataset) {
  if (identical(method_id, "PP_FIXED")) return("hdbayes")
  if (identical(method_id, "NPP")) return(if (identical(endpoint_type(dataset), "binary")) "quadrature" else "hdbayes")
  stop("pp_default_engine: PP_FIXED or NPP", call. = FALSE)
}

# ---- data -------------------------------------------------------------------------------------------------------------
# The patients as hdbayes data sets: current trial first, then one per historical study (`by_study`) or all external
# controls together (one common a0). Returns the data list, the formula, the standardisation of the covariates and of
# the outcome, and the patient frame. `a0` (PP_FIXED, one value per historical study): the covariates are centred and
# scaled over the current trial and the studies with a0 > 0 only, so a study with a0 = 0 changes nothing, the same fit
# as leaving it out (its likelihood to the power 0 already contributes nothing).
pp_hdbayes_data <- function(dataset, adjust, by_study, label, a0 = NULL) {
  cont <- is_continuous(dataset)
  pf <- patient_frame(dataset, adjust, by_study)
  d <- pf$data
  if (!any(d$ext == 1L)) stop(sprintf("%s needs at least one external control", label), call. = FALSE)
  used <- if (is.null(a0)) rep(TRUE, nrow(d)) else if (by_study) d$ext == 0L | a0[pmax(d$study, 1L)] > 0 else d$ext == 0L | a0[1] > 0
  if (!by_study) d$study <- d$ext
  K <- length(pf$covariates)
  s <- 1
  if (cont) {
    s <- suppressWarnings(as.numeric(sigma_ref(dataset)))
    if (!length(s) || !is.finite(s) || s <= 0) s <- stats::sd(d$y[d$ext == 0L])          # current-trial sd when the control sd is 0
    if (!is.finite(s) || s <= 0) s <- 1
  }
  mk <- sdk <- numeric()
  if (K) {
    X <- as.matrix(d[pf$covariates])
    sdk <- apply(X[used, , drop = FALSE], 2, stats::sd); mk <- colMeans(X[used, , drop = FALSE])
    flat <- !is.finite(sdk) | sdk <= 0
    if (any(flat))
      stop(sprintf("covariate(s) %s take one value in every record used, so their slopes cannot be estimated; leave them out of participant_level.covariates",
                   paste(pf$labels[flat], collapse = ", ")), call. = FALSE)
    for (k in seq_len(K)) d[[pf$covariates[k]]] <- (X[, k] - mk[k]) / sdk[k]
  }
  d$y <- if (cont) as.numeric(d$y) / s else as.integer(d$y)
  cols <- c("y", "trt", pf$covariates)
  studies <- sort(unique(d$study[d$ext == 1L]))      # a historical study without patients (n = 0) drops out
  data.list <- c(list(d[d$study == 0L, cols, drop = FALSE]), lapply(studies, function(h) d[d$study == h, cols, drop = FALSE]))
  formula <- stats::as.formula(paste("y ~ trt", if (K) paste("+", paste(pf$covariates, collapse = " + ")) else ""))
  list(data.list = data.list, formula = formula, studies = studies, frame = pf, s = s, cov_mean = mk, cov_sd = sdk,
       Zcur = if (K) as.matrix(d[d$ext == 0L, pf$covariates, drop = FALSE]) else NULL,
       n_by_study = vapply(data.list[-1], nrow, integer(1)))
}

# Prior mean and sd of each coefficient (intercept, trt, slopes) on the fitted scale: hdbayes' default N(0, 10^2) except
# the continuous intercept, which takes the plan's control_vague_prior in units of s.
pp_hdbayes_beta_prior <- function(dataset, estimand, p, s) {
  mean <- rep(0, p); sd <- rep(10, p)
  if (is_continuous(dataset)) {
    v <- need_normal_prior(estimand$control_vague_prior, "estimand.control_vague_prior")
    mean[1] <- v$mean / s; sd[1] <- v$sd / s
  }
  list(mean = mean, sd = sd)
}

# lm.npp's Stan data (hdbayes 0.2.0, R/lm_npp.R), built the same way with one change: lm() returns NA for a coefficient
# whose column is zero in a historical data set (the treatment flag always is), and lm.npp() then stops ("Variable
# 'hist_mle' has NA values"). The Stan program uses the historical data only through X0'X0, X0'X0 betahat0 = X0'y0,
# y0'y0 and n0, and lm()'s pivoted solution with the aliased coefficients set to 0 solves the normal equations
# X0'X0 b = X0'y0, so it gives exactly the same model.
npp_lm_standat <- function(formula, data.list, beta.mean, beta.sd, a0.shape1, a0.shape2, sigmasq.shape = 2.1, sigmasq.scale = 1.1) {
  hdbayes:::data.checks(formula, stats::gaussian("identity"), data.list, NULL)
  res <- hdbayes:::stack.data(formula = formula, data.list = data.list)
  y <- res$y; X <- res$X; st <- res$start.index; en <- res$end.index
  p <- ncol(X); K <- length(data.list) - 1
  hist_mle <- matrix(NA_real_, p, K); hist_prec <- array(NA_real_, c(K, p, p)); sumy0sq <- numeric(K)
  for (k in seq_len(K)) {
    idx <- st[1 + k]:en[1 + k]
    X0 <- X[idx, , drop = FALSE]; y0 <- y[idx]
    sumy0sq[k] <- sum(y0^2)
    hist_prec[k, , ] <- crossprod(X0)
    b <- suppressWarnings(stats::lm.fit(X0, y0)$coefficients)
    b[is.na(b)] <- 0
    hist_mle[, k] <- as.numeric(b)
  }
  # vectors of length K as 1-d arrays: cmdstanr writes a plain length-1 vector as a scalar, which the precompiled program
  # rejects for vector[K] with K = 1 (lm.npp() itself fails that way with one historical study)
  vecK <- function(x) array(as.numeric(x), dim = K)
  list(K = K, n = en[1], n0s = vecK(1 + en[-1] - st[-1]), p = p, y = y[st[1]:en[1]],
       X = X[st[1]:en[1], , drop = FALSE], hist_prec = hist_prec, hist_mle = hist_mle, sumy0sq = vecK(sumy0sq),
       mean_beta = beta.mean, cov_beta = diag(beta.sd^2, nrow = p, ncol = p), sigmasq_shape = sigmasq.shape,
       sigmasq_scale = sigmasq.scale, a0_shape1 = a0.shape1, a0_shape2 = a0.shape2, a0_lower = vecK(rep(0, K)), a0_upper = vecK(rep(1, K)))
}

# hdbayes' Stan program `model`: the executable hdbayes built when it was installed, when there is one (a source install
# with CmdStan present); otherwise (a binary install, or a library that is not writable) hdbayes' own .stan file is
# compiled once into the shared CmdStan cache of cmdstan_setup(), under its lock, and reused by later processes.
# instantiate::stan_package_model() would instead compile into the package's own folder, unlocked.
pp_hdbayes_model <- function(cs, model) {
  src <- system.file("bin", "stan", paste0(model, ".stan"), package = "hdbayes")
  if (!nzchar(src)) stop(sprintf("hdbayes %s has no Stan program %s", utils::packageVersion("hdbayes"), model), call. = FALSE)
  exe <- file.path(dirname(src), if (.Platform$OS.type == "windows") paste0(model, ".exe") else model)
  if (file.exists(exe) && file.mtime(exe) >= file.mtime(src)) return(cmdstanr::cmdstan_model(exe_file = exe))
  cmdstan_cached(cs, {
    f <- cmdstanr::write_stan_file(readLines(src, warn = FALSE), dir = cs$cache_dir,
                                   basename = sprintf("hdbayes-%s-%s", utils::packageVersion("hdbayes"), model))
    suppressMessages(cmdstanr::cmdstan_model(f, quiet = TRUE))
  })
}

# Sample one of hdbayes' programs; the fit is checked chain by chain and its files removed by the caller.
pp_hdbayes_sample <- function(model, standat, mc, seed, label) {
  cs <- cmdstan_setup("hdbayes")
  mod <- pp_hdbayes_model(cs, model)
  log <- utils::capture.output(fit <- tryCatch(suppressMessages(
    mod$sample(data = standat, chains = mc$chains, iter_warmup = mc$warmup, iter_sampling = mc$iter - mc$warmup, seed = seed,
               adapt_delta = mc$adapt_delta, max_treedepth = mc$max_treedepth, refresh = 0, show_messages = FALSE)),
    error = function(e) e))
  if (inherits(fit, "error"))
    stop(paste(c(sprintf("%s sampling failed: %s", label, conditionMessage(fit)), utils::tail(log[nzchar(log)], 5)), collapse = "\n"), call. = FALSE)
  list(fit = fit, log = log, cmdstan_version = cs$version)
}

# ---- fit ----------------------------------------------------------------------------------------------------------------
# model "pp": glm.pp with a0 (one value per historical study); "npp": lm.npp with a0_h ~ Beta(a0_prior$a, a0_prior$b).
# Returns the draws in chain order on the outcome scale (alpha = intercept at the covariate means, beta = treatment
# coefficient, G = slopes per covariate sd, sd = outcome sd, a0 = draws x studies for NPP), the data and diagnostics.
pp_hdbayes_fit <- function(dataset, params, estimand, execution, model = c("pp", "npp")) {
  model <- match.arg(model)
  cont <- is_continuous(dataset)
  label <- if (model == "pp") "PP_FIXED" else "NPP"
  if (!cont && model == "npp") stop("the NPP hdbayes engine is for a continuous endpoint; binary NPP runs engine 'quadrature'", call. = FALSE)
  if (is_survival(dataset)) stop(sprintf("%s: survival fits go through engine_power_prior_survival(), not this binary / continuous engine", label), call. = FALSE)
  H <- length(dataset$historical %||% list())
  if (H == 0) stop(sprintf("%s requires at least one historical study", label), call. = FALSE)
  adjust <- pp_hdbayes_adjust(params)
  mc <- pp_hdbayes_mcmc(params$mcmc)
  a0 <- if (model == "pp") pp_hdbayes_a0(params$a0, H) else NULL
  ap <- if (model == "npp") params$a0_prior %||% list(dist = "beta", a = 1, b = 1) else NULL
  if (model == "npp" && !(is.finite(as.numeric(ap$a %||% NA)) && is.finite(as.numeric(ap$b %||% NA)) && ap$a > 0 && ap$b > 0))
    stop("a0_prior must be {dist: beta, a > 0, b > 0}", call. = FALSE)
  # one data set per historical study when the studies' discounts can differ; with one common fixed a0 the external
  # controls form one data set (L_1^a0 x ... x L_H^a0 is the pooled likelihood to the power a0)
  by_study <- H > 1 && (model == "npp" || length(unique(a0)) > 1)
  dd <- pp_hdbayes_data(dataset, adjust, by_study, label, if (model == "pp") a0)
  bp <- pp_hdbayes_beta_prior(dataset, estimand, 2L + length(dd$frame$covariates), dd$s)
  if (model == "pp") {
    a0_fit <- if (by_study) a0[dd$studies] else a0[1]
    fam <- if (cont) stats::gaussian("identity") else stats::binomial("logit")
    standat <- hdbayes:::get.stan.data.pp(formula = dd$formula, family = fam, data.list = dd$data.list, a0.vals = a0_fit,
                                          beta.mean = bp$mean, beta.sd = bp$sd)
    sm <- pp_hdbayes_sample("glm_pp", standat, mc, execution$seed, "hdbayes glm.pp")
  } else {
    standat <- npp_lm_standat(dd$formula, dd$data.list, bp$mean, bp$sd, as.numeric(ap$a), as.numeric(ap$b))
    sm <- pp_hdbayes_sample("lm_npp", standat, mc, execution$seed, "hdbayes lm.npp")
  }
  fit <- sm$fit
  on.exit(cmdstan_remove_files(fit), add = TRUE)
  cmdstan_check_chains(fit, sm$log, sprintf("hdbayes %s sampling", if (model == "pp") "glm.pp" else "lm.npp"))
  p <- standat$p; Kd <- length(dd$data.list) - 1L
  vars <- c(sprintf("beta[%d]", seq_len(p)),
            if (model == "pp" && cont) "dispersion[1]", if (model == "npp") c("sigmasq", sprintf("a0s[%d]", seq_len(Kd))))
  dr <- cmdstan_draws_by_chain(fit, vars)
  s <- dd$s
  K <- length(dd$frame$covariates)
  draws <- list(alpha = dr[["beta[1]"]], beta = dr[["beta[2]"]],
                G = if (K) do.call(cbind, unname(dr[sprintf("beta[%d]", 2L + seq_len(K))])) else NULL,
                sd = if (model == "pp" && cont) sqrt(dr[["dispersion[1]"]]) * s else if (model == "npp") sqrt(dr[["sigmasq"]]) * s,
                a0 = if (model == "npp") do.call(cbind, unname(dr[sprintf("a0s[%d]", seq_len(Kd))])))
  diag <- c(cmdstan_fit_diagnostics(fit, vars), list(cmdstan_version = sm$cmdstan_version),
            if (cont) list(fitted_outcome_unit = sprintf("y / sigma_ref (sigma_ref = %.6g, the current-control sd); draws scaled back", s)))
  list(draws = draws, chains = attr(dr, "chains"), data = dd, a0 = a0, a0_prior = ap, by_study = by_study, prior = bp,
       H = H, model = model, diag = diag)
}

# ---- summary --------------------------------------------------------------------------------------------------------------
pp_hdbayes_summary <- function(f, dataset, estimand, execution, rules = list()) {
  cont <- is_continuous(dataset)
  dd <- f$data; pf <- dd$frame; dr <- f$draws; s <- dd$s; K <- length(pf$covariates)
  g <- gcomp_draws(dr$alpha, dr$beta, dr$G, dd$Zcur, if (cont) "identity" else "logit")
  if (cont) g <- g * s
  q <- if (cont) c("mean_control", "mean_treatment", "mean_difference") else c("p_control", "p_treatment", "risk_difference")
  draws <- setNames(list(g$control, g$treatment, g$difference), q)
  level <- execution$credible_level %||% 0.95
  hc_id <- vapply(dataset$historical, function(h) as.character(h$study_id), character(1))
  hc_n <- vapply(dataset$historical, function(h) as.numeric(h$n), numeric(1))
  labels <- unname(pf$labels)
  cov_rows <- if (K) lapply(seq_len(K), function(k) list(name = labels[k], mean_in_records = unname(dd$cov_mean[k]), sd_in_records = unname(dd$cov_sd[k]),
                                                          prior_sd_per_unit = 10 * s / unname(dd$cov_sd[k]),
                                                          posterior_mean_per_unit = mean(dr$G[, k]) * s / unname(dd$cov_sd[k]))) else NULL
  avg <- sprintf("all %d current-trial participants (both arms)", pf$n_current)
  is_pp <- identical(f$model, "pp")
  if (is_pp) {
    a0 <- f$a0
    # rows actually fitted: a study without rows in the records adds nothing
    ess <- if (f$by_study) sum(a0[dd$studies] * dd$n_by_study) else a0[1] * sum(dd$n_by_study)
    a0_info <- list(a0_by_study = as.list(setNames(a0, hc_id)))
    weight <- list(value = mean(a0), definition = "a0_fixed",
                   note = if (length(unique(a0)) > 1) paste0("per-study a0: ", paste(sprintf("%s=%g", hc_id, a0), collapse = ", ")) else "common a0 for all historical studies")
    ess_note <- "external controls counted at their study's a0 (sum of a0_h x n_h); the initial prior is not counted"
  } else {
    A <- dr$a0
    a0m <- setNames(rep(NA_real_, f$H), hc_id)
    a0m[dd$studies] <- colMeans(A)
    a0_info <- list(a0_posterior_mean_by_study = as.list(a0m),
                    a0_posterior_median_by_study = as.list(setNames(replace(rep(NA_real_, f$H), dd$studies, apply(A, 2, stats::median)), hc_id)),
                    a0_posterior_sd_by_study = as.list(setNames(replace(rep(NA_real_, f$H), dd$studies, apply(A, 2, stats::sd)), hc_id)),
                    a0_posterior_mean = mean(colMeans(A)),
                    a0_prior = list(dist = "beta", a = f$a0_prior$a, b = f$a0_prior$b, independent_per_study = TRUE))
    ess <- sum(colMeans(A) * dd$n_by_study)
    weight <- list(value = mean(colMeans(A)), definition = "a0_posterior_mean",
                   note = sprintf("a0_h ~ Beta(%g, %g), independent per historical study; posterior means %s", f$a0_prior$a, f$a0_prior$b,
                                  paste(sprintf("%s=%.3g", hc_id[dd$studies], colMeans(A)), collapse = ", ")))
    ess_note <- "external controls counted at the posterior mean of their study's a0 (sum of E[a0_h] x n_h); a plug-in summary, the NPP prior is a mixture over a0; the initial prior is not counted"
  }
  if (K) ess_note <- paste0(ess_note, "; with covariates the external patients also inform the covariate slopes, so this counts patients, not information about the control rate alone")
  cd <- c(a0_info,
          if (cont) list(outcome_sd_posterior_median = stats::median(dr$sd)),
          list(n_external_by_study = as.list(setNames(hc_n, hc_id)), n_external_fitted = sum(dd$n_by_study), n_historical_studies = f$H,
               historical_studies_fitted = if (f$by_study) "one data set per study, each with its own a0" else "external controls as one data set (one common a0)",
               patient_data = pf$source, patient_data_note = pf$note, covariates = cov_rows,
               averaging_population = if (K) avg else NULL),
          f$diag)
  cd <- cd[!vapply(cd, is.null, logical(1))]
  vague_txt <- if (cont) {
    v <- need_normal_prior(estimand$control_vague_prior, "estimand.control_vague_prior")
    if (is_pp) sprintf("intercept (control mean at the covariate means) ~ N(%g, %g^2) (the plan's control vague prior); treatment effect and slopes ~ N(0, (10 sigma_ref)^2) per covariate sd", v$mean, v$sd)
    else sprintf("given the outcome variance sigma^2, intercept (control mean at the covariate means) ~ N(%g, (sigma / sigma_ref)^2 x %g^2) (the plan's control vague prior), treatment effect and slopes ~ N(0, (10 sigma)^2) per covariate sd", v$mean, v$sd)
  } else "intercept, treatment log odds ratio and slopes ~ N(0, 10^2) on the logit scale (hdbayes' default; slopes per covariate sd)"
  cov_txt <- if (K) sprintf("; covariates %s (centred and per sd; intercept and slopes shared by current and external patients); %s averaged over %s",
                            paste(labels, collapse = ", "), if (cont) "control and treatment means" else "p_control, p_treatment and the risk difference", avg) else "; no covariates"
  desc <- if (is_pp) {
    sprintf("power prior with fixed a0 (hdbayes glm.pp, %s): each historical study's likelihood raised to its a0 (%s); external rows are controls, so only the current trial has treated patients, but the external data still move the treatment effect through the shared intercept, slopes%s; %s%s%s",
            if (cont) "gaussian, one variance for all patients, estimated, prior half-normal(0, (10 sigma_ref^2)^2)" else "logistic",
            paste(sprintf("%s=%g", hc_id, f$a0), collapse = ", "), if (cont) " and variance" else "", vague_txt, cov_txt,
            if (K) ". With covariates this is not the same model as NO_BORROW at a0 = 0 or FULL_POOL at a0 = 1, which are closed-form and use no covariates" else "")
  } else {
    sprintf("normalized power prior (hdbayes lm.npp): normal linear model, one variance for all patients, estimated (inverse-gamma(2.1, 1.1 sigma_ref^2)); a0_h ~ Beta(%g, %g), one per historical study, independent; exact normalizing constant; external rows are controls, so only the current trial has treated patients, but the external data still move the treatment effect through the shared intercept, slopes and variance; %s%s",
            f$a0_prior$a, f$a0_prior$b, vague_txt, cov_txt)
  }
  list(estimates = lapply(draws, draw_summary, level = level, basis = "mcmc"),
       decision_probabilities = decision_probs(rules, draws, basis = "mcmc", chains = f$chains),
       borrowing = list(prior_ess = list(list(value = ess, definition = "a0_weighted_external_n", note = ess_note)),
                        weight = weight, conflict_diagnostics = cd, prior_description = desc),
       mc_se_mean_rd = mcse_mean_chains(draws[[3]], f$chains),
       n_draws = f$diag$draws_retained)
}

pp_hdbayes_run <- function(dataset, params, estimand, execution, rules, model) {
  f <- pp_hdbayes_fit(dataset, params, estimand, execution, model)
  out <- pp_hdbayes_summary(f, dataset, estimand, execution, rules)
  out$warnings <- c(f$data$frame$warnings, mcmc_warnings(f$diag))
  out$engine <- if (model == "pp") engine_meta("hdbayes", "hdbayes", "glm.pp (glm_pp.stan with get.stan.data.pp)")
                else engine_meta("hdbayes", "hdbayes", "lm.npp (lm_npp.stan)")
  out
}

engine_pp_fixed_hdbayes <- function(dataset, params, estimand, execution, rules = list())
  pp_hdbayes_run(dataset, params, estimand, execution, rules, "pp")

engine_npp_hdbayes <- function(dataset, params, estimand, execution, rules = list())
  pp_hdbayes_run(dataset, params, estimand, execution, rules, "npp")
