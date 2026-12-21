# Power priors in regression form with hdbayes (Alt, Chen, Carvalho, Ibrahim; CRAN 0.2.0), the default engine of
# PP_FIXED (binary and continuous) and NPP (binary since 3.0, continuous); docs/design/POWER_PRIOR_HDBAYES.md.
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
#   NO_BORROW and FULL_POOL (2.0, the anchors): hdbayes glm.post on the current trial only, and glm.pp with a0 = 1 for
#     every historical study; the model, priors and covariates of PP_FIXED's engine, so they are its a0 = 0 / 1 ends.
#   NPP (binary): hdbayes glm.npp, logistic; a0_h ~ Beta(a, b), independent per study, each study's power prior divided
#     by its own C_h(a0_h). log C_h(a0) comes from glm.npp.lognc's recipe (MCMC from that study's power prior, hdbayes'
#     glm_npp_prior program, then bridge sampling) on an a0 grid, the same grid for every study, refined where the a0
#     posteriors sit (npp_glm_lognc, npp_survival_refine) and kept for reuse with the same data.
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
# inverse-gamma(2.1, 1.1) (hdbayes' defaults, the latter in units of sigma_ref^2). Binary: the intercept (the control
# log odds at the covariate means) ~ N(0, 1.8^2), close to Beta(1, 1) on the control rate (PP_BINARY_INTERCEPT_SD; hdbayes'
# default N(0, 10^2) puts most of its mass near 0 and 1: with 0 events in 30 it gives a posterior mean rate of 0.0035
# against Beta(1, 1)'s 0.031); treatment log odds ratio and slopes ~ N(0, 10^2) (hdbayes' default).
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

# The engine each method runs when the configuration names none: hdbayes for PP_FIXED and NPP on every endpoint (binary
# NPP since 3.0; before, quadrature). Survival fits go through engine_power_prior_survival()
# (35_engine_power_prior_survival.R); this file holds the binary and continuous ones.
pp_default_engine <- function(method_id, dataset) {
  if (identical(method_id, "PP_FIXED")) return("hdbayes")
  if (identical(method_id, "NPP")) return("hdbayes")
  stop("pp_default_engine: PP_FIXED or NPP", call. = FALSE)
}

# ---- data -------------------------------------------------------------------------------------------------------------
# The patients as hdbayes data sets: current trial first, then one per historical study (`by_study`) or all external
# controls together (one common a0). Returns the data list, the formula, the standardisation of the covariates and of
# the outcome, and the patient frame. `a0` (PP_FIXED, one value per historical study): the covariates are centred and
# scaled over the current trial and the studies with a0 > 0 only, so a study with a0 = 0 changes nothing, the same fit
# as leaving it out (its likelihood to the power 0 already contributes nothing).
pp_hdbayes_data <- function(dataset, adjust, by_study, label, a0 = NULL, current_only = FALSE) {
  cont <- is_continuous(dataset)
  pf <- patient_frame(dataset, adjust, by_study)
  d <- pf$data
  if (!current_only && !any(d$ext == 1L)) stop(sprintf("%s needs at least one external control", label), call. = FALSE)
  used <- if (current_only) d$ext == 0L else if (is.null(a0)) rep(TRUE, nrow(d)) else if (by_study) d$ext == 0L | a0[pmax(d$study, 1L)] > 0 else d$ext == 0L | a0[1] > 0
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
  studies <- if (current_only) integer() else sort(unique(d$study[d$ext == 1L]))      # a historical study without patients (n = 0) drops out
  data.list <- c(list(d[d$study == 0L, cols, drop = FALSE]), lapply(studies, function(h) d[d$study == h, cols, drop = FALSE]))
  formula <- stats::as.formula(paste("y ~ trt", if (K) paste("+", paste(pf$covariates, collapse = " + ")) else ""))
  list(data.list = data.list, formula = formula, studies = studies, frame = pf, s = s, cov_mean = mk, cov_sd = sdk,
       Zcur = if (K) as.matrix(d[d$ext == 0L, pf$covariates, drop = FALSE]) else NULL,
       n_by_study = vapply(data.list[-1], nrow, integer(1)))
}

# Prior mean and sd of each coefficient (intercept, trt, slopes) on the fitted scale: hdbayes' default N(0, 10^2) except
# the intercept: continuous, the plan's control_vague_prior in units of s; binary, N(0, PP_BINARY_INTERCEPT_SD^2).
PP_BINARY_INTERCEPT_SD <- 1.8   # logit-normal(0, 1.8^2) is close to Beta(1, 1) (method cards item 36)
pp_hdbayes_beta_prior <- function(dataset, estimand, p, s) {
  mean <- rep(0, p); sd <- rep(10, p)
  if (is_continuous(dataset)) {
    v <- need_normal_prior(estimand$control_vague_prior, "estimand.control_vague_prior")
    mean[1] <- v$mean / s; sd[1] <- v$sd / s
  } else sd[1] <- PP_BINARY_INTERCEPT_SD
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
  # with its source, so cmdstanr knows the data types (an executable alone writes a length-1 vector as a scalar)
  if (file.exists(exe) && file.mtime(exe) >= file.mtime(src)) return(cmdstanr::cmdstan_model(stan_file = src, exe_file = exe, compile = FALSE))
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

# ---- binary NPP: log C_h(a0) ------------------------------------------------------------------------------------------
# log C(a0) of one historical study under the logistic power prior, on the a0 values `grid`, as hdbayes' glm.npp.lognc
# computes it: MCMC from the power prior L(beta | D_h)^a0 x N(beta; mean, sd) (hdbayes' glm_npp_prior program; 1000
# warmup and 1000 draws per chain, its defaults) and bridge sampling of the log density glm.npp.lognc() writes,
# a0 x hdbayes:::glm_lp(y0, beta, X0, ...) + the normal log prior (glm.npp.lognc() itself samples through instantiate,
# which compiles into the package folder, unlocked; hdbayes:::glm.pp.lognc() takes the draws but drops a one-column
# design to a vector and then fails). The treatment column is left out: it is 0 in every historical row, so its coefficient
# only meets its own prior, which integrates to 1 (the same C(a0)). log C(0) = 0 exactly. Values are kept for reuse, per
# study data, priors, settings and seed (npp_survival_lognc's cache: in memory and on disk in the CmdStan cache).
npp_glm_lognc <- function(cs, hist_df, formula, bp, grid, mc, seed) {
  X0 <- stats::model.matrix(formula, hist_df)
  keep <- colnames(X0) != "trt"
  X0 <- X0[, keep, drop = FALSE]
  n0 <- nrow(X0); p0 <- ncol(X0); y0 <- as.numeric(hist_df$y)
  # vectors as 1-d arrays: a study of one patient (or one coefficient) stays a vector in the Stan data
  prior <- list(n0 = n0, p = p0, y0 = array(y0, dim = n0), X0 = unname(X0), beta_mean = array(bp$mean[keep], dim = p0), beta_sd = array(bp$sd[keep], dim = p0),
                disp_mean = 0, disp_sd = 10, dist = 1L, link = 3L, offs0 = array(0, dim = n0))
  lmc <- list(chains = mc$chains, warmup = 1000L, iter = 2000L, adapt_delta = mc$adapt_delta, max_treedepth = mc$max_treedepth)
  key <- digest::digest(list(prior, lmc, seed, cs$version, as.character(utils::packageVersion("hdbayes")), "glm_npp_prior/glm.pp.lognc/v2"))
  f <- file.path(cs$cache_dir, "hdbayes_lognc", paste0(key, ".rds"))
  have <- .hdbayes_lognc[[key]]
  if (is.null(have) && file.exists(f)) have <- tryCatch(readRDS(f), error = function(e) NULL)
  if (is.null(have)) have <- data.frame(a0 = 0, lognc = 0, min_ess_bulk = NA_real_, max_rhat = NA_real_, divergent_transitions = 0L, max_treedepth_hits = 0L)
  todo <- setdiff(grid, have$a0)
  if (length(todo)) {
    vars <- sprintf("beta[%d]", seq_len(p0))
    rows <- lapply(todo, function(a) {
      label <- sprintf("hdbayes glm power prior sampling at a0 = %g", a)
      sm <- pp_hdbayes_sample("glm_npp_prior", c(prior, list(a0 = a)), lmc, npp_node_seed(seed, a), label)
      fit <- sm$fit
      on.exit(cmdstan_remove_files(fit), add = TRUE)
      cmdstan_check_chains(fit, sm$log, label)
      d <- fit$draws(variables = vars, format = "draws_matrix")
      dg <- cmdstan_fit_diagnostics(fit, vars)    # kept with the estimate, so a cached value reports them too
      dat <- list(a0 = a, y0 = y0, X0 = unname(X0), beta_mean = as.numeric(prior$beta_mean), beta_sd = as.numeric(prior$beta_sd), offs0 = rep(0, n0))
      log_density <- function(pars, data) {     # glm.npp.lognc()'s, for dist 1 (Bernoulli), link 3 (logit)
        beta <- pars[sprintf("beta[%d]", seq_along(data$beta_mean))]
        data$a0 * hdbayes:::glm_lp(data$y0, beta, data$X0, 1L, 3L, data$offs0, 1) + sum(stats::dnorm(beta, data$beta_mean, data$beta_sd, log = TRUE))
      }
      lb <- stats::setNames(rep(-Inf, p0), vars); ub <- stats::setNames(rep(Inf, p0), vars)
      set.seed(npp_node_seed(seed, a))
      utils::capture.output(bs <- bridgesampling::bridge_sampler(samples = unclass(as.matrix(d)), log_posterior = log_density, data = dat, lb = lb, ub = ub, silent = TRUE))
      data.frame(a0 = a, lognc = bs$logml, min_ess_bulk = dg$min_ess_bulk, max_rhat = dg$max_rhat,
                 divergent_transitions = dg$divergent_transitions, max_treedepth_hits = dg$max_treedepth_hits)
    })
    new <- do.call(rbind, rows)
    if (any(!is.finite(new$lognc))) stop("hdbayes log C(a0): bridge sampling gave a non-finite value", call. = FALSE)
    if (file.exists(f)) { disk <- tryCatch(readRDS(f), error = function(e) NULL); if (!is.null(disk)) have <- rbind(have, disk[!disk$a0 %in% have$a0, ]) }
    have <- rbind(have, new[!new$a0 %in% have$a0, ])
    have <- have[order(have$a0), ]
    dir.create(dirname(f), showWarnings = FALSE, recursive = TRUE)
    tmp <- tempfile(tmpdir = dirname(f), fileext = ".rds")
    tryCatch({ saveRDS(have, tmp); file.rename(tmp, f) }, error = function(e) unlink(tmp))
  }
  .hdbayes_lognc[[key]] <- have
  out <- have[match(grid, have$a0), ]
  rownames(out) <- NULL
  out
}

npp_a0_grid <- function(params) {
  grid <- as.numeric(unlist(params$a0_grid %||% NPP_SURVIVAL_A0_GRID))
  if (length(grid) < 3 || any(!is.finite(grid)) || grid[1] != 0 || utils::tail(grid, 1) != 1 || any(diff(grid) <= 0))
    stop("a0_grid must increase strictly from 0 to 1 with at least 3 values (log C(a0) is interpolated linearly between them)", call. = FALSE)
  grid
}

# glm.npp for binary NPP: log C_h(a0) per study on a common grid, the posterior, and the grid refined where any study's
# a0 posterior sits (npp_survival_refine), refitting at most NPP_SURVIVAL_REFINE_ROUNDS times.
npp_glm_fit <- function(dd, bp, ap, params, mc, seed) {
  cs <- cmdstan_setup(c("hdbayes", "bridgesampling", "digest", "posterior"))
  grid <- npp_a0_grid(params)
  Kd <- length(dd$data.list) - 1L
  rounds <- 0L; resolved <- FALSE
  repeat {
    lg <- lapply(seq_len(Kd), function(k) npp_glm_lognc(cs, dd$data.list[[1L + k]], dd$formula, bp, grid, mc, seed))
    L <- do.call(cbind, lapply(lg, `[[`, "lognc"))
    standat <- hdbayes:::get.stan.data.npp(formula = dd$formula, family = stats::binomial("logit"), data.list = dd$data.list,
                                           a0.lognc = grid, lognc = L, beta.mean = bp$mean, beta.sd = bp$sd,
                                           a0.shape1 = as.numeric(ap$a), a0.shape2 = as.numeric(ap$b))
    # get.stan.data.npp gives plain length-1 bounds for one study; the program declares vectors (npp_lm_standat's vecK)
    vecK <- function(x) array(as.numeric(x), dim = Kd)
    standat$a0_lower <- vecK(standat$a0_lower); standat$a0_upper <- vecK(standat$a0_upper)
    sm <- pp_hdbayes_sample("glm_npp_posterior", standat, mc, seed, "hdbayes glm.npp")
    cmdstan_check_chains(sm$fit, sm$log, "hdbayes glm.npp sampling")
    A <- sm$fit$draws(variables = sprintf("a0s[%d]", seq_len(Kd)), format = "draws_matrix")
    fin <- lapply(seq_len(Kd), function(k) npp_survival_refine(grid, L[, k], as.numeric(A[, k])))
    new <- setdiff(sort(unique(unlist(lapply(fin, `[[`, "grid")))), grid)
    if (!length(new)) { resolved <- TRUE; break }
    if (rounds >= NPP_SURVIVAL_REFINE_ROUNDS) break
    cmdstan_remove_files(sm$fit)
    grid <- sort(c(grid, new)); rounds <- rounds + 1L
  }
  ok <- do.call(rbind, lapply(lg, function(x) x[x$a0 > 0, ]))
  list(sm = sm, standat = standat,
       lognc = list(a0_grid = grid, lognc_by_study = L, refinements = rounds, resolved = resolved,
                    max_interpolation_error = max(vapply(fin, `[[`, 0, "max_err")),
                    min_ess_bulk = if (nrow(ok)) min(ok$min_ess_bulk) else NA_real_, max_rhat = if (nrow(ok)) max(ok$max_rhat) else NA_real_,
                    divergent_transitions = as.integer(sum(ok$divergent_transitions)), divergent_nodes = length(unique(ok$a0[ok$divergent_transitions > 0])),
                    max_treedepth_hits = as.integer(sum(ok$max_treedepth_hits)),
                    a0_central_99 = apply(A, 2, stats::quantile, c(0.005, 0.995))))
}

# ---- fit ----------------------------------------------------------------------------------------------------------------
# model "pp": glm.pp with a0 (one value per historical study); "npp": lm.npp (continuous) or glm.npp (binary) with
# a0_h ~ Beta(a0_prior$a, a0_prior$b); "post": glm.post on the current trial only (NO_BORROW). `label` names the method in
# messages (FULL_POOL runs "pp" with a0 = 1).
# Returns the draws in chain order on the outcome scale (alpha = intercept at the covariate means, beta = treatment
# coefficient, G = slopes per covariate sd, sd = outcome sd, a0 = draws x studies for NPP), the data and diagnostics.
pp_hdbayes_fit <- function(dataset, params, estimand, execution, model = c("pp", "npp", "post"), label = NULL) {
  model <- match.arg(model)
  cont <- is_continuous(dataset)
  label <- label %||% c(pp = "PP_FIXED", npp = "NPP", post = "NO_BORROW")[[model]]
  if (is_survival(dataset)) stop(sprintf("%s: survival fits go through engine_power_prior_survival(), not this binary / continuous engine", label), call. = FALSE)
  H <- length(dataset$historical %||% list())
  if (H == 0 && model != "post") stop(sprintf("%s requires at least one historical study", label), call. = FALSE)
  adjust <- pp_hdbayes_adjust(params)
  mc <- pp_hdbayes_mcmc(params$mcmc)
  a0 <- if (model == "pp") pp_hdbayes_a0(params$a0, H) else NULL
  ap <- if (model == "npp") params$a0_prior %||% list(dist = "beta", a = 1, b = 1) else NULL
  if (model == "npp" && !(is.finite(as.numeric(ap$a %||% NA)) && is.finite(as.numeric(ap$b %||% NA)) && ap$a > 0 && ap$b > 0))
    stop("a0_prior must be {dist: beta, a > 0, b > 0}", call. = FALSE)
  # one data set per historical study when the studies' discounts can differ; with one common fixed a0 the external
  # controls form one data set (L_1^a0 x ... x L_H^a0 is the pooled likelihood to the power a0)
  by_study <- H > 1 && (model == "npp" || length(unique(a0)) > 1)
  dd <- pp_hdbayes_data(dataset, adjust, by_study, label, if (model == "pp") a0, current_only = model == "post")
  bp <- pp_hdbayes_beta_prior(dataset, estimand, 2L + length(dd$frame$covariates), dd$s)
  if (model == "post") {
    fam <- if (cont) stats::gaussian("identity") else stats::binomial("logit")
    standat <- hdbayes:::get.stan.data.post(formula = dd$formula, family = fam, data.list = dd$data.list[1], beta.mean = bp$mean, beta.sd = bp$sd)
    sm <- pp_hdbayes_sample("glm_post", standat, mc, execution$seed, "hdbayes glm.post")
  } else if (model == "pp") {
    a0_fit <- if (by_study) a0[dd$studies] else a0[1]
    fam <- if (cont) stats::gaussian("identity") else stats::binomial("logit")
    standat <- hdbayes:::get.stan.data.pp(formula = dd$formula, family = fam, data.list = dd$data.list, a0.vals = a0_fit,
                                          beta.mean = bp$mean, beta.sd = bp$sd)
    sm <- pp_hdbayes_sample("glm_pp", standat, mc, execution$seed, "hdbayes glm.pp")
  } else if (cont) {
    standat <- npp_lm_standat(dd$formula, dd$data.list, bp$mean, bp$sd, as.numeric(ap$a), as.numeric(ap$b))
    sm <- pp_hdbayes_sample("lm_npp", standat, mc, execution$seed, "hdbayes lm.npp")
  } else {
    g <- npp_glm_fit(dd, bp, ap, params, mc, execution$seed)
    sm <- g$sm; standat <- g$standat
  }
  fit <- sm$fit
  on.exit(cmdstan_remove_files(fit), add = TRUE)
  cmdstan_check_chains(fit, sm$log, sprintf("hdbayes %s sampling", if (model == "post") "glm.post" else if (model == "pp") "glm.pp" else if (cont) "lm.npp" else "glm.npp"))
  p <- standat$p; Kd <- length(dd$data.list) - 1L
  vars <- c(sprintf("beta[%d]", seq_len(p)),
            if (model != "npp" && cont) "dispersion[1]", if (model == "npp") c(if (cont) "sigmasq", sprintf("a0s[%d]", seq_len(Kd))))
  dr <- cmdstan_draws_by_chain(fit, vars)
  s <- dd$s
  K <- length(dd$frame$covariates)
  draws <- list(alpha = dr[["beta[1]"]], beta = dr[["beta[2]"]],
                G = if (K) do.call(cbind, unname(dr[sprintf("beta[%d]", 2L + seq_len(K))])) else NULL,
                sd = if (model != "npp" && cont) sqrt(dr[["dispersion[1]"]]) * s else if (model == "npp" && cont) sqrt(dr[["sigmasq"]]) * s,
                a0 = if (model == "npp") do.call(cbind, unname(dr[sprintf("a0s[%d]", seq_len(Kd))])))
  diag <- c(cmdstan_fit_diagnostics(fit, vars), list(cmdstan_version = sm$cmdstan_version),
            if (cont) list(fitted_outcome_unit = sprintf("y / sigma_ref (sigma_ref = %.6g, the current-control sd); draws scaled back", s)))
  list(draws = draws, chains = attr(dr, "chains"), data = dd, a0 = a0, a0_prior = ap, by_study = by_study, prior = bp,
       H = H, model = model, label = label, diag = diag, lognc = if (model == "npp" && !cont) g$lognc)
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
  is_pp <- identical(f$model, "pp"); is_post <- identical(f$model, "post")
  full_pool <- identical(f$label, "FULL_POOL")
  if (is_post) {
    ess <- 0
    a0_info <- list()
    weight <- list(value = 0, definition = "none", note = "historical data not used")
    ess_note <- "no external data used; the initial prior is not counted"
  } else if (is_pp) {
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
  lg <- f$lognc
  cd <- c(a0_info,
          if (cont) list(outcome_sd_posterior_median = stats::median(dr$sd)),
          if (!is.null(lg)) list(a0_grid = I(lg$a0_grid), lognc_by_study = lapply(seq_len(ncol(lg$lognc_by_study)), function(k) I(lg$lognc_by_study[, k])),
                                 a0_grid_refinements = lg$refinements, a0_grid_resolved = lg$resolved,
                                 lognc_max_interpolation_error = lg$max_interpolation_error, lognc_min_ess_bulk = lg$min_ess_bulk, lognc_max_rhat = lg$max_rhat,
                                 lognc_divergent_transitions = lg$divergent_transitions, lognc_max_treedepth_hits = lg$max_treedepth_hits),
          list(n_external_by_study = as.list(setNames(hc_n, hc_id)), n_external_fitted = sum(dd$n_by_study), n_historical_studies = f$H,
               historical_studies_fitted = if (is_post) "none (current trial only)" else if (f$by_study) "one data set per study, each with its own a0" else "external controls as one data set (one common a0)",
               patient_data = pf$source, patient_data_note = pf$note, covariates = cov_rows,
               averaging_population = if (K) avg else NULL),
          f$diag)
  cd <- cd[!vapply(cd, is.null, logical(1))]
  vague_txt <- if (cont) {
    v <- need_normal_prior(estimand$control_vague_prior, "estimand.control_vague_prior")
    if (!identical(f$model, "npp")) sprintf("intercept (control mean at the covariate means) ~ N(%g, %g^2) (the plan's control vague prior); treatment effect and slopes ~ N(0, (10 sigma_ref)^2) per covariate sd", v$mean, v$sd)
    else sprintf("given the outcome variance sigma^2, intercept (control mean at the covariate means) ~ N(%g, (sigma / sigma_ref)^2 x %g^2) (the plan's control vague prior), treatment effect and slopes ~ N(0, (10 sigma)^2) per covariate sd", v$mean, v$sd)
  } else sprintf("intercept (control log odds at the covariate means) ~ N(0, %g^2), close to Beta(1, 1) on the control rate; treatment log odds ratio and slopes ~ N(0, 10^2) on the logit scale (hdbayes' default; slopes per covariate sd)", PP_BINARY_INTERCEPT_SD)
  cov_txt <- if (K) sprintf("; covariates %s (centred and per sd; intercept and slopes shared by current and external patients); %s averaged over %s",
                            paste(labels, collapse = ", "), if (cont) "control and treatment means" else "p_control, p_treatment and the risk difference", avg) else "; no covariates"
  fam_txt <- if (cont) "gaussian, one variance for all patients, estimated, prior half-normal(0, (10 sigma_ref^2)^2)" else "logistic"
  desc <- if (is_post) {
    sprintf("no borrowing (hdbayes glm.post, %s): the current trial only, the model and priors of PP_FIXED's engine at a0 = 0; %s%s",
            if (cont) "gaussian, variance estimated, prior half-normal(0, (10 sigma_ref^2)^2)" else "logistic", vague_txt, cov_txt)
  } else if (full_pool) {
    sprintf("full pooling (hdbayes glm.pp at a0 = 1, %s): every historical study's likelihood at full weight, so the external controls count as current controls (the model and priors of PP_FIXED's engine at a0 = 1); only the current trial has treated patients; %s%s",
            fam_txt, vague_txt, cov_txt)
  } else if (is_pp) {
    sprintf("power prior with fixed a0 (hdbayes glm.pp, %s): each historical study's likelihood raised to its a0 (%s); external rows are controls, so only the current trial has treated patients, but the external data still move the treatment effect through the shared intercept, slopes%s; %s%s",
            fam_txt, paste(sprintf("%s=%g", hc_id, f$a0), collapse = ", "), if (cont) " and variance" else "", vague_txt, cov_txt)
  } else if (cont) {
    sprintf("normalized power prior (hdbayes lm.npp): normal linear model, one variance for all patients, estimated (inverse-gamma(2.1, 1.1 sigma_ref^2)); a0_h ~ Beta(%g, %g), one per historical study, independent; exact normalizing constant; external rows are controls, so only the current trial has treated patients, but the external data still move the treatment effect through the shared intercept, slopes and variance; %s%s",
            f$a0_prior$a, f$a0_prior$b, vague_txt, cov_txt)
  } else {
    sprintf("normalized power prior (hdbayes glm.npp): logistic; a0_h ~ Beta(%g, %g), one per historical study, independent, each study's power prior divided by its own C_h(a0_h); log C_h(a0) by bridge sampling (glm.npp.lognc's recipe) on %d a0 values and interpolated linearly; external rows are controls, so only the current trial has treated patients, but the external data still move the treatment effect through the shared intercept and slopes; %s%s",
            f$a0_prior$a, f$a0_prior$b, length(f$lognc$a0_grid), vague_txt, cov_txt)
  }
  list(estimates = lapply(draws, draw_summary, level = level, basis = "mcmc"),
       decision_probabilities = decision_probs(rules, draws, basis = "mcmc", chains = f$chains),
       borrowing = list(prior_ess = list(list(value = ess, definition = "a0_weighted_external_n", note = ess_note)),
                        weight = weight, conflict_diagnostics = cd, prior_description = desc),
       mc_se_mean_rd = mcse_mean_chains(draws[[3]], f$chains),
       n_draws = f$diag$draws_retained)
}

pp_hdbayes_run <- function(dataset, params, estimand, execution, rules, model, label = NULL) {
  f <- pp_hdbayes_fit(dataset, params, estimand, execution, model, label)
  out <- pp_hdbayes_summary(f, dataset, estimand, execution, rules)
  lg <- f$lognc
  out$warnings <- c(f$data$frame$warnings, mcmc_warnings(f$diag),
                    if (!is.null(lg) && !lg$resolved) sprintf("results not reliable: log C(a0): after %d refinements the a0 grid (%d values) still does not resolve where the a0 posteriors sit (estimated interpolation error of log C up to %.2g); the a0 posterior may be inaccurate",
                                                              lg$refinements, length(lg$a0_grid), lg$max_interpolation_error),
                    if (!is.null(lg) && lg$divergent_transitions > 0) sprintf("log C(a0): %d divergent transitions in the power prior sampling (at %d a0 values)", lg$divergent_transitions, lg$divergent_nodes),
                    if (!is.null(lg) && lg$max_treedepth_hits > 0) sprintf("log C(a0): %d iterations hit max treedepth in the power prior sampling", lg$max_treedepth_hits),
                    if (!is.null(lg) && is.finite(lg$min_ess_bulk) && lg$min_ess_bulk < 1000) sprintf("log C(a0): bulk ESS %.0f (below 1000) in the power prior sampling", lg$min_ess_bulk),
                    if (!is.null(lg) && is.finite(lg$max_rhat) && lg$max_rhat > 1.1) sprintf("log C(a0): Rhat %.3f (above 1.1) in the power prior sampling", lg$max_rhat))
  out$engine <- if (model == "post") engine_meta("hdbayes", "hdbayes", "glm.post (glm_post.stan with get.stan.data.post)")
                else if (model == "pp") engine_meta("hdbayes", "hdbayes", "glm.pp (glm_pp.stan with get.stan.data.pp)")
                else if (is_continuous(dataset)) engine_meta("hdbayes", "hdbayes", "lm.npp (lm_npp.stan)")
                else engine_meta("hdbayes", "hdbayes", "glm.npp (glm.npp.lognc's recipe per study on the a0 grid, then get.stan.data.npp + glm_npp_posterior.stan)")
  out
}

engine_pp_fixed_hdbayes <- function(dataset, params, estimand, execution, rules = list())
  pp_hdbayes_run(dataset, params, estimand, execution, rules, "pp")

engine_npp_hdbayes <- function(dataset, params, estimand, execution, rules = list()) {
  if (identical(endpoint_type(dataset), "binary")) npp_binary_settings_check(params, "hdbayes")
  pp_hdbayes_run(dataset, params, estimand, execution, rules, "npp")
}

# Binary NPP: the settings each engine reads (register.NPP_BINARY_ENGINE_SETTINGS in Python, checked again where
# run_configuration() dispatches NPP and at each binary NPP engine's entry, for direct calls): a setting of another
# engine is refused, not ignored. `eng`: the engine that runs (default: the one params names, else hdbayes).
NPP_BINARY_ENGINE_SETTINGS <- list(hdbayes = c("a0_grid", "mcmc"), quadrature = "grid_size", BayesPPD = "mcmc", NPP = "mcmc")
npp_binary_settings_check <- function(params, eng = params$engine %||% "hdbayes") {
  stray <- setdiff(intersect(names(params), unique(unlist(NPP_BINARY_ENGINE_SETTINGS))), NPP_BINARY_ENGINE_SETTINGS[[eng]])
  for (k in sort(stray))
    stop(sprintf("NPP on binary: %s applies only for engine %s", k,
                 paste(names(NPP_BINARY_ENGINE_SETTINGS)[vapply(NPP_BINARY_ENGINE_SETTINGS, function(s) k %in% s, logical(1))], collapse = " or ")), call. = FALSE)
  invisible(TRUE)
}

# The anchors (2.0): NO_BORROW = glm.post on the current trial; FULL_POOL = glm.pp with a0 = 1 for every historical study.
engine_no_borrow_hdbayes <- function(dataset, params, estimand, execution, rules = list())
  pp_hdbayes_run(dataset, params, estimand, execution, rules, "post", "NO_BORROW")

engine_full_pool_hdbayes <- function(dataset, params, estimand, execution, rules = list()) {
  if (!is.null(params$a0)) stop("FULL_POOL takes no a0 (it is 1 for every historical study)", call. = FALSE)
  out <- pp_hdbayes_run(dataset, c(params, list(a0 = 1)), estimand, execution, rules, "pp", "FULL_POOL")
  out$borrowing$weight$note <- "a0 = 1 for every historical study (full pooling)"
  out
}
