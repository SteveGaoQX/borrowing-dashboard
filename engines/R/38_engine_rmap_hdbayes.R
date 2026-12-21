# RMAP with patient-level covariates (RMAP 1.8, Steve 2026-12-18 and 2026-12-20): hdbayes 0.2.0.
#
# Used when the dataset has participant-level records that list covariates and adjust is true; otherwise RMAP stays on
# RBesT without covariates (14_engine_rmap.R, 22_engines_continuous.R). One GLM per study, patient i of study j:
#   g(E y_ij) = beta_0j + x_i' beta_xj + d_i beta_dj        (logit for binary, identity with sd sigma_j for continuous)
# Several historical studies: hdbayes::glm.rmap. Every coefficient k is exchangeable across the studies,
# beta_kj ~ N(mu_k, s_k^2), mu_k ~ N(meta mean), s_k ~ HalfNormal(tau scale); the MAP prior of the current study's
# coefficients is mixed with a vague prior, prior = (1 - robust_weight) MAP + robust_weight vague, and the posterior is
# the two-part mixture whose weight hdbayes computes from the two marginal likelihoods (bridge sampling). The historical
# studies have no treatment arm (d = 0), so the treatment coefficient is not borrowed.
# One historical study (option 3, Steve 2026-12-20): no MAP (one study leaves s_k to its prior alone). The informative
# part pools the study with the current trial (one intercept, a power prior with a0 = 1); the vague part gives the
# current trial its own intercept but keeps the slopes learned from the study, so the slopes always come from the
# history and only the control level is robustified (rmap_hdbayes_single_study). Built from hdbayes::glm.post and
# glm.logml.post following glm.rmap's mixing; not a function hdbayes offers as such.
#
# Covariates are centred and divided by their sd over all records used, so the intercept is the control response at the
# average covariate values and each slope is per covariate sd; slopes are reported back per unit. Binary: p_control,
# p_treatment and the risk difference are averaged over all current-trial participants draw by draw (gcomp_draws, as
# COMMENSURATE 2.0). Continuous: the mean difference is the treatment coefficient.
# Priors on each coefficient (intercept, slopes per covariate sd, treatment), the same in the MAP hyperprior (meta mean)
# and the vague component:
#   binary      intercept N(0, beta_prior_sd^2), slopes N(0, covariate_prior_scale^2), treatment trt_prior;
#               between-study sd s_k ~ HalfNormal(tau_prior scale) for every coefficient.
#   continuous  intercept N(m0, sd0^2) with m0 = beta_prior$mean (required, as on the RBesT route) and sd0 = beta_prior$sd
#               (unit information sigma_h by default); the vague intercept is the unit-information N(robust_mean, sigma_h^2
#               / robust_n) RBesT's robustify builds (robust_mean defaults to m0); slopes N(0, (covariate_prior_scale
#               sigma_h)^2); treatment trt_prior (default N(0, (100 sigma_h)^2)); s_k ~ HalfNormal(tau scale, default
#               sigma_h / 2); each study's outcome variance ~ HalfNormal((10 sigma_h)^2) (hdbayes puts its half-normal
#               prior on the variance, its `dispersion`, not on the sd; with the scale in squared outcome units the
#               results do not depend on the units). sigma_h: RBesT's reference scale of the historical arms.
# Several studies: the treatment coefficient is kept out of the heterogeneity model. glm.rmap's between-study sd would
# also apply to it, and the current study's treatment coefficient would then be meta mean + sd x deviation, with prior
# variance trt_sd^2 + tau^2 instead of trt_sd^2 (the history has no treatment arm to inform that sd). Its half-normal
# scale is set to 1e-6 x trt_sd, so the prior is trt_prior.
RMAP_HDBAYES_VERSION <- "0.2.0"

# The records split by study: current trial (y, trt, covariates) and one data frame per historical study, covariates
# centred and scaled over all records. NULL when the dataset offers no covariates (or adjust is false); list(why = ...)
# when it offers them but they cannot be used.
rmap_covariate_frame <- function(dataset, adjust = TRUE) {
  pl <- dataset$participant_level
  covs <- unlist(pl$columns$covariates)
  if (!isTRUE(adjust) || is.null(pl) || !length(covs)) return(NULL)
  df <- tryCatch(read_participant_level(dataset), error = function(e) e)
  iss <- if (inherits(df, "error")) conditionMessage(df) else pl_issues(dataset, df)
  hist <- dataset$historical %||% list()
  cols <- pl$columns
  if (!length(iss) && length(hist) > 1 && is.null(cols$study))
    iss <- "participant_level: with several historical studies the records need a study column to tell the studies apart"
  if (length(iss)) return(list(why = paste(iss, collapse = "; ")))
  af <- pl_analysis_frame(dataset, df)
  fr <- af$frame; K <- length(af$covariates)
  ctr <- vapply(af$covariates, function(k) mean(fr[[k]]), numeric(1))
  sdk <- vapply(af$covariates, function(k) stats::sd(fr[[k]]), numeric(1))
  if (any(!is.finite(sdk) | sdk <= 0))
    return(list(why = sprintf("covariate(s) %s do not vary over the records", paste(unname(af$labels[!is.finite(sdk) | sdk <= 0]), collapse = ", "))))
  for (k in af$covariates) fr[[k]] <- (fr[[k]] - ctr[[k]]) / sdk[[k]]
  frame_of <- function(rows) {
    d <- data.frame(y = fr$y[rows])
    for (k in af$covariates) d[[k]] <- fr[[k]][rows]
    d$trt <- as.integer(fr$arm[rows] == "treatment")
    d
  }
  ids <- vapply(hist, function(h) as.character(h$study_id), character(1))
  st <- if (!is.null(cols$study)) as.character(df[[cols$study]]) else rep(ids[1], nrow(df))
  cur <- frame_of(which(fr$grp == 1L))
  hl <- lapply(ids, function(i) frame_of(which(fr$grp == 0L & st == i)))
  names(hl) <- ids
  list(current = cur, historical = hl, covariates = af$covariates, labels = af$labels, center = ctr, sd = sdk,
       formula = stats::as.formula(paste("y ~", paste(c(af$covariates, "trt"), collapse = " + "))),
       note = sprintf("participant-level records: %d current-trial patients, %s; covariates %s", nrow(cur),
                      paste(sprintf("%d from historical study %s", vapply(hl, nrow, 1L), ids), collapse = ", "),
                      paste(unname(af$labels), collapse = ", ")))
}

# Settings with defaults filled in; the coefficient vectors are in hdbayes's order (intercept, slopes, treatment). One
# function per endpoint, so that the register-parity test (tests/test_register_engine_parity.py) sees each endpoint's
# reads; rmap_hdbayes_common() checks the settings both share, passed in as values.
rmap_hdbayes_common <- function(w_rob, mc, csc) {
  if (!is.numeric(w_rob) || length(w_rob) != 1 || !is.finite(w_rob) || w_rob < 0 || w_rob > 1)
    stop("robust_weight must be in [0, 1]", call. = FALSE)
  chains <- as.integer(mc$chains %||% 4L); iter <- as.integer(mc$iter %||% 6000L); warmup <- as.integer(mc$warmup %||% 2000L)
  if (any(!is.finite(c(chains, iter, warmup))) || chains < 2 || warmup < 1 || chains * (iter - warmup) < 1000)
    stop("mcmc needs at least two chains, at least one warmup iteration and chains x (iter - warmup) >= 1000 retained draws", call. = FALSE)
  if (length(csc) != 1 || !is.finite(csc) || csc <= 0) stop("covariate_prior_scale must be a number > 0", call. = FALSE)
  list(w_rob = w_rob, chains = chains, warmup = warmup, sampling = iter - warmup, covariate_prior_scale = csc)
}

rmap_hdbayes_settings_binary <- function(params, K) {
  st <- rmap_hdbayes_common(params$robust_weight %||% 0.2, params$mcmc %||% list(), as.numeric(params$covariate_prior_scale %||% 10))
  tp <- params$trt_prior %||% list(mean = 0, sd = 10)
  b_sd <- params$beta_prior_sd %||% 2
  mean0 <- c(0, rep(0, K), tp$mean); sd0 <- c(b_sd, rep(st$covariate_prior_scale, K), tp$sd)
  c(st, list(cont = FALSE, tau_scale = params$tau_prior$scale %||% 1, meta_mean = mean0, meta_sd = sd0, vague_mean = mean0, vague_sd = sd0,
             trt_prior = tp, beta_prior_sd = b_sd))
}

rmap_hdbayes_settings_normal <- function(params, dataset, K) {
  st <- rmap_hdbayes_common(params$robust_weight %||% 0.2, params$mcmc %||% list(), as.numeric(params$covariate_prior_scale %||% 100))
  hn <- hist_normal(dataset)
  sigma_h <- hist_sigma_ref(hn)
  if (is.null(params$beta_prior$mean))
    stop("RMAP on a continuous endpoint needs the centre of the prior on the intercept: set beta_prior$mean to \"historical_mean\" (the pooled mean of all historical patients) or to a number in outcome units, or tell the planning agent how to choose it", call. = FALSE)
  bp <- resolve_beta_prior_normal(utils::modifyList(list(sd = "unit_information"), params$beta_prior), hn, sigma_h)
  tp <- params$trt_prior %||% list(mean = 0, sd = 100 * sigma_h)
  n_rob <- params$robust_n %||% 1
  if (!is.numeric(n_rob) || n_rob <= 0) stop("robust_n must be > 0", call. = FALSE)
  m_rob <- params$robust_mean %||% bp$mean
  csc <- st$covariate_prior_scale
  c(st, list(cont = TRUE, tau_scale = params$tau_prior$scale %||% (sigma_h / 2), sigma_h = sigma_h, beta_prior = bp,
             meta_mean = c(bp$mean, rep(0, K), tp$mean), meta_sd = c(bp$sd, rep(csc * sigma_h, K), tp$sd),
             vague_mean = c(m_rob, rep(0, K), tp$mean), vague_sd = c(sigma_h / sqrt(n_rob), rep(csc * sigma_h, K), tp$sd),
             robust_mean = m_rob, robust_n = n_rob, disp_sd = (10 * sigma_h)^2, trt_prior = tp))
}

# The hdbayes fit. Returns the mixture draws of the current study's coefficients, the posterior weight of the
# informative part and diagnostics. set.seed() makes the bridge sampling and the mixture resampling reproducible.
rmap_hdbayes_fit <- function(cf, st, seed) {
  for (p in c("hdbayes", "posterior", "cmdstanr", "bridgesampling")) need_package(p)
  if (is.null(tryCatch(cmdstanr::cmdstan_version(error_on_NA = FALSE), error = function(e) NULL)))   # same message as cmdstan_setup
    stop("CmdStan was not found: install it (cmdstanr::install_cmdstan()) or point the CMDSTAN environment variable at an installation", call. = FALSE)
  ver <- as.character(utils::packageVersion("hdbayes"))
  if (!identical(ver, RMAP_HDBAYES_VERSION))
    stop(sprintf("the covariate route of RMAP is checked with hdbayes %s only; found %s", RMAP_HDBAYES_VERSION, ver), call. = FALSE)
  fam <- if (st$cont) stats::gaussian() else stats::binomial("logit")
  data_list <- c(list(cf$current), unname(cf$historical))
  disp <- if (st$cont) list(disp.mean = 0, disp.sd = st$disp_sd) else list()
  # own folder for CmdStan's files: cmdstanr names them from the minute and R's random numbers, so two fits in the same
  # minute after the same set.seed() would share names (see 31_engine_commensurate_survival.R)
  out_dir <- tempfile("cmdstan-"); dir.create(out_dir)
  on.exit(unlink(out_dir, recursive = TRUE), add = TRUE)
  common <- list(iter_warmup = st$warmup, iter_sampling = st$sampling, chains = st$chains, seed = seed, refresh = 0, show_messages = FALSE,
                 output_dir = out_dir)
  set.seed(seed)
  msgs <- character(); wmsgs <- character()
  log_out <- utils::capture.output(res <- suppressWarnings(withCallingHandlers(tryCatch({
    if (length(cf$historical) >= 2) {
      do.call(hdbayes::glm.rmap, c(list(formula = cf$formula, family = fam, data.list = data_list, w = 1 - st$w_rob,
                                        meta.mean.mean = st$meta_mean, meta.mean.sd = st$meta_sd, meta.sd.mean = 0,
                                        meta.sd.sd = c(rep(st$tau_scale, length(st$meta_sd) - 1L), 1e-6 * st$trt_prior$sd),
                                        norm.vague.mean = st$vague_mean, norm.vague.sd = st$vague_sd), disp, common))
    } else {
      rmap_hdbayes_single_study(cf, st, fam, data_list, disp, common)
    }
  }, error = function(e) e), warning = function(w) { wmsgs <<- c(wmsgs, conditionMessage(w)); invokeRestart("muffleWarning") },
     message = function(m) { msgs <<- c(msgs, conditionMessage(m)); invokeRestart("muffleMessage") })))
  # cmdstanr reports divergent transitions per fit as a message "N of M (x%) transitions ended with a divergence"
  div <- regmatches(msgs, regexpr("[0-9]+ of [0-9]+ \\([^)]*\\) transitions ended with a divergence", msgs))
  n_div <- sum(as.integer(sub(" of .*", "", div)))
  if (inherits(res, "error")) stop(sprintf("hdbayes fit failed: %s", conditionMessage(res)), call. = FALSE)
  K <- length(cf$covariates)
  vars <- c("(Intercept)", cf$covariates, "trt")
  d <- posterior::as_draws_df(res$post.samples)
  miss <- setdiff(vars, names(d))
  if (length(miss)) stop(sprintf("hdbayes returned no draws for %s", paste(miss, collapse = ", ")), call. = FALSE)
  inf <- if (length(cf$historical) >= 2) res$post.samples.bhm else res$post.samples.pp
  vars_v <- if (length(cf$historical) >= 2) vars else c("a_cur", cf$covariates, "trt")
  ess_rhat <- function(x, v = vars) {
    s <- posterior::summarise_draws(posterior::subset_draws(posterior::as_draws_df(x), variable = v), "rhat", "ess_bulk")
    c(max_rhat = max(s$rhat, na.rm = TRUE), min_ess_bulk = min(s$ess_bulk, na.rm = TRUE))
  }
  di <- ess_rhat(inf); dv <- ess_rhat(res$post.samples.vague, vars_v)
  list(alpha = d[["(Intercept)"]], gamma = if (K) as.matrix(as.data.frame(d)[, cf$covariates, drop = FALSE]) else NULL, beta = d[["trt"]],
       weight = unname(res$post.weight.bhm %||% res$post.weight.pp),
       diag = list(max_rhat = max(di[["max_rhat"]], dv[["max_rhat"]]), min_ess_bulk = min(di[["min_ess_bulk"]], dv[["min_ess_bulk"]]),
                   divergent_transitions = n_div, draws_retained = nrow(d), hdbayes_version = ver,
                   # hdbayes's own convergence warnings (glm.logml.map warns on the historical-only fit's R-hat / ESS)
                   hdbayes_warnings = unique(grep("r-?hat|ess|effective sample|converge", wmsgs, ignore.case = TRUE, value = TRUE)),
                   route = if (length(cf$historical) >= 2) "hdbayes::glm.rmap" else "hdbayes::glm.post: one intercept (power prior a0 = 1) mixed with own current intercept and shared slopes, as glm.rmap mixes"))
}

# One historical study (option 3, with the vague part sharing the slopes; Steve 2026-12-20 19:32). Two models of the
# current and historical patients together, each fitted with hdbayes::glm.post:
#   informative  one intercept for both:          g(E y) = alpha + x'beta_x + d beta_d   (power prior a0 = 1)
#   vague        own intercepts, slopes shared:    g(E y) = alpha_cur [current] / alpha_hist [history] + x'beta_x + d beta_d
# Both take the slopes from the history, so the posterior weight depends on whether the current control level agrees
# with the history, as without covariates. (A vague part that also had vague slopes, as glm.rmap's, has to learn every
# slope again; the marginal likelihood penalizes each one and the vague part almost never wins, even under clear
# conflict.) Priors: alpha and alpha_hist the MAP intercept prior (meta_mean[1], meta_sd[1]); alpha_cur the vague
# intercept (vague_mean[1], vague_sd[1]); slopes and treatment as in the vague prior. Weights: prior 1 - robust_weight
# and robust_weight times each model's marginal likelihood of the current data given the history,
# m(current and history) / m(history) (hdbayes::glm.logml.post; m(history) is the same in both and cancels, so it is not
# fitted); draws resampled from the two posteriors as glm.rmap does, kept in the sampled order.
rmap_hdbayes_single_study <- function(cf, st, fam, data_list, disp, common) {
  K <- length(cf$covariates)
  post <- function(f, d, m, s) do.call(hdbayes::glm.post, c(list(formula = f, family = fam, data.list = list(d), beta.mean = m, beta.sd = s), disp, common))
  cur <- data_list[[1]]; hist <- data_list[[2]]
  both <- rbind(cbind(cur, a_cur = 1, a_hist = 0), cbind(hist, a_cur = 0, a_hist = 1))
  i_mean <- st$meta_mean[1]; i_sd <- st$meta_sd[1]
  s_mean <- st$vague_mean[1 + seq_len(K)]; s_sd <- st$vague_sd[1 + seq_len(K)]
  t_mean <- st$vague_mean[K + 2]; t_sd <- st$vague_sd[K + 2]
  d_inf <- post(cf$formula, both[, names(cur)], c(i_mean, s_mean, t_mean), c(i_sd, s_sd, t_sd))
  d_sep <- post(stats::as.formula(paste("y ~ 0 + a_cur + a_hist +", paste(c(cf$covariates, "trt"), collapse = " + "))), both,
                c(st$vague_mean[1], i_mean, s_mean, t_mean), c(st$vague_sd[1], i_sd, s_sd, t_sd))
  lm_inf <- hdbayes::glm.logml.post(post.samples = d_inf)$logml; lm_sep <- hdbayes::glm.logml.post(post.samples = d_sep)$logml
  lw <- c(log(1 - st$w_rob) + lm_inf, log(st$w_rob) + lm_sep)
  wt <- exp(lw[1] - (max(lw) + log(sum(exp(lw - max(lw))))))
  vn <- c("(Intercept)", cf$covariates, "trt")
  a <- as.data.frame(posterior::merge_chains(d_inf))[, vn, drop = FALSE]
  b <- as.data.frame(posterior::merge_chains(d_sep)); b[["(Intercept)"]] <- b[["a_cur"]]; b <- b[, vn, drop = FALSE]
  m <- min(nrow(a), nrow(b))
  pick <- stats::rbinom(m, 1, wt) == 1
  rows <- sample.int(m, m, replace = TRUE)
  mix <- a[rows, , drop = FALSE]; mix[!pick, ] <- b[rows[!pick], , drop = FALSE]   # draw i from the part picked for it
  d <- posterior::as_draws_df(mix)
  list(post.samples = d, post.weight.pp = wt, post.samples.pp = d_inf, post.samples.vague = d_sep,
       logml = list(together = lm_inf, own_intercepts = lm_sep))
}

# The covariate route when it applies: returns the result, or NULL with the reason the covariates were not used (or
# NULL silently when the dataset offers none).
rmap_try_covariates <- function(dataset, params, estimand, execution, rules) {
  cf <- rmap_covariate_frame(dataset, params$adjust %||% TRUE)
  if (is.null(cf)) return(NULL)
  if (!is.null(cf$why)) return(structure(list(), why = sprintf("covariates not used: %s; fitted with RBesT to the summary data without covariates", cf$why)))
  engine_rmap_hdbayes(dataset, params, estimand, execution, rules, cf)
}

engine_rmap_hdbayes <- function(dataset, params, estimand, execution, rules, cf) {
  K <- length(cf$covariates)
  st <- if (is_continuous(dataset)) rmap_hdbayes_settings_normal(params, dataset, K) else rmap_hdbayes_settings_binary(params, K)
  f <- rmap_hdbayes_fit(cf, st, execution$seed)
  cont <- st$cont
  Xcur <- if (K) as.matrix(cf$current[, cf$covariates, drop = FALSE]) else NULL
  g <- gcomp_draws(f$alpha, f$beta, f$gamma, Xcur, if (cont) "identity" else "logit")
  q <- if (cont) c("mean_control", "mean_treatment", "mean_difference") else c("p_control", "p_treatment", "risk_difference")
  draws <- setNames(list(g$control, g$treatment, g$difference), q)
  level <- execution$credible_level %||% 0.95
  H <- length(cf$historical); labels <- unname(cf$labels)
  per_unit <- if (K) sweep(f$gamma, 2, cf$sd, "/") else NULL
  cov_rows <- if (K) lapply(seq_len(K), function(k) list(name = labels[k], sd_in_records = unname(cf$sd[k]), posterior_mean_per_unit = mean(per_unit[, k]))) else NULL
  tau_txt <- sprintf("HalfNormal(%.4g)", st$tau_scale)
  pri <- if (cont) sprintf("intercept N(%.6g, %.4g^2) (centre %s), slopes N(0, (%g sigma_h)^2) per covariate sd, treatment N(%g, %g^2), sigma_h = %.4g",
                           st$beta_prior$mean, st$beta_prior$sd, if (identical(st$beta_prior$mean_source, "historical_mean")) "the pooled mean of all historical patients" else "set by the analyst",
                           st$covariate_prior_scale, st$trt_prior$mean, st$trt_prior$sd, st$sigma_h)
         else sprintf("intercept N(0, %g^2), slopes N(0, %g^2) per covariate sd (log-odds), treatment log odds ratio N(%g, %g^2)",
                      st$beta_prior_sd, st$covariate_prior_scale, st$trt_prior$mean, st$trt_prior$sd)
  desc <- if (H >= 2)
    sprintf("robust MAP prior with covariates (hdbayes glm.rmap): one GLM per study, intercept and every slope exchangeable across the %d historical studies and the current trial, between-study sd ~ %s each, the treatment coefficient with a near-zero between-study sd (not borrowed, its prior stays as below); MAP prior mixed with a vague prior, weight %g on the vague part; %s; the treatment coefficient is not borrowed (no treatment arm in the history); covariates %s",
            H, tau_txt, st$w_rob, pri, paste(labels, collapse = ", "))
  else sprintf("one historical study used directly (not a MAP prior: with one study the between-study sd would rest on its prior alone): the current trial pooled with the study (one intercept, power prior a0 = 1), mixed with a model that gives the current trial its own control level (intercept %s) but keeps the slopes learned from the study, weight %g on that part, mixed as hdbayes glm.rmap mixes; the covariate slopes always come from the history, only the control level is robustified; %s; the treatment coefficient is not borrowed; covariates %s",
               if (cont) sprintf("N(%.6g, %.4g^2)", st$vague_mean[1], st$vague_sd[1]) else sprintf("N(0, %g^2)", st$vague_sd[1]), st$w_rob, pri, paste(labels, collapse = ", "))
  out <- list(
    estimates = lapply(draws, draw_summary, level = level, basis = "mcmc"),
    decision_probabilities = decision_probs(rules, draws, basis = "mcmc"),
    borrowing = list(
      weight = list(value = 1 - st$w_rob, definition = "rmap_prespecified_informative_weight",
                    note = sprintf("prespecified weight of the informative part; posterior informative weight %.4g (reported separately in conflict_diagnostics)", f$weight)),
      conflict_diagnostics = c(list(posterior_informative_weight = f$weight, posterior_informative_weight_definition = "rmap_posterior_informative_weight",
                                    n_historical_studies = H, patient_data = "participant_level", patient_data_note = cf$note, covariates = cov_rows,
                                    averaging_population = sprintf("all %d current-trial participants (both arms)", nrow(cf$current))),
                               f$diag),
      prior_description = desc),
    mc_se_mean_rd = mcse_mean_chains(draws[[3]]))
  warns <- character()
  if (H == 1) warns <- c(warns, "one historical study: not a MAP prior; the current trial is pooled with the study or given its own control level, the covariate slopes always come from the study")
  if (H == 2) warns <- c(warns, "only 2 historical studies: the between-study sds are driven by their prior")
  if (is.finite(f$diag$max_rhat) && f$diag$max_rhat > 1.05) warns <- c(warns, sprintf("max Rhat %.3f > 1.05: MCMC may not have converged", f$diag$max_rhat))
  if (f$diag$divergent_transitions > 0) warns <- c(warns, sprintf("%d divergent transitions over the hdbayes fits (Stan); the estimates may be biased if many", f$diag$divergent_transitions))
  if (length(f$diag$hdbayes_warnings)) warns <- c(warns, paste("hdbayes:", f$diag$hdbayes_warnings))
  if (is.finite(f$diag$min_ess_bulk) && f$diag$min_ess_bulk < 400) warns <- c(warns, sprintf("min bulk effective sample size %.0f < 400: increase mcmc sampling", f$diag$min_ess_bulk))
  out$warnings <- warns
  out$engine <- engine_meta("hdbayes", "hdbayes", if (H >= 2) "glm.rmap" else "glm.post (pooled) + glm.post (own current intercept, shared slopes), mixed as glm.rmap")
  out$n_draws <- f$diag$draws_retained
  out
}
