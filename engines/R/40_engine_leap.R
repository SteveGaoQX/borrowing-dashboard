# Latent exchangeability prior (LEAP; Alt, Chang, Jiang, Liu, Mo, Xia & Ibrahim 2024, Biometrics, doi 10.1093/biomtc/ujae083),
# fitted with the authors' package hdbayes 0.2.0, glm.leap (CmdStan). Each historical patient belongs to the exchangeable
# class (probability gamma: it shares the current trial's regression coefficients, and for a continuous outcome its
# variance) or to a second class with its own coefficients; the current trial's patients all use the first class:
#   p(theta_1, theta_2, gamma | D, D0) ∝ f(D | theta_1) prod_i [gamma f(y_0i | x_0i, theta_1) + (1 - gamma) f(y_0i | x_0i, theta_2)]
#                                        × pi_0(theta_1) pi_0(theta_2) pi(gamma),   gamma ~ Beta(a, b) truncated to [0, b_up].
# K = 2 classes (hdbayes default; the paper's simulations). Several historical studies are stacked into one historical
# data set with one gamma, as glm.leap does. Participant-level records with at least one covariate are required; for a
# binary outcome at least one covariate must take more than two values (paper, Section 7: without one, gamma is not
# identified from the data).
#
# What the wrapper does itself (hdbayes 0.2.0 does not):
# - gamma's upper bound: default min(n / n0, 1) (paper, Section 3.4: the historical data do not dominate), n the current
#   trial's patients (both arms), n0 the historical patients; glm.leap's own default is 1. Steve 2026-12-20.
# - the design matrix is built once over all records: covariates centred and scaled over current and historical records
#   together and passed as numeric columns, so glm.leap's per-data-set model.matrix cannot code a factor or a scale() in
#   the formula differently in each data set. Historical patients have trt = 0.
# - continuous outcome: centred and scaled by the mean and SD of all records before the fit, so that hdbayes's default
#   priors (coefficients N(0, 10^2), half-normal(0, 10) on the variance) are weakly informative whatever the outcome's
#   units; results are converted back. The paper puts the half-normal on the SD; hdbayes puts it on the variance.
# - the effect over the current trial: control and treatment means averaged over all current patients (gcomp_draws, as
#   RMAP with covariates), from the exchangeable class's coefficients; binary risk difference, continuous mean difference.
# - sampler diagnostics: glm.leap returns only the draws; divergences are read from cmdstanr's messages, R-hat and bulk
#   ESS from the draws (posterior).

LEAP_HDBAYES_VERSION <- "0.2.0"

leap_frame <- function(dataset) {
  pl <- dataset$participant_level
  covs <- unlist(pl$columns$covariates)
  if (is.null(pl)) stop("LEAP needs participant-level records of the current trial and the historical data (per-patient outcome and covariates)", call. = FALSE)
  if (!length(covs)) stop("LEAP needs at least one covariate in the participant-level records (Alt et al. 2024, Section 7: without covariates the latent classes are not identified)", call. = FALSE)
  df <- read_participant_level(dataset)
  iss <- pl_issues(dataset, df)
  if (length(iss)) stop(paste(iss, collapse = "; "), call. = FALSE)
  af <- pl_analysis_frame(dataset, df)
  fr <- af$frame
  sdk <- vapply(af$covariates, function(k) stats::sd(fr[[k]]), numeric(1))
  bad <- !is.finite(sdk) | sdk <= 0
  if (any(bad)) stop(sprintf("LEAP: covariate(s) %s do not vary over the records", paste(unname(af$labels[bad]), collapse = ", ")), call. = FALSE)
  if (!is_continuous(dataset)) {   # only the historical records enter the mixture, so the check is on them
    nval <- vapply(af$covariates, function(k) length(unique(fr[[k]][fr$grp == 0L])), integer(1))
    if (all(nval <= 2))
      stop("LEAP on a binary outcome needs at least one covariate with more than two values among the historical patients, such as age (Alt et al. 2024, Section 7: with binary covariates only the exchangeability probability is barely identified from the data)", call. = FALSE)
  }
  ctr <- vapply(af$covariates, function(k) mean(fr[[k]]), numeric(1))
  for (k in af$covariates) fr[[k]] <- (fr[[k]] - ctr[[k]]) / sdk[[k]]
  cont <- is_continuous(dataset)
  y_ctr <- if (cont) mean(fr$y) else 0; y_sd <- if (cont) stats::sd(fr$y) else 1
  if (cont && (!is.finite(y_sd) || y_sd <= 0)) stop("LEAP: the outcome does not vary over the records", call. = FALSE)
  part <- function(rows) {
    d <- data.frame(y = (fr$y[rows] - y_ctr) / y_sd)
    for (k in af$covariates) d[[k]] <- fr[[k]][rows]
    d$trt <- as.integer(fr$arm[rows] == "treatment")
    d
  }
  cur <- part(which(fr$grp == 1L)); hist <- part(which(fr$grp == 0L))
  if (!nrow(hist)) stop("LEAP needs participant-level records of at least one historical patient", call. = FALSE)
  if (any(hist$trt != 0)) stop("LEAP: historical records must all be controls (the historical treatment coefficient is not defined)", call. = FALSE)
  list(current = cur, historical = hist, covariates = af$covariates, labels = af$labels, sd = sdk, cont = cont, y_ctr = y_ctr, y_sd = y_sd,
       formula = stats::as.formula(paste("y ~", paste(c(af$covariates, "trt"), collapse = " + "))))
}

leap_settings <- function(params, n, n0) {
  up <- params$gamma_upper %||% "n_over_n0"
  b_up <- if (identical(up, "n_over_n0")) min(n / n0, 1) else up
  if (!is.numeric(b_up) || length(b_up) != 1 || !is.finite(b_up) || b_up <= 0 || b_up > 1)
    stop("LEAP gamma_upper must be \"n_over_n0\" or a number in (0, 1]", call. = FALSE)
  gp <- params$gamma_prior %||% list(a = 1, b = 1)
  ab <- c(as.numeric(gp$a %||% NA), as.numeric(gp$b %||% NA))
  if (any(!is.finite(ab)) || any(ab <= 0)) stop("LEAP gamma_prior needs a > 0 and b > 0 (Beta(a, b))", call. = FALSE)
  mc <- params$mcmc %||% list()
  chains <- as.integer(mc$chains %||% 4L); iter <- as.integer(mc$iter %||% 6000L); warmup <- as.integer(mc$warmup %||% 2000L)
  ad <- as.numeric(mc$adapt_delta %||% 0.8)
  if (any(!is.finite(c(chains, iter, warmup))) || chains < 2 || warmup < 1 || chains * (iter - warmup) < 1000)
    stop("mcmc needs at least two chains, at least one warmup iteration and chains x (iter - warmup) >= 1000 retained draws", call. = FALSE)
  if (!is.finite(ad) || ad < 0.1 || ad >= 1) stop("mcmc adapt_delta must lie in [0.1, 1)", call. = FALSE)
  list(gamma_upper = b_up, gamma_upper_rule = if (identical(up, "n_over_n0")) sprintf("min(n / n0, 1) = min(%d / %d, 1)", n, n0) else "set by the analyst",
       prob_conc = ab, chains = chains, warmup = warmup, sampling = iter - warmup, adapt_delta = ad)
}

leap_fit <- function(lf, st, seed) {
  for (p in c("hdbayes", "posterior", "cmdstanr")) need_package(p)
  if (is.null(tryCatch(cmdstanr::cmdstan_version(error_on_NA = FALSE), error = function(e) NULL)))   # same message as cmdstan_setup
    stop("CmdStan was not found: install it (cmdstanr::install_cmdstan()) or point the CMDSTAN environment variable at an installation", call. = FALSE)
  ver <- as.character(utils::packageVersion("hdbayes"))
  if (!identical(ver, LEAP_HDBAYES_VERSION)) stop(sprintf("LEAP is checked with hdbayes %s only; found %s", LEAP_HDBAYES_VERSION, ver), call. = FALSE)
  fam <- if (lf$cont) stats::gaussian() else stats::binomial("logit")
  out_dir <- tempfile("cmdstan-"); dir.create(out_dir)   # own folder: cmdstanr's file names can clash within a minute
  on.exit(unlink(out_dir, recursive = TRUE), add = TRUE)
  set.seed(seed)
  msgs <- character()
  utils::capture.output(res <- suppressWarnings(withCallingHandlers(tryCatch(
    hdbayes::glm.leap(formula = lf$formula, family = fam, data.list = list(lf$current, lf$historical), K = 2,
                      prob.conc = st$prob_conc, gamma.lower = 0, gamma.upper = st$gamma_upper,
                      iter_warmup = st$warmup, iter_sampling = st$sampling, chains = st$chains,
                      seed = seed, refresh = 0, show_messages = FALSE, output_dir = out_dir, adapt_delta = st$adapt_delta),
    error = function(e) e), warning = function(w) invokeRestart("muffleWarning"),
    message = function(m) { msgs <<- c(msgs, conditionMessage(m)); invokeRestart("muffleMessage") })))
  if (inherits(res, "error")) stop(sprintf("hdbayes glm.leap failed: %s", conditionMessage(res)), call. = FALSE)
  div <- regmatches(msgs, regexpr("[0-9]+ of [0-9]+ \\([^)]*\\) transitions ended with a divergence", msgs))
  d <- posterior::as_draws_df(res)
  vars <- c("(Intercept)", lf$covariates, "trt", "probs[1]", if (lf$cont) "dispersion[1]")
  miss <- setdiff(vars, names(d))
  if (length(miss)) stop(sprintf("hdbayes glm.leap returned no draws for %s", paste(miss, collapse = ", ")), call. = FALSE)
  s <- posterior::summarise_draws(posterior::subset_draws(d, variable = vars), "rhat", "ess_bulk")
  K <- length(lf$covariates)
  list(alpha = d[["(Intercept)"]], beta = d[["trt"]], gamma_cov = if (K) as.matrix(as.data.frame(d)[, lf$covariates, drop = FALSE]) else NULL,
       exch = d[["probs[1]"]], disp = if (lf$cont) d[["dispersion[1]"]] else NULL, chain = d$.chain,
       diag = list(max_rhat = max(s$rhat, na.rm = TRUE), min_ess_bulk = min(s$ess_bulk, na.rm = TRUE),
                   divergent_transitions = sum(as.integer(sub(" of .*", "", div))), draws_retained = nrow(d), hdbayes_version = ver))
}

engine_leap <- function(dataset, params, estimand, execution, rules = list()) {
  lf <- leap_frame(dataset)
  n <- nrow(lf$current); n0 <- nrow(lf$historical)
  st <- leap_settings(params, n, n0)
  f <- leap_fit(lf, st, execution$seed)
  cont <- lf$cont
  Xcur <- as.matrix(lf$current[, lf$covariates, drop = FALSE])
  g <- gcomp_draws(f$alpha, f$beta, f$gamma_cov, Xcur, if (cont) "identity" else "logit")   # 05_wrapper_helpers.R
  if (cont) {   # back to the outcome's units
    g$control <- lf$y_ctr + lf$y_sd * g$control; g$treatment <- lf$y_ctr + lf$y_sd * g$treatment; g$difference <- lf$y_sd * g$difference
  }
  q <- if (cont) c("mean_control", "mean_treatment", "mean_difference") else c("p_control", "p_treatment", "risk_difference")
  draws <- setNames(list(g$control, g$treatment, g$difference), q)
  level <- execution$credible_level %||% 0.95
  labels <- unname(lf$labels)
  gm <- mean(f$exch)
  out <- list(
    estimates = lapply(draws, draw_summary, level = level, basis = "mcmc"),
    decision_probabilities = decision_probs(rules, draws, basis = "mcmc", chains = st$chains),   # draws in chain order
    borrowing = list(
      weight = list(value = gm, definition = "leap_exchangeability_posterior_mean",
                    note = sprintf("posterior mean of gamma, the probability that a historical patient is exchangeable with the current trial (prior Beta(%g, %g) on [0, %.4g]); gamma x n0 = %.1f of the %d historical patients, a mixing-weight equivalent, not the expected number of these patients in the exchangeable class", st$prob_conc[1], st$prob_conc[2], st$gamma_upper, gm * n0, n0)),
      conflict_diagnostics = c(list(gamma_posterior_mean = gm, gamma_posterior_quantiles = unname(stats::quantile(f$exch, c(0.025, 0.5, 0.975))),
                                    gamma_upper = st$gamma_upper, gamma_upper_rule = st$gamma_upper_rule, gamma_prior = list(a = st$prob_conc[1], b = st$prob_conc[2]),
                                    gamma_times_n_historical = gm * n0,
                                    gamma_times_n_historical_definition = "posterior mean of gamma times the number of historical patients: a mixing-weight equivalent, not the expected number of the observed historical patients in the exchangeable class (their membership also depends on their outcomes)",
                                    n_current = n, n_historical = n0,
                                    historical_studies_stacked = length(dataset$historical %||% list()),
                                    patient_data = "participant_level", covariates = labels,
                                    averaging_population = sprintf("all %d current-trial participants (both arms)", n)),
                               if (cont) list(outcome_centre = lf$y_ctr, outcome_sd = lf$y_sd), f$diag),
      prior_description = sprintf(paste0("LEAP (hdbayes glm.leap, K = 2): each of the %d historical patients is exchangeable with the current trial with probability gamma ~ Beta(%g, %g) on [0, %.4g] (%s), ",
                                         "otherwise in a second class with its own coefficients; coefficients N(0, 10^2) in both classes%s; covariates %s centred and scaled over all records"),
                                  n0, st$prob_conc[1], st$prob_conc[2], st$gamma_upper, st$gamma_upper_rule,
                                  if (cont) sprintf(", variance half-normal(0, 10) in each class, all on the outcome centred at %.6g and scaled by %.6g (the mean and SD of all records)", lf$y_ctr, lf$y_sd) else " (log-odds scale)",
                                  paste(labels, collapse = ", "))),
    mc_se_mean_rd = mcse_mean_chains(draws[[3]], st$chains))   # draws in chain order
  warns <- character()
  if (length(dataset$historical %||% list()) > 1) warns <- c(warns, sprintf("%d historical studies stacked into one historical data set with one gamma (as glm.leap does); differences between them are not modelled", length(dataset$historical)))
  if (st$gamma_upper < 1 && stats::quantile(f$exch, 0.5) > 0.9 * st$gamma_upper)
    warns <- c(warns, sprintf("gamma presses against its upper bound %.4g: the bound, not the data, limits the borrowing", st$gamma_upper))
  if (is.finite(f$diag$max_rhat) && f$diag$max_rhat > 1.05) warns <- c(warns, sprintf("max Rhat %.3f > 1.05: MCMC may not have converged", f$diag$max_rhat))
  if (f$diag$divergent_transitions > 0) warns <- c(warns, sprintf("%d divergent transitions (Stan); the estimates may be biased if many", f$diag$divergent_transitions))
  if (is.finite(f$diag$min_ess_bulk) && f$diag$min_ess_bulk < 400) warns <- c(warns, sprintf("min bulk effective sample size %.0f < 400: increase mcmc sampling", f$diag$min_ess_bulk))
  out$warnings <- warns
  out$engine <- engine_meta("hdbayes", "hdbayes", "glm.leap (K = 2), design matrix and gamma bound built by the wrapper")
  out$n_draws <- f$diag$draws_retained
  out
}
