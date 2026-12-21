# PP_FIXED, NPP, NO_BORROW and FULL_POOL on a survival endpoint: hdbayes 0.2.0's piecewise exponential (PWE) power priors, fitted
# with CmdStan (docs/design/SURVIVAL_ENDPOINT.md, "Power priors on survival: hdbayes"). The model is the one of
# Psioda, Soukup & Ibrahim (2018) and of hdbayes `pwe.pp` / `pwe.npp`, on the dataset's time breaks 0 = b_0 < ... < b_K
# (follow-up beyond b_K is censored at b_K):
#   hazard of patient i in interval k:  h_i(t) = lambda_k exp(log_hr z_i + x_i' gamma)
#   lambda_k: baseline hazard, shared by the current and the external controls; half-normal(0, sd) initial prior
#             (hdbayes' default sd 10, or the configuration's baseline_prior)
#   log_hr:   treatment coefficient z_i (0/1), the estimand's log_hr_prior; not borrowed (external rows are controls)
#   gamma:    covariate coefficients (only with covariates), N(0, 10^2) (hdbayes' default), shared and discounted
#   PP_FIXED: every external row's log likelihood times one fixed a0 (hdbayes stacks the external studies into one data
#             set with one a0);  NPP: a0 ~ Beta(a, b), the power prior divided by C(a0), estimated on an a0 grid.
# RMST, survival at t* and the log HR of both arms all come from this one fit (treatment hazard = control hazard x HR).
# NO_BORROW (2.0): hdbayes pwe.post on the current trial only; FULL_POOL (2.0): pwe.pp with a0 = 1; so they are this
# model's a0 = 0 / 1 ends. The previous engines stay as named references: PP_FIXED, NO_BORROW and FULL_POOL engine
# "analytic" (engine_pp_fixed_survival, independent Gamma hazards per arm; also used by EB_PP) and NPP engine
# "quadrature" (engine_npp_quadrature_survival).
#
# Data. hdbayes takes one row per patient (time, event, covariates) and no case weights. Two routes:
#  * records: the participant-level records, when the configuration adjusts (adjust, default true), the records list
#    covariates, every external study is given as records and the records agree with the interval summaries; time
#    beyond b_K is censored at b_K;
#  * summaries (otherwise): the PWE likelihood of a group of patients with one linear predictor depends on its data only
#    through the events r_k and the exposure E_k of every interval, so each group (current control, current treatment,
#    every external study) is replaced by whole pseudo-patients with exactly those totals (pwe_pseudo_records). Their
#    likelihood equals that of any set of patients with the same summaries, so the fit is exact, not an approximation.
#    Summaries no set of whole patients can have are refused.
# Before every fit, the events and exposure per interval of the Stan data hdbayes builds are recomputed and checked
# against the dataset (power_prior_surv_check_data).
HDBAYES_SURVIVAL_VERSION <- "0.2.0"
POWER_PRIOR_SURVIVAL_LABEL <- c(PP_FIXED = "PP_FIXED (hdbayes pwe.pp)", NPP = "NPP (hdbayes pwe.npp)")
POWER_PRIOR_SURVIVAL_ANCHORS <- "At a0 = 0 / 1 this proportional-hazards model is NO_BORROW / FULL_POOL (their engine hdbayes)"

# The survival power-prior configurations and anchors, by engine: hdbayes (default) or the previous engine kept as a
# reference.
engine_power_prior_survival <- function(method_id, dataset, params, estimand, execution, rules = list()) {
  eng <- params$engine %||% "hdbayes"
  # settings of one engine given to the other would be silently ignored (adjust has a default and is ignored by the
  # previous engines, which have no covariates)
  stray <- if (identical(eng, "hdbayes")) intersect(names(params), "grid_size") else intersect(names(params), c("baseline_prior", "mcmc", "a0_grid"))
  if (length(stray))
    stop(sprintf("survival %s: %s %s only for engine %s", method_id, paste(stray, collapse = ", "), if (length(stray) > 1) "apply" else "applies",
                 if (identical(eng, "hdbayes")) "quadrature" else "hdbayes"), call. = FALSE)
  if (method_id %in% c("NO_BORROW", "FULL_POOL")) {
    # checked by name: a0 is no setting of the anchors (or of NPP, whose parameters this function also reads), only refused
    if ("a0" %in% names(params)) stop(sprintf("%s takes no a0", method_id), call. = FALSE)
    a0 <- if (identical(method_id, "NO_BORROW")) 0 else 1
    return(switch(eng,
      hdbayes = if (a0 == 0) engine_no_borrow_survival_hdbayes(dataset, params, estimand, execution, rules)
                else engine_full_pool_survival_hdbayes(dataset, params, estimand, execution, rules),
      analytic = engine_pp_fixed_survival(dataset, list(a0 = a0), estimand, execution, rules),
      stop(sprintf("survival %s engine '%s' does not exist (hdbayes, or analytic: the previous closed-form engine, kept as a reference)", method_id, eng), call. = FALSE)))
  }
  if (identical(method_id, "PP_FIXED")) switch(eng,
    hdbayes = engine_pp_fixed_survival_hdbayes(dataset, params, estimand, execution, rules),
    analytic = engine_pp_fixed_survival(dataset, params, estimand, execution, rules),
    stop(sprintf("survival PP_FIXED engine '%s' does not exist (hdbayes, or analytic: the previous closed-form engine, kept as a reference)", eng), call. = FALSE))
  else switch(eng,
    hdbayes = engine_npp_survival_hdbayes(dataset, params, estimand, execution, rules),
    quadrature = engine_npp_quadrature_survival(dataset, params, estimand, execution, rules),
    stop(sprintf("survival NPP engine '%s' does not exist (hdbayes, or quadrature: the previous Gamma engine, kept as a reference)", eng), call. = FALSE))
}

# ---- data ------------------------------------------------------------------------------------------------------------
# Events and exposure of records in every interval (b_{k-1}, b_k]; time beyond b_K counts as censored at b_K (the rule of
# survival.interval_summary in Python).
pwe_interval_stats <- function(time, event, b) {
  K <- length(b) - 1L
  list(r = vapply(seq_len(K), function(k) sum(event == 1 & time > b[k] & time <= b[k + 1]), numeric(1)),
       E = vapply(seq_len(K), function(k) sum(pmax(0, pmin(time, b[k + 1]) - b[k])), numeric(1)))
}

# Whole pseudo-patients with exactly the events r_k and the exposure E_k of every interval. A patient whose follow-up ends
# in interval k at b_{k-1} + x spends the full length len_j in every earlier interval j and x in interval k. Working back
# from the last interval with S = the patients whose follow-up ends after interval k (they spend len_k S in it), interval
# k needs n_k = max(r_k, ceiling(R_k / len_k)) patients ending in it, R_k = E_k - len_k S its remaining exposure; all of
# them end at b_{k-1} + R_k / n_k, r_k with an event and the rest censored. Each n_k is the smallest that works and a
# larger S only shrinks what the earlier intervals can hold, so this succeeds whenever any set of whole patients has these
# summaries. It fails, and the summaries are refused, when an interval has less exposure than the patients needed for
# the later intervals spend in it, or has events but no exposure of its own.
pwe_pseudo_records <- function(r, E, b, label, max_rows = 1e6) {
  K <- length(b) - 1L; len <- diff(b)
  if (length(r) != K || length(E) != K || any(!is.finite(c(r, E))) || any(r < 0) || any(E < 0) || any(r != round(r)))
    stop(sprintf("%s: events and exposure must be %d finite nonnegative numbers (events whole)", label, K), call. = FALSE)
  n <- numeric(K); x <- numeric(K); S <- 0
  for (k in K:1) {
    R <- E[k] - len[k] * S
    tol <- 1e-9 * max(E[k], len[k] * S, len[k])
    if (R < -tol)
      stop(sprintf("%s: interval %d (%g, %g] has exposure %g, less than the %g that the %d patients still followed after it must spend in it (%d x %g); no set of whole patients has these interval summaries",
                   label, k, b[k], b[k + 1], E[k], len[k] * S, as.integer(S), as.integer(S), len[k]), call. = FALSE)
    R <- max(R, 0)
    if (r[k] > 0 && R <= tol)
      stop(sprintf("%s: interval %d (%g, %g] has %g events but no exposure of its own beyond the follow-up passing through to later intervals; no set of whole patients has these interval summaries",
                   label, k, b[k], b[k + 1], r[k]), call. = FALSE)
    n[k] <- if (R > tol) max(r[k], ceiling(R / len[k] - 1e-9)) else r[k]
    x[k] <- if (n[k] > 0) min(R / n[k], len[k]) else 0
    S <- S + n[k]
    if (S > max_rows) stop(sprintf("%s: the interval summaries need more than %g patients", label, max_rows), call. = FALSE)
  }
  ks <- which(n > 0)
  data.frame(time = rep(pmin(b[ks] + x[ks], b[ks + 1]), n[ks]),
             event = unlist(lapply(ks, function(k) rep(c(1L, 0L), c(r[k], n[k] - r[k])))))
}

# The data hdbayes is given: list(current = data.frame(time, event, trt, cov_1..), external = data.frame(...) or NULL,
# covariates, labels, source, note, warnings, expected = events and exposure per interval of the groups current control,
# current treatment and external (all studies) that the Stan data must carry, X = covariates of the current-trial
# participants, the population the RMST and survival are averaged over).
power_prior_surv_data <- function(dataset, adjust = TRUE, who = "PP_FIXED", current_only = FALSE) {
  if (!is.logical(adjust) || length(adjust) != 1 || is.na(adjust)) stop("adjust must be true or false", call. = FALSE)
  b <- surv_breaks(dataset); bK <- tail(b, 1)
  hs <- hist_surv(dataset)
  cc <- arm_surv(dataset$current$control); tt <- arm_surv(dataset$current$treatment)
  agg <- list(control = cc[c("r", "E")], treatment = tt[c("r", "E")],
              external = if (hs$H) list(r = colSums(hs$r), E = colSums(hs$E)))
  # whether the external data carry any information: decided from their summed interval exposure on both routes (records
  # of external patients all censored at time 0 are rows without information, as an all-zero summary is)
  no_ext_info <- hs$H > 0 && sum(hs$E) <= 0
  no_ext_warning <- "the external studies have no follow-up in the time breaks (0 events and 0 exposure in every interval): nothing is borrowed"
  pl <- dataset$participant_level
  covs <- unlist(pl$columns$covariates)
  why <- NULL
  if (!is.null(pl) && adjust && length(covs) && hs$H) {
    af <- tryCatch(survival_records_frame(dataset, who, "the outcome model", need_n = FALSE), error = function(e) e)
    if (!inherits(af, "error")) {
      fr <- af$frame
      fr$event <- as.integer(fr$event == 1 & fr$time <= bK); fr$time <- pmin(fr$time, bK)
      fr$trt <- as.integer(fr$arm == "treatment")
      grp <- list(control = fr$grp == 1 & fr$trt == 0, treatment = fr$grp == 1 & fr$trt == 1, external = fr$grp == 0)
      got <- lapply(grp, function(m) pwe_interval_stats(fr$time[m], fr$event[m], b))
      bad <- names(grp)[vapply(names(grp), function(g)
        any(got[[g]]$r != agg[[g]]$r) || any(abs(got[[g]]$E - agg[[g]]$E) > 1e-6 * pmax(abs(got[[g]]$E), abs(agg[[g]]$E))), logical(1))]
      if (!length(bad)) {
        keep <- c("time", "event", "trt", af$covariates)
        cur <- fr[fr$grp == 1, keep]; ext <- fr[fr$grp == 0, keep]
        if (no_ext_info) { ext <- NULL; got$external <- NULL }
        return(list(current = cur, external = ext, covariates = af$covariates, labels = af$labels, source = "participant_level",
                    expected = got, X = as.matrix(cur[, af$covariates, drop = FALSE]),
                    warnings = if (no_ext_info) no_ext_warning else character(),
                    note = sprintf("participant-level records: %d current-trial patients and %d external controls; covariates %s",
                                   nrow(cur), if (is.null(ext)) 0L else nrow(ext), paste(af$labels, collapse = ", "))))
      }
      why <- sprintf("the records disagree with the interval summaries of %s", paste(bad, collapse = ", "))
    } else why <- conditionMessage(af)
  }
  # a group with no follow-up at all (every interval 0 events and 0 exposure) gives no rows
  rows <- function(v, trt, label) { pr <- pwe_pseudo_records(v$r, v$E, b, label); pr$trt <- rep(as.integer(trt), nrow(pr)); pr }
  cur <- rbind(rows(agg$control, 0L, "current control"), rows(agg$treatment, 1L, "current treatment"))
  # current_only (NO_BORROW): no external pseudo-patients, which an external summary might not allow
  ext <- if (hs$H && !current_only) do.call(rbind, lapply(seq_len(hs$H), function(h)
    rows(list(r = hs$r[h, ], E = hs$E[h, ]), 0L, sprintf("historical study %s", hs$id[h]))))
  if (no_ext_info || (!is.null(ext) && !nrow(ext))) ext <- NULL
  if (!nrow(cur)) stop("the current trial has no follow-up in the time breaks", call. = FALSE)
  warns <- if (is.null(why)) character() else
    sprintf("covariates not used: the participant-level records cannot be used (%s); fitted to the interval summaries without covariates", why)
  note <- sprintf("interval summaries (events and exposure per interval of each arm and external study, as whole pseudo-patients with exactly those totals): %d current-trial and %d external rows, no covariates%s",
                  nrow(cur), if (is.null(ext)) 0L else nrow(ext),
                  if (!is.null(why)) " (the records could not be used)" else if (!is.null(pl) && !adjust && length(covs)) " (adjust = false)" else "")
  if (hs$H && is.null(ext)) warns <- c(warns, no_ext_warning)
  list(current = cur, external = ext, covariates = character(), labels = setNames(character(), character()), source = "summary",
       expected = if (is.null(ext)) agg[c("control", "treatment")] else agg, X = NULL, warnings = warns, note = note)
}

# The events and exposure per interval that hdbayes' Stan data carry, by group (current control / treatment from the
# treatment column of X1, external from y0), must equal the expected ones: guards the pseudo-records and the interval
# index hdbayes assigns every row.
power_prior_surv_check_data <- function(sd, expected, tol = 1e-9) {
  b <- as.numeric(sd$breaks); K <- sd$J
  stats <- function(y, j, d) {
    len <- diff(b)
    E <- vapply(seq_len(K), function(k) sum(ifelse(j > k, len[k], ifelse(j == k, y - b[k], 0))), numeric(1))
    r <- vapply(seq_len(K), function(k) sum(d == 1 & j == k), numeric(1))
    list(r = r, E = E)
  }
  trt <- sd$X1[, 1]
  got <- list(control = stats(sd$y1[trt == 0], sd$intindx[trt == 0], sd$death_ind[trt == 0]),
              treatment = stats(sd$y1[trt == 1], sd$intindx[trt == 1], sd$death_ind[trt == 1]))
  if (!is.null(expected$external)) got$external <- stats(sd$y0, sd$intindx0, sd$death_ind0)
  for (g in names(got)) for (q in c("r", "E")) {
    a <- got[[g]][[q]]; e <- as.numeric(expected[[g]][[q]])
    if (length(a) != length(e) || any(abs(a - e) > tol * pmax(1, abs(e))))
      stop(sprintf("hdbayes data check failed for %s %s: %s vs %s", g, if (q == "r") "events" else "exposure",
                   paste(signif(a, 8), collapse = ", "), paste(signif(e, 8), collapse = ", ")), call. = FALSE)
  }
  invisible(TRUE)
}

# ---- settings, model, sampling ---------------------------------------------------------------------------------------
# MCMC as COMMENSURATE_SURV: 4 chains, 1000 warmup, iter (warmup included) = warmup + ceiling(n_draws / chains), so the
# plan's n_draws sets the draws kept; adapt_delta and max_treedepth default to cmdstanr's (0.8, 10), the settings hdbayes
# samples with. Baseline prior half-normal(0, 10) (hdbayes' default) unless the configuration sets baseline_prior.sd.
power_prior_surv_params <- function(params, execution = list()) {
  base <- params$baseline_prior %||% list(dist = "half_normal", sd = 10)
  if (!identical(base$dist, "half_normal") || length(base$sd) != 1 || !is.finite(as.numeric(base$sd)) || as.numeric(base$sd) <= 0)
    stop("baseline_prior must be {dist: half_normal, sd > 0} (hdbayes' prior on every interval's baseline hazard)", call. = FALSE)
  mc <- params$mcmc %||% list()
  chains <- as.integer(mc$chains %||% 4L); warmup <- as.integer(mc$warmup %||% 1000L)
  iter <- as.integer(mc$iter %||% (warmup + ceiling((execution$n_draws %||% 20000L) / chains)))
  adapt <- as.numeric(mc$adapt_delta %||% 0.8); depth <- as.integer(mc$max_treedepth %||% 10L)
  if (any(!is.finite(c(chains, iter, warmup))) || chains < 2 || warmup < 0 || iter <= warmup || chains * (iter - warmup) < 1000)
    stop("mcmc needs at least two chains and 1000 retained draws", call. = FALSE)
  if (!is.finite(adapt) || adapt <= 0 || adapt >= 1 || !is.finite(depth) || depth < 1) stop("invalid mcmc adapt_delta or max_treedepth", call. = FALSE)
  list(baseline_sd = as.numeric(base$sd), adjust = params$adjust %||% TRUE,
       mcmc = list(chains = chains, iter = iter, warmup = warmup, adapt_delta = adapt, max_treedepth = depth))
}

# hdbayes' own Stan program (bin/stan/<name>.stan of the installed package), compiled into the CmdStan cache of
# cmdstan_setup() under its lock, not into the package library (hdbayes itself compiles there through instantiate).
.hdbayes_models <- new.env(parent = emptyenv())
hdbayes_model <- function(cs, name) {
  key <- paste(cs$version, name)
  if (!is.null(.hdbayes_models[[key]])) return(.hdbayes_models[[key]])
  src <- system.file("bin", "stan", paste0(name, ".stan"), package = "hdbayes")
  if (!nzchar(src)) stop(sprintf("hdbayes has no Stan program %s", name), call. = FALSE)
  m <- cmdstan_cached(cs, cmdstanr::cmdstan_model(cmdstanr::write_stan_file(readLines(src, warn = FALSE), dir = cs$cache_dir), quiet = TRUE))
  .hdbayes_models[[key]] <- m
  m
}

hdbayes_setup <- function() {
  cs <- cmdstan_setup(c("hdbayes", "survival", "bridgesampling", "digest"))
  ver <- as.character(utils::packageVersion("hdbayes"))
  if (!identical(ver, HDBAYES_SURVIVAL_VERSION))
    stop(sprintf("the survival power priors are checked with hdbayes %s only (its Stan programs and data layout are used directly); found %s",
                 HDBAYES_SURVIVAL_VERSION, ver), call. = FALSE)
  c(cs, list(hdbayes_version = ver))
}

hdbayes_sample <- function(cs, name, data, mc, seed, label) {
  mod <- hdbayes_model(cs, name)
  pc <- min(mc$chains, max(1L, suppressWarnings(as.integer(Sys.getenv("MC_CORES", "1"))), na.rm = TRUE))
  log <- utils::capture.output(fit <- tryCatch(
    mod$sample(data = data, chains = mc$chains, parallel_chains = pc, iter_warmup = mc$warmup, iter_sampling = mc$iter - mc$warmup,
               seed = seed, adapt_delta = mc$adapt_delta, max_treedepth = mc$max_treedepth, refresh = 0, show_messages = FALSE,
               show_exceptions = FALSE),
    error = function(e) e))
  if (inherits(fit, "error"))
    stop(paste(c(sprintf("%s failed: %s", label, conditionMessage(fit)), utils::tail(log[nzchar(log)], 5)), collapse = "\n"), call. = FALSE)
  cmdstan_check_chains(fit, log, label)
  fit
}

power_prior_surv_formula <- function(covariates)
  stats::as.formula(paste("survival::Surv(time, event) ~", paste(c("trt", covariates), collapse = " + ")))

# ---- the fit and its result -----------------------------------------------------------------------------------------
# Everything both methods share once the draws are there: hazards of both arms, the population multipliers with
# covariates, the summaries through assemble_survival, diagnostics and the log-HR label.
power_prior_surv_result <- function(fit, extra_vars, pd, dataset, estimand, execution, rules, cs, label) {
  K <- length(surv_breaks(dataset)) - 1L
  p <- length(pd$covariates)
  vars <- c(sprintf("lambda[%d]", seq_len(K)), sprintf("beta[%d]", seq_len(1L + p)), extra_vars)
  dr <- cmdstan_draws_by_chain(fit, vars)
  diag <- c(cmdstan_fit_diagnostics(fit, vars), list(cmdstan_version = cs$version, hdbayes_version = cs$hdbayes_version))
  chains <- attr(dr, "chains")
  Lc <- do.call(cbind, dr[sprintf("lambda[%d]", seq_len(K))])
  beta <- dr[["beta[1]"]]
  Lt <- Lc * exp(beta)
  M <- if (p) exp(do.call(cbind, dr[sprintf("beta[%d]", 1L + seq_len(p))]) %*% t(pd$X))   # draws x current participants
  loghr <- if (wants_log_hr(estimand, rules)) list(draws = beta, basis = "mcmc") else NULL
  out <- assemble_survival(Lc, dataset, estimand, execution, rules, log_hr = loghr, basis = "mcmc", chains = chains,
                           treatment_hazards = Lt, population = M)
  out$survival$log_hr$label <- if (p) "conditional" else "marginal"
  out$survival$log_hr$definition <- if (p)
    sprintf("conditional log hazard ratio (treatment vs control, given the covariates %s): the treatment coefficient of the proportional-hazards piecewise-exponential model hdbayes fits; RMST and survival are averaged over the current-trial participants' covariates", paste(pd$labels, collapse = ", "))
  else "log hazard ratio (treatment vs control, no covariates): the treatment coefficient of the proportional-hazards piecewise-exponential model hdbayes fits, treatment hazard = control hazard x exp(log_hr) in every interval; RMST and survival come from the same draws"
  mcse <- function(v) mcse_mean_chains(v, chains)
  out$diag <- diag
  out$mcse <- list(log_hr = mcse(beta), control_log_hazards = unname(apply(log(Lc), 2, mcse)))
  out$dr <- dr
  out$n_draws <- diag$draws_retained
  out$warnings <- c(out$warnings, pd$warnings,
                    sprintf("%s: the plan's Gamma control and treatment priors are not used by this model (baseline hazards: half-normal; treatment: the log HR prior).", label),
                    mcmc_warnings(diag))
  out
}

# Plug-in effective control prior for the cross-method comparison (ENE, borrowed fraction, prior-predictive check): per
# interval Gamma(vague shape + a0 sum_h r_hk, vague rate + a0 sum_h E_hk), the events and exposure the power prior takes
# from the external data at a0, on the plan's vague scale (as for the previous engine). hdbayes' half-normal initial
# prior on the baseline hazards and, with covariates, the covariate effects are not in it.
power_prior_surv_borrowing <- function(dataset, estimand, a0) {
  hs <- hist_surv(dataset); cc <- arm_surv(dataset$current$control)
  vague <- need_gamma_prior(estimand$control_vague_prior, "estimand.control_vague_prior")
  pr <- pp_fixed_gamma_prior(hs, rep(a0, hs$H), vague)
  list(prior_ess = list(list(value = sum(pr$shape), definition = "gamma_shape_events",
                             note = sprintf("plug-in at a0 = %.4g: the plan's vague shape plus a0 x the external events of every interval (events the power prior takes from the external data); hdbayes' half-normal initial prior is not counted", a0))),
       control_prior_mixture = lapply(seq_len(hs$K), function(k) list(weight = 1, shape = pr$shape[k], rate = pr$rate[k], interval = k, component = "power_prior_event_plug_in")),
       survival_ene = list(posterior = pr$shape + cc$r, reference = vague$shape + cc$r,
                           reference_label = "no borrowing: the plan's vague Gamma prior and the current control data (closed form), with the a0-weighted external events added for the method (plug-in)"))
}

# hdbayes' Stan data for pwe.pp / pwe.npp (its own data functions) from the rows of power_prior_surv_data.
power_prior_surv_standat <- function(fun, pd, dataset, estimand, pr, ...) {
  lhr <- log_hr_prior(estimand)
  p <- length(pd$covariates)
  dl <- c(list(pd$current), if (!is.null(pd$external)) list(pd$external))
  sd <- fun(formula = power_prior_surv_formula(pd$covariates), data.list = dl, breaks = surv_breaks(dataset),
            beta.mean = c(lhr$mean, rep(0, p)), beta.sd = c(lhr$sd, rep(10, p)),
            base.hazard.mean = 0, base.hazard.sd = pr$baseline_sd, ...)
  if (!identical(colnames(sd$X1)[1], "trt")) stop("hdbayes data: the first column of the design matrix is not the treatment indicator", call. = FALSE)
  power_prior_surv_check_data(sd, pd$expected)
  sd
}

engine_pp_fixed_survival_hdbayes <- function(dataset, params, estimand, execution, rules = list(), label = "PP_FIXED") {
  pr <- power_prior_surv_params(params, execution)
  hs <- hist_surv(dataset)
  a0 <- params$a0
  if (is.null(a0)) stop("PP_FIXED requires params$a0", call. = FALSE)
  a0 <- as.numeric(unlist(a0))
  if (!length(a0) || any(!is.finite(a0)) || any(a0 < 0 | a0 > 1)) stop("a0 must lie in [0, 1]", call. = FALSE)
  if (length(unique(a0)) > 1)
    stop("survival PP_FIXED (hdbayes pwe.pp) takes one a0 for all historical studies: hdbayes stacks them into one external data set. Give one value (per-study a0 needs engine = \"analytic\", the previous independent-hazard engine)", call. = FALSE)
  a0 <- a0[1]
  pd <- power_prior_surv_data(dataset, pr$adjust, label)
  cs <- hdbayes_setup()
  sd <- power_prior_surv_standat(hdbayes:::get.pwe.stan.data.pp, pd, dataset, estimand, pr, a0 = a0)
  fit <- hdbayes_sample(cs, "pwe_pp", sd, pr$mcmc, execution$seed, "hdbayes pwe.pp sampling")
  on.exit(cmdstan_remove_files(fit), add = TRUE)
  out <- power_prior_surv_result(fit, character(), pd, dataset, estimand, execution, rules, cs, label)
  bw <- power_prior_surv_borrowing(dataset, estimand, if (hs$H) a0 else 0)
  out$borrowing <- c(
    list(weight = list(value = if (hs$H) a0 else 0, definition = "a0_fixed",
                       note = paste0(if (hs$H > 1) "one a0 for all historical studies (hdbayes stacks them into one external data set). " else "",
                                     POWER_PRIOR_SURVIVAL_ANCHORS, ".")),
         conflict_diagnostics = c(list(covariates = I(unname(pd$labels)), data_source = pd$source, data_note = pd$note, historical_studies_pooled = hs$H,
                                       log_hr_posterior_mcse = out$mcse$log_hr, control_log_hazard_mcse = out$mcse$control_log_hazards), out$diag),
         prior_description = sprintf("hdbayes pwe.pp: proportional hazards, baseline hazard of each of %d intervals shared by current and external controls, half-normal(0, %g) initial prior; every external patient's log likelihood x a0 = %s; log HR ~ N(%g, %g^2)%s. %s",
                                     hs$K, pr$baseline_sd, if (hs$H) format(signif(a0, 4)) else "n/a (no external data)",
                                     log_hr_prior(estimand)$mean, log_hr_prior(estimand)$sd,
                                     if (length(pd$covariates)) sprintf("; covariates %s, N(0, 10^2), shared and discounted", paste(pd$labels, collapse = ", ")) else "",
                                     POWER_PRIOR_SURVIVAL_ANCHORS)),
    bw)
  out$engine <- engine_meta("hdbayes", "hdbayes", "pwe.pp (get.pwe.stan.data.pp + its Stan program pwe_pp, CmdStan)")
  out$diag <- NULL; out$mcse <- NULL; out$dr <- NULL
  out
}

# ---- the anchors ------------------------------------------------------------------------------------------------------
# NO_BORROW: hdbayes pwe.post on the current trial only (the rows and covariates of PP_FIXED's route, without the
# external rows); FULL_POOL: pwe.pp with a0 = 1.
engine_no_borrow_survival_hdbayes <- function(dataset, params, estimand, execution, rules = list()) {
  pr <- power_prior_surv_params(params, execution)
  hs <- hist_surv(dataset)
  pd <- power_prior_surv_data(dataset, pr$adjust, "NO_BORROW", current_only = TRUE)
  pd$external <- NULL; pd$expected$external <- NULL
  pd$warnings <- setdiff(pd$warnings, grep("nothing is borrowed", pd$warnings, value = TRUE))
  cs <- hdbayes_setup()
  sd <- power_prior_surv_standat(hdbayes:::get.pwe.stan.data.post, pd, dataset, estimand, pr)
  fit <- hdbayes_sample(cs, "pwe_post", sd, pr$mcmc, execution$seed, "hdbayes pwe.post sampling")
  on.exit(cmdstan_remove_files(fit), add = TRUE)
  out <- power_prior_surv_result(fit, character(), pd, dataset, estimand, execution, rules, cs, "NO_BORROW")
  bw <- power_prior_surv_borrowing(dataset, estimand, 0)
  out$borrowing <- c(
    list(weight = list(value = 0, definition = "none", note = "historical data not used"),
         conflict_diagnostics = c(list(covariates = I(unname(pd$labels)), data_source = pd$source, data_note = pd$note,
                                       log_hr_posterior_mcse = out$mcse$log_hr, control_log_hazard_mcse = out$mcse$control_log_hazards), out$diag),
         prior_description = sprintf("no borrowing (hdbayes pwe.post): proportional hazards on the current trial only, baseline hazard of each of %d intervals with a half-normal(0, %g) prior; log HR ~ N(%g, %g^2)%s; the model of PP_FIXED's engine at a0 = 0",
                                     hs$K, pr$baseline_sd, log_hr_prior(estimand)$mean, log_hr_prior(estimand)$sd,
                                     if (length(pd$covariates)) sprintf("; covariates %s, N(0, 10^2)", paste(pd$labels, collapse = ", ")) else "")),
    bw)
  out$engine <- engine_meta("hdbayes", "hdbayes", "pwe.post (get.pwe.stan.data.post + its Stan program pwe_post, CmdStan)")
  out$diag <- NULL; out$mcse <- NULL; out$dr <- NULL
  out
}

engine_full_pool_survival_hdbayes <- function(dataset, params, estimand, execution, rules = list()) {
  if (!hist_surv(dataset)$H) stop("FULL_POOL requires at least one historical study", call. = FALSE)
  out <- engine_pp_fixed_survival_hdbayes(dataset, c(params, list(a0 = 1)), estimand, execution, rules, label = "FULL_POOL")
  out$borrowing$weight$note <- "a0 = 1: every external patient counts as a current control (hdbayes stacks the external studies into one data set)"
  out$borrowing$prior_description <- sub(paste0(". ", POWER_PRIOR_SURVIVAL_ANCHORS), "",
                                         sub("^hdbayes pwe.pp:", "full pooling (hdbayes pwe.pp at a0 = 1):", out$borrowing$prior_description), fixed = TRUE)
  out
}

# ---- NPP: log C(a0) on a grid ----------------------------------------------------------------------------------------
# hdbayes' pwe.npp.lognc for every a0 of the grid: MCMC from the power prior of the external data alone (hdbayes'
# pwe_pp_prior program, its data as pwe.npp.lognc builds it), then its bridge-sampling estimate (pwe.pp.lognc). At
# a0 = 0 the power prior is the normalized initial prior, so log C(0) = 0 exactly (no fit). hdbayes interpolates log C
# linearly between the grid values. log C(a0) = log E_0[L_0^a0] is convex and, with precise external data, changes like
# log(a0) down to very small a0, so a fixed grid can be far too coarse where the a0 posterior sits (a precise, conflicting
# history puts it near 1e-3 or below; a history with no events and much exposure spreads it over 1e-3 to 1e-1). The grid is
# therefore checked against the a0 posterior and refined there (npp_survival_refine). The default grid is spaced so that
# most data need at most one refinement.
# Every value depends only on the external data, the priors, a0, the MCMC settings and the seed (the seed of a value is
# derived from the run's seed and a0, so it does not depend on the rest of the grid): values are kept (memory, and on
# disk in the CmdStan cache) under a hash of those and reused for the same external data; a run gives the same numbers
# whatever is in the cache.
NPP_SURVIVAL_A0_GRID <- c(0, 0.0025, 0.005, 0.0075, 0.01, 0.015, 0.02, 0.03, 0.04, 0.05, 0.065, 0.08, 0.1, 0.125, 0.15, 0.2,
                          0.25, 0.3, 0.35, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 1)
NPP_SURVIVAL_REFINE_ROUNDS <- 4L
NPP_SURVIVAL_INTERP_TOL <- 0.05     # largest estimated error of the interpolated log C(a0) where the a0 posterior sits
.hdbayes_lognc <- new.env(parent = emptyenv())

npp_node_seed <- function(seed, a) as.integer((as.numeric(seed) + round(a * 1e9)) %% 2147483646 + 1)

npp_survival_lognc <- function(cs, sd, grid, mc, seed) {
  prior <- sd[c("n0", "J", "p", "y0", "X0", "intindx0", "death_ind0", "breaks", "beta_mean", "beta_sd", "hazard_mean", "hazard_sd")]
  # pwe.npp.lognc's own MCMC defaults (1000 warmup, 1000 draws per chain), whatever the main fit uses
  lmc <- list(chains = mc$chains, warmup = 1000L, iter = 2000L, adapt_delta = mc$adapt_delta, max_treedepth = mc$max_treedepth)
  key <- digest::digest(list(prior, lmc, seed, cs$version, cs$hdbayes_version, "pwe_pp_prior/pwe.pp.lognc/node-seed-v2"))
  f <- file.path(cs$cache_dir, "hdbayes_lognc", paste0(key, ".rds"))
  have <- .hdbayes_lognc[[key]]
  if (is.null(have) && file.exists(f)) have <- tryCatch(readRDS(f), error = function(e) NULL)
  if (is.null(have)) have <- data.frame(a0 = 0, lognc = 0, min_ess_bulk = NA_real_, max_rhat = NA_real_, divergent_transitions = 0L, max_treedepth_hits = 0L)
  todo <- setdiff(grid, have$a0)
  if (length(todo)) {
    rows <- lapply(todo, function(a) {
      fit <- hdbayes_sample(cs, "pwe_pp_prior", c(prior, list(a0 = a)), lmc, npp_node_seed(seed, a), sprintf("hdbayes power prior sampling at a0 = %g", a))
      # the sampler's divergences and treedepth hits, kept with the estimate so that a cached value reports them too
      sdg <- fit$sampler_diagnostics(format = "draws_array")
      div <- as.integer(sum(sdg[, , "divergent__"])); td <- as.integer(sum(sdg[, , "treedepth__"] >= fit$metadata()$max_treedepth))
      d <- fit$draws(format = "draws_df"); cmdstan_remove_files(fit)
      attr(d, "data") <- c(prior, list(a0 = a))
      summ <- posterior::summarise_draws(d)
      set.seed(npp_node_seed(seed, a))
      utils::capture.output(res <- hdbayes:::pwe.pp.lognc(post.samples = d, is.prior = TRUE, bridge.args = list(silent = TRUE)))
      data.frame(a0 = a, lognc = res$lognc, min_ess_bulk = min(summ$ess_bulk, na.rm = TRUE), max_rhat = max(summ$rhat, na.rm = TRUE),
                 divergent_transitions = div, max_treedepth_hits = td)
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

# Whether the grid resolves the a0 posterior of a fit, judged on a window around its mass: W = [lo / 4, min(1, 4 hi)],
# [lo, hi] the central 99% of the a0 draws (wider than the draws because a too coarse grid pushes the mass out of the
# gaps where linear interpolation overstates log C, which is convex). Two checks:
# - the first positive grid value must lie at or below W (between 0 and it log C changes fastest and its curvature
#   cannot be estimated); otherwise values are added from lo / 16 up to it, ratio about 1.3;
# - in every gap (a_i, a_i+1) that meets W the error of linear interpolation, (a_i+1 - a_i)^2 / 8 x the curvature of
#   log C, must be at most NPP_SURVIVAL_INTERP_TOL. The curvature is estimated by the second divided differences of the
#   computed log C at the two ends of the gap (log C(0) = 0 counts), times a_i+1 / a_i because it grows towards 0;
#   otherwise the gap is cut into enough parts, spaced evenly on the log scale (at most 30 per gap and round).
# Returns list(grid, added = number of values added, max_err = largest estimated error over W).
npp_survival_refine <- function(grid, lognc, a0_draws, tol = NPP_SURVIVAL_INTERP_TOL) {
  q <- stats::quantile(a0_draws, c(0.005, 0.995), names = FALSE); lo <- max(q[1], 1e-12); hi <- max(q[2], lo)
  wlo <- lo / 4; whi <- min(1, 4 * hi)
  a <- grid; f <- lognc; n <- length(a)
  d2 <- rep(NA_real_, n)
  for (i in 2:(n - 1)) d2[i] <- 2 * ((f[i + 1] - f[i]) / (a[i + 1] - a[i]) - (f[i] - f[i - 1]) / (a[i] - a[i - 1])) / (a[i + 1] - a[i - 1])
  add <- numeric(); err <- 0
  if (a[2] > wlo) add <- c(add, exp(seq(log(wlo / 4), log(a[2]), length.out = ceiling(log(a[2] / (wlo / 4)) / log(1.3)) + 1)))
  for (i in seq_len(n - 1)[-1]) if (a[i] < whi && a[i + 1] > wlo) {
    e <- (a[i + 1] - a[i])^2 / 8 * max(abs(d2[c(i, i + 1)]), na.rm = TRUE) * a[i + 1] / a[i]
    err <- max(err, e)
    if (e > tol) { m <- min(30, ceiling(sqrt(e / tol))); add <- c(add, exp(seq(log(a[i]), log(a[i + 1]), length.out = m + 1))) }
  }
  add <- signif(add[add > 0 & add < 1], 4)
  add <- unique(add[vapply(add, function(x) all(abs(log(x) - log(a[-1])) > 0.005), logical(1))])
  list(grid = sort(unique(c(grid, add))), added = length(add), max_err = err)
}

engine_npp_survival_hdbayes <- function(dataset, params, estimand, execution, rules = list()) {
  pr <- power_prior_surv_params(params, execution)
  hs <- hist_surv(dataset)
  if (hs$H == 0) stop("NPP requires at least one historical study", call. = FALSE)
  ap <- params$a0_prior %||% list(dist = "beta", a = 1, b = 1)
  if (!identical(ap$dist, "beta") || length(ap$a) != 1 || length(ap$b) != 1 || !is.finite(ap$a) || !is.finite(ap$b) || ap$a <= 0 || ap$b <= 0)
    stop("a0_prior must be a beta prior with positive a and b", call. = FALSE)
  grid <- as.numeric(unlist(params$a0_grid %||% NPP_SURVIVAL_A0_GRID))
  if (length(grid) < 3 || any(!is.finite(grid)) || grid[1] != 0 || tail(grid, 1) != 1 || any(diff(grid) <= 0))
    stop("a0_grid must increase strictly from 0 to 1 with at least 3 values (log C(a0) is interpolated linearly between them)", call. = FALSE)
  pd <- power_prior_surv_data(dataset, pr$adjust, "NPP")
  if (is.null(pd$external)) stop("NPP: the external studies have no follow-up in the time breaks (0 events and 0 exposure in every interval), so there is nothing to discount", call. = FALSE)
  cs <- hdbayes_setup()
  # the external data and priors of log C(a0): the same Stan data, without the current data
  sd0 <- power_prior_surv_standat(hdbayes:::get.pwe.stan.data.pp, pd, dataset, estimand, pr, a0 = 0)
  # fit on the grid; refine it where the a0 posterior sits and refit, at most NPP_SURVIVAL_REFINE_ROUNDS times
  rounds <- 0L; resolved <- FALSE
  repeat {
    lg <- npp_survival_lognc(cs, sd0, grid, pr$mcmc, execution$seed)
    sd <- power_prior_surv_standat(hdbayes:::get.pwe.stan.data.npp, pd, dataset, estimand, pr,
                                   a0.lognc = lg$a0, lognc = lg$lognc, a0.shape1 = ap$a, a0.shape2 = ap$b)
    fit <- hdbayes_sample(cs, "pwe_npp", sd, pr$mcmc, execution$seed, "hdbayes pwe.npp sampling")
    finer <- npp_survival_refine(lg$a0, lg$lognc, as.numeric(fit$draws("a0", format = "draws_matrix")))
    if (!finer$added) { resolved <- TRUE; break }
    if (rounds >= NPP_SURVIVAL_REFINE_ROUNDS) break
    cmdstan_remove_files(fit)
    grid <- finer$grid; rounds <- rounds + 1L
  }
  on.exit(cmdstan_remove_files(fit), add = TRUE)
  out <- power_prior_surv_result(fit, "a0", pd, dataset, estimand, execution, rules, cs, "NPP")
  a0 <- out$dr[["a0"]]; chains <- attr(out$dr, "chains")
  am <- mean(a0)
  bw <- power_prior_surv_borrowing(dataset, estimand, am)
  bw$prior_ess[[1]]$note <- paste(bw$prior_ess[[1]]$note, "(a0 at its posterior mean; the NPP prior is a mixture over a0)")
  lognc_ok <- lg[lg$a0 > 0, ]
  out$borrowing <- c(
    list(weight = list(value = am, definition = "a0_posterior_mean",
                       note = sprintf("a0 ~ Beta(%g, %g), one a0 for all historical studies and intervals; posterior median %.4g, sd %.4g. %s.",
                                      ap$a, ap$b, stats::median(a0), stats::sd(a0), POWER_PRIOR_SURVIVAL_ANCHORS)),
         conflict_diagnostics = c(list(a0_posterior_mean = am, a0_posterior_median = stats::median(a0), a0_posterior_sd = stats::sd(a0),
                                       a0_posterior_mcse = mcse_mean_chains(a0, chains), a0_prior_mean = ap$a / (ap$a + ap$b),
                                       a0_grid = I(lg$a0), lognc = I(lg$lognc), a0_grid_refinements = rounds, a0_grid_resolved = resolved,
                                       lognc_max_interpolation_error = finer$max_err,
                                       lognc_min_ess_bulk = if (nrow(lognc_ok)) min(lognc_ok$min_ess_bulk) else NA_real_,
                                       lognc_max_rhat = if (nrow(lognc_ok)) max(lognc_ok$max_rhat) else NA_real_,
                                       lognc_divergent_transitions = as.integer(sum(lognc_ok$divergent_transitions)),
                                       lognc_max_treedepth_hits = as.integer(sum(lognc_ok$max_treedepth_hits)),
                                       covariates = I(unname(pd$labels)), data_source = pd$source, data_note = pd$note, historical_studies_pooled = hs$H,
                                       log_hr_posterior_mcse = out$mcse$log_hr, control_log_hazard_mcse = out$mcse$control_log_hazards), out$diag),
         prior_description = sprintf("hdbayes pwe.npp: proportional hazards, baseline hazard of each of %d intervals shared by current and external controls, half-normal(0, %g) initial prior; external log likelihood x a0 divided by C(a0), a0 ~ Beta(%g, %g), log C(a0) by bridge sampling on %d a0 values (pwe.npp.lognc; the grid refined where the a0 posterior sits) and interpolated linearly; log HR ~ N(%g, %g^2)%s. %s",
                                     hs$K, pr$baseline_sd, ap$a, ap$b, length(grid), log_hr_prior(estimand)$mean, log_hr_prior(estimand)$sd,
                                     if (length(pd$covariates)) sprintf("; covariates %s, N(0, 10^2), shared and discounted", paste(pd$labels, collapse = ", ")) else "",
                                     POWER_PRIOR_SURVIVAL_ANCHORS)),
    bw)
  lw <- c(if (!resolved) sprintf("results not reliable: log C(a0): after %d refinements the a0 grid (%d values) still does not resolve where the a0 posterior sits (central 99%% %.3g to %.3g; estimated interpolation error of log C up to %.2g); the a0 posterior may be inaccurate",
                                  rounds, length(grid), stats::quantile(a0, 0.005), stats::quantile(a0, 0.995), finer$max_err),
          if (any(lognc_ok$min_ess_bulk < 1000)) sprintf("log C(a0): bulk ESS below 1000 at a0 = %s", paste(signif(lognc_ok$a0[lognc_ok$min_ess_bulk < 1000], 3), collapse = ", ")),
          if (any(lognc_ok$max_rhat > 1.1)) sprintf("log C(a0): Rhat above 1.1 at a0 = %s", paste(signif(lognc_ok$a0[lognc_ok$max_rhat > 1.1], 3), collapse = ", ")),
          if (any(lognc_ok$divergent_transitions > 0)) sprintf("log C(a0): %d divergent transitions in the power prior sampling at a0 = %s", as.integer(sum(lognc_ok$divergent_transitions)),
                                                               paste(signif(lognc_ok$a0[lognc_ok$divergent_transitions > 0], 3), collapse = ", ")),
          if (any(lognc_ok$max_treedepth_hits > 0)) sprintf("log C(a0): %d iterations hit max treedepth in the power prior sampling", as.integer(sum(lognc_ok$max_treedepth_hits))))
  out$warnings <- c(out$warnings, lw,
                    "Survival NPP comparison ENE and prior-predictive metrics use a plug-in prior at posterior mean a0; survival/RMST estimates integrate over a0.")
  out$engine <- engine_meta("hdbayes", "hdbayes", "pwe.npp (pwe.npp.lognc on the a0 grid, get.pwe.stan.data.npp + its Stan program pwe_npp, CmdStan)")
  out$diag <- NULL; out$mcse <- NULL; out$dr <- NULL
  out
}
