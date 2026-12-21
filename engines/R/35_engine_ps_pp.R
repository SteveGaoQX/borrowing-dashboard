# PS-integrated power prior (PS_PP; Wang et al. 2019, Lu et al. 2022) for control-arm augmentation via psrwe:
# psrwe_est -> psrwe_borrow(distance) -> psrwe_powerp(prior_type = "fixed"). Bayesian: Stan draws from the authors'
# package, summarised here. Strata on all current participants and the overlap from current controls, as PSCL.
# psrwe's Stan models put a Dirichlet on the strata's borrowing shares, which needs every share > 0; with the distance
# allocation a stratum with fewer than 10 external controls (or no measured overlap) has share 0 and sampling cannot
# start, so those cases are stopped here with the reason before psrwe is called.

PS_PP_MCMC <- list(chains = 4L, warmup = 1000L, adapt_delta = 0.95)

engine_ps_pp_psrwe <- function(dataset, params, estimand, execution, rules = list()) {
  need_package("psrwe"); need_package("rstan")
  df <- read_participant_level(dataset)
  iss <- pl_issues(dataset, df)
  if (length(iss)) stop(paste(iss, collapse = "; "), call. = FALSE)
  if (!length(unlist(dataset$participant_level$columns$covariates)))
    stop("PS power prior needs at least one covariate in the participant-level records (participant_level.columns.covariates): the propensity score is fitted on them", call. = FALSE)
  cols <- dataset$participant_level$columns
  mapped <- unlist(cols[intersect(c("id", "source", "arm", "study", "outcome"), names(cols))])
  clash <- intersect(unlist(cols$covariates), mapped)
  if (length(clash))
    stop(sprintf("PS power prior: covariate %s is also a record column (outcome, arm, source, study or id); the propensity score must not be fitted on the outcome or the design columns",
                 paste(clash, collapse = ", ")), call. = FALSE)
  af <- pl_analysis_frame(dataset, df)
  A <- params$total_borrow
  if (is.null(A)) stop("PS power prior requires params$total_borrow (number of external controls' worth of information)", call. = FALSE)
  A <- as.numeric(A)
  if (!is.finite(A) || A < 0) stop("total_borrow must be a number >= 0", call. = FALSE)
  S <- as.integer(params$n_strata %||% 5)
  level <- execution$credible_level %||% 0.95
  cont <- is_continuous(dataset)
  q <- if (cont) c("mean_control", "mean_treatment", "mean_difference") else c("p_control", "p_treatment", "risk_difference")
  set.seed(execution$seed)
  ps_obj <- psrwe::psrwe_est(af$frame, v_covs = af$covariates, v_grp = "grp", cur_grp_level = 1, v_arm = "arm",
                             ctl_arm_level = "control", ps_method = "logistic", nstrata = S, trim_ab = "both", stra_ctl_only = FALSE)
  ps_pp_check_strata(ps_obj, S, cont)
  bor <- psrwe::psrwe_borrow(ps_obj, total_borrow = A, method = "distance")
  tb <- bor$Borrow
  if (any(!is.finite(tb$Proportion)) || any(tb$Proportion <= 0)) {
    k <- which(!is.finite(tb$Proportion) | tb$Proportion <= 0)
    stop(sprintf("PS power prior: the measured overlap of current and external controls is 0 in stratum %s, so psrwe's sampler cannot start (it needs every stratum's share of the borrowing > 0). Use fewer strata (n_strata = %d now)",
                 paste(k, collapse = ", "), S), call. = FALSE)
  }
  nd <- as.integer(execution$n_draws %||% 20000)
  mc <- PS_PP_MCMC
  iter <- mc$warmup + max(1000L, as.integer(ceiling(nd / mc$chains)))
  if (cont) ps_pp_check_continuous(bor, S)
  stan_warn <- character()
  fit <- withCallingHandlers(
    psrwe::psrwe_powerp(bor, v_outcome = "y", outcome_type = if (cont) "continuous" else "binary",
                        prior_type = "fixed", seed = execution$seed, chains = mc$chains, iter = iter,
                        warmup = mc$warmup, control = list(adapt_delta = mc$adapt_delta), refresh = 0),
    warning = function(w) { stan_warn <<- c(stan_warn, conditionMessage(w)); invokeRestart("muffleWarning") })
  # psrwe's draws combined with psrwe's weights: control by current controls, treatment by current treated, difference by
  # all current participants per stratum. Taken in chain order (rstan permuted = FALSE): the same draws as psrwe's
  # Overall_Samples for control and treatment, and the Monte Carlo SE of a decision probability can use the chains.
  # psrwe pairs the two arms' independent draws in a shuffled order whose seed it does not control, so its difference
  # draws can change from call to call; pairing them in chain order keeps a run reproducible (same mean, same posterior).
  th <- function(post) { a <- rstan::extract(post, pars = "thetas", permuted = FALSE); matrix(a, ncol = dim(a)[3]) }
  tc <- th(fit$stan_rst$ctl_post); tt <- th(fit$stan_rst$trt_post)
  w <- function(n) n / sum(n)
  draws <- setNames(list(drop(tc %*% w(tb$N_Cur_CTL)), drop(tt %*% w(tb$N_Cur_TRT)), drop((tt - tc) %*% w(tb$N_Current))), q)
  # the sampled parameters: stratum means or rates, and the current SDs for a continuous outcome. With prior_type
  # "fixed" the powers, their shares (vs: a draw from its own prior, not in the likelihood) and the transformed
  # parameters are constants or prior-only, so they stay out of the convergence summary.
  pars <- c("thetas", if (cont) "taus")
  sm <- rbind(rstan::summary(fit$stan_rst$ctl_post, pars = pars)$summary, rstan::summary(fit$stan_rst$trt_post, pars = pars)$summary)
  sp <- c(rstan::get_sampler_params(fit$stan_rst$ctl_post, inc_warmup = FALSE), rstan::get_sampler_params(fit$stan_rst$trt_post, inc_warmup = FALSE))
  mcmc <- list(max_rhat = max(sm[, "Rhat"], na.rm = TRUE), min_n_eff = min(sm[, "n_eff"], na.rm = TRUE),
               divergent_transitions = sum(vapply(sp, function(m) sum(m[, "divergent__"]), 0)),
               chains = mc$chains, iter = iter, warmup = mc$warmup, draws_retained = as.integer(mc$chains * (iter - mc$warmup)),
               note = "two Stan fits (control arm with the power prior, treated arm without borrowing); R-hat and n_eff over the stratum means or rates, and the current SDs for a continuous outcome")
  warns <- character()
  if (mcmc$max_rhat > 1.05) warns <- c(warns, sprintf("max R-hat %.3f above 1.05: the chains have not converged", mcmc$max_rhat))
  if (mcmc$divergent_transitions > 0) warns <- c(warns, sprintf("%d divergent transitions after warmup", mcmc$divergent_transitions))
  if (mcmc$min_n_eff < 400) warns <- c(warns, sprintf("smallest effective sample size %.0f is below 400: the chains have not mixed well enough", mcmc$min_n_eff))
  # Stan's own sampler warnings (treedepth, effective sample size, R-hat, ...) are kept, without repeats
  warns <- c(warns, unique(sprintf("Stan: %s", trimws(grep("^\\s*$", stan_warn, invert = TRUE, value = TRUE)))))
  est <- setNames(lapply(draws, draw_summary, level = level, basis = "mcmc"), q)
  warns <- c(warns, sprintf("psrwe weights strata differently for %s (current controls), %s (current treated) and %s (all current), so the reported %s need not equal %s - %s",
                            q[1], q[2], q[3], q[3], q[2], q[1]))
  # psrwe's own diagnostics table needs the stratum estimates as data frames (posterior mean and SD per stratum)
  sdf <- function(m) data.frame(Mean = colMeans(m), StdErr = apply(m, 2, stats::sd))
  fit_like <- list(Borrow = tb, Control = list(Stratum_Estimate = sdf(tc)), Treatment = list(Stratum_Estimate = sdf(tt)),
                   Effect = list(Stratum_Estimate = sdf(tt - tc)))
  diag <- pscl_diagnostics(ps_obj, fit_like, af$labels, A, "distance", level, cont)
  diag$table$stratum_quantity <- "control / treatment / effect columns of the strata table: posterior mean and SD per stratum"
  warns <- c(warns, grep("SE is 0", diag$flags, invert = TRUE, value = TRUE))
  realised <- sum(tb$N_Borrow)
  list(estimates = est,
       decision_probabilities = decision_probs(rules, draws, basis = "mcmc", chains = mc$chains),
       borrowing = list(
         weight = list(value = realised, definition = "ps_borrow_total",
                       note = sprintf("requested total_borrow = %g, realised %.4g external controls' worth of information; per-stratum power a_s = N_borrow,s / n_ext,s (lambda in ps_diagnostics), fixed (psrwe prior_type = fixed)", A, realised)),
         prior_description = sprintf("PS power prior: %d PS strata from quantiles of the PS of all current participants; in stratum s the external likelihood raised to the fixed power a_s; %s; total borrowing %g split by the overlap. psrwe's own initial priors are used in both arms; the plan's treatment_prior and control_vague_prior are not used by this method",
                                     S, if (cont) sprintf("normal outcome, external SD treated as known, current SD half-Cauchy(0, 2.5); each stratum mean ~ N(0, 1000^2) in the treatment arm%s, and with only the external power likelihood otherwise (psrwe)",
                                                      if (A > 0) "" else " and in the control arm (total_borrow = 0)") else "Beta(1, 1) initial prior", A),
         ps_diagnostics = diag$table, conflict_diagnostics = mcmc),
       n_draws = mcmc$draws_retained,
       mc_se_mean_rd = mcse_mean_chains(draws[[3]], mc$chains),
       warnings = warns,
       engine = engine_meta("psrwe", "psrwe", "psrwe_est -> psrwe_borrow(distance) -> psrwe_powerp(fixed)"))
}

# Before psrwe_powerp: every stratum needs at least 10 external controls (the distance allocation gives a smaller one a
# share of 0, which psrwe's Dirichlet rejects) and at least one current control and one current treated patient.
ps_pp_check_strata <- function(ps_obj, S, cont = FALSE, min_n0 = PSCL_THRESHOLDS$min_external_per_stratum) {
  d <- ps_obj$data; st <- as.integer(d[["_strata_"]]); g <- d[["_grp_"]]; a <- d[["_arm_"]]
  n_ex <- tabulate(st[g == 0 & !is.na(st)], S)
  small <- which(n_ex < min_n0)
  if (length(small))
    stop(sprintf("PS power prior: stratum %s has fewer than %d external controls (%s), so psrwe's sampler cannot start (a stratum below %d gets a borrowing share of 0, which its model does not allow). Use fewer strata (n_strata = %d now)",
                 paste(small, collapse = ", "), min_n0, paste(n_ex[small], collapse = ", "), min_n0, S), call. = FALSE)
  # psrwe measures the overlap from the current and external controls of each stratum (metric_ovl): with at most 10
  # distinct PS values it uses their frequencies, otherwise a kernel density of each group, which needs at least 2
  # current controls; a continuous outcome needs 2 to estimate the stratum's SD. Every stratum needs a current control
  # and a current treated patient.
  n_cc <- tabulate(st[g == 1 & a == 0 & !is.na(st)], S)
  ps <- d[["_ps_"]]
  kde <- vapply(seq_len(S), function(k) length(unique(ps[st %in% k & (g == 0 | a == 0)])) > 10, logical(1))
  need <- ifelse(cont | kde, 2L, 1L)
  bad <- which(n_cc < need)
  if (length(bad))
    stop(sprintf("PS power prior: stratum %s has %s current control%s, fewer than the %s needed (%s). Use fewer strata (n_strata = %d now)",
                 paste(bad, collapse = ", "), paste(n_cc[bad], collapse = ", "), if (all(n_cc[bad] == 1)) "" else "s",
                 paste(need[bad], collapse = ", "),
                 if (cont) "a continuous outcome needs 2 to estimate the stratum's SD" else "2 when psrwe measures the overlap with a kernel density, i.e. the stratum has more than 10 distinct propensity scores; at least 1 otherwise",
                 S), call. = FALSE)
  n_ct <- tabulate(st[g == 1 & a == 1 & !is.na(st)], S)
  if (any(n_ct == 0))
    stop(sprintf("PS power prior: stratum %s has no current treated patient. Use fewer strata (n_strata = %d now)",
                 paste(which(n_ct == 0), collapse = ", "), S), call. = FALSE)
  invisible(TRUE)
}


# Continuous outcome: psrwe estimates each stratum's current SD (half-Cauchy prior) and uses the external SD of the
# stratum as known. Constant outcomes give an improper posterior (current) or a zero prior scale (external), so each
# stratum needs at least 2 different current outcomes in each arm, and different external outcomes where it borrows.
ps_pp_check_continuous <- function(bor, S) {
  d <- bor$data; st <- as.integer(d[["_strata_"]]); g <- d[["_grp_"]]; a <- d[["_arm_"]]; y <- d$y
  nd <- function(m) vapply(seq_len(S), function(k) length(unique(y[m & st %in% k])), 0L)
  for (arm in c(0, 1)) {
    k <- which(nd(g == 1 & a == arm) < 2)
    if (length(k))
      stop(sprintf("PS power prior: in stratum %s the current %s all have the same outcome, so the stratum's SD cannot be estimated. Use fewer strata (n_strata = %d now)",
                   paste(k, collapse = ", "), if (arm == 0) "controls" else "treated patients", S), call. = FALSE)
  }
  k <- which(nd(g == 0) < 2 & bor$Borrow$N_Borrow > 0)
  if (length(k))
    stop(sprintf("PS power prior: in stratum %s the external controls all have the same outcome (SD 0), which psrwe uses as a known SD. Use fewer strata (n_strata = %d now)",
                 paste(k, collapse = ", "), S), call. = FALSE)
  invisible(TRUE)
}
