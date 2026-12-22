# Dispatcher: one configuration envelope + one dataset -> one result (common schema).

# Methods with a continuous-endpoint engine (stages 1 and 3, docs/design/CONTINUOUS_ENDPOINT.md; PS_SAM,
# docs/design/PS_SAM.md; ADJ_REG, docs/design/BENCHMARK_TRACK_P.md); every other method refuses a continuous dataset here instead of failing somewhere inside a
# binary engine. For methods with several engines, CONTINUOUS_ENGINES lists the ones with a continuous path (the first
# is the default).
CONTINUOUS_METHODS <- c("NO_BORROW", "FULL_POOL", "PP_FIXED", "RMAP", "EB_RMAP", "SAM", "PSCL", "PS_SAM", "TEST_THEN_POOL", "DISCOUNT_PRIOR", "NPP", "COMMENSURATE", "ADJ_REG", "EB_PP", "SREC", "PS_PP", "ELASTIC_PRIOR", "LEAP", "CWPP")
CONTINUOUS_ENGINES <- list(EB_PP = "analytic", NO_BORROW = c("hdbayes", "analytic"), FULL_POOL = c("hdbayes", "analytic"), PP_FIXED = c("hdbayes", "analytic"), DISCOUNT_PRIOR = "analytic", NPP = c("hdbayes", "quadrature"), COMMENSURATE = c("psborrow2", "quadrature", "rstan"))

check_continuous_engine <- function(method_id, params) {
  if (!(method_id %in% CONTINUOUS_METHODS))
    stop(sprintf("method '%s' has no engine for a continuous endpoint yet (continuous: %s)", method_id, paste(CONTINUOUS_METHODS, collapse = ", ")), call. = FALSE)
  ok <- CONTINUOUS_ENGINES[[method_id]]
  if (!is.null(ok) && !((params$engine %||% ok[1]) %in% ok))
    stop(sprintf("%s engine '%s' has no continuous-endpoint path; use engine '%s'", method_id, params$engine, paste(ok, collapse = "' or '")), call. = FALSE)
  invisible(TRUE)
}
# Survival endpoint (docs/design/SURVIVAL_ENDPOINT.md): the conjugate power-prior family and SURV_EXNEX; SURV_EXNEX runs on
# survival data only.
SURVIVAL_METHODS <- c("NO_BORROW", "FULL_POOL", "PP_FIXED", "SURV_EXNEX", "NPP", "COMMENSURATE_SURV", "EB_PP", "PSKM", "SREC", "SAM", "ELASTIC_PRIOR", "DISCOUNT_PRIOR", "TAN_TWO_STEP", "CWPP", "PS_COMMENSURATE")
SURVIVAL_ONLY_METHODS <- c("SURV_EXNEX", "COMMENSURATE_SURV", "PSKM", "TAN_TWO_STEP")

# PP_FIXED and NPP 2.0 fit hdbayes' proportional-hazards power priors (35_engine_power_prior_survival.R); their previous
# engines stay as named references (the first engine listed is the default).
SURVIVAL_ENGINES <- list(NO_BORROW = c("hdbayes", "analytic"), FULL_POOL = c("hdbayes", "analytic"), PP_FIXED = c("hdbayes", "analytic"), NPP = c("hdbayes", "quadrature"))
check_survival_engine <- function(method_id, params) {
  ok <- SURVIVAL_ENGINES[[method_id]]
  if (!is.null(ok) && !((params$engine %||% ok[1]) %in% ok))
    stop(sprintf("survival %s engine '%s' does not exist; use engine '%s'", method_id, params$engine, paste(ok, collapse = "' or '")), call. = FALSE)
  if (!(method_id %in% SURVIVAL_METHODS))
    stop(sprintf("method '%s' has no engine for a survival endpoint yet (survival: %s)", method_id, paste(SURVIVAL_METHODS, collapse = ", ")), call. = FALSE)
  invisible(TRUE)
}
# Warnings that say a result's numbers (or one of its comparison figures) cannot be used come first, in the order of
# these prefixes, then the data warnings that explain them, then package messages and routine diagnostics in their order.
LEAD_WARNING_PREFIXES <- c("results not reliable", "borrowed events not reliable", "both current arms have 0 events",
                           "the current control has 0 events")
lead_warnings_first <- function(w) {
  w <- as.character(w)
  rank <- vapply(w, function(x) { k <- which(startsWith(x, LEAD_WARNING_PREFIXES)); if (length(k)) k[1] else length(LEAD_WARNING_PREFIXES) + 1L }, 1L)
  unname(w[order(rank, seq_along(w))])
}

run_configuration <- function(envelope, dataset) {
  cfg <- envelope$config
  est <- envelope$estimand
  exec <- envelope$execution
  rules <- envelope$decision_rules %||% list()
  t0 <- Sys.time()
  warns <- character()
  res <- withCallingHandlers(
    tryCatch({
      v <- validate_dataset(dataset)
      if (!v$ok) stop(paste(v$errors, collapse = "; "))
      # dataset-level warnings belong to the dataset view; keep only engine warnings on the result
      params <- cfg$params %||% list()
      # PSCL 1.2 cuts strata on all current participants; a saved PSCL 1.0 / 1.1 analysis would silently get other numbers
      if (identical(cfg$method_id, "PSCL") && (envelope$method_version %||% "") %in% c("1.0", "1.1"))
        stop(sprintf("this PSCL %s analysis was made with strata on current controls only; PSCL 1.2 cuts them on all current participants and gives different numbers. Rerun it as a new analysis, or reproduce it at commit 55b753b", envelope$method_version), call. = FALSE)
      # COMMENSURATE 2.0 fits psborrow2's model (covariates, estimated continuous sd); a saved 1.x analysis would silently get other numbers
      if (identical(cfg$method_id, "COMMENSURATE") && grepl("^1\\.", envelope$method_version %||% ""))
        stop(sprintf("this COMMENSURATE %s analysis was made before COMMENSURATE 2.0, whose default engine and model changed (psborrow2, covariates when the data have them, the continuous sd estimated), so the numbers may differ. Rerun it as a new analysis, or reproduce it at commit 55b753b", envelope$method_version), call. = FALSE)
      # PS_SAM 1.2 adds the paper's Beta(1, 1) (binary), SAMprior's unit-information vague component and a required delta
      # (continuous); a saved PS_SAM 1.0 / 1.1 analysis would silently get other numbers
      if (identical(cfg$method_id, "PS_SAM") && (envelope$method_version %||% "") %in% c("1.0", "1.1"))
        stop(sprintf("this PS_SAM %s analysis was made before PS_SAM 1.2, which adds the paper's initial Beta(1, 1) to the binary prior, uses SAMprior's unit-information vague component and requires delta on a continuous endpoint, so the numbers may differ. Rerun it as a new analysis, or reproduce it at commit 4693aaf", envelope$method_version), call. = FALSE)
      # SURV_EXNEX 2.0 takes RMST and survival of both arms from the paper's PH fit; a saved 1.0 analysis would silently change
      if (identical(cfg$method_id, "SURV_EXNEX") && grepl("^1\\.", envelope$method_version %||% ""))
        stop(sprintf("this SURV_EXNEX %s analysis was made before SURV_EXNEX 2.0, which takes RMST, survival and the log HR of both arms from the paper's proportional-hazards model (the treatment arm had separate hazards per interval before), so the numbers may differ. Rerun it as a new analysis, or reproduce it at commit d7025a8", envelope$method_version), call. = FALSE)
      # SURV_EXNEX 2.1: eta's default prior is the paper's analysis choice N(log pooled historical hazard, 1) (was N(0, 10^2))
      # and the STRAT reference always keeps N(0, 10^2) (in 2.0 it shared the analysis hyperpriors); a saved 2.0 analysis would
      # silently get another prior, or another borrowed-events reference
      if (identical(cfg$method_id, "SURV_EXNEX") && identical(envelope$method_version %||% "", "2.0"))
        stop(sprintf("this SURV_EXNEX %s analysis used one prior of eta for every fit (default N(0, 10^2)); SURV_EXNEX 2.1 centres it at the pooled historical log hazard with sd 1 (the paper's analysis prior) and gives the stratified reference its own N(0, 10^2), so the numbers may differ. Rerun it as a new analysis, or reproduce it at commit bf3d01f", envelope$method_version), call. = FALSE)
      # SURV_EXNEX 2.2: with one historical study the EX part is that study itself, no longer a MAP prior
      if (identical(cfg$method_id, "SURV_EXNEX") && identical(envelope$method_version %||% "", "2.1") && length(dataset$historical %||% list()) == 1)
        stop(sprintf("this SURV_EXNEX %s analysis has one historical study, which SURV_EXNEX 2.2 uses directly in each interval (N(log(r/E), 1/r)) instead of through a MAP prior, so the numbers may differ. Rerun it as a new analysis, or reproduce it at commit 979b8e6", envelope$method_version), call. = FALSE)
      # COMMENSURATE_SURV 1.0 is fitted by psborrow2 with other default priors (tau Gamma(0.001, 0.001), baseline N(0, 10^2))
      if (identical(cfg$method_id, "COMMENSURATE_SURV") && grepl("^0\\.", envelope$method_version %||% ""))
        stop(sprintf("this COMMENSURATE_SURV %s analysis was made with the prototype engine before COMMENSURATE_SURV 1.0 (psborrow2, default tau prior Gamma(0.001, 0.001) and baseline prior N(0, 10^2)), so the numbers may differ. Rerun it as a new analysis, or reproduce it at commit cbc8de3", envelope$method_version), call. = FALSE)
      # RMAP 1.6 (continuous; checked before the RMAP 1.7 guard, since 993ee77 also refuses these): the intercept prior's centre has no default and its sd default became sigma_h (was 100 sigma_h),
      # so a saved continuous RMAP analysis from before would silently get another prior
      if (identical(cfg$method_id, "RMAP") && is_continuous(dataset) && grepl("^1\\.[0-5]$", envelope$method_version %||% ""))
        stop(sprintf("this continuous RMAP %s analysis was made before RMAP 1.6, whose prior on the MAP intercept has no default centre and a unit-information sd (it was N(0, (100 sigma_h)^2) unless set), so the numbers may differ. Rerun it as a new analysis with the centre chosen, or reproduce it at commit 4693aaf", envelope$method_version), call. = FALSE)
      # RMAP 1.7: one historical study is used directly, not through gMAP; a saved one-study analysis would silently change
      if (identical(cfg$method_id, "RMAP") && length(dataset$historical %||% list()) == 1 && grepl("^1\\.[0-6]$", envelope$method_version %||% ""))
        stop(sprintf("this RMAP %s analysis with one historical study was made before RMAP 1.7, which uses that study directly as the informative component instead of a MAP prior fitted to one study, so the numbers differ. Rerun it as a new analysis, or reproduce it at commit 993ee77", envelope$method_version), call. = FALSE)
      # TEST_THEN_POOL 2.0: binary tests with Fisher exact by default (was the chi-square) and its decision rules are
      # one-sided Fisher exact tests (were Wald z-tests); continuous pools by patients (was by precision, the same only
      # with one historical study whose sd equals the current control's). A saved 1.x analysis that met any of these
      # would silently get other numbers
      if (identical(cfg$method_id, "TEST_THEN_POOL") && grepl("^1\\.", envelope$method_version %||% "")) {
        hs <- dataset$historical %||% list()
        changed <- if (is_continuous(dataset)) {
          length(hs) >= 2 || any(vapply(hs, function(s) !identical(as.numeric(s$sd), as.numeric(dataset$current$control$sd)), TRUE))
        } else is.null(cfg$params$test) || length(rules) > 0 || identical(as.numeric(cfg$params$alpha_test %||% 0.05), 0)   # 2.0 pools at 0 whatever the p-value
        if (changed)
          stop(sprintf("this TEST_THEN_POOL %s analysis was made before TEST_THEN_POOL 2.0, which tests binary data with Fisher exact tests in both steps (the chi-square and one-sided Wald tests before) and pools continuous controls by patients (Li, Liu & Snavely 2020; by precision before), so the numbers may differ. Rerun it as a new analysis, or reproduce it at commit 46af810", envelope$method_version), call. = FALSE)
      }
      # SAM 2.0 (binary, continuous): two or more historical studies take the MAP prior by default (tau HalfNormal(1) on
      # binary, at most 4 components), one study is used directly even when map is asked for, and theta_h / method_w are
      # no longer settings; a saved 1.x analysis that met any of these would silently get other numbers
      if (identical(cfg$method_id, "SAM") && !is_survival(dataset) && grepl("^1\\.", envelope$method_version %||% "")) {
        sam_ip <- cfg$params$informative_prior
        if ((is.null(sam_ip) && length(dataset$historical %||% list()) >= 2) || identical(sam_ip, "map") ||
            !is.null(cfg$params$theta_h) || !is.null(cfg$params$method_w))
          stop(sprintf("this SAM %s analysis was made before SAM 2.0, which uses the MAP prior by default with two or more historical studies (tau ~ HalfNormal(1) on binary, at most 4 mixture components), uses one historical study directly and fixes theta_h at the informative prior's mean, so the numbers may differ. Rerun it as a new analysis, or reproduce it at commit d1e8297", envelope$method_version), call. = FALSE)
      }
      # PP_FIXED / NPP 2.0 on survival: hdbayes' proportional-hazards model (RMST, survival and log HR from one fit, one a0
      # for all external studies, half-normal baseline prior); a saved 1.x survival analysis would silently get other numbers
      if (cfg$method_id %in% c("PP_FIXED", "NPP") && is_survival(dataset) && grepl("^1\\.", envelope$method_version %||% ""))
        stop(sprintf("this survival %s %s analysis was made before %s 2.0, whose survival engine became hdbayes' proportional-hazards power prior (RMST, survival and the log HR from one fit; the treatment arm had its own hazard in every interval before), so the numbers may differ. Rerun it as a new analysis, or reproduce it at commit cbc8de3",
                     cfg$method_id, envelope$method_version, cfg$method_id), call. = FALSE)
      # PP_FIXED 2.0 (binary, continuous) and NPP 2.0 (continuous) fit hdbayes' regression power priors (covariates, the
      # continuous variance estimated); a saved 1.x analysis on those endpoints would silently get other numbers
      if (identical(cfg$method_id, "PP_FIXED") && !is_survival(dataset) && grepl("^1\\.", envelope$method_version %||% ""))
        stop(sprintf("this PP_FIXED %s analysis was made before PP_FIXED 2.0, whose default engine and model changed on binary and continuous endpoints (hdbayes glm.pp: a regression with covariates when the data have them, a normal prior on the logit intercept, the continuous variance estimated), so the numbers may differ. Rerun it as a new analysis, or reproduce it at commit cbc8de3", envelope$method_version), call. = FALSE)
      if (identical(cfg$method_id, "NPP") && is_continuous(dataset) && grepl("^1\\.", envelope$method_version %||% ""))
        stop(sprintf("this continuous NPP %s analysis was made before NPP 2.0, whose default engine and model changed on the continuous endpoint (hdbayes lm.npp: the variance estimated and shared, one a0 per historical study, covariates when the data have them), so the numbers may differ. Rerun it as a new analysis, or reproduce it at commit cbc8de3", envelope$method_version), call. = FALSE)
      # RMAP 1.8: participant-level covariates are fitted with hdbayes; a saved analysis of such a dataset fitted the summary
      # data without covariates (RBesT) and would silently change
      if (identical(cfg$method_id, "RMAP") && length(unlist(dataset$participant_level$columns$covariates)) && !identical(cfg$params$adjust, FALSE) &&
          grepl("^1\\.[0-7]$", envelope$method_version %||% ""))
        stop(sprintf("this RMAP %s analysis was made before RMAP 1.8, which fits the dataset's participant-level covariates with hdbayes (earlier versions fitted the summary data without covariates), so the numbers differ. Rerun it as a new analysis, rerun it with adjust: false for the summary-data fit, or reproduce it at the commit before RMAP 1.8", envelope$method_version), call. = FALSE)
      # PP_FIXED 3.0 / NPP 3.0 on binary: the intercept prior N(0, 1.8^2) (close to Beta(1, 1) on the control rate; was
      # hdbayes' N(0, 10^2)) and, for NPP, hdbayes glm.npp (one a0 per study, covariates) instead of quadrature
      if (identical(cfg$method_id, "PP_FIXED") && identical(endpoint_type(dataset), "binary") && grepl("^2\\.", envelope$method_version %||% "") &&
          identical(params$engine %||% "hdbayes", "hdbayes"))
        stop(sprintf("this binary PP_FIXED %s analysis was made before PP_FIXED 3.0, whose prior on the logit intercept became N(0, 1.8^2), close to Beta(1, 1) on the control rate (it was N(0, 10^2)), so the numbers may differ. Rerun it as a new analysis, or reproduce it at commit 64e257f9", envelope$method_version), call. = FALSE)
      if (identical(cfg$method_id, "NPP") && identical(endpoint_type(dataset), "binary") && grepl("^[12]\\.", envelope$method_version %||% "") && is.null(params$engine))
        stop(sprintf("this binary NPP %s analysis was made before NPP 3.0, whose default engine on the binary endpoint became hdbayes glm.npp (a logistic regression with covariates when the data have them, one a0 per historical study, intercept prior N(0, 1.8^2); it was quadrature with one common a0), so the numbers may differ. Rerun it as a new analysis, name engine quadrature, or reproduce it at commit 64e257f9", envelope$method_version), call. = FALSE)
      # NO_BORROW / FULL_POOL 2.0: hdbayes (glm.post / pwe.post; glm.pp / pwe.pp at a0 = 1), covariates when the data
      # have them; a saved 1.x analysis (closed form, no engine parameter) would silently get other numbers
      if (cfg$method_id %in% c("NO_BORROW", "FULL_POOL") && grepl("^1\\.", envelope$method_version %||% "") && is.null(params$engine))
        stop(sprintf("this %s %s analysis was made before %s 2.0, whose default engine became hdbayes (a regression on the patients with the priors of PP_FIXED's engine, covariates when the data have them; survival: proportional hazards; it was the closed form), so the numbers may differ. Rerun it as a new analysis, name engine analytic, or reproduce it at commit 64e257f9",
                     cfg$method_id, envelope$method_version, cfg$method_id), call. = FALSE)
      # the methods fitted to patient rows: a configuration that names no engine runs the one the data allow (the
      # records engine with usable participant-level records, otherwise the calculation from the summaries;
      # route_engine() in 05_wrapper_helpers.R). A plan names it already (register.pin_configuration).
      if (cfg$method_id %in% names(ROUTE_RECORDS_ENGINE) && is.null(params$engine))
        params$engine <- route_engine(cfg$method_id, dataset, params)
      if (is_continuous(dataset)) check_continuous_engine(cfg$method_id, params)
      if (is_survival(dataset)) check_survival_engine(cfg$method_id, params)
      else if (cfg$method_id %in% SURVIVAL_ONLY_METHODS) stop(sprintf("method '%s' runs on a survival endpoint only", cfg$method_id), call. = FALSE)
      out <- if (is_survival(dataset) && cfg$method_id %in% names(SURVIVAL_ENGINES))
        engine_power_prior_survival(cfg$method_id, dataset, params, est, exec, rules)   # 35_engine_power_prior_survival.R
      else switch(cfg$method_id,
        NO_BORROW = switch(params$engine %||% "hdbayes",   # 35_engine_power_prior_hdbayes.R; analytic: the closed form, a reference
          hdbayes = engine_no_borrow_hdbayes(dataset, params, est, exec, rules),
          analytic = engine_pp_fixed_analytic(dataset, list(a0 = 0), est, exec, rules),
          stop("unknown engine for NO_BORROW (hdbayes, or analytic: the closed form, kept as a reference)")),
        FULL_POOL = switch(params$engine %||% "hdbayes",
          hdbayes = engine_full_pool_hdbayes(dataset, params, est, exec, rules),
          analytic = engine_pp_fixed_analytic(dataset, list(a0 = 1), est, exec, rules),
          stop("unknown engine for FULL_POOL (hdbayes, or analytic: the closed form, kept as a reference)")),
        PP_FIXED = switch(params$engine,   # 35_engine_power_prior_hdbayes.R
          hdbayes = engine_pp_fixed_hdbayes(dataset, params, est, exec, rules),
          analytic = engine_pp_fixed_analytic(dataset, params, est, exec, rules),
          BayesPPD = engine_pp_fixed_bayesppd(dataset, params, est, exec, rules),
          stop("unknown engine for PP_FIXED")),
        NPP = {
          # binary: a setting of another engine is refused (35_engine_power_prior_hdbayes.R)
          if (identical(endpoint_type(dataset), "binary")) npp_binary_settings_check(params)
          switch(params$engine,
          hdbayes = engine_npp_hdbayes(dataset, params, est, exec, rules),
          quadrature = engine_npp_quadrature(dataset, params, est, exec, rules),
          BayesPPD = engine_npp_bayesppd(dataset, params, est, exec, rules),
          NPP = engine_npp_npp(dataset, params, est, exec, rules),
          stop("unknown engine for NPP"))
        },
        RMAP = engine_rmap_rbest(dataset, params, est, exec, rules),
        EB_RMAP = engine_eb_rmap(dataset, params, est, exec, rules),   # 39_engine_eb_rmap.R
        LEAP = engine_leap(dataset, params, est, exec, rules),   # 40_engine_leap.R
        SURV_EXNEX = engine_surv_exnex(dataset, params, est, exec, rules),
        COMMENSURATE_SURV = switch(params$engine %||% "psborrow2",   # 31_engine_commensurate_survival.R
          psborrow2 = engine_commensurate_survival(dataset, params, est, exec, rules),
          rstan = engine_commensurate_survival_summaries(dataset, params, est, exec, rules),
          stop(sprintf("COMMENSURATE_SURV engine '%s' does not exist (psborrow2 on the records, rstan on the interval summaries)", params$engine), call. = FALSE)),
        EB_PP = if (is_continuous(dataset)) engine_eb_pp_normal(dataset, params, est, exec, rules) else engine_eb_pp_survival(dataset, params, est, exec, rules),
        SAM = if (is_survival(dataset)) engine_sam_survival(dataset, params, est, exec, rules) else engine_sam_samprior(dataset, params, est, exec, rules),   # survival: 39_engine_sam_survival.R
        PSCL = engine_pscl_psrwe(dataset, params, est, exec, rules),
        PS_PP = engine_ps_pp_psrwe(dataset, params, est, exec, rules),
        PSKM = engine_pskm_psrwe(dataset, params, est, exec, rules),   # survival only (33_engine_pskm.R)
        PS_SAM = engine_ps_sam(dataset, params, est, exec, rules),
        PS_COMMENSURATE = engine_ps_commensurate(dataset, params, est, exec, rules),   # binary (36_...R) and survival (37_engine_ps_commensurate_survival.R)
        SREC = engine_srec(dataset, params, est, exec, rules),   # continuous and survival; no binary (34_engine_srec.R)
        TAN_TWO_STEP = engine_tan(dataset, params, est, exec, rules),   # survival only (37_engine_tan.R)
        CWPP = engine_cwpp(dataset, params, est, exec, rules),   # survival (38_engine_cwpp.R) and continuous (38_engine_cwpp_continuous.R)
        ADJ_REG = engine_adj_reg(dataset, params, est, exec, rules),   # benchmark-only reference (28_engine_adjusted_regression.R)
        TEST_THEN_POOL = engine_test_then_pool(dataset, params, est, exec, rules),
        ELASTIC_PRIOR = if (is_survival(dataset)) engine_elastic_survival(dataset, params, est, exec, rules) else engine_elastic_prior(dataset, params, est, exec, rules),   # step version: binary and continuous 41_engine_elastic_prior.R, survival 42_engine_elastic_survival.R
        DISCOUNT_PRIOR = if (is_survival(dataset)) engine_discount_prior_survival(dataset, params, est, exec, rules) else switch(params$engine %||% "analytic",   # survival: 40_engine_discount_survival.R
                                analytic = engine_discount_prior(dataset, params, est, exec, rules),
                                bayesDP = engine_discount_prior_bayesdp(dataset, params, est, exec, rules),
                                stop("unknown DISCOUNT_PRIOR engine: ", params$engine)),
        COMMENSURATE = if (is_continuous(dataset)) engine_commensurate_normal(dataset, params, est, exec, rules) else switch(params$engine %||% "psborrow2",
          rstan = engine_commensurate_rstan(dataset, params, est, exec, rules),
          psborrow2 = engine_commensurate_psborrow2(dataset, params, est, exec, rules),
          stop("unknown engine for COMMENSURATE")),
        stop(sprintf("method '%s' has no executable engine", cfg$method_id)))
      out$status <- "ok"
      if (cfg$method_id %in% names(ROUTE_RECORDS_ENGINE)) {
        # which calculation ran: fitted to the records, or computed from the summaries (and why the records were not used)
        out$calculation <- route_calculation(cfg$method_id, dataset, params, out$engine$name %||% params$engine)   # the engine that ran
        if (!is.null(out$calculation$records_not_used))
          out$warnings <- c(sprintf("participant-level records not used: %s; computed directly from the summaries, without covariates", out$calculation$records_not_used), out$warnings)
      }
      out
    }, error = function(e) list(status = "failed", error = conditionMessage(e))),
    warning = function(w) { warns <<- c(warns, conditionMessage(w)); invokeRestart("muffleWarning") })
  if (identical(res$status, "ok")) {
    # NO_BORROW ignores historical data by construction; say so explicitly.
    if (identical(cfg$method_id, "NO_BORROW")) res$borrowing$weight <- list(value = 0, definition = "none", note = "historical data not used")
    # Common currency across methods (21_comparison_metrics.R): ELIR ESS of the effective control prior and the
    # prior-predictive tail of the current control count (binary), mean (continuous) or total events (survival, with the ENE
    # and the borrowed events; 25_survival.R). Absent when the engine has no mixture effective prior (Beta for binary,
    # normal for continuous, Gamma or normal-on-the-log-hazard per interval for survival).
    cmp <- tryCatch(if ((identical(cfg$method_id, "EB_PP") && is_continuous(dataset)) || (cfg$method_id %in% c("SAM", "ELASTIC_PRIOR") && is_survival(dataset))) res$borrowing$comparison
                    else if (is_survival(dataset)) comparison_block_survival(res$borrowing %||% list(), dataset, est, exec)
                    else (if (is_continuous(dataset)) comparison_block_normal else comparison_block)(res$borrowing %||% list(), dataset, est), error = function(e) {
      warns <<- c(warns, paste("comparison metrics not computed:", conditionMessage(e))); NULL })
    if (!is.null(cmp)) res$borrowing$comparison <- cmp
    res$borrowing$survival_ene <- NULL; res$borrowing$survival_prior_predictive <- NULL   # engine-internal inputs of the survival block
  }
  result <- list(
    schema_version = "0.1",
    config_id = cfg$config_id,
    method_id = cfg$method_id,
    method_version = envelope$method_version %||% "unversioned",
    engine = res$engine %||% engine_meta("none", "borrowengines", "run_configuration"),
    status = res$status,
    error = res$error,
    estimates = res$estimates,
    decision_probabilities = res$decision_probabilities %||% list(),
    frequentist_decisions = res$frequentist_decisions,
    borrowing = res$borrowing,
    survival = res$survival,
    calculation = res$calculation,
    warnings = I(lead_warnings_first(unique(c(warns, res$warnings)))),
    provenance = list(
      data_hash = envelope$data_hash %||% "unknown",
      config_hash = envelope$config_hash %||% "unknown",
      seed = as.integer(exec$seed),
      n_draws = as.integer(res$n_draws %||% (if (identical(cfg$method_id, "COMMENSURATE_SURV") && !is.null(res$survival$n_draws)) res$survival$n_draws else exec$n_draws)),
      r_version = R.version.string,
      package_versions = package_versions(),
      timestamp = format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z"),
      runtime_s = as.numeric(difftime(Sys.time(), t0, units = "secs")),
      mc_se_mean_risk_difference = if (endpoint_type(dataset) == "binary") res$mc_se_mean_rd,
      mc_se_mean_difference = if (is_continuous(dataset)) res$mc_se_mean_rd,
      mc_se_mean_rmst_difference = if (is_survival(dataset)) res$mc_se_mean_rd))
  result$provenance <- result$provenance[!vapply(result$provenance, is.null, logical(1))]
  result[!vapply(result, is.null, logical(1))]
}
