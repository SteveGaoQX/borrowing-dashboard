# SURV_EXNEX: interval-specific EXNEX borrowing for the control hazards (RN2020 Sec. 2.5; Jiayue's survborrowpaper
# "RMAP"), run through the vendored JAGS core (26_survborrowpaper_core.R). Only this per-interval version is offered on the
# survival endpoint (no single robust weight for the whole curve).
# Model: log hazards theta_jk of every study j and interval k; historical studies exchangeable, theta_jk ~ N(mu_k, tau_k^2)
# with tau_k ~ HalfNormal(heterogeneity_sd) and mu_k linked over time (RN2020 Appendix B: mu_1 ~ N(eta, tau_time^2),
# mu_k ~ N(mu_{k-1} + rho_{k-1}, w tau_time^2)); the current control is exchangeable in interval k with prior probability
# ex_probability_k, otherwise theta_k ~ N(nex_mean_k, nex_sd_k^2) (NEX). Hyperpriors (SURV_EXNEX 2.1): the paper's
# EX-analysis set, eta ~ N(log of the pooled historical hazard, 1) and rho ~ N(0, 1) (RN2020 Sec. 3.1 (ii): "centered at
# log(0.31) (the overall estimated log-hazard for death)", 0.31 = the 9 historical studies' events / exposure), used for
# the historical MAP prior (ENE, default NEX centres) and the analysis alike; the stratified current-only reference keeps
# the paper's vague eta ~ N(0, 10^2) (Sec. 3.1 (iii)), so the no-borrowing reference carries no historical information.
# One model for the estimates, the paper's proportional-hazards model (RN2020 eq. (12); the authors' MAPSURV code):
# treatment hazard = current control hazard x exp(beta) in every interval, beta ~ log_hr_prior. RMST, survival and the
# log HR all come from that one fit (until SURV_EXNEX 2.0 the treatment arm had separate conjugate hazards per interval).
# One historical study (2.2): no MAP prior; each interval's EX part is that study's estimate (surv_exnex_one_study) and the
# PH and EXNEX fits use the EXNEX_ONE model (26_survborrowpaper_core.R). Four JAGS fits (three with one study):
#   1. MAP_PRIOR  historical studies + one study without data -> MAP prior draws of the current control's log hazards;
#   2. PH         historical studies + current control + treatment arm (EXNEX, proportional hazards) -> the estimates:
#                 control and treatment hazards, log HR, posterior exchangeability probabilities;
#   3. EXNEX      historical studies + the current control only  -> posterior ENE of the control data, compared with
#   4. STRAT      the current control alone (same time structure) -> the reference ENE (one historical study: the
#                 one-study model with ex_probability 0, the current control alone under the same NEX prior). The ENE
#                 pair is on the control data only: under PH the treatment arm also informs the control hazards, which is not borrowing.
# ENE (RN2020 Sec. 2.3): per interval a normal mixture is fitted to the draws
# (RBesT::automixfit) and its ELIR ESS taken with sigma = 1 (one event); the prior of interval k is
# ex_probability_k MAP_k + (1 - ex_probability_k) N(nex_mean_k, nex_sd_k^2) (RBesT::robustify), summed over intervals.

SURV_EXNEX_HYPERPRIORS <- list(initial_mean = "historical_pooled", initial_sd = 1, rho_mean = 0, rho_sd = 1, heterogeneity_sd = 0.5,
                               time_log_mean = log(0.25), time_log_sd = 0.707293, discount = c(0, 1))
SURV_EXNEX_STRAT_ETA <- list(mean = 0, sd = 10)   # the stratified reference's eta (RN2020 Sec. 3.1 (iii))

# A JAGS fit that clearly did not mix (05_wrapper_helpers.R's R-hat bound, or min ESS < 100), and how it is described.
surv_exnex_unconverged <- function(d) (is.finite(d$max_rhat) && d$max_rhat > UNRELIABLE_RHAT) || (is.finite(d$min_ess) && d$min_ess < 100)
surv_exnex_fit_stat <- function(d) sprintf("max Rhat %s, min effective sample size %.0f",
                                           if (is.finite(d$max_rhat)) sprintf("%.3f", d$max_rhat) else "not available (one chain)", d$min_ess)
# The MAP fit feeds the analysis only through the default NEX centres (`feeds`: several studies, nex_mean omitted, some
# ex_probability < 1). Otherwise it gives the prior ENE and the prior predictive check where some interval uses the MAP
# component (`uses_map`: some ex_probability > 0), and else only the standalone MAP summaries.
surv_exnex_map_warning <- function(d, feeds, uses_map = TRUE) {
  if (is.null(d) || !surv_exnex_unconverged(d)) return(character())
  if (feeds) sprintf("results not reliable: the default NEX centres come from the MAP prior fit, which did not converge (%s); lengthen mcmc or give nex_mean", surv_exnex_fit_stat(d))
  else if (uses_map) sprintf("the MAP prior fit did not converge (%s): the prior ENE and the prior predictive check are not reliable; the estimates do not use it", surv_exnex_fit_stat(d))
  else sprintf("the MAP prior fit did not converge (%s): only the MAP prior's own summaries (map_prior_ene, map_prior_mean_log_hazard) are not reliable; with ex_probability 0 and nex_mean given, nothing else uses it", surv_exnex_fit_stat(d))
}

# What the current control's hazards rest on when it has no events: the NEX prior (its centres from the plan, or from the
# historical data when nex_mean is omitted) and, where ex_probability > 0, the borrowed information.
surv_exnex_zero_control_note <- function(pe, nex_given, one) {
  centres <- if (nex_given) "N(nex_mean, nex_sd^2) with the centres set in the plan" else
    sprintf("N(nex_mean, nex_sd^2) whose centres come from the historical data (%s)", if (one) "the study's log(r / E)" else "the MAP prior means")
  sprintf("the current control has 0 events: its hazards rest mostly on the priors (%s), and the no-borrowing reference mixes slowly",
          if (all(pe <= 0)) paste0("the NEX prior ", centres, if (nex_given) "; nothing is borrowed with ex_probability 0" else "; nothing is borrowed beyond the NEX prior with ex_probability 0")
          else paste0("the borrowed information where exchangeable, otherwise the NEX prior ", centres))
}

# The EXNEX fit and the no-borrowing reference give only the borrowed events. With one study and ex_probability 0
# everywhere (`exact_zero`), every interval's posterior ENE is the reference's, so the borrowed events are exactly 0
# whatever those fits did, and nothing is flagged.
surv_exnex_ene_warning <- function(dg, exact_zero = FALSE) {
  if (exact_zero) return(character())
  ene_bad <- Filter(function(nm) surv_exnex_unconverged(dg[[nm]]), intersect(c("exnex", "strat", "reference"), names(dg)))
  if (!length(ene_bad)) return(character())
  sprintf("borrowed events not reliable: the %s fit%s did not converge (%s); the estimates come from the proportional-hazards fit",
          paste(ene_bad, collapse = " and "), if (length(ene_bad) > 1) "s" else "",
          paste(vapply(ene_bad, function(nm) paste0(nm, ": ", surv_exnex_fit_stat(dg[[nm]])), ""), collapse = "; "))
}

# eta's centre: a number, or "historical_pooled" = log(all historical events / all historical exposure), the paper's
# "overall estimated log-hazard" (log hazard per the dataset's time unit)
surv_exnex_eta_centre <- function(value, hs) {
  if (is.numeric(value)) return(value)
  if (!identical(value, "historical_pooled")) stop("hyperpriors initial_mean must be a number or \"historical_pooled\"", call. = FALSE)
  ev <- sum(hs$r); ex <- sum(hs$E)
  if (!(ev > 0 && ex > 0)) stop("hyperpriors initial_mean = \"historical_pooled\" needs at least one historical event; give the centre of eta as a number", call. = FALSE)
  log(ev / ex)
}

# Normal mixture of a sample of log hazards (RBesT automixfit, lowest AIC among 1..4 components), sigma = 1 (one event).
surv_mixfit <- function(x, seed) {
  set.seed(seed)
  x <- x[round(seq(1, length(x), length.out = min(length(x), 40000)))]
  mix <- suppressMessages(RBesT::automixfit(x, type = "norm"))
  RBesT::sigma(mix) <- 1
  mix
}
surv_elir <- function(mix) unname(suppressMessages(RBesT::ess(mix, method = "elir", sigma = 1)))

jags_diagnostics <- function(fit, node, extra = character()) {
  s <- fit$samples; cols <- c(paste0(node, "[", seq_len(fit$input$K), "]"), extra)
  sub <- coda::as.mcmc.list(lapply(s, function(ch) coda::mcmc(as.matrix(ch)[, cols, drop = FALSE])))
  rh <- if (length(s) > 1) tryCatch(coda::gelman.diag(sub, autoburnin = FALSE, multivariate = FALSE)$psrf[, 1], error = function(e) NA_real_) else NA_real_
  es <- tryCatch(coda::effectiveSize(sub), error = function(e) NA_real_)
  list(max_rhat = suppressWarnings(max(rh, na.rm = TRUE)), min_ess = suppressWarnings(min(es, na.rm = TRUE)), n_draws = nrow(fit$theta_draws))
}

# One historical study (SURV_EXNEX 2.2): each interval's EX part is the study's own estimate of the log hazard,
# N(log(r / E), 1 / r) (the normal approximation of its Poisson likelihood, r events in exposure E), not a MAP prior. An
# interval without events takes r = 0.5; an interval without exposure has no estimate, so its EX part is its NEX part
# (no borrowing there). Returns mean, sd and the intervals adjusted.
surv_exnex_one_study <- function(r, E) {
  rr <- ifelse(r > 0, r, 0.5)
  no_exp <- !(E > 0)
  list(mean = ifelse(no_exp, NA_real_, log(rr / ifelse(no_exp, 1, E))), sd = ifelse(no_exp, NA_real_, 1 / sqrt(rr)),
       zero_events = which(r == 0 & !no_exp), no_exposure = which(no_exp))
}

surv_exnex_input <- function(dataset) {
  hs <- hist_surv(dataset); K <- hs$K
  cc <- arm_surv(dataset$current$control)
  ids <- c(sprintf("hist_%d", seq_len(hs$H)), "current")   # internal labels (her CSV adapter merged "01" and "1")
  df <- data.frame(study = rep(ids, each = K), interval = rep(seq_len(K), length(ids)),
                   events = c(as.vector(t(hs$r)), cc$r), exposure = c(as.vector(t(hs$E)), cc$E))
  prepare_survival_aggregate(df, surv_breaks(dataset), target_study = "current", time_unit = dataset$endpoint$time_unit %||% "unspecified")
}

engine_surv_exnex <- function(dataset, params, estimand, execution, rules = list()) {
  need_package("rjags"); need_package("coda"); need_package("RBesT")
  hs <- hist_surv(dataset); K <- hs$K
  if (hs$H == 0) stop("SURV_EXNEX requires at least one historical study")
  if (K < 2) stop("SURV_EXNEX needs at least 2 time intervals (its time structure links neighbouring intervals)")
  hp <- utils::modifyList(SURV_EXNEX_HYPERPRIORS, params$hyperpriors %||% list())
  one <- hs$H == 1   # one historical study: the EX part is that study itself, no MAP prior and no eta
  eta_source <- if (one) "not used: one historical study (no time structure)" else
    if (identical(hp$initial_mean, "historical_pooled")) sprintf("log(%g historical events / %g exposure)", sum(hs$r), sum(hs$E)) else "plan"
  hp$initial_mean <- if (one) NA_real_ else surv_exnex_eta_centre(hp$initial_mean, hs)
  strat_prior <- survival_prior(SURV_EXNEX_STRAT_ETA$mean, SURV_EXNEX_STRAT_ETA$sd, hp$rho_mean, hp$rho_sd, hp$heterogeneity_sd, hp$time_log_mean,
                                hp$time_log_sd, as.numeric(unlist(hp$discount)))
  # with one study the EXNEX fits have no time structure; they are given STRAT's prior only to pass the core's checks
  prior <- if (one) strat_prior else survival_prior(hp$initial_mean, hp$initial_sd, hp$rho_mean, hp$rho_sd, hp$heterogeneity_sd, hp$time_log_mean,
                                                    hp$time_log_sd, as.numeric(unlist(hp$discount)))
  mc <- params$mcmc %||% list()
  chains <- as.integer(mc$chains %||% 4)
  ctl <- list(n_chains = chains, n_adapt = as.integer(mc$adapt %||% 1000), n_burnin = as.integer(mc$burnin %||% 4000),
              n_iter = as.integer(mc$iter %||% ceiling(execution$n_draws / chains)), thin = as.integer(mc$thin %||% 1))
  pe <- .paper_vector(as.numeric(unlist(params$ex_probability %||% 0.5)), K, "ex_probability")
  if (any(pe < 0 | pe > 1)) stop("ex_probability must lie in [0, 1]")
  nex_sd <- .paper_vector(as.numeric(unlist(params$nex_sd %||% 1)), K, "nex_sd", positive = TRUE)
  input <- surv_exnex_input(dataset)
  seed <- as.integer(execution$seed)
  if (one) {
    os <- surv_exnex_one_study(hs$r[1, ], hs$E[1, ])
    nd <- ctl$n_chains * (ctl$n_iter %/% ctl$thin)
    nex_mean <- if (is.null(params$nex_mean)) {
      if (length(os$no_exposure)) stop(sprintf("SURV_EXNEX: the historical study has no exposure in interval%s %s, so there is no default NEX centre there; give nex_mean",
                                               if (length(os$no_exposure) > 1) "s" else "", paste(os$no_exposure, collapse = ", ")))
      os$mean
    } else .paper_vector(as.numeric(unlist(params$nex_mean)), K, "nex_mean")
    ex_prior <- list(mean = ifelse(is.na(os$mean), nex_mean, os$mean), sd = ifelse(is.na(os$sd), nex_sd, os$sd))
    pe[os$no_exposure] <- 0   # nothing to be exchangeable with there: NEX only, the indicator is not active
    set.seed(seed)
    map <- list(theta_draws = vapply(seq_len(K), function(k) stats::rnorm(nd, ex_prior$mean[k], ex_prior$sd[k]), numeric(nd)))
    exnex_method <- "EXNEX_ONE"
  } else {
    map <- fit_survival_borrowing(input, "MAP_PRIOR", prior, control = ctl, seed = seed)
    nex_mean <- if (is.null(params$nex_mean)) unname(colMeans(map$theta_draws)) else .paper_vector(as.numeric(unlist(params$nex_mean)), K, "nex_mean")
    ex_prior <- NULL; exnex_method <- "EXNEX"
  }
  tt <- arm_surv(dataset$current$treatment); bp <- log_hr_prior(estimand)
  ph <- fit_survival_borrowing(input, exnex_method, prior, nex_mean = nex_mean, nex_sd = nex_sd, ex_probability = pe, control = ctl, seed = seed + 30L,
                               treatment = list(events = tt$r, exposure = tt$E, beta_prior = c(bp$mean, bp$sd)), ex_prior = ex_prior)
  beta <- unname(as.matrix(ph$samples)[, "beta.trt"])
  fit <- fit_survival_borrowing(input, exnex_method, prior, nex_mean = nex_mean, nex_sd = nex_sd, ex_probability = pe, control = ctl, seed = seed + 10L,
                                ex_prior = ex_prior)
  # no-borrowing reference for the borrowed events. Several studies: STRAT, the current control alone with the same time
  # structure and hyperpriors; it mixes slowly where the current control has no events (review Sec. 4), so it runs twice
  # as long, thinned by 2. One study: the matched model with ex_probability 0, the current control alone under the same
  # NEX prior N(nex_mean, nex_sd^2) per interval (the one-study model has no time structure, so STRAT would not match it).
  strat <- if (one) fit_survival_borrowing(input, "EXNEX_ONE", prior, nex_mean = nex_mean, nex_sd = nex_sd, ex_probability = rep(0, K),
                                           control = ctl, seed = seed + 20L, ex_prior = ex_prior) else
    fit_survival_borrowing(input, "STRAT", strat_prior, control = utils::modifyList(ctl, list(n_iter = 2L * ctl$n_iter, thin = 2L * ctl$thin)), seed = seed + 20L)
  lhr <- if (wants_log_hr(estimand, rules)) list(draws = beta, basis = "mcmc") else NULL
  Lc <- ph$hazard_draws; Lt <- Lc * exp(beta)   # per draw and interval: treatment hazard = control hazard x exp(log HR)
  set.seed(execution$seed)
  out <- assemble_survival(Lc, dataset, estimand, execution, rules, log_hr = lhr, basis = "mcmc", chains = ctl$n_chains, treatment_hazards = Lt)
  # ENE: prior (MAP_k robustified with the NEX component), MAP alone, posterior, and the stratified reference
  map_mix <- if (one) lapply(seq_len(K), function(k) RBesT::mixnorm(ex = c(1, ex_prior$mean[k], ex_prior$sd[k]), sigma = 1)) else
    lapply(seq_len(K), function(k) surv_mixfit(map$theta_draws[, k], seed + k))
  prior_mix <- lapply(seq_len(K), function(k) {
    if (pe[k] >= 1) return(map_mix[[k]])
    if (pe[k] <= 0) return(RBesT::mixnorm(nex = c(1, nex_mean[k], nex_sd[k]), sigma = 1))
    suppressMessages(RBesT::robustify(map_mix[[k]], weight = 1 - pe[k], mean = nex_mean[k], n = 1 / nex_sd[k]^2, sigma = 1))
  })
  post_ene <- vapply(seq_len(K), function(k) surv_elir(surv_mixfit(fit$theta_draws[, k], seed + 100L + k)), numeric(1))
  ref_ene <- vapply(seq_len(K), function(k) surv_elir(surv_mixfit(strat$theta_draws[, k], seed + 200L + k)), numeric(1))
  # one study: an interval with ex_probability 0 (set, or no historical exposure) has the same posterior in the analysis
  # and in the matched reference (intervals are independent in the one-study model), so its ENE is the reference's and
  # it adds exactly 0 to the borrowed events instead of Monte Carlo noise
  if (one) post_ene[pe <= 0] <- ref_ene[pe <= 0]
  post_ex <- replace(unname(ph$posterior_ex_probability), if (one) os$no_exposure else integer(), NA)   # NA: not eligible
  comps <- unlist(lapply(seq_len(K), function(k) {
    m <- prior_mix[[k]]; J <- ncol(m); has_nex <- pe[k] < 1
    lapply(seq_len(J), function(j) list(weight = unname(m[1, j]), mean = unname(m[2, j]), sd = unname(m[3, j]), interval = k,
                                        component = if (has_nex && j == J) "nex" else sprintf("map_%d", j)))
  }), recursive = FALSE)
  # prior predictive of the current control's total events: joint MAP draws keep the correlation between intervals
  cc <- arm_surv(dataset$current$control)
  set.seed(seed + 300L)
  th <- map$theta_draws; nd <- nrow(th)
  Z <- matrix(stats::runif(nd * K) < rep(pe, each = nd), nd, K)
  nex <- matrix(stats::rnorm(nd * K, rep(nex_mean, each = nd), rep(nex_sd, each = nd)), nd, K)
  mu <- as.numeric(exp(ifelse(Z, th, nex)) %*% cc$E)
  dg <- list(map_prior = if (!one) jags_diagnostics(map, "theta.pred"), proportional_hazards = jags_diagnostics(ph, "theta.target", extra = "beta.trt"),
             exnex = jags_diagnostics(fit, "theta.target"))
  dg[[if (one) "reference" else "strat"]] <- jags_diagnostics(strat, if (one) "theta.target" else "theta")
  dg <- Filter(Negate(is.null), dg)
  hp_out <- hp; hp_out$discount <- as.numeric(unlist(hp$discount))
  out$borrowing <- list(
    prior_ess = list(list(value = sum(vapply(prior_mix, surv_elir, numeric(1))), definition = "elir_events",
                          note = "prior ENE: per interval the ELIR ESS (sigma = 1, one event) of ex_probability MAP_k + (1 - ex_probability) NEX_k, summed over intervals")),
    weight = list(value = mean(pe), definition = "exnex_prior_ex_probability",
                  note = sprintf("prior exchangeability probability per interval: %s; posterior: %s (conflict_diagnostics)",
                                 paste(signif(pe, 3), collapse = ", "), paste(ifelse(is.na(post_ex), "not reported (no historical exposure)", signif(post_ex, 3)), collapse = ", "))),
    conflict_diagnostics = list(posterior_ex_probability = post_ex,
                                ex_not_eligible_intervals = if (one) os$no_exposure else integer(),
                                ex_not_eligible_note = if (one && length(os$no_exposure)) "intervals without historical exposure: NEX only (prior ex_probability set to 0), no exchangeability probability reported" else NULL,
                                prior_ex_probability = pe,
                                posterior_ex_probability_definition = "posterior probability that the current control is exchangeable with the historical studies in each interval (mean of the JAGS indicator in the proportional-hazards fit)",
                                model = "proportional hazards (RN2020 eq. (12)): treatment hazard = current control hazard x exp(beta) in every interval; RMST, survival and log HR from this one fit",
                                treatment_log_hr_prior = list(dist = "normal", mean = bp$mean, sd = bp$sd),
                                posterior_ene_basis = "EXNEX on the current control data alone: under PH the treatment arm also informs the control hazards, which is not borrowing, so it is left out of the borrowed-events comparison",
                                ex_source = if (one) "one historical study: each interval's EX part is that study's own estimate N(log(r / E), 1 / r), not a MAP prior" else "MAP prior of the historical studies (MAC joint fit)",
                                nex_mean = nex_mean, nex_mean_source = if (!is.null(params$nex_mean)) "plan" else if (one) "the historical study's log(r / E) in each interval" else "MAP prior mean of each interval (same hyperpriors)",
                                nex_sd = nex_sd, hyperpriors = hp_out, eta_centre_source = eta_source,
                                strat_eta = if (!one) SURV_EXNEX_STRAT_ETA, map_prior_ene = sum(vapply(map_mix, surv_elir, numeric(1))),
                                map_prior_mean_log_hazard = if (one) ex_prior$mean else unname(colMeans(map$theta_draws)), mcmc = ctl, diagnostics = dg),
    prior_description = paste0(if (one) sprintf("SURV_EXNEX: one historical study, %d intervals; current control exchangeable in each interval with prior probability %s with the historical study's own estimate N(log(r/E), 1/r) of the log hazard, otherwise N(nex_mean, %s^2)",
                                                K, paste(unique(signif(pe, 3)), collapse = "/"), paste(unique(signif(nex_sd, 3)), collapse = "/")) else
                               sprintf("SURV_EXNEX: %d historical studies, %d intervals; current control exchangeable in each interval with prior probability %s, otherwise N(nex_mean, %s^2) on the log hazard; tau_k ~ HalfNormal(%g), time structure eta ~ N(%.4g, %g^2) (%s), rho ~ N(%g, %g^2), tau_time ~ logN(%.4g, %.4g^2)",
                                hs$H, K, paste(unique(signif(pe, 3)), collapse = "/"), paste(unique(signif(nex_sd, 3)), collapse = "/"), hp$heterogeneity_sd,
                                hp$initial_mean, hp$initial_sd, eta_source, hp$rho_mean, hp$rho_sd, hp$time_log_mean, hp$time_log_sd),
                               sprintf("; treatment arm under proportional hazards, log HR ~ N(%g, %g^2)", bp$mean, bp$sd)),
    control_prior_mixture = comps,
    survival_ene = list(posterior = post_ene, reference = ref_ene,
                        reference_label = if (one) "the current control alone under the same NEX prior N(nex_mean, nex_sd^2) in each interval (the one-study model with ex_probability 0, JAGS)" else
                          sprintf("STRAT: the current control alone with the same time structure and hyperpriors, except eta ~ N(%g, %g^2) (JAGS)", SURV_EXNEX_STRAT_ETA$mean, SURV_EXNEX_STRAT_ETA$sd)),
    survival_prior_predictive = list(mu = mu))
  warns <- character()
  # fits that clearly did not mix lead the warnings (run_configuration puts them first): the PH fit gives every estimate,
  # the EXNEX and MAP fits the ENE figures, STRAT only the no-borrowing reference of "borrowed events"
  bad <- surv_exnex_unconverged; stat <- surv_exnex_fit_stat
  if (bad(dg$proportional_hazards))
    warns <- c(warns, sprintf("results not reliable: the proportional-hazards fit behind every estimate did not converge (%s); do not use these numbers. Lengthen mcmc or check the data", stat(dg$proportional_hazards)))
  warns <- c(warns, surv_exnex_map_warning(dg$map_prior, feeds = !one && is.null(params$nex_mean) && any(pe < 1), uses_map = any(pe > 0)))
  warns <- c(warns, surv_exnex_ene_warning(dg, exact_zero = one && all(pe <= 0)))
  if (sum(arm_surv(dataset$current$control)$r) == 0)
    warns <- c(warns, surv_exnex_zero_control_note(pe, nex_given = !is.null(params$nex_mean), one = one))
  for (nm in names(dg)) {
    d <- dg[[nm]]
    what <- if (nm == "proportional_hazards") "the log hazards and log HR" else "the log hazards"
    if (is.finite(d$max_rhat) && d$max_rhat > 1.05) warns <- c(warns, sprintf("%s fit: max Rhat of %s = %.3f (> 1.05); lengthen mcmc", nm, what, d$max_rhat))
    if (is.finite(d$min_ess) && d$min_ess < 400) warns <- c(warns, sprintf("%s fit: min effective sample size of %s = %.0f (< 400); lengthen mcmc", nm, what, d$min_ess))
  }
  if (one) {
    warns <- c(warns, "one historical study: each interval's EX part is that study's own estimate N(log(r / E), 1 / r), not a MAP prior (one study cannot inform the between-study heterogeneity)")
    if (length(os$zero_events)) warns <- c(warns, sprintf("the historical study has no events in interval%s %s: its EX part there uses 0.5 events", if (length(os$zero_events) > 1) "s" else "", paste(os$zero_events, collapse = ", ")))
    if (length(os$no_exposure)) warns <- c(warns, sprintf("the historical study has no exposure in interval%s %s: no borrowing there (NEX only, no exchangeability probability)", if (length(os$no_exposure) > 1) "s" else "", paste(os$no_exposure, collapse = ", ")))
  } else if (hs$H < 3) warns <- c(warns, "only 2 historical studies: the between-study heterogeneity tau_k is driven by its prior")
  out$warnings <- warns
  out$engine <- engine_meta("survborrowpaper", "rjags", paste("fit_survival_borrowing (survborrowpaper 0.1.1 core, vendored)",
    if (one) "EXNEX_ONE with the treatment arm under PH (estimates) / EXNEX_ONE and the matched EXNEX_ONE with ex_probability 0 (ENE; one historical study, no MAP prior)" else
      "MAP_PRIOR / EXNEX with the treatment arm under PH (estimates) / EXNEX and STRAT (ENE)"))
  out
}
