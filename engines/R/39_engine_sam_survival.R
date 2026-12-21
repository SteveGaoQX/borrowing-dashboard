# SAM prior on a survival endpoint (SAM 1.4): the exponential model of Yang et al. (2023), Supporting Information Web
# Appendix D. One constant hazard per arm over the whole follow-up (the dataset's time intervals are summed: events r and
# exposure E up to the last time break), so the model is proportional hazards by construction.
#   control prior   pi_SAM(lambda) = w Gamma(a + r_h, b + E_h) + (1 - w) Gamma(a, b)
#                   Gamma(a, b) = nf_prior (default Gamma(0.1, 0.1), the paper's example); r_h, E_h = all historical events
#                   and exposure added up (the paper has one historical study)
#   weight          w = 1 / (1 + R / prior_odds),  R = max{L(lambda_h - delta), L(lambda_h + delta)} / L(lambda_h),
#                   L(lambda) = lambda^r_c exp(-lambda E_c) the current control's exponential likelihood, lambda_h the mean of
#                   the informative component; SAMprior::SAM_weight (gammaMix method), the authors' package
#   posterior       each Gamma component updated by (r_c, E_c), weights by the components' marginal likelihoods (closed
#                   form; the weight formula printed in the paper has typos, see codebase/methods/A8c_sam)
#   treatment       lambda_t ~ Gamma(shape + r_t, rate + E_t), the plan's treatment_prior
#   estimates       RMST and survival at t* from the constant hazards, log HR = log(lambda_t / lambda_c) per draw
# The decision direction comes from the plan's decision rules (e.g. rmst_difference greater, or log_hr less when the event
# is death or progression).

sam_surv_totals <- function(arm) { a <- arm_surv(arm); list(r = sum(a$r), E = sum(a$E)) }

sam_surv_hist <- function(dataset) {
  hs <- hist_surv(dataset)
  list(H = hs$H, r = if (hs$H) sum(hs$r) else 0, E = if (hs$H) sum(hs$E) else 0)
}

# Likelihood ratio R and weight w (closed form; equal to SAMprior::SAM_weight on the same inputs, checked in the tests).
# A hazard at or below 0 has likelihood 0 (dgamma of a negative value), as in SAMprior.
sam_surv_weight <- function(lambda_h, delta, r, E, prior_odds = 1) {
  ll <- function(l) if (l > 0) r * log(l) - l * E else -Inf
  lr <- max(ll(lambda_h - delta), ll(lambda_h + delta)) - ll(lambda_h)
  R <- exp(lr)
  list(R = R, w = 1 / (1 + R / prior_odds))
}

# Conjugate update of a Gamma mixture (weights w, shapes a, rates b) by r events in exposure E.
sam_surv_postmix <- function(w, a, b, r, E) {
  lm <- ifelse(w > 0, log(w) + a * log(b) - lgamma(a) + lgamma(a + r) - (a + r) * log(b + E), -Inf)
  pw <- exp(lm - max(lm)); pw <- pw / sum(pw)
  list(w = pw, a = a + r, b = b + E)
}

rgammamix <- function(nd, mix) {
  comp <- sample.int(length(mix$w), nd, replace = TRUE, prob = mix$w)
  rgamma(nd, shape = mix$a[comp], rate = mix$b[comp])
}

# Effective number of events of a Gamma mixture on the hazard: the ELIR (Neuenschwander et al. 2020) of the prior of the
# log hazard eta with one event as the unit of information, E_prior[-d^2 log p(eta) / d eta^2]. One Gamma(a, b) component
# gives exactly a, the platform's survival ENE (25_survival.R), so the number is comparable with the other survival rows.
sam_surv_ene <- function(mix) {
  keep <- mix$w > 0; w <- mix$w[keep]; a <- mix$a[keep]; b <- mix$b[keep]
  if (length(w) == 1) return(a)
  f <- function(eta) vapply(eta, function(e) {
    lf <- log(w) + a * log(b) - lgamma(a) + a * e - b * exp(e)
    m <- max(lf); p <- exp(lf - m); dens <- sum(p) * exp(m); p <- p / sum(p)
    g <- a - b * exp(e); h <- -b * exp(e)
    -(sum(p * (h + g^2)) - sum(p * g)^2) * dens
  }, numeric(1))
  # integrate on the log-hazard scale between wide quantiles of every component
  lo <- min(log(stats::qgamma(1e-12, a, b))); hi <- max(log(stats::qgamma(1 - 1e-12, a, b)))
  stats::integrate(f, lo, hi, subdivisions = 2000L, rel.tol = 1e-8)$value
}

engine_sam_survival <- function(dataset, params, estimand, execution, rules = list()) {
  delta <- params$delta
  if (is.null(delta) || !is.numeric(delta) || length(delta) != 1 || !is.finite(delta) || delta <= 0)
    stop("SAM on a survival endpoint requires params$delta > 0: the clinically significant difference of the control hazard (events per unit of time)", call. = FALSE)
  odds <- params$prior_odds %||% 1
  if (!is.numeric(odds) || length(odds) != 1 || !is.finite(odds) || odds <= 0) stop("prior_odds must be a positive number", call. = FALSE)
  nf <- params$nf_prior %||% list(dist = "gamma", shape = 0.1, rate = 0.1)
  nf <- need_gamma_prior(nf, "params.nf_prior")
  hs <- sam_surv_hist(dataset)
  if (hs$H == 0) stop("SAM requires at least one historical study", call. = FALSE)
  if (hs$E <= 0) stop("SAM on a survival endpoint needs historical follow-up (exposure > 0)", call. = FALSE)
  cc <- sam_surv_totals(dataset$current$control); tt <- sam_surv_totals(dataset$current$treatment)
  if (cc$E <= 0) stop("SAM on a survival endpoint needs current control follow-up (exposure > 0)", call. = FALSE)
  tp <- need_gamma_prior(estimand$treatment_prior, "estimand.treatment_prior")

  inf <- list(a = nf$shape + hs$r, b = nf$rate + hs$E)
  lambda_h <- inf$a / inf$b
  sw <- sam_surv_weight(lambda_h, delta, cc$r, cc$E, odds)
  if (requireNamespace("SAMprior", quietly = TRUE) && requireNamespace("RBesT", quietly = TRUE)) {
    # the authors' package on the same inputs (its gammaMix method takes the summed events u and exposure w)
    w_pkg <- unname(as.numeric(suppressMessages(SAMprior::SAM_weight(
      if.prior = RBesT::mixgamma(c(1, inf$a, inf$b), likelihood = "exp"), theta.h = lambda_h,
      method.w = if (odds == 1) "LRT" else "PPR", prior.odds = odds, delta = delta, u = cc$r, w = cc$E))))
    if (is.finite(w_pkg) && abs(w_pkg - sw$w) > 1e-8) stop(sprintf("SAM weight %.10g differs from SAMprior::SAM_weight %.10g", sw$w, w_pkg), call. = FALSE)
  }
  prior <- list(w = c(sw$w, 1 - sw$w), a = c(inf$a, nf$shape), b = c(inf$b, nf$rate))
  post <- sam_surv_postmix(prior$w, prior$a, prior$b, cc$r, cc$E)

  nd <- execution$n_draws
  set.seed(execution$seed)
  lc <- rgammamix(nd, post)
  lt <- rgamma(nd, shape = tp$shape + tt$r, rate = tp$rate + tt$E)
  K <- length(surv_breaks(dataset)) - 1L
  Lc <- matrix(lc, nd, K); Lt <- matrix(lt, nd, K)   # one constant hazard over every interval
  lhr <- if (wants_log_hr(estimand, rules)) list(draws = log(lt) - log(lc), basis = "monte_carlo") else NULL
  out <- assemble_survival(Lc, dataset, estimand, execution, rules, log_hr = lhr, treatment_hazards = Lt)
  if (!is.null(lhr)) {
    out$survival$log_hr$definition <- "log hazard ratio of the exponential model (one constant hazard per arm): log(lambda_t / lambda_c), the model's own proportional-hazards parameter"
    out$survival$log_hr$prior <- NULL
  }

  # comparison block (the common currency of 21_comparison_metrics.R / 25_survival.R), on the one control hazard
  ene_prior <- sam_surv_ene(prior)
  set.seed(execution$seed)
  mu <- rgammamix(20000L, prior) * cc$E
  tails <- survival_prior_predictive(cc$r, mu)
  cmp <- list(
    effective_control_prior_definition = "the SAM mixture prior of the control arm's single constant hazard (exponential model), after the data-dependent weight is set",
    historical_events_total = hs$r, ene_unit = "events",
    prior_ess_elir = ene_prior, prior_ene_by_interval = I(ene_prior),
    vague_prior_ess_elir = nf$shape, full_pooling_ess_elir = nf$shape + hs$r, borrowed_ess = ene_prior - nf$shape,
    prior_predictive = c(list(events_control = cc$r, exposure_control = cc$E, expected_events = mean(mu)), tails,
                         list(definition = "Box (1980) prior-predictive tail probabilities of the current control's total events X under the SAM prior, X | lambda ~ Poisson(lambda E_c), by Monte Carlo; two-sided = min(1, 2 * min(lower, upper))")),
    ess_definition = "effective number of events of the SAM prior of the one control hazard: the ELIR of the prior of the log hazard with one event as the unit of information (a Gamma(a, b) component alone gives a)",
    posterior_ene = sam_surv_ene(post), reference_posterior_ene = nf$shape + cc$r,
    borrowed_events_reference = "no borrowing: the vague component Gamma(a, b) and the current control data (closed form)")
  cmp$borrowed_events <- cmp$posterior_ene - cmp$reference_posterior_ene
  if (hs$r > 1e-9) cmp$borrowed_fraction <- (ene_prior - nf$shape) / hs$r

  out$borrowing <- list(
    prior_ess = list(list(value = ene_prior, definition = "elir_events",
                          note = "effective number of events of the SAM mixture prior of the control hazard (ELIR on the log hazard, one event = one unit)")),
    weight = list(value = sw$w, definition = "sam_data_dependent_weight",
                  note = sprintf("w = 1/(1+R%s), R = %.4g from the likelihood-ratio test with lambda_h = %.4g and delta = %g (hazard per unit of time); this weight depends on the current data",
                                 if (odds == 1) "" else sprintf(" / %g", odds), sw$R, lambda_h, delta)),
    conflict_diagnostics = list(likelihood_ratio_R = sw$R, lambda_h = lambda_h, delta = delta, prior_odds = odds,
                                method = if (odds == 1) "LRT" else "PPR",
                                historical_events = hs$r, historical_exposure = hs$E, n_historical_studies = hs$H,
                                control_events = cc$r, control_exposure = cc$E,
                                posterior_informative_weight = post$w[1]),
    prior_description = sprintf("SAM prior of the control hazard, exponential model (one constant hazard per arm over the whole follow-up, the time intervals summed; Yang et al. 2023, Web Appendix D): %.4g x Gamma(%g, %g) [historical, %d stud%s summed] + %.4g x Gamma(%g, %g) [vague]",
                                sw$w, inf$a, inf$b, hs$H, if (hs$H == 1) "y" else "ies", 1 - sw$w, nf$shape, nf$rate),
    comparison = cmp)
  out$warnings <- c(if (hs$H > 1) sprintf("%d historical studies are added up into one informative component (the paper has one study; no MAP prior on survival yet)", hs$H))
  out$engine <- engine_meta("closed_form", "borrowengines", "engine_sam_survival (weight checked against SAMprior::SAM_weight)")
  out
}
