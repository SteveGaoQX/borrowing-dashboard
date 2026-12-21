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

log1pexp <- function(x) ifelse(x > 35, x, log1p(exp(pmin(x, 35))))

# Likelihood ratio R and weight w (closed form; equal to SAMprior::SAM_weight on the same inputs, checked in the tests).
# A negative hazard has likelihood 0 (dgamma of a negative value), as in SAMprior; a zero hazard has likelihood 1 when there
# are no events (SAMprior's dgamma(0, shape = 1, rate = E) up to the same constant) and 0 otherwise. The weights are also
# returned on the log scale, log w and log(1 - w), so that neither is lost to rounding when R is extreme.
sam_surv_weight <- function(lambda_h, delta, r, E, prior_odds = 1) {
  ll <- function(l) if (l > 0) r * log(l) - l * E else if (l == 0 && r == 0) 0 else -Inf
  lr <- max(ll(lambda_h - delta), ll(lambda_h + delta)) - ll(lambda_h)
  x <- lr - log(prior_odds)                      # log(R / prior_odds)
  list(R = exp(lr), log_R = lr, w = 1 / (1 + exp(x)), log_w = c(-log1pexp(x), -log1pexp(-x)))
}

# Conjugate update of a Gamma mixture (log weights lw, shapes a, rates b) by r events in exposure E.
sam_surv_postmix <- function(lw, a, b, r, E) {
  lm <- lw + a * log(b) - lgamma(a) + lgamma(a + r) - (a + r) * log(b + E)
  pw <- exp(lm - max(lm)); pw <- pw / sum(pw)
  list(w = pw, a = a + r, b = b + E)
}

# Draws of log(lambda), lambda ~ a Gamma mixture: log Gamma(a) = log Gamma(a + 1) + log(U) / a for a shape below 1, where
# rgamma itself underflows to 0 (half of the draws at shape 0.001, a zero-event arm under the default vague prior).
# Shapes of 1 or more use rgamma directly (the same random numbers as rgamma(nd, a, b)).
rloggamma <- function(nd, a, b) {
  a <- rep_len(a, nd); b <- rep_len(b, nd); small <- a < 1
  out <- log(rgamma(nd, shape = ifelse(small, a + 1, a), rate = b))
  if (any(small)) out[small] <- out[small] + log(stats::runif(sum(small))) / a[small]
  out
}
rloggammamix <- function(nd, mix) {
  comp <- sample.int(length(mix$w), nd, replace = TRUE, prob = mix$w)
  rloggamma(nd, mix$a[comp], mix$b[comp])
}
rgammamix <- function(nd, mix) exp(rloggammamix(nd, mix))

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
  # integrate on the log-hazard scale piece by piece, the pieces cut at quantiles of every component, so that a narrow
  # component inside a wide one is not stepped over
  eta_q <- function(p, a, b) {          # quantile of log(lambda); qgamma underflows to 0 far in the left tail of a small shape
    q <- stats::qgamma(p, a, b)
    ifelse(q > 0 & is.finite(q), log(q), (log(p) + lgamma(a + 1)) / a - log(b))
  }
  ps <- c(1e-12, 1e-8, 1e-4, 0.01, 0.1, 0.5, 0.9, 0.99, 1 - 1e-4, 1 - 1e-8, 1 - 1e-12)
  cuts <- sort(unique(unlist(lapply(seq_along(a), function(k) eta_q(ps, a[k], b[k])))))
  sum(vapply(seq_len(length(cuts) - 1L), function(j)
    stats::integrate(f, cuts[j], cuts[j + 1L], subdivisions = 1000L, rel.tol = 1e-9, abs.tol = 1e-12)$value, numeric(1)))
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
  # the authors' package on the same inputs (its gammaMix method takes the summed events u and exposure w); the run stops
  # if the two differ by more than 1e-8 and records whether the check ran
  check <- if (!requireNamespace("SAMprior", quietly = TRUE) || !requireNamespace("RBesT", quietly = TRUE)) {
    "not run: SAMprior or RBesT is not installed"
  } else {
    w_pkg <- tryCatch(unname(as.numeric(suppressMessages(SAMprior::SAM_weight(
      if.prior = RBesT::mixgamma(c(1, inf$a, inf$b), likelihood = "exp"), theta.h = lambda_h,
      method.w = if (odds == 1) "LRT" else "PPR", prior.odds = odds, delta = delta, u = cc$r, w = cc$E)))),
      error = function(e) structure(NA_real_, error = conditionMessage(e)))
    if (!is.null(attr(w_pkg, "error"))) {
      paste("failed to run:", attr(w_pkg, "error"))
    } else if (length(w_pkg) != 1 || !is.finite(w_pkg)) {
      "not conclusive: SAMprior::SAM_weight gave no finite weight for these data"
    } else if (abs(w_pkg - sw$w) > 1e-8) {
      stop(sprintf("SAM weight %.10g differs from SAMprior::SAM_weight %.10g", sw$w, w_pkg), call. = FALSE)
    } else sprintf("agrees with SAMprior::SAM_weight (difference %.1e)", abs(w_pkg - sw$w))
  }
  prior <- list(w = exp(sw$log_w), a = c(inf$a, nf$shape), b = c(inf$b, nf$rate))
  post <- sam_surv_postmix(sw$log_w, prior$a, prior$b, cc$r, cc$E)

  nd <- execution$n_draws
  set.seed(execution$seed)
  log_lc <- rloggammamix(nd, post)
  log_lt <- rloggamma(nd, tp$shape + tt$r, tp$rate + tt$E)
  lc <- exp(log_lc); lt <- exp(log_lt)
  K <- length(surv_breaks(dataset)) - 1L
  Lc <- matrix(lc, nd, K); Lt <- matrix(lt, nd, K)   # one constant hazard over every interval
  lhr <- if (wants_log_hr(estimand, rules)) list(draws = log_lt - log_lc, basis = "monte_carlo") else NULL
  out <- assemble_survival(Lc, dataset, estimand, execution, rules, log_hr = lhr, treatment_hazards = Lt)
  # With one constant hazard per arm, RMST difference > 0 exactly when lambda_t < lambda_c. Decide that on the log hazards:
  # when both hazards are tiny (no events in either arm under a flat prior) both RMSTs round to t* and would tie.
  for (j in seq_along(rules)) {
    r <- rules[[j]]
    if (identical(as.character(r$quantity), "rmst_difference") && isTRUE(r$threshold == 0)) {
      hit <- if (identical(r$direction, "greater")) log_lt < log_lc else log_lt > log_lc
      p <- mean(hit)
      out$decision_probabilities[[j]] <- decision_entry(r, p, "monte_carlo", draws_probability_se(hit, p, 1L))
    }
  }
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
    conflict_diagnostics = list(likelihood_ratio_R = sw$R, log_likelihood_ratio = sw$log_R, weight_check = check, lambda_h = lambda_h, delta = delta, prior_odds = odds,
                                method = if (odds == 1) "LRT" else "PPR",
                                historical_events = hs$r, historical_exposure = hs$E, n_historical_studies = hs$H,
                                control_events = cc$r, control_exposure = cc$E,
                                posterior_informative_weight = post$w[1]),
    prior_description = sprintf("SAM prior of the control hazard, exponential model (one constant hazard per arm over the whole follow-up, the time intervals summed; Yang et al. 2023, Web Appendix D): %.4g x Gamma(%g, %g) [historical, %d stud%s summed] + %.4g x Gamma(%g, %g) [vague]",
                                prior$w[1], inf$a, inf$b, hs$H, if (hs$H == 1) "y" else "ies", prior$w[2], nf$shape, nf$rate),
    comparison = cmp)
  out$warnings <- c(if (hs$H > 1) sprintf("%d historical studies are added up into one informative component (the paper has one study; no MAP prior on survival yet)", hs$H))
  out$engine <- engine_meta("closed_form", "borrowengines", paste0("engine_sam_survival (SAMprior weight check: ", check, ")"))
  out
}
