# Continuous-endpoint engines, stage 3 (2026-10-27; docs/design/CONTINUOUS_ENDPOINT.md, "Stage 3"): TEST_THEN_POOL and
# DISCOUNT_PRIOR. Same conventions as stage 1 (22_engines_continuous.R): arm SDs are treated as known (plug-in), so every
# likelihood is normal in the arm mean, and priors are normal and in outcome units. Both methods pool the historical arms
# first, as their binary versions pool the counts: precision-weighted mean m_h with standard error
# se_h = 1 / sqrt(sum n_h / sd_h^2), the likelihood of one common mean from all historical arms. The binary entry points
# (engine_test_then_pool, engine_discount_prior) hand over here when dataset$endpoint$type is "continuous".

hist_pooled_normal <- function(hn) {
  prec <- sum(1 / hn$se^2)
  list(mean = sum(hn$mean / hn$se^2) / prec, se = sqrt(1 / prec), prec = prec, n = sum(hn$n), studies = hn$H)
}

# ---- test-then-pool (Viele et al. 2014, Section 2.1 item 4 and Section 2.3) --------------------------------------------
# H0: mu_c = mu_h, tested with the two-sample z-test of the current control mean against the pooled historical mean,
# z = (ybar_c - m_h) / sqrt(se_c^2 + se_h^2), two-sided p = 2 pnorm(-|z|); this is also the test of the WOW project's
# TestAndPool_normal (codebase/own_projects/WAIC_gated/func/TAP_function.R). p > alpha_test: the historical arms are
# pooled with the current control (precision-weighted mean of all control arms, the maximum-likelihood estimate of one
# common mean when the SDs are known); otherwise the current control mean stands alone. Wald z intervals; decision
# rules are one-sided Wald z-tests, as for binary.
engine_test_then_pool_normal <- function(dataset, params, estimand, execution, rules = list()) {
  hn <- hist_normal(dataset)
  if (hn$H == 0) stop("TEST_THEN_POOL requires at least one historical study")
  alpha <- params$alpha_test %||% 0.05
  if (alpha < 0 || alpha > 1) stop("alpha_test must lie in [0, 1]")
  level <- execution$credible_level %||% 0.95
  vague <- need_normal_prior(estimand$control_vague_prior, "estimand.control_vague_prior")
  cc <- arm_normal(dataset$current$control); tt <- arm_normal(dataset$current$treatment)
  hp <- hist_pooled_normal(hn)
  z_eq <- (cc$mean - hp$mean) / sqrt(cc$se^2 + hp$se^2)
  pval <- 2 * stats::pnorm(-abs(z_eq))
  pooled <- alpha == 0 || pval > alpha   # alpha_test = 0 pools even when the p-value underflows to 0
  prec_c <- 1 / cc$se^2 + if (pooled) hp$prec else 0
  m_c <- (cc$mean / cc$se^2 + if (pooled) hp$prec * hp$mean else 0) / prec_c
  se_c <- sqrt(1 / prec_c)
  d <- tt$mean - m_c; se_d <- sqrt(tt$se^2 + se_c^2)
  z <- stats::qnorm(1 - (1 - level) / 2)
  fs <- function(est, se, note) list(estimate = est, se = se, se_method = "known-sd plug-in: sd / sqrt(n) per arm; pooled arms precision-weighted",
                                     interval = list(type = "wald_confidence", level = level, lower = est - z * se, upper = est + z * se),
                                     basis = "maximum_likelihood", note = note)
  test_label <- "two-sample z-test of the control means (arm sds known), two-sided"
  pool_note <- if (pooled) {
    sprintf("pooled: %g historical controls (%d stud%s, precision-weighted mean) added to %g current controls", hp$n, hn$H, if (hn$H == 1) "y" else "ies", cc$n)
  } else sprintf("not pooled: %g current controls only", cc$n)
  est <- list(
    mean_control = fs(m_c, se_c, pool_note),
    mean_treatment = fs(tt$mean, tt$se, "current treatment arm only"),
    mean_difference = fs(d, se_d, "treatment minus (possibly pooled) control"))
  draws <- list(mean_control = list(est = m_c, se = se_c), mean_treatment = list(est = tt$mean, se = tt$se), mean_difference = list(est = d, se = se_d))
  fdec <- lapply(rules, function(r) {
    q <- draws[[r$quantity]]
    zr <- (q$est - r$threshold) / q$se
    p <- if (identical(r$direction, "greater")) stats::pnorm(zr, lower.tail = FALSE) else stats::pnorm(zr)
    list(name = r$name, quantity = r$quantity, direction = r$direction, threshold = r$threshold, p_value = p, statistic = zr,
         test = "one-sided Wald z-test, known-sd SE")
  })
  # Normal-prior equivalent of the pooling decision (for the cross-method comparison only; the estimator is frequentist):
  # pooled = vague prior updated with every historical arm (the FULL_POOL prior), not pooled = vague prior alone.
  cpm <- if (pooled) pp_fixed_normal_prior(hn, rep(1, hn$H), vague) else vague
  list(estimates = est,
       decision_probabilities = list(),
       frequentist_decisions = fdec,
       borrowing = list(
         prior_ess = list(list(value = if (pooled) hp$n else 0, definition = "historical_n_pooled",
                               note = "number of historical control patients actually pooled (0 or all); not a prior ESS")),
         weight = list(value = as.numeric(pooled), definition = "pooling_indicator",
                       note = sprintf("%s: z = %.4g, p = %.4g vs alpha_test = %g -> %s", test_label, z_eq, pval, alpha, if (pooled) "pool" else "do not pool")),
         conflict_diagnostics = list(test = test_label, statistic = z_eq, p_value = pval, alpha_test = alpha, pooled = pooled,
                                     historical_mean = hp$mean, historical_se = hp$se, current_control_mean = cc$mean, current_control_se = cc$se,
                                     mean_difference_historical_minus_current = hp$mean - cc$mean, n_historical = hp$n, n_current_control = cc$n),
         prior_description = sprintf("test-then-pool: %s at alpha = %g; %s", test_label, alpha, pool_note),
         control_prior_mixture = list(list(weight = 1, mean = cpm$mean, sd = cpm$sd, component = if (pooled) "pooled_historical_equivalent" else "vague_only"))),
       warnings = if (length(rules)) "decision rules reported as one-sided Wald z-tests (frequentist), not posterior probabilities" else character(),
       engine = engine_meta("analytic", "borrowengines", "engine_test_then_pool_normal"))
}

# ---- Bayesian discount prior (Haddad et al. 2017; bayesDP::bdpnormal, method = "fixed") -----------------------------
# Stochastic comparison of the current and the pooled historical control mean under independent posteriors from the
# plan's control_vague_prior, theta_c ~ N(m_c, v_c) and theta_h ~ N(m_h', v_h'):
#   p_hat = 2 min{P(theta_c < theta_h), P(theta_c > theta_h)},  P(theta_c < theta_h) = pnorm((m_h' - m_c) / sqrt(v_c + v_h'))
# in closed form (with a flat vague prior p_hat is the two-sided p-value of the test-then-pool z-test). alpha = alpha_max x
# F(p_hat) as for binary; the control prior is the vague prior times the pooled historical likelihood raised to alpha,
# which is the fixed power prior with a0 = alpha for every historical arm (pp_fixed_normal_prior). bayesDP's bdpnormal
# draws each arm's variance from its posterior instead of fixing it (t-type posteriors), see test-continuous-discount-prior.R.
engine_discount_prior_normal <- function(dataset, params, estimand, execution, rules = list()) {
  if (!identical(params$engine %||% "analytic", "analytic")) stop("continuous DISCOUNT_PRIOR has only the analytic engine")
  pr <- discount_params(params)
  hn <- hist_normal(dataset)
  if (hn$H == 0) stop("DISCOUNT_PRIOR requires at least one historical study")
  vague <- need_normal_prior(estimand$control_vague_prior, "estimand.control_vague_prior")
  cc <- arm_normal(dataset$current$control); hp <- hist_pooled_normal(hn)
  post_c <- normal_update(vague$mean, vague$sd, cc$mean, cc$se)
  post_h <- normal_update(vague$mean, vague$sd, hp$mean, hp$se)
  if (identical(pr$p_hat_method, "exact")) {
    p_less <- stats::pnorm(0, post_c$mean - post_h$mean, sqrt(post_c$sd^2 + post_h$sd^2))
  } else if (identical(pr$p_hat_method, "monte_carlo")) {
    set.seed(execution$seed)
    p_less <- mean(stats::rnorm(pr$number_mcmc, post_c$mean, post_c$sd) < stats::rnorm(pr$number_mcmc, post_h$mean, post_h$sd))
  } else stop("p_hat_method must be exact or monte_carlo")
  p_hat <- 2 * min(p_less, 1 - p_less)
  alpha <- if (pr$fix_alpha) pr$alpha_max else discount_alpha(p_hat, pr$discount_function, pr$alpha_max, pr$weibull_shape, pr$weibull_scale)
  prior <- pp_fixed_normal_prior(hn, rep(alpha, hn$H), vague)
  post <- normal_update(prior$mean, prior$sd, cc$mean, cc$se)
  out <- assemble_from_control_normal_mixture(1, post$mean, post$sd, dataset, estimand, execution, rules, basis_control = "closed_form")
  sref <- sigma_ref(dataset)
  out$borrowing <- list(
    prior_ess = list(list(value = sref^2 / prior$sd^2, definition = "normal_precision_sigma_ref",
                          note = sprintf("prior precision in current-control patients: sigma_ref^2 / prior variance with sigma_ref = %.4g (current-control sd); vague prior plus alpha x the pooled historical precision", sref))),
    weight = list(value = alpha, definition = "discount_alpha",
                  note = sprintf("alpha = alpha_max x %s(p_hat); p_hat = 2 min{P(theta_c < theta_h), P(theta_c > theta_h)} = %.4f under independent normal posteriors (arm sds known); data-dependent, not a prespecified a0%s",
                                 pr$discount_function, p_hat, if (pr$fix_alpha) " (fix_alpha: alpha held at alpha_max)" else "")),
    conflict_diagnostics = list(p_less = p_less, p_hat_two_sided = p_hat, discount_function = pr$discount_function, alpha_max = pr$alpha_max,
                                weibull_shape = pr$weibull_shape, weibull_scale = pr$weibull_scale, fix_alpha = pr$fix_alpha, p_hat_method = pr$p_hat_method,
                                historical_pooled = list(mean = hp$mean, se = hp$se, n = hp$n, studies = hn$H),
                                current_control = list(mean = cc$mean, se = cc$se, n = cc$n)),
    prior_description = sprintf("control prior N(%.6g, %.6g^2) = N(%g, %g^2) x pooled historical likelihood^alpha (precision-weighted mean %.6g, se %.4g), alpha = %.4f from p_hat = %.4f",
                                prior$mean, prior$sd, vague$mean, vague$sd, hp$mean, hp$se, alpha, p_hat),
    control_prior_mixture = list(list(weight = 1, mean = prior$mean, sd = prior$sd, component = "discount_power_prior")))
  out$warnings <- character()
  out$engine <- engine_meta("analytic", "borrowengines", "engine_discount_prior_normal")
  out
}
