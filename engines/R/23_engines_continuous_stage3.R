# Continuous-endpoint engines, stage 3 (2026-10-27; docs/design/CONTINUOUS_ENDPOINT.md, "Stage 3"): TEST_THEN_POOL,
# DISCOUNT_PRIOR, NPP and COMMENSURATE. Same conventions as stage 1 (22_engines_continuous.R): arm SDs are treated as known
# (plug-in), so every likelihood is normal in the arm mean, and priors are normal and in outcome units. All four pool the
# historical arms first, as their binary versions pool the counts: precision-weighted mean m_h with standard error
# se_h = 1 / sqrt(sum n_h / sd_h^2), the likelihood of one common mean from all historical arms. The binary entry points
# (engine_test_then_pool, engine_discount_prior, engine_npp_quadrature, engine_commensurate_rstan) hand over here when
# dataset$endpoint$type is "continuous".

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

# ---- normalized power prior with a common random a0 (Duan et al. 2006; Neuenschwander et al. 2009) ------------------
# With the arm sds known, the conditional prior L(mu | D_h)^a0 N(mu; m0, s0^2) / C(a0) is normal, N(M(a0), 1 / P(a0)) with
# P(a0) = 1 / s0^2 + a0 W, W = sum n_h / sd_h^2 and M(a0) = (m0 / s0^2 + a0 W m_h) / P(a0), so C(a0) is closed form and
#   p(a0 | D) ∝ Beta(a0; c, d) N(ybar_c; M(a0), se_c^2 + 1 / P(a0)),   mu_c | a0, D ~ normal (conjugate update).
# a0 is integrated on the logit scale, a0 = plogis(u), in two passes: a uniform grid over u in [-34.5, 34.5] (a0 from
# 1e-15 to 1 - 1e-15) finds where the posterior mass is, and a uniform grid over that region (trapezoid rule) integrates it.
# Precise, conflicting history puts the posterior of a0 near 1 / W or below, far under the first node of a uniform grid in
# a0 (the binary engine's midpoint grid); a concentrated Beta prior puts it in a narrow interior band (both found by Codex
# in review, 2026-10-27). The prior mass beyond the ends sits on nodes at a0 = 0 and 1, where the likelihood factor is flat.
# The control posterior is the normal mixture over the nodes. Factors of the historical likelihood that do not involve mu
# cancel against C(a0), so the arm means (sufficient statistics) give the same posterior as participant records would.
npp_normal_prior <- function(a0, hp, vague) {
  P <- 1 / vague$sd^2 + a0 * hp$prec
  list(prec = P, mean = (vague$mean / vague$sd^2 + a0 * hp$prec * hp$mean) / P)
}

# Nodes on [0, 1] and their log weights for the posterior of a0, given the log likelihood factor llik(a0). Pass 1 adds
# nodes across the bulk of the Beta prior, so that a concentrated prior cannot fall between the uniform nodes.
npp_a0_nodes <- function(llik, a, b, G) {
  U <- -stats::qlogis(1e-15)
  lu <- function(u) a * stats::plogis(u, log.p = TRUE) + b * stats::plogis(-u, log.p = TRUE) - lbeta(a, b)   # Beta density x da0/du
  trap <- function(u) lu(u) + llik(stats::plogis(u)) + log((c(diff(u), 0) + c(0, diff(u))) / 2)        # trapezoid weights
  l_end <- c(stats::pbeta(stats::plogis(-U), a, b, log.p = TRUE) + llik(0),
             stats::pbeta(stats::plogis(U), a, b, lower.tail = FALSE, log.p = TRUE) + llik(1))
  qb <- pmin(U, pmax(-U, stats::qlogis(stats::qbeta(c(1e-12, 1 - 1e-12), a, b))))
  u <- sort(unique(c(seq(-U, U, length.out = G), seq(qb[1], qb[2], length.out = 201)))); l <- trap(u)
  top <- max(l, l_end)
  cdf <- cumsum(exp(l - top)) / (sum(exp(l - top)) + sum(exp(l_end - top)))
  n <- length(u)
  if (cdf[n] > 1e-14) {   # pass 2: a uniform grid over the region holding all but 1e-14 of the mass, widened by two nodes
    ia <- max(1L, which(cdf > 1e-14)[1] - 2L); ib <- min(n, which(cdf >= cdf[n] - 1e-14)[1] + 2L)
    u <- seq(u[ia], u[ib], length.out = G); l <- trap(u)
  }
  list(a0 = c(0, stats::plogis(u), 1), lw = c(l_end[1], l, l_end[2]))
}

engine_npp_quadrature_normal <- function(dataset, params, estimand, execution, rules = list()) {
  if (!identical(params$engine %||% "quadrature", "quadrature")) stop("continuous NPP has only the quadrature engine")
  hn <- hist_normal(dataset)
  if (hn$H == 0) stop("NPP requires at least one historical study")
  ap <- params$a0_prior %||% list(dist = "beta", a = 1, b = 1)
  G <- as.integer(params$grid_size %||% 2001)
  vague <- need_normal_prior(estimand$control_vague_prior, "estimand.control_vague_prior")
  cc <- arm_normal(dataset$current$control); hp <- hist_pooled_normal(hn)
  llik <- function(a0) { pg <- npp_normal_prior(a0, hp, vague); stats::dnorm(cc$mean, pg$mean, sqrt(cc$se^2 + 1 / pg$prec), log = TRUE) }
  nodes <- npp_a0_nodes(llik, ap$a, ap$b, G)
  grid <- nodes$a0; pg <- npp_normal_prior(grid, hp, vague)
  w <- exp(nodes$lw - max(nodes$lw)); w <- w / sum(w)
  P1 <- pg$prec + 1 / cc$se^2
  m_i <- (pg$mean * pg$prec + cc$mean / cc$se^2) / P1
  a0_mean <- sum(w * grid)
  a0_sd <- sqrt(max(sum(w * grid^2) - a0_mean^2, 0))
  a0_median <- grid[which(cumsum(w) >= 0.5)[1]]
  out <- assemble_from_control_normal_mixture(w, m_i, sqrt(1 / P1), dataset, estimand, execution, rules, basis_control = "quadrature")
  pm <- npp_normal_prior(a0_mean, hp, vague); sref <- sigma_ref(dataset)
  out$borrowing <- list(
    prior_ess = list(list(value = sref^2 * pm$prec, definition = "normal_precision_sigma_ref",
                          note = sprintf("prior precision in current-control patients (sigma_ref = %.4g, the current-control sd) at the posterior mean of a0; approximation, the NPP prior is a continuous mixture over a0", sref))),
    weight = list(value = a0_mean, definition = "a0_posterior_mean",
                  note = sprintf("a0 ~ Beta(%g, %g) prior; posterior median %.4g, sd %.4g", ap$a, ap$b, a0_median, a0_sd)),
    conflict_diagnostics = list(a0_posterior_mean = a0_mean, a0_posterior_median = a0_median, a0_posterior_sd = a0_sd,
                                a0_prior_mean = ap$a / (ap$a + ap$b), grid_size = G,
                                historical_pooled = list(mean = hp$mean, se = hp$se, n = hp$n, studies = hn$H)),
    prior_description = sprintf("normalized power prior, a0 ~ Beta(%g, %g), initial N(%g, %g^2), %d historical stud%s pooled under a common a0 (arm sds known)",
                                ap$a, ap$b, vague$mean, vague$sd, hn$H, if (hn$H == 1) "y" else "ies"),
    # effective control prior for the cross-method comparison: plug-in at the posterior mean of a0, as for binary
    control_prior_mixture = list(list(weight = 1, mean = pm$mean, sd = sqrt(1 / pm$prec), component = "npp_plug_in_a0_posterior_mean")))
  out$warnings <- character()
  out$engine <- engine_meta("quadrature", "borrowengines", "engine_npp_quadrature_normal")
  out
}

# ---- commensurate prior (Hobbs et al. 2011; psborrow2's normal outcome with the outcome sd known) -------------------
# The binary engine's model on the mean scale: external (pooled historical) mean mu_ext, current control mean mu_c,
# treatment effect beta (never borrowed),
#   m_h ~ N(mu_ext, se_h^2),  ybar_c ~ N(mu_c, se_c^2),  ybar_t ~ N(mu_c + beta, se_t^2),
#   mu_c ~ N(mu_ext, 1 / tau),  tau ~ Gamma(shape, rate),  mu_ext ~ baseline_prior,  beta ~ trt_prior.
# Given tau everything is normal, so engine 'quadrature' (the default) integrates tau numerically and the rest exactly:
# mu_ext | m_h ~ N(m_e, v_e); the treatment arm is an observation ybar_t - b0 of mu_c with variance se_t^2 + s_b^2; with
# L = 1 / se_c^2 + 1 / (se_t^2 + s_b^2) and y* the precision-weighted combination of ybar_c and ybar_t - b0,
#   p(tau | D) ∝ Gamma(tau; shape, rate) N(y*; m_e, v_e + 1 / tau + 1 / L),
# mu_c | tau, D is normal, and beta | mu_c, D is normal. Engine 'rstan' samples the same model with Stan
# (inst/stan/commensurate_normal.stan) as the binary engine does; psborrow2 is the cross-check in the tests.
# Defaults (outcome units): baseline_prior = the plan's control_vague_prior and trt_prior = N(0, (100 sigma_ref)^2), both
# flat on the scale of the data; tau_prior = Gamma(0.001, 0.001 sigma_ref^2), the binary default Gamma(0.001, 0.001) for
# tau sigma_ref^2, the precision in units of one current-control patient's variance. A Gamma(0.001, 0.001) on tau itself
# would make the amount of borrowing depend on the units in which the outcome is measured.
commensurate_params_normal <- function(params, dataset, estimand) {
  sref <- sigma_ref(dataset)
  vague <- need_normal_prior(estimand$control_vague_prior, "estimand.control_vague_prior")
  bp <- params$baseline_prior; tp <- params$trt_prior; tau <- params$tau_prior
  bp <- if (is.null(bp)) vague else need_normal_prior(c(list(dist = "normal"), bp[c("mean", "sd")]), "baseline_prior")
  tp <- if (is.null(tp)) list(mean = 0, sd = 100 * sref) else need_normal_prior(c(list(dist = "normal"), tp[c("mean", "sd")]), "trt_prior")
  tau_default <- is.null(tau)
  if (tau_default) tau <- list(dist = "gamma", shape = 0.001, rate = 0.001 * sref^2)
  if (!is.finite(as.numeric(tau$shape %||% NA)) || !is.finite(as.numeric(tau$rate %||% NA)) || tau$shape <= 0 || tau$rate <= 0)
    stop("tau_prior must be {dist: gamma, shape > 0, rate > 0}")
  tau_fixed <- as.numeric(params$tau_fixed %||% 0)
  if (!is.finite(tau_fixed) || tau_fixed < 0) stop("tau_fixed must be >= 0")
  list(baseline_prior = bp, trt_prior = tp, tau_prior = list(dist = "gamma", shape = as.numeric(tau$shape), rate = as.numeric(tau$rate)),
       tau_default = tau_default, tau_fixed = tau_fixed, engine = params$engine %||% "quadrature", mcmc = params$mcmc %||% list(), sigma_ref = sref)
}

# The pieces of the model that do not involve tau (see the comment above).
commensurate_normal_parts <- function(hp, cc, tt, pr) {
  bp <- pr$baseline_prior; tp <- pr$trt_prior
  v_e <- 1 / (1 / bp$sd^2 + 1 / hp$se^2)
  m_e <- v_e * (bp$mean / bp$sd^2 + hp$mean / hp$se^2)
  Vt <- tt$se^2 + tp$sd^2
  L <- 1 / cc$se^2 + 1 / Vt
  Pb <- 1 / tp$sd^2 + 1 / tt$se^2
  list(m_e = m_e, v_e = v_e, L = L, ystar = (cc$mean / cc$se^2 + (tt$mean - tp$mean) / Vt) / L,
       Pb = Pb, c_b = (1 / tt$se^2) / Pb, K_b = (tp$mean / tp$sd^2 + tt$mean / tt$se^2) / Pb)
}

# Nodes and weights of the posterior of tau on the log scale. On that scale the posterior falls like tau^(shape + 1/2)
# below the scale where the data start to pool (1 / s2, s2 = v_e + 1 / L) and follows the prior's upper tail above it.
# Pass 1 finds where the mass is on a wide grid that also covers the bulk of the tau prior; pass 2 puts a uniform grid
# over that region (the trapezoid rule on a uniform grid is very accurate for a smooth density that vanishes at both
# ends, and an informative tau prior can be narrower than pass 1's spacing). The end densities are returned.
commensurate_tau_nodes <- function(z, pr, n_nodes = 2001) {
  a <- pr$tau_prior$shape; b <- pr$tau_prior$rate
  t0 <- -log(z$v_e + 1 / z$L)
  q <- stats::qgamma(c(1e-12, 1 - 1e-12), a, b)
  lo <- min(t0 - 60, if (q[1] > 0) log(q[1]) else Inf)
  hi <- max(t0 + 25, log(q[2]))
  lf <- function(t) stats::dgamma(exp(t), a, b, log = TRUE) + t + stats::dnorm(z$ystar, z$m_e, sqrt(z$v_e + exp(-t) + 1 / z$L), log = TRUE)
  t1 <- seq(lo, hi, length.out = n_nodes); l1 <- lf(t1)
  c1 <- cumsum(exp(l1 - max(l1))); c1 <- c1 / c1[n_nodes]
  ia <- max(1L, which(c1 > 1e-14)[1] - 2L); ib <- min(n_nodes, which(c1 >= 1 - 1e-14)[1] + 2L)
  t <- seq(t1[ia], t1[ib], length.out = n_nodes); l <- lf(t)
  f <- exp(l - max(l))
  w <- f * c(0.5, rep(1, n_nodes - 2), 0.5); w <- w / sum(w)
  list(t = t, tau = exp(t), w = w, end_density = c(f[1], f[n_nodes]))
}

# Moments given each tau node: mu_c | tau, D ~ N(mc, vc); mu_ext | tau, D has mean me; mu_t and beta are normal too.
commensurate_normal_given_tau <- function(z, tau) {
  pv <- z$v_e + 1 / tau
  P <- 1 / pv + z$L
  mc <- (z$m_e / pv + z$ystar * z$L) / P; vc <- 1 / P
  list(pv = pv, mc = mc, vc = vc, me = (z$m_e / z$v_e + tau * mc) / (1 / z$v_e + tau),
       mt = (1 - z$c_b) * mc + z$K_b, vt = (1 - z$c_b)^2 * vc + 1 / z$Pb)
}

commensurate_borrowing_normal <- function(tau_q, mean_gap, mean_ext, prec_eff, z, pr, hn, hp, extra_diag = list()) {
  sref <- pr$sigma_ref
  list(
    prior_ess = list(list(value = sref^2 * prec_eff, definition = "normal_precision_sigma_ref",
                          note = sprintf("plug-in: the posterior mean of the prior precision of mu_c given tau, E[1 / (v_e + 1 / tau)], in current-control patients (sigma_ref = %.4g); for NPP the same rule is the posterior mean of a0", sref))),
    weight = list(value = unname(tau_q[2]), definition = "commensurate_tau_posterior_median",
                  note = sprintf("posterior median of the commensurability precision tau in 1 / outcome units^2 (90%% interval %.3g to %.3g); tau x sigma_ref^2 = %.3g current-control patients' worth of precision between mu_c and mu_ext; larger = more borrowing; not a 0-1 weight",
                                 tau_q[1], tau_q[3], tau_q[2] * sref^2)),
    conflict_diagnostics = c(list(tau_posterior_median = unname(tau_q[2]), tau_posterior_q05 = unname(tau_q[1]), tau_posterior_q95 = unname(tau_q[3]),
                                  tau_prior = if (pr$tau_fixed > 0) list(fixed = pr$tau_fixed) else c(pr$tau_prior, list(default_from_sigma_ref = pr$tau_default)),
                                  mean_gap_posterior_mean = mean_gap, mean_external_posterior_mean = mean_ext,
                                  external_mean_given_historical_only = z$m_e, external_sd_given_historical_only = sqrt(z$v_e),
                                  n_external_pooled = hp$n, n_historical_studies = hn$H), extra_diag),
    prior_description = sprintf("commensurate prior: mu_c ~ N(mu_ext, 1/tau), %s; mu_ext ~ N(%g, %g^2), treatment effect ~ N(%g, %g^2) (not borrowed); external controls from %d stud%s pooled into one cohort (precision-weighted mean %.6g, se %.4g)",
                                if (pr$tau_fixed > 0) sprintf("tau fixed at %g", pr$tau_fixed) else sprintf("tau ~ Gamma(shape %g, rate %g)%s", pr$tau_prior$shape, pr$tau_prior$rate, if (pr$tau_default) " (default: 0.001 and 0.001 x sigma_ref^2)" else ""),
                                pr$baseline_prior$mean, pr$baseline_prior$sd, pr$trt_prior$mean, pr$trt_prior$sd, hn$H, if (hn$H == 1) "y" else "ies", hp$mean, hp$se),
    # effective control prior for the cross-method comparison (plug-in, see prior_ess): N(m_e, 1 / E[1 / (v_e + 1 / tau)])
    control_prior_mixture = list(list(weight = 1, mean = z$m_e, sd = sqrt(1 / prec_eff), component = "commensurate_plug_in_posterior_mean_precision")))
}

engine_commensurate_normal <- function(dataset, params, estimand, execution, rules = list()) {
  hn <- hist_normal(dataset)
  if (hn$H == 0) stop("COMMENSURATE requires at least one historical study")
  pr <- commensurate_params_normal(params, dataset, estimand)
  if (!(pr$engine %in% c("quadrature", "rstan"))) stop(sprintf("COMMENSURATE engine '%s' has no continuous-endpoint path; use 'quadrature' or 'rstan'", pr$engine))
  cc <- arm_normal(dataset$current$control); tt <- arm_normal(dataset$current$treatment); hp <- hist_pooled_normal(hn)
  z <- commensurate_normal_parts(hp, cc, tt, pr)
  if (identical(pr$engine, "rstan")) return(commensurate_fit_normal(dataset, estimand, execution, rules, pr, z, hn, hp, cc, tt))
  level <- execution$credible_level %||% 0.95
  if (pr$tau_fixed > 0) {
    nodes <- list(tau = pr$tau_fixed, w = 1, t = log(pr$tau_fixed), end_density = c(0, 0))
  } else nodes <- commensurate_tau_nodes(z, pr)
  g <- commensurate_normal_given_tau(z, nodes$tau)
  w <- nodes$w; nd <- execution$n_draws
  set.seed(execution$seed)
  k <- if (length(w) == 1) rep(1L, nd) else sample.int(length(w), nd, replace = TRUE, prob = w)
  mu_c <- stats::rnorm(nd, g$mc[k], sqrt(g$vc[k]))
  beta <- stats::rnorm(nd, z$K_b - z$c_b * mu_c, sqrt(1 / z$Pb))
  smry <- function(m, v) if (length(w) == 1) normal_summary(m, sqrt(v), level, basis = "closed_form") else mixnorm_summary(w, m, sqrt(v), level, basis = "quadrature")
  out <- list(estimates = list(mean_control = smry(g$mc, g$vc), mean_treatment = smry(g$mt, g$vt), mean_difference = draw_summary(beta, level)),
              decision_probabilities = decision_probs(rules, list(mean_control = mu_c, mean_treatment = mu_c + beta, mean_difference = beta)),
              mc_se_mean_rd = stats::sd(beta) / sqrt(nd))
  cdf <- cumsum(w) - w / 2   # trapezoid weights: half of each node's mass lies on either side of it
  tq <- function(p) if (length(w) == 1) nodes$tau else exp(stats::approx(cdf, nodes$t, xout = p, ties = "ordered", rule = 2)$y)
  tau_q <- vapply(c(0.05, 0.5, 0.95), tq, 0)
  warns <- character()
  if (max(nodes$end_density) > 1e-8) warns <- sprintf("tau quadrature: the posterior density at the ends of the log-tau range is %.2g of its maximum; the range may be too narrow", max(nodes$end_density))
  out$borrowing <- commensurate_borrowing_normal(tau_q, sum(w * (g$mc - g$me)), sum(w * g$me), sum(w / g$pv), z, pr, hn, hp,
                                                 list(quadrature_nodes = length(w), log_tau_range = range(nodes$t), end_density_relative = max(nodes$end_density)))
  out$warnings <- warns
  out$engine <- engine_meta("quadrature", "borrowengines", "engine_commensurate_normal")
  out
}

# Engine 'rstan': the same model sampled with Stan, compiled once per session and cached next to the .stan file.
.commensurate_normal_cache <- new.env(parent = emptyenv())
commensurate_normal_stan_model <- function() {
  if (!is.null(.commensurate_normal_cache$model)) return(.commensurate_normal_cache$model)
  file <- file.path(engines_root(), "inst", "stan", "commensurate_normal.stan")
  if (!file.exists(file)) stop("Stan program not found: ", file)
  need_package("rstan")
  .commensurate_normal_cache$model <- rstan::stan_model(file = file, model_name = "commensurate_normal", auto_write = TRUE)
  .commensurate_normal_cache$model
}

commensurate_fit_normal <- function(dataset, estimand, execution, rules, pr, z, hn, hp, cc, tt) {
  mc <- pr$mcmc
  chains <- as.integer(mc$chains %||% 4); iter <- as.integer(mc$iter %||% 3000); warmup <- as.integer(mc$warmup %||% 1000)
  stan_data <- list(ybar_c = cc$mean, se_c = cc$se, ybar_t = tt$mean, se_t = tt$se, has_ext = 1L, ybar_h = hp$mean, se_h = hp$se,
                    mu0 = pr$baseline_prior$mean, sd0 = pr$baseline_prior$sd, b0 = pr$trt_prior$mean, sd_trt = pr$trt_prior$sd,
                    tau_a = pr$tau_prior$shape, tau_b = pr$tau_prior$rate, tau_fixed = pr$tau_fixed)
  fit <- suppressWarnings(rstan::sampling(commensurate_normal_stan_model(), data = stan_data, chains = chains, iter = iter, warmup = warmup,
                                          seed = execution$seed, refresh = 0,
                                          control = list(adapt_delta = mc$adapt_delta %||% 0.95, max_treedepth = mc$max_treedepth %||% 12)))
  dr <- as.data.frame(rstan::extract(fit, pars = c("mean_control", "mean_treatment", "mean_difference", "mean_external", "tau"), permuted = TRUE))
  sm <- rstan::summary(fit, pars = c("mu_ext", "beta_trt", "tau", "mean_control"))$summary
  sp <- rstan::get_sampler_params(fit, inc_warmup = FALSE)
  diag <- list(max_rhat = max(sm[, "Rhat"], na.rm = TRUE), min_n_eff = min(sm[, "n_eff"], na.rm = TRUE),
               divergent_transitions = sum(sapply(sp, function(m) sum(m[, "divergent__"]))),
               max_treedepth_hits = sum(sapply(sp, function(m) sum(m[, "treedepth__"] >= (mc$max_treedepth %||% 12)))),
               chains = chains, iter = iter, warmup = warmup)
  level <- execution$credible_level %||% 0.95
  out <- list(estimates = list(mean_control = draw_summary(dr$mean_control, level, basis = "mcmc"),
                               mean_treatment = draw_summary(dr$mean_treatment, level, basis = "mcmc"),
                               mean_difference = draw_summary(dr$mean_difference, level, basis = "mcmc")),
              decision_probabilities = decision_probs(rules, list(mean_control = dr$mean_control, mean_treatment = dr$mean_treatment, mean_difference = dr$mean_difference)),
              mc_se_mean_rd = stats::sd(dr$mean_difference) / sqrt(nrow(dr)))
  tau_q <- stats::quantile(dr$tau, c(0.05, 0.5, 0.95), names = FALSE)
  out$borrowing <- commensurate_borrowing_normal(tau_q, mean(dr$mean_control - dr$mean_external), mean(dr$mean_external),
                                                 mean(1 / (z$v_e + 1 / dr$tau)), z, pr, hn, hp, diag)
  warns <- character()
  if (is.finite(diag$max_rhat) && diag$max_rhat > 1.05) warns <- c(warns, sprintf("max Rhat %.3f > 1.05", diag$max_rhat))
  if (diag$divergent_transitions > 0) warns <- c(warns, sprintf("%d divergent transitions", diag$divergent_transitions))
  if (diag$max_treedepth_hits > 0) warns <- c(warns, sprintf("%d iterations hit max treedepth", diag$max_treedepth_hits))
  out$warnings <- warns
  out$engine <- engine_meta("rstan", "rstan", "sampling(commensurate_normal.stan)")
  out
}
