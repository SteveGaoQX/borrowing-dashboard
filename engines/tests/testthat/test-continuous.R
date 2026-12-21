# Continuous endpoint, stage 1 (docs/design/CONTINUOUS_ENDPOINT.md): closed forms for the power-prior family, RMAP and
# SAM against direct RBesT / SAMprior calls (RBesT's normal-endpoint article for the Crohn data), PSCL against the
# independent reference, the comparison block, input rejection and the guards for methods or engines without a
# continuous path. Shared helpers (cont_dataset, cont_env, the Crohn settings, ...) are in helper-continuous.R; the
# stage-3 methods have their own files (test-continuous-<method>.R).

test_that("continuous datasets are validated: n >= 2, finite mean, sd > 0, and counts are not accepted", {
  expect_true(validate_dataset(cont_dataset())$ok)
  expect_match(validate_dataset(cont_dataset(ctl = list(n = 30, mean = 10, sd = 0)))$errors, "sd must be a finite number > 0", all = FALSE)
  expect_match(validate_dataset(cont_dataset(ctl = list(n = 1, mean = 10, sd = 2)))$errors, "n must be an integer >= 2", all = FALSE)
  expect_match(validate_dataset(cont_dataset(ctl = list(n = 30, x = 10)))$errors, "current.control: n, mean and sd required", all = FALSE)
  expect_match(validate_dataset(cont_dataset(hist = list(list(study_id = "H1", arm = "control", n = 100, x = 30))))$errors,
               "historical\\[1\\]: n, mean and sd required", all = FALSE)
  bad <- cont_dataset(); bad$endpoint$type <- "time_to_event"
  expect_match(validate_dataset(bad)$errors, "endpoint.type must be 'binary', 'continuous' or 'survival'", all = FALSE)
  bad$endpoint$type <- "survival"   # survival arms are events and exposure per interval (test-survival.R)
  expect_match(validate_dataset(bad)$errors, "time_breaks must start at 0", all = FALSE)
  r <- run_configuration(cont_env("NO_BORROW"), cont_dataset(ctl = list(n = 30, mean = 10, sd = -1)))
  expect_equal(r$status, "failed")
})

test_that("continuous power prior: closed form with common and per-study a0, anchors, prior ESS and provenance", {
  ds <- cont_dataset()
  hn <- hist_normal(ds); cc <- arm_normal(ds$current$control); tt <- arm_normal(ds$current$treatment)
  rule <- list(list(name = "sup", quantity = "mean_difference", direction = "greater", threshold = 0))
  for (a0 in list(0.5, c(0.2, 0.9))) {
    a <- rep(a0, length.out = 2)
    prec0 <- 1 / 1000^2 + sum(a * hn$n / hn$sd^2); m0 <- sum(a * hn$n * hn$mean / hn$sd^2) / prec0
    prec1 <- prec0 + cc$n / cc$sd^2; m1 <- (m0 * prec0 + cc$mean * cc$n / cc$sd^2) / prec1
    r <- run_configuration(cont_env("PP_FIXED", list(a0 = a0, engine = "analytic"), rule), ds)
    expect_equal(r$status, "ok")
    mc <- r$estimates$mean_control
    expect_equal(mc$mean, m1, tolerance = 1e-12)
    expect_equal(mc$sd, sqrt(1 / prec1), tolerance = 1e-12)
    expect_equal(c(mc$interval$lower, mc$interval$upper), m1 + c(-1, 1) * qnorm(0.975) * sqrt(1 / prec1), tolerance = 1e-12)
    expect_equal(mc$basis, "closed_form")
    expect_equal(mix_matrix(r$borrowing$control_prior_mixture), matrix(c(1, m0, sqrt(1 / prec0)), ncol = 1), tolerance = 1e-12)
    expect_equal(r$borrowing$prior_ess[[1]]$value, cc$sd^2 * prec0, tolerance = 1e-12)
    expect_equal(r$borrowing$prior_ess[[1]]$definition, "normal_precision_sigma_ref")
    expect_equal(r$borrowing$weight$value, mean(a))
    pt <- 1 / 1000^2 + tt$n / tt$sd^2; mt <- (tt$mean * tt$n / tt$sd^2) / pt
    expect_equal(r$estimates$mean_treatment$mean, mt, tolerance = 1e-12)
    d_sd <- sqrt(1 / pt + 1 / prec1)
    expect_lt(abs(r$estimates$mean_difference$mean - (mt - m1)), 4 * d_sd / sqrt(40000))
    p_exact <- pnorm(0, mt - m1, d_sd, lower.tail = FALSE)
    expect_equal(r$decision_probabilities[[1]]$posterior_probability, p_exact, tolerance = 1e-10)
    expect_equal(r$decision_probabilities[[1]]$basis, "exact")
    expect_true(is.finite(r$provenance$mc_se_mean_difference))
    expect_null(r$provenance$mc_se_mean_risk_difference)
  }
  # a0 = 0 and a0 = 1 are the anchors
  r0 <- run_configuration(cont_env("PP_FIXED", list(a0 = 0, engine = "analytic")), ds); rn <- run_configuration(cont_env("NO_BORROW"), ds)
  r1 <- run_configuration(cont_env("PP_FIXED", list(a0 = 1, engine = "analytic")), ds); rf <- run_configuration(cont_env("FULL_POOL"), ds)
  expect_equal(r0$estimates, rn$estimates)
  expect_equal(r1$estimates, rf$estimates)
  expect_equal(rn$estimates$mean_control$mean, (cc$mean * cc$n / cc$sd^2) / (1 / 1000^2 + cc$n / cc$sd^2), tolerance = 1e-12)
  expect_equal(rn$borrowing$weight$definition, "none")
  # with no historical study only the vague prior is left
  rh <- run_configuration(cont_env("PP_FIXED", list(a0 = 0.5, engine = "analytic")), cont_dataset(hist = list()))
  expect_equal(rh$estimates$mean_control, rn$estimates$mean_control)
})

test_that("continuous comparison block: ELIR of a normal is sigma_ref^2 / s^2, a common a0 is the borrowed fraction, prior-predictive tails", {
  ds <- cont_dataset(hist = list(list(study_id = "H1", arm = "control", n = 120, mean = 9, sd = 4.2)))
  hn <- hist_normal(ds); cc <- arm_normal(ds$current$control)
  for (a0 in c(0.3, 0.8)) {
    prec0 <- 1 / 1000^2 + a0 * hn$n / hn$sd^2; m0 <- a0 * hn$n * hn$mean / hn$sd^2 / prec0
    cmp <- run_configuration(cont_env("PP_FIXED", list(a0 = a0, engine = "analytic")), ds)$borrowing$comparison
    expect_equal(cmp$sigma_ref, 4.2)
    expect_equal(cmp$prior_ess_elir, 4.2^2 * prec0, tolerance = 1e-6)
    expect_equal(cmp$vague_prior_ess_elir, 4.2^2 / 1000^2, tolerance = 1e-6)
    expect_equal(cmp$full_pooling_ess_elir, 4.2^2 * (1 / 1000^2 + hn$n / hn$sd^2), tolerance = 1e-6)
    expect_equal(cmp$borrowed_fraction, a0, tolerance = 1e-6)
    pp <- cmp$prior_predictive
    expect_equal(pp$p_lower, pnorm(cc$mean, m0, sqrt(1 / prec0 + cc$se^2)), tolerance = 1e-12)
    expect_equal(pp$p_upper, 1 - pp$p_lower, tolerance = 1e-12)
    expect_equal(pp$p_two_sided, min(1, 2 * min(pp$p_lower, pp$p_upper)))
    expect_equal(c(pp$mean_control, pp$se_control, pp$expected_mean), c(cc$mean, cc$se, m0), tolerance = 1e-12)
  }
})

test_that("continuous RMAP equals the RBesT normal-endpoint article pipeline (Crohn data, same seed)", {
  skip_if_not_installed("RBesT")
  ds <- example_json("rbest_crohn")
  seed <- 689654
  params <- list(tau_prior = list(dist = "HalfNormal", scale = CROHN_SIGMA / 2), beta_prior = list(mean = 0, sd = CROHN_SIGMA),
                 robust_weight = 0.2, robust_mean = -50, n_components = 4)
  r <- run_configuration(cont_env("RMAP", params, crohn_rules, crohn_estimand(), seed = seed), ds)
  expect_equal(r$status, "ok")
  # the article's calls, data in the same study order
  h <- hist_normal(ds)
  dat <- data.frame(study = factor(h$id, levels = h$id), y = h$mean, y_se = CROHN_SIGMA / sqrt(h$n), n = h$n)
  set.seed(seed)
  map_mcmc <- suppressMessages(RBesT::gMAP(cbind(y, y_se) ~ 1 | study, weights = n, data = dat, family = gaussian,
                                           beta.prior = cbind(0, CROHN_SIGMA), tau.dist = "HalfNormal", tau.prior = cbind(0, CROHN_SIGMA / 2),
                                           chains = 4, iter = 6000, warmup = 2000))
  map <- suppressMessages(RBesT::automixfit(map_mcmc))
  map_robust <- suppressMessages(RBesT::robustify(map, weight = 0.2, mean = -50))
  post_pbo <- suppressMessages(RBesT::postmix(map_robust, m = -63.1, se = 13.9))
  post_act <- suppressMessages(RBesT::postmix(RBesT::mixnorm(c(1, -50, 1), sigma = CROHN_SIGMA, param = "mn"), m = -29.2, se = 14.0))
  expect_equal(unname(RBesT::sigma(map)), CROHN_SIGMA)
  expect_equal(mix_matrix(r$borrowing$control_prior_mixture), unname(map_robust[1:3, , drop = FALSE]), tolerance = 1e-10)
  expect_equal(r$borrowing$control_prior_mixture[[ncol(map_robust)]]$component, "robust")
  expect_equal(r$estimates$mean_control$mean, unname(summary(post_pbo)["mean"]), tolerance = 1e-8)
  expect_equal(r$estimates$mean_control$sd, unname(summary(post_pbo)["sd"]), tolerance = 1e-8)
  expect_equal(c(r$estimates$mean_control$interval$lower, r$estimates$mean_control$interval$upper),
               unname(RBesT::qmix(post_pbo, c(0.025, 0.975))), tolerance = 1e-6)
  expect_equal(r$estimates$mean_treatment$mean, unname(summary(post_act)["mean"]), tolerance = 1e-10)
  expect_equal(r$estimates$mean_treatment$sd, unname(summary(post_act)["sd"]), tolerance = 1e-10)
  p_exact <- c(RBesT::pmixdiff(post_act, post_pbo, 0), RBesT::pmixdiff(post_act, post_pbo, -50))
  dp <- vapply(r$decision_probabilities, `[[`, 0, "posterior_probability")
  for (k in 1:2) expect_equal(dp[k], p_exact[k], tolerance = 1e-8)                 # normal mixtures: both exact
  ess <- setNames(vapply(r$borrowing$prior_ess, `[[`, 0, "value"), vapply(r$borrowing$prior_ess, `[[`, "", "definition"))
  for (m in c("elir", "moment", "morita")) expect_equal(unname(ess[m]), unname(suppressMessages(RBesT::ess(map_robust, method = m))), tolerance = 1e-8)
  expect_equal(r$borrowing$conflict_diagnostics$posterior_informative_weight, 1 - unname(post_pbo[1, ncol(post_pbo)]), tolerance = 1e-10)
  # the article's story: a MAP prior centred near -50 and a negative trial (the dual criterion P(active better) > 0.95 fails)
  expect_true(abs(unname(summary(map)["mean"]) + 50) < 5)
  expect_lt(p_exact[1], 0.95)
})

test_that("continuous RMAP defaults: tau ~ HalfNormal(sigma_h / 2), unit-information intercept prior at the chosen centre, robust component N(MAP mean, sigma_h^2)", {
  skip_if_not_installed("RBesT")
  ds <- example_json("rbest_crohn")
  mc <- list(chains = 2, iter = 3000, warmup = 1000)
  hm <- list(mean = "historical_mean")
  # the centre of the intercept prior has no default (RMAP 1.6): the run refuses without it
  none <- run_configuration(cont_env("RMAP", list(robust_weight = 0.2, mcmc = mc), crohn_rules, crohn_estimand(), seed = 7), ds)
  expect_equal(none$status, "failed")
  expect_match(none$error, "needs the centre of the prior on the MAP intercept")
  r <- run_configuration(cont_env("RMAP", list(robust_weight = 0.2, n_components = 3, beta_prior = hm, mcmc = mc),
                                  crohn_rules, crohn_estimand(), seed = 7), ds)
  expect_equal(r$status, "ok")
  cd <- r$borrowing$conflict_diagnostics
  expect_equal(cd$sigma_historical, CROHN_SIGMA, tolerance = 1e-12)
  expect_equal(cd$tau_prior$scale, CROHN_SIGMA / 2, tolerance = 1e-12)
  h <- hist_normal(ds)
  expect_equal(cd$beta_prior$mean, sum(h$n * h$mean) / sum(h$n), tolerance = 1e-12)   # pooled mean of all historical patients
  expect_equal(cd$beta_prior$sd, CROHN_SIGMA, tolerance = 1e-12)                      # unit information, the article's scale
  expect_equal(c(cd$beta_prior$mean_source, cd$beta_prior$sd_source), c("historical_mean", "unit_information"))
  expect_match(r$borrowing$prior_description, "centre the pooled mean of all historical patients")
  # a number, and the earlier wide prior
  rw <- run_configuration(cont_env("RMAP", list(robust_weight = 0.2, n_components = 3, beta_prior = list(mean = -40, sd = "wide"), mcmc = mc),
                                   crohn_rules, crohn_estimand(), seed = 7), ds)
  expect_equal(c(rw$borrowing$conflict_diagnostics$beta_prior$mean, rw$borrowing$conflict_diagnostics$beta_prior$sd), c(-40, 100 * CROHN_SIGMA), tolerance = 1e-12)
  expect_match(rw$borrowing$prior_description, "centre set by the analyst")
  # a saved continuous RMAP analysis from before 1.6 is refused (its intercept prior would change silently)
  old <- cont_env("RMAP", list(robust_weight = 0.2, beta_prior = list(mean = -40), mcmc = mc), crohn_rules, crohn_estimand(), seed = 7)
  old$method_version <- "1.5"
  r_old <- run_configuration(old, ds)
  expect_equal(r_old$status, "failed"); expect_match(r_old$error, "made before RMAP 1.6.*commit 4693aaf")
  M <- mix_matrix(r$borrowing$control_prior_mixture); K <- ncol(M)
  expect_equal(M[1, K], 0.2, tolerance = 1e-12)
  expect_equal(M[3, K], CROHN_SIGMA, tolerance = 1e-12)
  expect_equal(M[2, K], sum(M[1, -K] * M[2, -K]) / 0.8, tolerance = 1e-10)  # mean of the MAP part
  # robust_weight = 0 is the plain MAP prior; robust_n = 4 halves the robust SD
  r0 <- run_configuration(cont_env("RMAP", list(robust_weight = 0, beta_prior = hm, mcmc = mc), crohn_rules, crohn_estimand(), seed = 7), ds)
  expect_false("robust" %in% vapply(r0$borrowing$control_prior_mixture, `[[`, "", "component"))
  r4 <- run_configuration(cont_env("RMAP", list(robust_weight = 0.2, robust_n = 4, robust_mean = -50, beta_prior = hm, mcmc = mc),
                                   crohn_rules, crohn_estimand(), seed = 7), ds)
  M4 <- mix_matrix(r4$borrowing$control_prior_mixture)
  expect_equal(M4[2:3, ncol(M4)], c(-50, CROHN_SIGMA / 2), tolerance = 1e-12)
  bad <- run_configuration(cont_env("RMAP", list(robust_weight = 1.5, beta_prior = hm)), ds)
  expect_equal(bad$status, "failed")
})

test_that("continuous SAM: weight equals SAMprior and the closed-form LRT, prior equals SAM_prior, posterior equals postmix", {
  skip_if_not_installed("SAMprior")
  ds <- example_json("rbest_crohn")
  delta <- 44
  r <- run_configuration(cont_env("SAM", list(delta = delta, informative_prior = "pooled_normal"), crohn_rules, crohn_estimand()), ds)
  expect_equal(r$status, "ok")
  hn <- hist_normal(ds); cc <- arm_normal(ds$current$control)
  prec <- sum(1 / hn$se^2); m_pool <- sum(hn$mean / hn$se^2) / prec
  if_prior <- RBesT::mixnorm(c(1, m_pool, sqrt(1 / prec)), sigma = CROHN_SIGMA)
  w_pkg <- unname(SAMprior::SAM_weight(if.prior = if_prior, theta.h = m_pool, method.w = "LRT", delta = delta, m = cc$mean, n = cc$n, sigma = cc$sd))
  R <- exp(max(-cc$n * delta * (delta - 2 * cc$mean + 2 * m_pool) / (2 * cc$sd^2), -cc$n * delta * (delta + 2 * cc$mean - 2 * m_pool) / (2 * cc$sd^2)))
  expect_equal(r$borrowing$weight$value, w_pkg, tolerance = 1e-10)
  expect_equal(r$borrowing$weight$value, 1 / (1 + R), tolerance = 1e-10)
  expect_equal(r$borrowing$conflict_diagnostics$likelihood_ratio_R, R, tolerance = 1e-10)
  prior_pkg <- suppressMessages(SAMprior::SAM_prior(if.prior = if_prior, weight = w_pkg, sigma = CROHN_SIGMA))  # default unit-information nf prior
  expect_equal(mix_matrix(r$borrowing$control_prior_mixture), unname(prior_pkg[1:3, , drop = FALSE]), tolerance = 1e-10)
  post <- RBesT::postmix(prior_pkg, m = cc$mean, se = cc$se)
  expect_equal(r$estimates$mean_control$mean, unname(summary(post)["mean"]), tolerance = 1e-10)
  expect_equal(r$estimates$mean_control$sd, unname(summary(post)["sd"]), tolerance = 1e-10)
  # an explicit non-informative component replaces SAMprior's default
  rn <- run_configuration(cont_env("SAM", list(delta = delta, informative_prior = "pooled_normal", nf_prior = list(mean = -40, sd = 200)), crohn_rules, crohn_estimand()), ds)
  M <- mix_matrix(rn$borrowing$control_prior_mixture)
  expect_equal(M[2:3, 2], c(-40, 200))
  # the MAP informative prior runs too
  rm <- run_configuration(cont_env("SAM", list(delta = delta, informative_prior = "map", tau_prior = list(dist = "HalfNormal", scale = 44),
                                                 mcmc = list(chains = 2, iter = 3000, warmup = 1000)), crohn_rules, crohn_estimand(), seed = 5), ds)
  expect_equal(rm$status, "ok")
  expect_true(rm$borrowing$conflict_diagnostics$n_components >= 1)
  # SAM 2.0: with 6 historical studies the MAP prior is the default, tau ~ HalfNormal(sigma_h / 2) (the SAMprior vignette's)
  rd <- run_configuration(cont_env("SAM", list(delta = delta, mcmc = list(chains = 2, iter = 3000, warmup = 1000)), crohn_rules, crohn_estimand(), seed = 5), ds)
  expect_equal(rd$status, "ok")
  expect_match(rd$borrowing$conflict_diagnostics$informative_prior, sprintf("^MAP prior from 6 historical studies .*HalfNormal\\(%.4g\\)", CROHN_SIGMA / 2))
  expect_equal(run_configuration(cont_env("SAM", list(delta = delta, informative_prior = "pooled_beta")), ds)$status, "failed")
  # a saved SAM 1.x analysis that the 2.0 defaults would change is refused; one that pinned the pooled prior still runs
  old <- cont_env("SAM", list(delta = delta), crohn_rules, crohn_estimand()); old$method_version <- "1.4"
  r_old <- run_configuration(old, ds)
  expect_equal(r_old$status, "failed"); expect_match(r_old$error, "made before SAM 2.0.*commit d1e8297")
  old$config$params$informative_prior <- "pooled_normal"
  expect_equal(run_configuration(old, ds)$status, "ok")
})

test_that("continuous SAM prior odds: SAMprior's PPR weight, odds 1 = LRT, the delta -> 0 limit is odds / (1 + odds)", {
  skip_if_not_installed("SAMprior")
  ds <- example_json("rbest_crohn")
  delta <- 44
  hn <- hist_normal(ds); cc <- arm_normal(ds$current$control)
  prec <- sum(1 / hn$se^2); m_pool <- sum(hn$mean / hn$se^2) / prec
  if_prior <- RBesT::mixnorm(c(1, m_pool, sqrt(1 / prec)), sigma = CROHN_SIGMA)
  run <- function(p) run_configuration(cont_env("SAM", c(p, list(informative_prior = "pooled_normal")), crohn_rules, crohn_estimand()), ds)   # the pooled prior: if_prior below
  base <- run(list(delta = delta)); one <- run(list(delta = delta, prior_odds = 1)); q <- run(list(delta = delta, prior_odds = 0.25))
  expect_equal(q$status, "ok")
  # odds 1 is the default: the same weight, method, prior and posterior (Steve, 2026-10-28: earlier outputs unchanged)
  expect_identical(one$borrowing$weight$value, base$borrowing$weight$value)
  expect_identical(one$estimates, base$estimates)
  expect_equal(one$borrowing$conflict_diagnostics$method, "LRT")
  R <- base$borrowing$conflict_diagnostics$likelihood_ratio_R
  w_pkg <- unname(SAMprior::SAM_weight(if.prior = if_prior, theta.h = m_pool, method.w = "PPR", prior.odds = 0.25, delta = delta,
                                       m = cc$mean, n = cc$n, sigma = cc$sd))
  expect_equal(q$borrowing$weight$value, w_pkg, tolerance = 1e-10)
  expect_equal(q$borrowing$weight$value, 1 / (1 + R / 0.25), tolerance = 1e-10)
  expect_lt(q$borrowing$weight$value, base$borrowing$weight$value)
  expect_equal(q$borrowing$conflict_diagnostics[c("method", "prior_odds")], list(method = "PPR", prior_odds = 0.25))
  expect_match(q$borrowing$weight$note, "R / 0.25", fixed = TRUE)
  # as delta -> 0, R -> 1 whatever the data: the weight tends to odds / (1 + odds) (1/2 under LRT)
  expect_equal(run(list(delta = 1e-6, prior_odds = 0.1))$borrowing$weight$value, 0.1 / 1.1, tolerance = 1e-6)
  expect_equal(run(list(delta = 1e-6))$borrowing$weight$value, 0.5, tolerance = 1e-6)
  for (bad in list(0, -1, "a")) expect_equal(run(list(delta = delta, prior_odds = bad))$status, "failed")
})

test_that("continuous SAM weight from the summary data equals SAMprior's weight from the raw current-control records", {
  skip_if_not_installed("SAMprior")
  ds <- example_json("synthetic_pscl_continuous_imbalanced_v1")
  df <- read_participant_level(ds)
  y <- df$outcome[df$source == "current" & df$arm == "control"]
  hn <- hist_normal(ds); m_pool <- hn$mean; sigma_h <- hist_sigma_ref(hn)
  if_prior <- RBesT::mixnorm(c(1, m_pool, hn$se), sigma = sigma_h)
  for (delta in c(1, 3)) {
    r <- run_configuration(cont_env("SAM", list(delta = delta)), ds)
    w_raw <- unname(SAMprior::SAM_weight(if.prior = if_prior, theta.h = m_pool, method.w = "LRT", data = y, delta = delta))
    expect_equal(r$borrowing$weight$value, w_raw, tolerance = 1e-8)
  }
})

test_that("continuous PSCL equals the independent reference (estimates, SEs, intervals, allocation, strata on all current)", {
  skip_if_not_installed("psrwe")
  ds <- example_json("synthetic_pscl_continuous_imbalanced_v1")
  af <- pl_analysis_frame(ds, read_participant_level(ds))
  expect_type(af$frame$y, "double")
  q <- c("mean_control", "mean_treatment", "mean_difference")
  for (A in c(0, 40, 150)) {
    r <- run_configuration(cont_env("PSCL", list(total_borrow = A, n_strata = 5, stderr_method = "jk")), ds)
    expect_equal(r$status, "ok", info = paste(A))
    st <- r$borrowing$ps_diagnostics$strata
    ovl <- vapply(st, `[[`, numeric(1), "overlap")
    ref <- pscl_reference(af$frame, af$covariates, 5, A, "distance", 0.95, ovl = ovl, outcome_type = "continuous")
    for (k in q) {
      e <- r$estimates[[k]]
      expect_equal(e$estimate, ref[[k]]$estimate, tolerance = 1e-12, info = paste(A, k))
      expect_equal(e$se, ref[[k]]$se, tolerance = 1e-12, info = paste(A, k))
      expect_equal(c(e$interval$lower, e$interval$upper), c(ref[[k]]$lower, ref[[k]]$upper), tolerance = 1e-12)
      expect_equal(e$interval$type, "wald_confidence")
    }
    expect_null(r$estimates$p_control)
    expect_equal(vapply(st, `[[`, numeric(1), "n_borrow"), ref$strata$n_borrow, tolerance = 1e-12)
    expect_equal(vapply(st, `[[`, numeric(1), "lambda"), ref$strata$lambda, tolerance = 1e-12)
    expect_null(r$borrowing$comparison)
  }
  # total_borrow = 0: post-stratified current-only means with sample-sd SEs, by hand from psrwe's strata
  r0 <- run_configuration(cont_env("PSCL", list(total_borrow = 0, n_strata = 5, stderr_method = "jk")), ds)
  ps <- psrwe::psrwe_est(af$frame, v_covs = af$covariates, v_grp = "grp", cur_grp_level = 1, v_arm = "arm", ctl_arm_level = "control", nstrata = 5,
                         stra_ctl_only = FALSE)
  d <- ps$data[ps$data$grp == 1, ]
  by <- split(d, d[["_strata_"]])
  mu <- function(s, a) mean(s$y[s$arm == a]); se <- function(s, a) sd(s$y[s$arm == a]) / sqrt(sum(s$arm == a)); n <- function(s, a) sum(s$arm == a)
  nc <- vapply(by, n, 0, "control"); nt <- vapply(by, n, 0, "treatment")
  expect_equal(r0$estimates$mean_control$estimate, sum(nc / sum(nc) * vapply(by, mu, 0, "control")), tolerance = 1e-12)
  expect_equal(r0$estimates$mean_control$se, sqrt(sum((nc / sum(nc))^2 * vapply(by, se, 0, "control")^2)), tolerance = 1e-12)
  w <- (nc + nt) / sum(nc + nt)
  expect_equal(r0$estimates$mean_difference$se, sqrt(sum(w^2 * (vapply(by, se, 0, "treatment")^2 + vapply(by, se, 0, "control")^2))), tolerance = 1e-12)
})

test_that("continuous participant-level records that disagree with the aggregate view, or are not numeric, are refused", {
  skip_if_not_installed("psrwe")
  edited <- function(edit_records = identity, edit_dataset = identity) {
    ds <- example_json("synthetic_pscl_continuous_imbalanced_v1")
    df <- read_participant_level(ds)
    dir <- tempfile("cont"); dir.create(dir)
    utils::write.csv(edit_records(df), file.path(dir, "p.csv"), row.names = FALSE)
    ds$participant_level$path <- "p.csv"
    ds <- edit_dataset(ds); attr(ds, "base_dir") <- dir; ds
  }
  env <- cont_env("PSCL", list(total_borrow = 40, n_strata = 5, stderr_method = "jk"))
  first_cc <- function(df) which(df$source == "current" & df$arm == "control")[1]
  r <- run_configuration(env, edited(function(df) { df$outcome[first_cc(df)] <- df$outcome[first_cc(df)] + 1; df }))
  expect_equal(r$status, "failed"); expect_match(r$error, "current control has n=50, mean=.* but the aggregate view says")
  r <- run_configuration(env, edited(function(df) { df$outcome[first_cc(df)] <- NA; df }))
  expect_equal(r$status, "failed"); expect_match(r$error, "outcome must be numeric with no missing values")
  r <- run_configuration(env, edited(function(df) { df$outcome <- as.character(df$outcome); df$outcome[1] <- "n/a"; df }))
  expect_equal(r$status, "failed"); expect_match(r$error, "outcome must be numeric")
  r <- run_configuration(env, edited(edit_dataset = function(ds) { ds$historical[[1]]$sd <- ds$historical[[1]]$sd * 1.01; ds }))
  expect_equal(r$status, "failed"); expect_match(r$error, "historical study EXT1 has n=300")
  # several historical studies need a study column in the records
  two <- function(ds) {
    ds$participant_level$columns$study <- NULL
    h <- ds$historical[[1]]; h2 <- h; h2$study_id <- "EXT2"; ds$historical <- list(h, h2); ds
  }
  r <- run_configuration(env, edited(function(df) df[setdiff(names(df), "study")], two))
  expect_equal(r$status, "failed"); expect_match(r$error, "need a study column")
})

test_that("methods without a continuous engine, binary-only engines and Beta priors are refused on a continuous dataset", {
  ds <- cont_dataset()
  for (m in c("MEM")) {
    r <- run_configuration(cont_env(m), ds)
    expect_equal(r$status, "failed", info = m)
    expect_match(r$error, "has no engine for a continuous endpoint", info = m)
  }
  for (me in list(c("PP_FIXED", "BayesPPD"), c("DISCOUNT_PRIOR", "bayesDP"), c("NPP", "BayesPPD"), c("NPP", "NPP"), c("COMMENSURATE", "bayesDP"))) {   # COMMENSURATE: psborrow2, quadrature, rstan
    r <- run_configuration(cont_env(me[1], list(a0 = 0.5, engine = me[2])), ds)
    expect_equal(r$status, "failed"); expect_match(r$error, sprintf("%s engine '%s' has no continuous-endpoint path", me[1], me[2]), fixed = TRUE)
  }
  beta_est <- example_estimand()
  r <- run_configuration(cont_env("PP_FIXED", list(a0 = 0.5), estimand = beta_est), ds)
  expect_equal(r$status, "failed"); expect_match(r$error, "must be a normal prior")
  # and a binary dataset still runs the binary engine
  rb <- run_configuration(cont_env("PP_FIXED", list(a0 = 0.5, engine = "analytic"), estimand = beta_est), example_dataset())
  expect_equal(rb$status, "ok"); expect_false(is.null(rb$estimates$p_control))
  expect_true(is.finite(rb$provenance$mc_se_mean_risk_difference)); expect_null(rb$provenance$mc_se_mean_difference)
})
