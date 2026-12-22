# Survival endpoint, first batch (docs/design/SURVIVAL_ENDPOINT.md): dataset checks, the piecewise-exponential helpers,
# NO_BORROW / FULL_POOL / PP_FIXED with conjugate Gamma hazards against closed forms, the default t*, the log-HR
# quadrature, the comparison block (ENE, borrowed events) and the guards. SURV_EXNEX: test-survival-exnex.R.
# PP_FIXED runs here with engine "analytic", its previous survival engine (kept as a reference and used by EB_PP); its
# default survival engine since PP_FIXED 2.0, hdbayes' proportional-hazards pwe.pp: test-survival-power-prior-hdbayes.R.

test_that("survival datasets are validated: time breaks, one value per interval, events = sum, participant-level records required", {
  expect_true(validate_dataset(surv_dataset())$ok)
  ex <- example_json("synthetic_survival_v1")
  expect_true(validate_dataset(ex)$ok)
  bad <- surv_dataset(); bad$endpoint$time_breaks <- list(1, 3, 6)
  expect_match(validate_dataset(bad)$errors, "time_breaks must start at 0", all = FALSE)
  bad <- surv_dataset(); bad$current$control$interval_events <- list(1, 2)
  expect_match(validate_dataset(bad)$errors, "one value per interval", all = FALSE)
  bad <- surv_dataset(); bad$current$control$events <- 3
  expect_match(validate_dataset(bad)$errors, "events must equal the sum", all = FALSE)
  bad <- surv_dataset(); bad$historical[[1]]$interval_exposure <- list(0, 340, 520)
  expect_match(validate_dataset(bad)$errors, "events needs exposure > 0", all = FALSE)
  bad <- surv_dataset(); bad$participant_level <- NULL
  expect_match(validate_dataset(bad)$errors, "needs participant-level records", all = FALSE)
  bad <- surv_dataset(); bad$current$treatment$max_followup <- 0
  expect_match(validate_dataset(bad)$errors, "max_followup must be > 0", all = FALSE)
})

test_that("piecewise-exponential survival and RMST equal numerical integration, including zero hazards and t inside an interval", {
  b <- c(0, 3, 6, 12)
  L <- rbind(c(0.05, 0.02, 0.1), c(0, 0.3, 1e-14), c(2, 0, 0.01))
  for (t in c(2, 3, 7.5, 12)) {
    for (i in seq_len(nrow(L))) {
      S <- function(u) vapply(u, function(x) exp(-sum(L[i, ] * interval_overlap(x, b))), 0)
      expect_equal(surv_at(L[i, , drop = FALSE], t, b), S(t), tolerance = 1e-14)
      expect_equal(rmst_at(L[i, , drop = FALSE], t, b), integrate(S, 0, t, rel.tol = 1e-12)$value, tolerance = 1e-9)
    }
  }
  expect_equal(rmst_at(matrix(0, 1, 3), 7.5, b), 7.5)
  expect_equal(rmst_at(matrix(0.1, 1, 1), 5, c(0, 10)), (1 - exp(-0.5)) / 0.1, tolerance = 1e-14)   # one interval (K = 1)
})

test_that("default t*: the smaller arm's maximum follow-up, capped at the last break; a plan t* within the breaks", {
  ds <- surv_dataset(max_followup = c(treatment = 10.5, control = 9.25))
  expect_equal(survival_t_star(ds, list())$value, 9.25)
  expect_match(survival_t_star(ds, list())$source, "maximum follow-up")
  ds2 <- surv_dataset(max_followup = c(treatment = 15, control = 13))
  expect_equal(survival_t_star(ds2, list())$value, 12)
  expect_match(survival_t_star(ds2, list())$source, "last time break")
  expect_equal(survival_t_star(ds2, list(t_star = 4))$value, 4)
  expect_error(survival_t_star(ds2, list(t_star = 12.5)), "must lie in")
  r <- run_configuration(surv_env("NO_BORROW", estimand = surv_estimand(t_star = 20)), ds2)
  expect_equal(r$status, "failed"); expect_match(r$error, "t_star")
  ex <- example_json("synthetic_survival_v1")
  expect_equal(survival_t_star(ex, list())$value, ex$provenance$truth$t_star)
})

test_that("survival power prior: Gamma prior and posterior per interval in closed form; exact means of S(t*) and RMST within Monte Carlo error", {
  ds <- surv_dataset(max_followup = c(treatment = 11, control = 10))
  hs <- hist_surv(ds); cc <- arm_surv(ds$current$control); tt <- arm_surv(ds$current$treatment); b <- surv_breaks(ds)
  nd <- 40000
  rule <- list(list(name = "sup", quantity = "rmst_difference", direction = "greater", threshold = 0))
  for (a0 in list(0.5, c(0.2, 0.9))) {
    a <- rep(a0, length.out = 2)
    shape0 <- 0.001 + colSums(a * hs$r); rate0 <- 0.001 + colSums(a * hs$E)
    r <- run_configuration(surv_env("PP_FIXED", list(engine = "analytic", a0 = a0), rule, estimand = surv_estimand(log_hr = FALSE), n_draws = nd), ds)
    expect_equal(r$status, "ok")
    cpm <- r$borrowing$control_prior_mixture
    expect_equal(vapply(cpm, `[[`, 0, "shape"), shape0, tolerance = 1e-12)
    expect_equal(vapply(cpm, `[[`, 0, "rate"), rate0, tolerance = 1e-12)
    expect_equal(vapply(cpm, `[[`, 0L, "interval"), 1:3)
    expect_equal(r$borrowing$prior_ess[[1]]$value, sum(shape0), tolerance = 1e-12)
    expect_equal(r$borrowing$prior_ess[[1]]$definition, "gamma_shape_events")
    ts <- 10
    expect_equal(r$survival$t_star, ts)
    sh1 <- shape0 + cc$r; rt1 <- rate0 + cc$E; sht <- 0.001 + tt$r; rtt <- 0.001 + tt$E
    est <- r$estimates
    # exact posterior means; tolerance 4 Monte Carlo standard errors
    tol <- function(q) 4 * est[[q]]$sd / sqrt(nd)
    expect_lt(abs(est$survival_control$mean - gamma_mean_survival(ts, sh1, rt1, b)), tol("survival_control"))
    expect_lt(abs(est$survival_treatment$mean - gamma_mean_survival(ts, sht, rtt, b)), tol("survival_treatment"))
    expect_lt(abs(est$rmst_control$mean - gamma_mean_rmst(ts, sh1, rt1, b)), tol("rmst_control"))
    expect_lt(abs(est$rmst_treatment$mean - gamma_mean_rmst(ts, sht, rtt, b)), tol("rmst_treatment"))
    expect_lt(abs(est$rmst_difference$mean - (gamma_mean_rmst(ts, sht, rtt, b) - gamma_mean_rmst(ts, sh1, rt1, b))), tol("rmst_difference"))
    expect_equal(est$rmst_difference$basis, "monte_carlo")
    expect_null(est$log_hr)
    expect_false(r$survival$log_hr$computed)
    expect_true(is.finite(r$provenance$mc_se_mean_rmst_difference))
    expect_null(r$provenance$mc_se_mean_difference); expect_null(r$provenance$mc_se_mean_risk_difference)
    # curves: S(0) = 1, monotone, the t* value inside the band
    cv <- r$survival$curves
    expect_equal(cv$control$median[1], 1); expect_true(all(diff(cv$control$median) <= 1e-12))
    expect_true(ts %in% cv$time)
  }
  # anchors: a0 = 0 is NO_BORROW, a0 = 1 is FULL_POOL (same seed, same draws)
  e <- surv_estimand()
  r0 <- run_configuration(surv_env("PP_FIXED", list(engine = "analytic", a0 = 0), estimand = e), ds); rn <- run_configuration(surv_env("NO_BORROW", estimand = e), ds)
  r1 <- run_configuration(surv_env("PP_FIXED", list(engine = "analytic", a0 = 1), estimand = e), ds); rf <- run_configuration(surv_env("FULL_POOL", estimand = e), ds)
  expect_equal(r0$estimates, rn$estimates); expect_equal(r1$estimates, rf$estimates)
  expect_equal(vapply(rf$borrowing$control_prior_mixture, `[[`, 0, "shape"), 0.001 + colSums(hs$r), tolerance = 1e-12)
  expect_equal(rn$borrowing$weight$definition, "none")
  # with no historical study only the vague prior is left
  rh <- run_configuration(surv_env("PP_FIXED", list(engine = "analytic", a0 = 0.5), estimand = e), surv_dataset(hist = list()))
  expect_equal(rh$estimates$rmst_control, run_configuration(surv_env("NO_BORROW", estimand = e), surv_dataset(hist = list()))$estimates$rmst_control)
  expect_equal(vapply(rh$borrowing$control_prior_mixture, `[[`, 0, "shape"), rep(0.001, 3))
  expect_equal(rh$borrowing$comparison$prior_ess_elir, 0.003, tolerance = 1e-12)
  expect_equal(rh$borrowing$comparison$full_pooling_ess_elir, 0.003, tolerance = 1e-12)
  expect_equal(as.character(rh$warnings), "participant-level records not used: the configuration names engine analytic; computed directly from the summaries, without covariates")
})

test_that("log HR quadrature equals integrate() of its one-dimensional posterior and approaches the Poisson-regression estimate", {
  ds <- surv_dataset()
  cc <- arm_surv(ds$current$control); tt <- arm_surv(ds$current$treatment); hs <- hist_surv(ds)
  shape <- 0.001 + 0.5 * colSums(hs$r); rate <- 0.001 + 0.5 * colSums(hs$E); pr <- list(mean = 0, sd = 10)
  q <- log_hr_gamma_quadrature(shape, rate, cc, tt, pr, nd = 1000)
  lp <- function(beta) dnorm(beta, 0, 10, log = TRUE) + beta * sum(tt$r) -
    vapply(beta, function(x) sum((shape + cc$r + tt$r) * log(rate + cc$E + exp(x) * tt$E)), 0)
  m0 <- optimize(lp, c(-5, 5), maximum = TRUE)$maximum
  f <- function(x) exp(lp(x) - lp(m0))
  Z <- integrate(f, -Inf, Inf, rel.tol = 1e-12)$value
  m <- integrate(function(x) x * f(x), -Inf, Inf, rel.tol = 1e-12)$value / Z
  v <- integrate(function(x) (x - m)^2 * f(x), -Inf, Inf, rel.tol = 1e-12)$value / Z
  expect_equal(q$mean, m, tolerance = 1e-6); expect_equal(q$sd, sqrt(v), tolerance = 1e-6)
  p0 <- integrate(f, -Inf, 0, rel.tol = 1e-12)$value / Z
  expect_lt(abs(mean(q$draws < 0) - p0), mc_tol(p0, 1000))
  expect_equal(q$quantile(0.5), uniroot(function(x) integrate(f, -Inf, x, rel.tol = 1e-12)$value / Z - 0.5, c(-3, 3), tol = 1e-12)$root, tolerance = 1e-5)
  # large counts and flat priors: the posterior approaches the Poisson GLM log HR (PWE proportional hazards, no borrowing)
  set.seed(3); K <- 4; E_c <- c(2000, 1800, 1500, 1200); E_t <- c(2100, 1900, 1600, 1300); lam <- c(0.05, 0.04, 0.03, 0.02)
  r_c <- rpois(K, lam * E_c); r_t <- rpois(K, lam * exp(-0.4) * E_t)
  g <- glm(c(r_c, r_t) ~ factor(rep(1:K, 2)) + rep(0:1, each = K) + offset(log(c(E_c, E_t))), family = poisson)
  q2 <- log_hr_gamma_quadrature(rep(0.001, K), rep(0.001, K), list(r = r_c, E = E_c), list(r = r_t, E = E_t), pr, nd = 1000)
  expect_lt(abs(q2$mean - unname(coef(g)[K + 1])), 0.02 * sqrt(vcov(g)[K + 1, K + 1]) + 1e-3)
  expect_equal(q2$sd, sqrt(vcov(g)[K + 1, K + 1]), tolerance = 0.02)
  # through the engine: label, basis and the decision probability on log_hr
  rule <- list(list(name = "hr", quantity = "log_hr", direction = "less", threshold = 0))
  r <- run_configuration(surv_env("PP_FIXED", list(engine = "analytic", a0 = 0.5), rule), ds)
  expect_equal(r$estimates$log_hr$basis, "quadrature")
  expect_equal(r$estimates$log_hr$mean, m, tolerance = 1e-6)
  expect_equal(r$survival$log_hr$label, "marginal"); expect_true(r$survival$log_hr$computed)
  expect_lt(abs(r$decision_probabilities[[1]]$posterior_probability - p0), mc_tol(p0, 40000))
  d <- r$decision_probabilities[[1]]   # independent draws by inverse CDF of the quadrature
  expect_equal(d$basis, "monte_carlo"); expect_equal(d$mc_se, sqrt(d$posterior_probability * (1 - d$posterior_probability) / 40000))
  # a rule on log_hr alone makes the engine compute it even when the quantity list leaves it out
  r2 <- run_configuration(surv_env("NO_BORROW", rules = rule, estimand = surv_estimand(log_hr = FALSE)), ds)
  expect_equal(r2$status, "ok"); expect_false(is.null(r2$estimates$log_hr))
})

test_that("survival comparison block: ENE = sum of Gamma shapes, a common a0 is the borrowed fraction, borrowed events, prior-predictive tails", {
  ds <- surv_dataset(); hs <- hist_surv(ds); cc <- arm_surv(ds$current$control)
  for (a0 in c(0, 0.3, 1)) {
    r <- run_configuration(surv_env("PP_FIXED", list(engine = "analytic", a0 = a0), estimand = surv_estimand(log_hr = FALSE)), ds)
    cm <- r$borrowing$comparison
    expect_equal(cm$prior_ess_elir, 3 * 0.001 + a0 * sum(hs$r), tolerance = 1e-12)
    expect_equal(cm$prior_ene_by_interval, 0.001 + a0 * colSums(hs$r), tolerance = 1e-12)
    expect_equal(cm$vague_prior_ess_elir, 0.003, tolerance = 1e-12)
    expect_equal(cm$full_pooling_ess_elir, 0.003 + sum(hs$r), tolerance = 1e-12)
    expect_equal(cm$borrowed_fraction, a0, tolerance = 1e-12)
    expect_equal(cm$posterior_ene, 0.003 + a0 * sum(hs$r) + sum(cc$r), tolerance = 1e-12)
    expect_equal(cm$reference_posterior_ene, 0.003 + sum(cc$r), tolerance = 1e-12)
    expect_equal(cm$borrowed_events, a0 * sum(hs$r), tolerance = 1e-12)
    expect_equal(cm$ene_unit, "events"); expect_equal(cm$historical_events_total, sum(hs$r))
    pp <- cm$prior_predictive
    expect_equal(pp$events_control, sum(cc$r)); expect_equal(pp$exposure_control, sum(cc$E))
    expect_true(pp$p_lower + pp$p_upper >= 1 - 1e-12); expect_lte(pp$p_two_sided, 1)
    expect_null(r$borrowing$survival_ene); expect_null(r$borrowing$survival_prior_predictive)
  }
  # full pooling: the prior-predictive mean of the current control's events is sum_k E_ck (a + sum r_hk) / (b + sum E_hk)
  r <- run_configuration(surv_env("FULL_POOL", estimand = surv_estimand(log_hr = FALSE), n_draws = 100000), ds)
  mu <- sum(cc$E * (0.001 + colSums(hs$r)) / (0.001 + colSums(hs$E)))
  expect_equal(r$borrowing$comparison$prior_predictive$expected_events, mu, tolerance = 0.01)
  # the prior predictive flags a control that conflicts with the history (current hazards 3x the historical ones)
  conflict <- surv_dataset(ctl = list(r = c(24, 18, 15), E = c(150, 130, 200)))
  r <- run_configuration(surv_env("FULL_POOL", estimand = surv_estimand(log_hr = FALSE)), conflict)
  expect_lt(r$borrowing$comparison$prior_predictive$p_two_sided, 0.001)
})

test_that("survival guards: methods without a survival engine, SURV_EXNEX off survival, non-gamma priors and missing rule quantities", {
  ds <- surv_dataset()
  for (m in c("RMAP", "COMMENSURATE", "TEST_THEN_POOL", "PSCL", "PS_SAM")) {
    r <- run_configuration(surv_env(m), ds)
    expect_equal(r$status, "failed"); expect_match(r$error, "no engine for a survival endpoint")
  }
  r <- run_configuration(surv_env("SURV_EXNEX"), example_dataset())
  expect_equal(r$status, "failed"); expect_match(r$error, "survival endpoint only")
  e <- surv_estimand(); e$control_vague_prior <- list(dist = "beta", a = 1, b = 1)
  r <- run_configuration(surv_env("NO_BORROW", estimand = e), ds)
  expect_equal(r$status, "failed"); expect_match(r$error, "gamma prior")
  r <- run_configuration(surv_env("NO_BORROW", rules = list(list(name = "x", quantity = "mean_difference", direction = "greater", threshold = 0))), ds)
  expect_equal(r$status, "failed"); expect_match(r$error, "not available")
  r <- run_configuration(surv_env("PP_FIXED", list(engine = "analytic", a0 = c(0.5, 0.5, 0.5))), ds)
  expect_equal(r$status, "failed"); expect_match(r$error, "one value per historical study")
})

test_that("the synthetic example: estimates near the generator's truth, borrowing narrows the control RMST interval", {
  ds <- example_json("synthetic_survival_v1"); tr <- ds$provenance$truth
  rn <- run_configuration(surv_env("NO_BORROW", n_draws = 20000), ds)
  rf <- run_configuration(surv_env("FULL_POOL", n_draws = 20000), ds)
  rp <- run_configuration(surv_env("PP_FIXED", list(engine = "analytic", a0 = 0.5), n_draws = 20000), ds)
  for (r in list(rn, rf, rp)) expect_equal(r$status, "ok")
  w <- function(r) r$estimates$rmst_control$interval$upper - r$estimates$rmst_control$interval$lower
  expect_lt(w(rf), w(rp)); expect_lt(w(rp), w(rn))
  for (r in list(rn, rf, rp)) {
    expect_lt(abs(r$estimates$rmst_difference$mean - tr$rmst_difference), 3 * r$estimates$rmst_difference$sd)
    expect_lt(abs(r$estimates$log_hr$mean - tr$log_hr), 3 * r$estimates$log_hr$sd)
  }
  expect_equal(rp$survival$t_star, tr$t_star)
})

test_that("log HR quadrature where the posterior lies far from the prior, with a very wide prior and zero treatment exposure (Codex review)", {
  ref <- function(shape, rate, cc, tt, pr) {   # adaptive integration around the mode, in log-sum-exp form
    lp <- function(beta) dnorm(beta, pr$mean, pr$sd, log = TRUE) + beta * sum(tt$r) -
      vapply(beta, function(b) sum((shape + cc$r + tt$r) * ifelse(tt$E > 0, log(rate + cc$E + exp(b) * tt$E), log(rate + cc$E))), 0)
    m0 <- optimize(lp, c(-20, 20), maximum = TRUE, tol = 1e-12)$maximum
    f <- function(x) exp(lp(x) - lp(m0))
    Z <- integrate(f, m0 - 5, m0 + 5, rel.tol = 1e-10, subdivisions = 2000)$value
    m <- integrate(function(x) x * f(x), m0 - 5, m0 + 5, rel.tol = 1e-10, subdivisions = 2000)$value / Z
    c(mean = m, sd = sqrt(integrate(function(x) (x - m)^2 * f(x), m0 - 5, m0 + 5, rel.tol = 1e-10, subdivisions = 2000)$value / Z))
  }
  cases <- list(list(cc = list(r = 1000, E = 1000), tt = list(r = 100, E = 1000), pr = list(mean = 0, sd = 0.1)),
                list(cc = list(r = 5000, E = 50000), tt = list(r = 1000, E = 50000), pr = list(mean = 0, sd = 0.1)),
                list(cc = list(r = c(20, 15, 4), E = c(400, 300, 80)), tt = list(r = c(12, 9, 0), E = c(420, 310, 0)), pr = list(mean = 0, sd = 100)))
  for (cs in cases) {
    K <- length(cs$cc$r)
    q <- log_hr_gamma_quadrature(rep(0.001, K), rep(0.001, K), cs$cc, cs$tt, cs$pr, nd = 100)
    rf <- ref(rep(0.001, K), rep(0.001, K), cs$cc, cs$tt, cs$pr)
    expect_equal(q$mean, unname(rf["mean"]), tolerance = 1e-6)
    expect_equal(q$sd, unname(rf["sd"]), tolerance = 1e-5)
    expect_true(all(is.finite(q$draws)))
  }
  # Codex round 2: a control prior that puts the mode far outside any prior-based window (Gamma(0.001, 1e20) on the
  # control hazard, 100,000 events in each arm, log HR prior N(0, 1): mode 34.54, posterior sd 0.0045)
  cc <- list(r = 1e5, E = 1e5); tt <- list(r = 1e5, E = 1e5); pr <- list(mean = 0, sd = 1)
  q <- log_hr_gamma_quadrature(0.001, 1e20, cc, tt, pr, nd = 100)
  lp <- function(b) dnorm(b, 0, 1, log = TRUE) + b * 1e5 - (0.001 + 2e5) * log(1e20 + 1e5 + exp(b) * 1e5)
  m0 <- optimize(lp, c(0, 60), maximum = TRUE, tol = 1e-12)$maximum
  f <- function(x) exp(lp(x) - lp(m0))
  Z <- integrate(f, m0 - 0.2, m0 + 0.2, rel.tol = 1e-10)$value
  mr <- integrate(function(x) x * f(x), m0 - 0.2, m0 + 0.2, rel.tol = 1e-10)$value / Z
  sr <- sqrt(integrate(function(x) (x - mr)^2 * f(x), m0 - 0.2, m0 + 0.2, rel.tol = 1e-10)$value / Z)
  expect_equal(q$mean, mr, tolerance = 1e-8); expect_equal(q$sd, sr, tolerance = 1e-5)
  expect_equal(mr, 34.538, tolerance = 1e-4)
})

test_that("Monte Carlo SE of MCMC draws uses their effective sample size (autocorrelated series)", {
  set.seed(4); n <- 10000; phi <- 0.9
  x <- c(as.numeric(arima.sim(list(ar = phi), n / 2)), as.numeric(arima.sim(list(ar = phi), n / 2)))
  e <- survival_ess(x, chains = 2)
  expect_lt(e, n / 10); expect_gt(e, n / 40)          # theory: n (1 - phi) / (1 + phi) = n / 19
  expect_equal(survival_ess(x), n)                     # independent draws (conjugate engines)
  expect_true(is.na(survival_ess(x, chains = 0)))
})

test_that("one interval: the result JSON keeps prior_ene_by_interval an array; asking for log_hr leaves the RMST draws unchanged", {
  ds <- surv_dataset(breaks = c(0, 12), ctl = list(r = 9, E = 400), trt = list(r = 6, E = 420), hist = list(list(r = 30, E = 1200)))
  r <- run_configuration(surv_env("PP_FIXED", list(engine = "analytic", a0 = 0.5)), ds)
  expect_equal(r$status, "ok")
  f <- tempfile(fileext = ".json"); write_result_json(r, f)
  back <- jsonlite::fromJSON(f, simplifyVector = FALSE)
  expect_true(is.list(back$borrowing$comparison$prior_ene_by_interval)); expect_length(back$borrowing$comparison$prior_ene_by_interval, 1)
  expect_true(is.list(back$survival$time_breaks))
  unlink(f)
  ds2 <- surv_dataset()
  with_hr <- run_configuration(surv_env("PP_FIXED", list(engine = "analytic", a0 = 0.5)), ds2)
  without <- run_configuration(surv_env("PP_FIXED", list(engine = "analytic", a0 = 0.5), estimand = surv_estimand(log_hr = FALSE)), ds2)
  for (q in c("rmst_control", "rmst_treatment", "rmst_difference", "survival_control", "survival_treatment"))
    expect_equal(with_hr$estimates[[q]], without$estimates[[q]])
})
