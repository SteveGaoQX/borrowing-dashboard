# Continuous test-then-pool (stage 3, docs/design/CONTINUOUS_ENDPOINT.md): the closed form, the WOW project's
# TestAndPool_normal (codebase/own_projects/WAIC_gated/func/TAP_function.R), the NO_BORROW / FULL_POOL anchors, the
# pooling boundary, several historical arms with different sds, and the dispatcher round trip.

ttp_ex <- list(seed = 1, n_draws = 1000, credible_level = 0.95)
ttp_conflict <- function() cont_dataset(hist = list(list(study_id = "H1", arm = "control", n = 100, mean = 14, sd = 4),
                                                    list(study_id = "H2", arm = "control", n = 80, mean = 15, sd = 5)))

# Written out independently of the engine: arm by arm, the upper tail instead of pnorm(-|z|), n-over-variance weights.
ttp_by_hand <- function(ds, alpha, level = 0.95) {
  h <- ds$historical; cc <- ds$current$control; tt <- ds$current$treatment
  w <- vapply(h, function(s) s$n / s$sd^2, 0); m_h <- sum(w * vapply(h, function(s) s$mean, 0)) / sum(w)
  se_c <- cc$sd / sqrt(cc$n); se_t <- tt$sd / sqrt(tt$n)
  z <- (cc$mean - m_h) / sqrt(se_c^2 + 1 / sum(w)); p <- 2 * pnorm(abs(z), lower.tail = FALSE)
  pooled <- p > alpha
  prec <- cc$n / cc$sd^2 + if (pooled) sum(w) else 0
  m <- (cc$mean * cc$n / cc$sd^2 + if (pooled) sum(w * vapply(h, function(s) s$mean, 0)) else 0) / prec
  q <- qnorm(1 - (1 - level) / 2)
  list(z = z, p = p, pooled = pooled, m_h = m_h, se_h = sqrt(1 / sum(w)), mean = m, se = sqrt(1 / prec), se_t = se_t,
       d = tt$mean - m, se_d = sqrt(se_t^2 + 1 / prec), q = q, n_h = sum(vapply(h, function(s) s$n, 0)))
}

tap_env <- function() {
  f <- normalizePath(file.path(root, "..", "codebase", "own_projects", "WAIC_gated", "func", "TAP_function.R"))
  env <- new.env(parent = asNamespace("RBesT"))   # mixnorm / postmix without attaching RBesT (the file calls library(RBesT))
  for (e in parse(f)) if (!(is.call(e) && identical(e[[1]], as.name("library")))) eval(e, env)
  env
}

test_that("continuous test-then-pool equals the closed form: z-test, pooling decision, estimates and Wald intervals", {
  for (ds in list(cont_dataset(), ttp_conflict())) for (alpha in c(0.05, 0.2)) {
    b <- ttp_by_hand(ds, alpha)
    r <- engine_test_then_pool(ds, list(alpha_test = alpha), cont_estimand(), ttp_ex)   # the binary entry point hands over
    cd <- r$borrowing$conflict_diagnostics
    expect_equal(cd$statistic, b$z, tolerance = 1e-12)
    expect_equal(cd$p_value, b$p, tolerance = 1e-12)
    expect_identical(cd$pooled, b$pooled)
    expect_equal(c(cd$historical_mean, cd$historical_se), c(b$m_h, b$se_h), tolerance = 1e-12)
    e <- r$estimates
    expect_equal(c(e$mean_control$estimate, e$mean_control$se), c(b$mean, b$se), tolerance = 1e-12)
    expect_equal(c(e$mean_control$interval$lower, e$mean_control$interval$upper), b$mean + c(-1, 1) * b$q * b$se, tolerance = 1e-12)
    expect_equal(c(e$mean_treatment$estimate, e$mean_treatment$se), c(ds$current$treatment$mean, b$se_t), tolerance = 1e-12)
    expect_equal(c(e$mean_difference$estimate, e$mean_difference$se), c(b$d, b$se_d), tolerance = 1e-12)
    expect_equal(c(e$mean_difference$interval$lower, e$mean_difference$interval$upper), b$d + c(-1, 1) * b$q * b$se_d, tolerance = 1e-12)
    for (k in names(e)) { expect_equal(e[[k]]$interval$type, "wald_confidence"); expect_equal(e[[k]]$basis, "maximum_likelihood") }
    expect_null(e$p_control)
    expect_equal(r$borrowing$weight$value, as.numeric(b$pooled))
    expect_equal(r$borrowing$weight$definition, "pooling_indicator")
    expect_equal(r$borrowing$prior_ess[[1]]$value, if (b$pooled) b$n_h else 0)
  }
  # the two datasets fall on either side of the test at alpha = 0.05
  expect_true(engine_test_then_pool(cont_dataset(), list(), cont_estimand(), ttp_ex)$borrowing$conflict_diagnostics$pooled)
  expect_false(engine_test_then_pool(ttp_conflict(), list(), cont_estimand(), ttp_ex)$borrowing$conflict_diagnostics$pooled)
})

test_that("continuous test-then-pool equals the WOW project's TestAndPool_normal (p-value, decision, pooled and unpooled mean)", {
  skip_if_not_installed("RBesT")
  tap <- tap_env()
  one <- function(mean_h, sd_h = 4, n_h = 120) cont_dataset(hist = list(list(study_id = "H1", arm = "control", n = n_h, mean = mean_h, sd = sd_h)))
  cases <- list(one(10), one(11.5), one(12.2), one(14), cont_dataset(), ttp_conflict())
  for (ds in cases) for (alpha in c(0.05, 0.1)) {
    r <- engine_test_then_pool(ds, list(alpha_test = alpha), cont_estimand(), ttp_ex)
    cd <- r$borrowing$conflict_diagnostics; cc <- ds$current$control
    # TestAndPool_normal takes the historical mean and its standard error; with several arms, the pooled (precision-weighted) ones
    w <- suppressMessages(suppressWarnings(tap$TestAndPool_normal(y_bar = cc$mean, n = cc$n, sigma = cc$sd, mu_inf = cd$historical_mean,
                                                                  tau_inf = cd$historical_se, alpha = alpha, mu_weak = 0, tau_weak = 1e8)))
    expect_equal(cd$p_value, w$p_value, tolerance = 1e-10)
    expect_identical(cd$pooled, w$borrow)
    s <- summary(w$posterior)   # pooled: N(mu_inf, tau_inf^2) updated with the current mean; not pooled: N(0, 1e8^2), i.e. flat
    expect_equal(r$estimates$mean_control$estimate, unname(s["mean"]), tolerance = 1e-10)
    expect_equal(r$estimates$mean_control$se, unname(s["sd"]), tolerance = 1e-10)
  }
})

test_that("alpha_test = 0 / 1 are the FULL_POOL / NO_BORROW anchors, and pooling stops where |z| crosses the critical value", {
  flat <- cont_estimand(c_sd = 1e8)
  for (ds in list(cont_dataset(), ttp_conflict())) {
    r0 <- run_configuration(cont_env("TEST_THEN_POOL", list(alpha_test = 0), estimand = flat), ds)
    r1 <- run_configuration(cont_env("TEST_THEN_POOL", list(alpha_test = 1), estimand = flat), ds)
    fp <- run_configuration(cont_env("FULL_POOL", estimand = flat), ds); nb <- run_configuration(cont_env("NO_BORROW", estimand = flat), ds)
    expect_equal(c(r0$estimates$mean_control$estimate, r0$estimates$mean_control$se), c(fp$estimates$mean_control$mean, fp$estimates$mean_control$sd), tolerance = 1e-9)
    expect_equal(c(r1$estimates$mean_control$estimate, r1$estimates$mean_control$se), c(nb$estimates$mean_control$mean, nb$estimates$mean_control$sd), tolerance = 1e-9)
    expect_equal(r0$borrowing$weight$value, 1); expect_equal(r1$borrowing$weight$value, 0)
  }
  # alpha_test = 0 pools even when the p-value underflows to 0 (|z| of about 60)
  far <- cont_dataset(hist = list(list(study_id = "H1", arm = "control", n = 10000, mean = 60, sd = 4)))
  r <- engine_test_then_pool(far, list(alpha_test = 0), cont_estimand(), ttp_ex)
  expect_equal(r$borrowing$conflict_diagnostics$p_value, 0); expect_true(r$borrowing$conflict_diagnostics$pooled)
  # the cliff: current control means just inside / just outside the acceptance region of the size-0.10 test
  b <- ttp_by_hand(cont_dataset(), 0.1)
  s_diff <- sqrt((4.2^2 / 30) + b$se_h^2); crit <- qnorm(0.95)
  for (sgn in c(-1, 1)) {
    inside <- cont_dataset(ctl = list(n = 30, mean = b$m_h + sgn * (crit - 1e-6) * s_diff, sd = 4.2))
    outside <- cont_dataset(ctl = list(n = 30, mean = b$m_h + sgn * (crit + 1e-6) * s_diff, sd = 4.2))
    ri <- engine_test_then_pool(inside, list(alpha_test = 0.1), cont_estimand(), ttp_ex)
    ro <- engine_test_then_pool(outside, list(alpha_test = 0.1), cont_estimand(), ttp_ex)
    expect_true(ri$borrowing$conflict_diagnostics$pooled); expect_false(ro$borrowing$conflict_diagnostics$pooled)
    # all-or-nothing: the control estimate jumps by most of the gap to the historical mean at the boundary
    expect_gt(abs(ri$estimates$mean_control$estimate - ro$estimates$mean_control$estimate), 0.5 * crit * s_diff)
  }
})

test_that("several historical arms with different sds pool by precision, the same as adding the arms one at a time", {
  ds <- cont_dataset(hist = list(list(study_id = "H1", arm = "control", n = 50, mean = 9.5, sd = 2),
                                 list(study_id = "H2", arm = "control", n = 200, mean = 11, sd = 8),
                                 list(study_id = "H3", arm = "control", n = 90, mean = 10.2, sd = 4)))
  r <- engine_test_then_pool(ds, list(alpha_test = 0.05), cont_estimand(), ttp_ex)
  expect_true(r$borrowing$conflict_diagnostics$pooled)
  # sequential conjugate updates from a flat start: each arm adds n / sd^2 to the precision
  m <- 0; prec <- 0
  for (a in c(ds$historical, list(ds$current$control))) { p_new <- prec + a$n / a$sd^2; m <- (m * prec + a$mean * a$n / a$sd^2) / p_new; prec <- p_new }
  expect_equal(r$estimates$mean_control$estimate, m, tolerance = 1e-12)
  expect_equal(r$estimates$mean_control$se, sqrt(1 / prec), tolerance = 1e-12)
  n_weighted <- sum(vapply(ds$historical, function(s) s$n * s$mean, 0)) / sum(vapply(ds$historical, function(s) s$n, 0))
  expect_gt(abs(r$borrowing$conflict_diagnostics$historical_mean - n_weighted), 0.05)   # not the patient-weighted mean
})

test_that("dispatcher: frequentist decisions, comparison block of the pooling decision, input checks", {
  rule <- list(list(name = "sup", quantity = "mean_difference", direction = "greater", threshold = 0, probability = 0.975))
  for (ds in list(cont_dataset(), ttp_conflict())) {
    r <- run_configuration(cont_env("TEST_THEN_POOL", list(alpha_test = 0.05), rule), ds)
    expect_equal(r$status, "ok")
    expect_length(r$decision_probabilities, 0)
    md <- r$estimates$mean_difference; fd <- r$frequentist_decisions[[1]]
    expect_equal(fd$p_value, pnorm(md$estimate / md$se, lower.tail = FALSE), tolerance = 1e-12)
    expect_equal(fd$statistic, md$estimate / md$se, tolerance = 1e-12)
    expect_match(paste(r$warnings, collapse = " "), "one-sided Wald")
    expect_null(r$provenance$mc_se_mean_difference); expect_null(r$provenance$mc_se_mean_risk_difference)
    cmp <- r$borrowing$comparison
    expect_equal(cmp$borrowed_fraction, r$borrowing$weight$value, tolerance = 1e-9)   # pooled = the FULL_POOL prior, not pooled = the vague prior
    expect_equal(cmp$sigma_ref, ds$current$control$sd)
  }
  ds <- cont_dataset()
  expect_error(engine_test_then_pool(ds, list(alpha_test = 2), cont_estimand(), ttp_ex), "alpha_test")
  expect_error(engine_test_then_pool(cont_dataset(hist = list()), list(), cont_estimand(), ttp_ex), "requires at least one")
  bad <- run_configuration(cont_env("TEST_THEN_POOL", estimand = example_estimand()), ds)
  expect_equal(bad$status, "failed"); expect_match(bad$error, "must be a normal prior")
  # the binary engine is unchanged on binary data
  rb <- engine_test_then_pool(example_dataset(), list(), example_estimand(), example_execution())
  expect_equal(rb$estimates$p_control$interval$type, "wilson_score_confidence")
})
