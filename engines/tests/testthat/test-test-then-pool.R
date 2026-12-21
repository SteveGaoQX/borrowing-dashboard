test_that("Wilson and Newcombe intervals reproduce reference values", {
  # Wilson score interval == prop.test(correct = FALSE)
  pt <- stats::prop.test(9, 30, correct = FALSE, conf.level = 0.95)
  w <- wilson_interval(9, 30, 0.95)
  expect_equal(unname(w[["lower"]]), pt$conf.int[1], tolerance = 1e-10)
  expect_equal(unname(w[["upper"]]), pt$conf.int[2], tolerance = 1e-10)
  # Newcombe (1998, Stat Med 17:873-890) Table II, method 10: 56/70 vs 48/80 -> 0.0524 to 0.3339
  nr <- newcombe_interval(56, 70, 48, 80, 0.95)
  expect_lt(abs(nr[["lower"]] - 0.0524), 5e-4)
  expect_lt(abs(nr[["upper"]] - 0.3339), 5e-4)
})

test_that("test-then-pool pools under agreement and refuses under conflict", {
  est <- example_estimand(); ex <- example_execution()
  conc <- example_dataset(hist = list(list(study_id = "H1", arm = "control", n = 200, x = 60)), xc = 9, nc = 30)    # 30% vs 30%
  conf <- example_dataset(hist = list(list(study_id = "H1", arm = "control", n = 200, x = 140)), xc = 9, nc = 30)   # 70% vs 30%
  r1 <- engine_test_then_pool(conc, list(), est, ex)
  r2 <- engine_test_then_pool(conf, list(), est, ex)
  expect_equal(r1$borrowing$weight$value, 1); expect_equal(r1$estimates$p_control$estimate, (9 + 60) / (30 + 200))
  expect_equal(r1$borrowing$prior_ess[[1]]$value, 200)
  expect_equal(r2$borrowing$weight$value, 0); expect_equal(r2$estimates$p_control$estimate, 9 / 30)
  expect_equal(r2$borrowing$prior_ess[[1]]$value, 0)
  expect_equal(r1$borrowing$conflict_diagnostics$p_value, stats::prop.test(c(60, 9), c(200, 30), correct = FALSE)$p.value)
  r3 <- engine_test_then_pool(conf, list(test = "fisher"), est, ex)
  expect_equal(r3$borrowing$conflict_diagnostics$p_value, stats::fisher.test(matrix(c(140, 60, 9, 21), 2))$p.value)
  expect_equal(r1$estimates$risk_difference$estimate, 30 / 60 - 69 / 230)
  expect_equal(r1$estimates$p_control$interval$type, "wilson_score_confidence")
  expect_equal(r1$estimates$risk_difference$interval$type, "newcombe_hybrid_score_confidence")
})

test_that("alpha_test = 0 always pools and alpha_test = 1 never pools; bad inputs rejected", {
  est <- example_estimand(); ex <- example_execution()
  conf <- example_dataset(hist = list(list(study_id = "H1", arm = "control", n = 200, x = 140)), xc = 9, nc = 30)
  expect_equal(engine_test_then_pool(conf, list(alpha_test = 0), est, ex)$borrowing$weight$value, 1)
  expect_equal(engine_test_then_pool(conf, list(alpha_test = 1), est, ex)$borrowing$weight$value, 0)
  expect_error(engine_test_then_pool(conf, list(alpha_test = 2), est, ex), "alpha_test")
  expect_error(engine_test_then_pool(conf, list(test = "z"), est, ex), "test must be")
  expect_error(engine_test_then_pool(example_dataset(hist = list()), list(), est, ex), "requires at least one")
})

test_that("zero SE with the estimate on the threshold gives z = 0 and no rejection (TEST_THEN_POOL 1.2)", {
  est <- example_estimand(); ex <- example_execution()
  rules <- list(list(name = "sup", quantity = "risk_difference", direction = "greater", threshold = 0, probability = 0.975))
  d <- example_dataset(hist = list(list(study_id = "H1", arm = "control", n = 300, x = 90)), xc = 0, nc = 20)
  d$current$treatment$x <- 0                                                           # both current arms without events
  r <- engine_test_then_pool(d, list(alpha_test = 1), est, ex, rules)                  # never pools: 0 / 20 vs 0 / 40
  fd <- r$frequentist_decisions[[1]]
  expect_equal(r$estimates$risk_difference$se, 0)
  expect_identical(fd$statistic, 0); expect_equal(fd$p_value, 0.5)
  d$current$treatment$x <- 3                                                           # zero SE is impossible here; a positive estimate
  expect_lt(engine_test_then_pool(d, list(alpha_test = 1), est, ex, rules)$frequentist_decisions[[1]]$p_value, 0.5)
})

test_that("decision rules become one-sided Wald tests and the dispatcher carries them", {
  d <- example_dataset(hist = list(list(study_id = "H1", arm = "control", n = 200, x = 60)), xc = 9, nc = 30)
  env <- list(config = list(config_id = "ttp", method_id = "TEST_THEN_POOL", role = "comparator", params = list(alpha_test = 0.05, test = "chisq"), label = "ttp"),
              estimand = example_estimand(), execution = example_execution(),
              decision_rules = list(list(name = "sup", quantity = "risk_difference", direction = "greater", threshold = 0, probability = 0.975)),
              data_hash = "sha256:test", config_hash = "sha256:test", method_version = "1.0")
  r <- run_configuration(env, d)
  expect_equal(r$status, "ok")
  expect_length(r$decision_probabilities, 0)
  fd <- r$frequentist_decisions[[1]]
  rd <- r$estimates$risk_difference
  expect_equal(fd$p_value, stats::pnorm(rd$estimate / rd$se, lower.tail = FALSE))
  expect_match(r$warnings[[1]], "one-sided Wald")
})

test_that("test-then-pool warns first, without refusing, when an arm is at 0 or all responders", {
  est <- example_estimand(); ex <- example_execution()
  rules <- list(list(name = "rd", quantity = "risk_difference", direction = "greater", threshold = 0))
  ds <- function(xt, nt, xc, nc, xh, nh) { d <- example_dataset(hist = list(list(study_id = "H1", arm = "control", n = nh, x = xh)), xc = xc, nc = nc)
                                           d$current$treatment$x <- xt; d$current$treatment$n <- nt; d }
  a <- engine_test_then_pool(ds(0, 40, 9, 30, 27, 100), list(), est, ex, rules)      # treatment 0/40
  b <- engine_test_then_pool(ds(40, 40, 9, 30, 30, 100), list(), est, ex, rules)     # treatment 40/40
  c0 <- engine_test_then_pool(ds(0, 40, 0, 30, 28, 100), list(), est, ex, rules)    # both current arms 0, not pooled
  for (r in list(a, b, c0)) {
    expect_match(r$warnings[1], "Wald SE is 0")
    expect_match(r$warnings[2], "one-sided Wald z-tests")
    expect_true(is.finite(r$estimates$risk_difference$interval$lower))   # still reported
  }
  expect_match(a$warnings[1], "treatment arm has 0 of 40"); expect_match(b$warnings[1], "treatment arm has 40 of 40")
  expect_match(a$warnings[1], "p-value of p_treatment, risk_difference are not")         # the control rate is not named
  expect_match(c0$warnings[1], "p-value of p_control, p_treatment, risk_difference are not")
  expect_equal(c0$borrowing$weight$value, 0)
  expect_match(c0$warnings[1], "control arm has 0 of 30 responders and the treatment arm has 0 of 40")
  # the current control at 0 is not a problem once pooled: the pooled control rate is not at a boundary
  p <- engine_test_then_pool(ds(5, 40, 0, 30, 1, 100), list(alpha_test = 0), est, ex, rules)
  expect_equal(p$borrowing$weight$value, 1); expect_false(any(grepl("Wald SE is 0", p$warnings)))
  n <- engine_test_then_pool(ds(12, 40, 9, 30, 27, 100), list(), est, ex)            # no edge, no rules: no warnings
  expect_length(n$warnings, 0)
})
