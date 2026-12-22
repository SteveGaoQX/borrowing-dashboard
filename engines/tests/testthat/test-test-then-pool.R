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
  expect_equal(r1$borrowing$conflict_diagnostics$p_value, stats::fisher.test(matrix(c(60, 140, 9, 21), 2))$p.value)   # Fisher by default (2.0)
  r3 <- engine_test_then_pool(conf, list(test = "chisq"), est, ex)                                                  # kept to reproduce 1.x
  expect_equal(r3$borrowing$conflict_diagnostics$p_value, stats::prop.test(c(140, 9), c(200, 30), correct = FALSE)$p.value)
  expect_equal(r1$estimates$risk_difference$estimate, 30 / 60 - 69 / 230)
  expect_equal(r1$estimates$p_control$interval$type, "wilson_score_confidence")
  expect_equal(r1$estimates$risk_difference$interval$type, "newcombe_hybrid_score_confidence")
})

test_that("alpha_test = 0 always pools and alpha_test = 1 never pools; bad inputs rejected", {
  est <- example_estimand(); ex <- example_execution()
  conf <- example_dataset(hist = list(list(study_id = "H1", arm = "control", n = 200, x = 140)), xc = 9, nc = 30)
  expect_equal(engine_test_then_pool(conf, list(alpha_test = 0), est, ex)$borrowing$weight$value, 1)
  far <- example_dataset(hist = list(list(study_id = "H1", arm = "control", n = 600, x = 600)), xc = 0, nc = 600)   # Fisher p underflows to 0
  expect_equal(engine_test_then_pool(far, list(alpha_test = 0), est, ex)$borrowing$weight$value, 1)
  expect_equal(engine_test_then_pool(conf, list(alpha_test = 1), est, ex)$borrowing$weight$value, 0)
  expect_error(engine_test_then_pool(conf, list(alpha_test = 2), est, ex), "alpha_test")
  expect_error(engine_test_then_pool(conf, list(test = "z"), est, ex), "test must be")
  expect_error(engine_test_then_pool(example_dataset(hist = list()), list(), est, ex), "requires at least one")
})

test_that("Viele et al. (2014) Section 2.1: 65/100 historical, 200 current controls, alpha 0.10 pools for 109 to 149 responders", {
  est <- example_estimand(); ex <- example_execution()
  at <- function(xc) example_dataset(hist = list(list(study_id = "H1", arm = "control", n = 100, x = 65)), xc = xc, nc = 200)
  pooled <- vapply(100:160, function(xc) engine_test_then_pool(at(xc), list(alpha_test = 0.1), est, ex)$borrowing$weight$value == 1, TRUE)
  expect_identical(range((100:160)[pooled]), c(109L, 149L)); expect_true(all(pooled[(109:149) - 99]))
})

test_that("step two is the paper's one-sided Fisher exact test of treatment against the (pooled) control; other rules get no decision", {
  est <- example_estimand(); ex <- example_execution()
  sup <- list(name = "sup", quantity = "risk_difference", direction = "greater", threshold = 0, probability = 0.975)
  d <- example_dataset(hist = list(list(study_id = "H1", arm = "control", n = 200, x = 60)), xc = 9, nc = 30)
  for (a in c(0, 1)) {                                                               # pooled, then current controls only
    r <- engine_test_then_pool(d, list(alpha_test = a), est, ex, list(sup))
    xc <- if (a == 0) 69 else 9; nc <- if (a == 0) 230 else 30
    xt <- d$current$treatment$x; nt <- d$current$treatment$n
    fd <- r$frequentist_decisions[[1]]
    expect_equal(fd$p_value, stats::fisher.test(matrix(c(xt, xc, nt - xt, nc - xc), 2), alternative = "greater")$p.value)
    expect_match(fd$test, "one-sided Fisher exact")
  }
  less <- modifyList(sup, list(direction = "less"))
  expect_equal(engine_test_then_pool(d, list(alpha_test = 1), est, ex, list(less))$frequentist_decisions[[1]]$p_value,
               stats::fisher.test(matrix(c(d$current$treatment$x, 9, d$current$treatment$n - d$current$treatment$x, 21), 2), alternative = "less")$p.value)
  # a margin, or another quantity: no decision, and a warning that says so
  other <- list(modifyList(sup, list(name = "margin", threshold = 0.1)), list(name = "rate", quantity = "p_treatment", direction = "greater", threshold = 0.3),
                modifyList(sup, list(name = "tiny", threshold = 1e-9)))
  r <- engine_test_then_pool(d, list(), est, ex, c(list(sup), other))
  expect_identical(vapply(r$frequentist_decisions, function(x) x$name, ""), "sup")
  expect_match(paste(r$warnings, collapse = " "), "no decision for margin, rate, tiny")
  expect_match(paste(r$warnings, collapse = " "), "Li, Liu & Snavely 2020")
  # both current arms without events: Fisher gives p = 1, no rejection (the Wald test needed a zero-SE rule here)
  z <- example_dataset(hist = list(list(study_id = "H1", arm = "control", n = 300, x = 90)), xc = 0, nc = 20)
  z$current$treatment$x <- 0
  expect_equal(engine_test_then_pool(z, list(alpha_test = 1), est, ex, list(sup))$frequentist_decisions[[1]]$p_value, 1)
})

test_that("the dispatcher carries the Fisher decision; a TEST_THEN_POOL 1.x analysis whose numbers change is refused", {
  d <- example_dataset(hist = list(list(study_id = "H1", arm = "control", n = 200, x = 60)), xc = 9, nc = 30)
  env <- function(params, version, rules = list(list(name = "sup", quantity = "risk_difference", direction = "greater", threshold = 0, probability = 0.975)))
    list(config = list(config_id = "ttp", method_id = "TEST_THEN_POOL", role = "comparator", params = params, label = "ttp"),
         estimand = example_estimand(), execution = example_execution(), decision_rules = rules,
         data_hash = "sha256:test", config_hash = "sha256:test", method_version = version)
  r <- run_configuration(env(list(alpha_test = 0.05), "2.0"), d)
  expect_equal(r$status, "ok"); expect_length(r$decision_probabilities, 0)
  expect_match(r$frequentist_decisions[[1]]$test, "Fisher exact")
  expect_match(paste(r$warnings, collapse = " "), "one-sided Fisher exact test")
  old <- run_configuration(env(list(alpha_test = 0.05, test = "chisq"), "1.2"), d)        # its decision rule was a Wald test
  expect_equal(old$status, "failed"); expect_match(old$error, "made before TEST_THEN_POOL 2.0")
  expect_match(run_configuration(env(list(alpha_test = 0.05), "1.2", list()), d)$error, "made before TEST_THEN_POOL 2.0")   # chi-square default
  expect_equal(run_configuration(env(list(alpha_test = 0.05, test = "chisq"), "1.2", list()), d)$status, "ok")   # same numbers
  expect_match(run_configuration(env(list(alpha_test = 0, test = "fisher"), "1.2", list()), d)$error, "made before TEST_THEN_POOL 2.0")   # 2.0 always pools at 0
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
    expect_match(r$warnings[2], "one-sided Fisher exact")
    expect_true(is.finite(r$estimates$risk_difference$interval$lower))   # still reported
  }
  expect_match(a$warnings[1], "treatment arm has 0 of 40"); expect_match(b$warnings[1], "treatment arm has 40 of 40")
  expect_match(a$warnings[1], "SE of p_treatment, risk_difference is not")              # the control rate is not named
  expect_match(c0$warnings[1], "SE of p_control, p_treatment, risk_difference is not")
  expect_equal(c0$borrowing$weight$value, 0)
  expect_match(c0$warnings[1], "control arm has 0 of 30 responders and the treatment arm has 0 of 40")
  # the current control at 0 is not a problem once pooled: the pooled control rate is not at a boundary
  p <- engine_test_then_pool(ds(5, 40, 0, 30, 1, 100), list(alpha_test = 0), est, ex, rules)
  expect_equal(p$borrowing$weight$value, 1); expect_false(any(grepl("Wald SE is 0", p$warnings)))
  n <- engine_test_then_pool(ds(12, 40, 9, 30, 27, 100), list(), est, ex)            # no edge, no rules: no warnings
  expect_length(n$warnings, 0)
})
