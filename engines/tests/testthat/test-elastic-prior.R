# ELASTIC_PRIOR 1.0 (41_engine_elastic_prior.R): the step elastic prior of Jiang, Nie & Yuan (2023), equation (5).

one_hist_bin <- function(x = 60, n = 200, xc = 9, nc = 30) example_dataset(hist = list(list(study_id = "H1", arm = "control", n = n, x = x)), xc = xc, nc = nc)
one_hist_cont <- function(mean = 10, sd = 4, n = 100, ctl = list(n = 30, mean = 10.4, sd = 4.2))
  cont_dataset(hist = list(list(study_id = "H1", arm = "control", n = n, mean = mean, sd = sd)), ctl = ctl)
bin_env <- function(method_id, params) list(config = list(config_id = "x", method_id = method_id, role = "primary", label = method_id, params = params),
                                            estimand = example_estimand(), execution = example_execution(), decision_rules = list(),
                                            data_hash = "sha256:test", config_hash = "sha256:test", method_version = "test")

test_that("binary T is the scaled Pearson chi-square and the threshold is the exact q0 quantile under agreement", {
  for (cs in list(c(60, 200, 9, 30), c(140, 200, 9, 30), c(5, 50, 0, 25), c(30, 40, 12, 60))) {
    expect_equal(elastic_T_binary(cs[1], cs[2], cs[3], cs[4]),
                 max(cs[2], cs[4])^(-1 / 4) * unname(suppressWarnings(stats::prop.test(c(cs[1], cs[3]), c(cs[2], cs[4]), correct = FALSE))$statistic), tolerance = 1e-12)
  }
  expect_identical(elastic_T_binary(0, 50, 0, 30), 0)
  # mirror-image current counts give the same statistic and the same decision (20/40 historical, 30 current controls)
  expect_identical(elastic_T_binary(20, 40, 10, 30), elastic_T_binary(20, 40, 20, 30))
  thr <- elastic_threshold_binary(20, 40, 30, 0.91)
  expect_identical(elastic_T_binary(20, 40, 10, 30) <= thr, elastic_T_binary(20, 40, 20, 30) <= thr)
  expect_identical(elastic_T_binary(44, 88, 15, 41), elastic_T_binary(44, 88, 26, 41))
  # distinct statistics stay distinct (no rounding): a large historical study
  expect_false(elastic_T_binary(41382, 86286, 60, 147) == elastic_T_binary(41382, 86286, 81, 147))
  thr <- elastic_threshold_binary(41382, 86286, 147, 0.91)
  acc <- which(vapply(0:147, function(x) elastic_T_binary(41382, 86286, x, 147), 0) <= thr) - 1
  expect_equal(acc, 61:81)
  for (cs in list(list(x = 60, n = 200, nc = 30, q0 = 0.91), list(x = 12, n = 40, nc = 60, q0 = 0.95), list(x = 5, n = 50, nc = 25, q0 = 0.8))) {
    thr <- elastic_threshold_binary(cs$x, cs$n, cs$nc, cs$q0)
    k <- 0:cs$nc; tk <- vapply(k, function(x) elastic_T_binary(cs$x, cs$n, x, cs$nc), 0); pk <- dbinom(k, cs$nc, cs$x / cs$n)
    expect_gte(sum(pk[tk <= thr]), cs$q0 - 1e-12); expect_lt(sum(pk[tk < thr]), cs$q0)   # the smallest t with P(T <= t) >= q0
    set.seed(5); xs <- rbinom(400000, cs$nc, cs$x / cs$n)
    expect_lt(abs(mean(vapply(xs, function(x) elastic_T_binary(cs$x, cs$n, x, cs$nc), 0) <= thr) - sum(pk[tk <= thr])), 4 * sqrt(0.25 / 400000))
  }
})

test_that("continuous T is the scaled two-sample t statistic and the threshold its t quantile", {
  h <- list(n = 100, mean = 10, sd = 4); cc <- list(n = 30, mean = 11.3, sd = 4.6)
  exact_sample <- function(n, m, s) { z <- scale(seq_len(n))[, 1]; m + s * z }
  tt <- stats::t.test(exact_sample(h$n, h$mean, h$sd), exact_sample(cc$n, cc$mean, cc$sd), var.equal = TRUE)
  expect_equal(elastic_T_normal(h, cc), max(h$n, cc$n)^(-1 / 4) * abs(unname(tt$statistic)), tolerance = 1e-12)
  # threshold: the q0 quantile with the historical sample fixed, as Zhenyu's T_distr (normal_optimized.R) simulates it
  for (cs in list(c(100, 30, 0.987), c(30, 30, 0.95), c(25, 60, 0.9), c(100, 200, 0.987))) {
    nh <- cs[1]; nc <- cs[2]; q0 <- cs[3]
    thr <- elastic_threshold_normal(nh, nc, q0)
    set.seed(7); R <- 100000; u0 <- 10; sig0 <- 4
    xc <- matrix(rnorm(R * nc, u0, sig0), R)
    sp <- sqrt(((nh - 1) * sig0^2 + (nc - 1) * apply(xc, 1, var)) / (nh + nc - 2))
    Ts <- max(nh, nc)^(-1 / 4) * abs(u0 - rowMeans(xc)) / (sp * sqrt(1 / nh + 1 / nc))
    expect_lt(abs(mean(Ts <= thr) - q0), 4 * sqrt(q0 * (1 - q0) / R))
  }
})

test_that("ELASTIC_PRIOR is PP_FIXED with a0 = 1 under agreement and a0 = 0 under conflict", {
  agree <- one_hist_bin(); conflict <- one_hist_bin(x = 140)
  for (ds in list(agree, conflict)) {
    el <- run_configuration(bin_env("ELASTIC_PRIOR", list(q0 = 0.91)), ds)
    expect_identical(el$status, "ok")
    g <- el$borrowing$weight$value
    pp <- run_configuration(bin_env("PP_FIXED", list(a0 = g)), ds)
    expect_equal(el$estimates, pp$estimates)
    expect_equal(el$borrowing$prior_ess, pp$borrowing$prior_ess)
    expect_equal(el$borrowing$conflict_diagnostics$prior_ess_paper, g * 200)
  }
  expect_equal(run_configuration(bin_env("ELASTIC_PRIOR", list(q0 = 0.91)), agree)$borrowing$weight$value, 1)
  expect_equal(run_configuration(bin_env("ELASTIC_PRIOR", list(q0 = 0.91)), conflict)$borrowing$weight$value, 0)
  # continuous
  ca <- one_hist_cont(); cf <- one_hist_cont(ctl = list(n = 30, mean = 14, sd = 4.2))
  for (ds in list(ca, cf)) {
    el <- run_configuration(cont_env("ELASTIC_PRIOR", list(q0 = 0.987)), ds)
    expect_identical(el$status, "ok")
    pp <- run_configuration(cont_env("PP_FIXED", list(a0 = el$borrowing$weight$value)), ds)
    expect_equal(el$estimates, pp$estimates)
  }
  expect_equal(run_configuration(cont_env("ELASTIC_PRIOR", list(q0 = 0.987)), ca)$borrowing$weight$value, 1)
  expect_equal(run_configuration(cont_env("ELASTIC_PRIOR", list(q0 = 0.987)), cf)$borrowing$weight$value, 0)
  # a larger q0 borrows under a larger difference
  mid <- one_hist_cont(ctl = list(n = 30, mean = 12.2, sd = 4.2))
  expect_equal(run_configuration(cont_env("ELASTIC_PRIOR", list(q0 = 0.6)), mid)$borrowing$weight$value, 0)
  expect_equal(run_configuration(cont_env("ELASTIC_PRIOR", list(q0 = 0.999)), mid)$borrowing$weight$value, 1)
})

test_that("ELASTIC_PRIOR refuses what it does not do", {
  expect_match(run_configuration(bin_env("ELASTIC_PRIOR", list()), one_hist_bin())$error, "q0")
  expect_match(run_configuration(bin_env("ELASTIC_PRIOR", list(q0 = 1)), one_hist_bin())$error, "between 0 and 1")
  expect_match(run_configuration(bin_env("ELASTIC_PRIOR", list(q0 = 0.9)), example_dataset())$error, "exactly one historical study")
  expect_match(run_configuration(surv_env("ELASTIC_PRIOR", list(q0 = 0.9)), surv_dataset())$error, "survival")
})
