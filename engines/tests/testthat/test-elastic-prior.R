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
  # exact ties merge, near values stay apart: the decision for x_c, through the engine's table
  decide <- function(xh, nh, nc, q0) { tab <- elastic_binary_table(xh, nh, nc); thr <- elastic_threshold_binary(xh, nh, nc, q0, tab)
                                       tab$group <= attr(thr, "group") }
  d1 <- decide(20, 40, 30, 0.91); expect_identical(d1[10 + 1], d1[20 + 1])                 # mirror counts
  t2 <- elastic_binary_table(44, 88, 41)
  expect_identical(t2$group[15 + 1], t2$group[26 + 1])
  t3 <- elastic_binary_table(18, 90, 36)                                                    # 3 and 12 of 36: chi-square 2.52 both
  expect_identical(t3$group[3 + 1], t3$group[12 + 1]); expect_identical(t3$T[3 + 1], t3$T[12 + 1])
  d3 <- decide(18, 90, 36, 0.91); expect_identical(d3[3 + 1], d3[12 + 1])
  t4 <- elastic_binary_table(41382, 86286, 147)                                             # distinct, 13th digit apart
  expect_false(t4$group[60 + 1] == t4$group[81 + 1])
  expect_equal(which(decide(41382, 86286, 147, 0.91)) - 1, 61:81)
  t5 <- elastic_binary_table(414, 115506, 834)                                              # 0 and 6 of 834 tie exactly (2484)
  expect_identical(t5$group[0 + 1], t5$group[6 + 1])
  d5 <- decide(414, 115506, 834, 0.91); expect_identical(d5[0 + 1], d5[6 + 1])
  expect_identical(elastic_bigmul(elastic_limbs(2^52 + 1), elastic_limbs(2^52 + 3)),
                   elastic_bigmul(elastic_limbs(2^52 + 3), elastic_limbs(2^52 + 1)))
  expect_equal(elastic_bigcmp(elastic_bigmul(elastic_limbs(2^52 + 1), elastic_limbs(2^52 + 3)),
                              elastic_bigmul(elastic_limbs(2^52 + 2), elastic_limbs(2^52 + 2))), -1)   # (m-1)(m+1) < m^2
  # the threshold group: cumulative probability reaches q0 there and not before
  for (cs in list(list(x = 60, n = 200, nc = 30, q0 = 0.91), list(x = 12, n = 40, nc = 60, q0 = 0.95), list(x = 5, n = 50, nc = 25, q0 = 0.8))) {
    tab <- elastic_binary_table(cs$x, cs$n, cs$nc); thr <- elastic_threshold_binary(cs$x, cs$n, cs$nc, cs$q0, tab)
    gq <- attr(thr, "group")
    expect_gte(sum(tab$prob[tab$group <= gq]), cs$q0 - 1e-12); expect_lt(sum(tab$prob[tab$group < gq]), cs$q0)
    set.seed(5); xs <- rbinom(400000, cs$nc, cs$x / cs$n)
    expect_lt(abs(mean(tab$group[xs + 1] <= gq) - sum(tab$prob[tab$group <= gq])), 4 * sqrt(0.25 / 400000))
  }
})

test_that("continuous T is the scaled two-sample t statistic and the threshold its quantile with the history fixed", {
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
    pp <- run_configuration(bin_env("PP_FIXED", list(a0 = g, engine = "analytic")), ds)   # PP_FIXED 2.0: the analytic engine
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
    pp <- run_configuration(cont_env("PP_FIXED", list(a0 = el$borrowing$weight$value, engine = "analytic")), ds)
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
  # survival (42_engine_elastic_survival.R, test-elastic-survival.R): one study, and its records, are needed
  expect_match(run_configuration(surv_env("ELASTIC_PRIOR", list(q0 = 0.9)), surv_dataset())$error, "exactly one historical study")
  expect_match(run_configuration(surv_env("ELASTIC_PRIOR", list(q0 = 0.9)), surv_dataset(hist = list(list(r = c(20, 14, 12), E = c(400, 340, 520)))))$error, "participant records")
})

test_that("ELASTIC_PRIOR binary: the threshold group reaches q0 itself, not a value just below it", {
  # 245999/251868 historical responders, 4 current controls: the smallest statistic's probability is 0.9099999999992,
  # below q0 = 0.91, so the threshold is the next group and the 3 responders' table is not excluded from borrowing
  tab <- elastic_binary_table(245999, 251868, 4)
  pg <- rowsum(tab$prob, tab$group, reorder = TRUE)[, 1]
  expect_lt(pg[1], 0.91); expect_gt(0.91 - pg[1], 1e-13)
  expect_identical(attr(elastic_threshold_binary(245999, 251868, 4, 0.91), "group"), 2L)
  expect_identical(attr(elastic_threshold_binary(245999, 251868, 4, pg[[1]]), "group"), 1L)
  # an exact cumulative equal to q0 still counts: historical rate 1/2, two controls, P(central count) = 1/2
  expect_identical(attr(elastic_threshold_binary(1, 2, 2, 0.5), "group"), 1L)
  expect_identical(attr(elastic_threshold_binary(1, 2, 2, 0.5001), "group"), 2L)
  # many groups: the slack follows the probabilities summed so far, not the number of groups (37/1275452, 3251 controls:
  # the first group's probability is 0.9099999999978, so q0 = 0.91 needs the second)
  pg2 <- rowsum(elastic_binary_table(37, 1275452, 3251)$prob, elastic_binary_table(37, 1275452, 3251)$group, reorder = TRUE)[, 1]
  expect_lt(pg2[[1]], 0.91)
  expect_identical(attr(elastic_threshold_binary(37, 1275452, 3251, 0.91), "group"), 2L)
  # a historical rate near 1: the probabilities come from the failure count, so the first group's 0.91000000000005
  # (exact) is not rounded below q0 = 0.91; both orientations agree
  expect_identical(attr(elastic_threshold_binary(2226823, 2226925, 2059, 0.91), "group"), 1L)
  expect_identical(attr(elastic_threshold_binary(102, 2226925, 2059, 0.91), "group"), 1L)
})
