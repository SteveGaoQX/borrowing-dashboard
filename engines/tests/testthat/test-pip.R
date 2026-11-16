# PIP (Egidi, Pauli & Torelli 2022; review row B12): engines/R/29_engine_pip.R.
# Expected values from codebase/methods/B12_pip/runs/1-4 (exact rule, Steve's smoke test 2026-10-20) and independent
# recomputations: a numerical-integration prior predictive (binary) and the authors' closed form (continuous).

pip_env <- function(ds, params = list(), estimand = example_estimand(), rules = list())
  list(config = list(config_id = "pip", method_id = "PIP", role = "primary", label = "PIP", params = params),
       estimand = estimand, execution = example_execution(seed = 7, n_draws = 40000), decision_rules = rules,
       data_hash = "sha256:test", config_hash = "sha256:test", method_version = "test")
one_hist <- function(x, n) list(list(study_id = "H1", arm = "control", n = n, x = x))

test_that("binary: runs/1 and runs/2 (13/30 and 24/30 against 20/80) give psi 0 and 0.24", {
  est <- example_estimand(); ex <- example_execution()
  r13 <- engine_pip(example_dataset(hist = one_hist(20, 80), xc = 13, nc = 30), list(), est, ex)
  r24 <- engine_pip(example_dataset(hist = one_hist(20, 80), xc = 24, nc = 30), list(), est, ex)
  expect_equal(r13$borrowing$conflict_diagnostics$psi, 0)
  expect_equal(r24$borrowing$conflict_diagnostics$psi, 0.24)
  expect_equal(r24$borrowing$weight$value, 0.76); expect_equal(r24$borrowing$weight$definition, "pip_informative_weight")
  d <- r24$borrowing$conflict_diagnostics
  expect_lt(d$p_value_one_step_below, 0.05); expect_gte(d$p_value_at_psi, 0.05)
})

test_that("binary: the p-value equals an independent numerical-integration prior predictive", {
  pmf_numint <- function(n, inf, weak, psi) {
    dens <- function(u) (1 - psi) * dbeta(u, inf[1], inf[2]) + psi * dbeta(u, weak[1], weak[2])
    vapply(0:n, function(k) integrate(function(u) dbinom(k, n, u) * dens(u), 0, 1, rel.tol = 1e-12)$value, numeric(1))
  }
  for (case in list(c(13, 0), c(24, 0.22), c(24, 0.24), c(5, 0.1), c(20, 0.5), c(2, 0.3))) {
    m <- pmf_numint(30, c(21, 61), c(1, 1), case[2])
    ref <- sum(m[m <= m[case[1] + 1] * (1 + 1e-9)])
    expect_equal(pip_pvalue_binary(case[1], 30, c(21, 61), c(1, 1), case[2]), ref, tolerance = 1e-8)
  }
})

test_that("binary: psi = 0 is full pooling and psi = 1 is no borrowing (exact control posterior)", {
  est <- example_estimand(); ex <- example_execution()
  ds <- example_dataset(hist = one_hist(20, 80), xc = 13, nc = 30)
  full <- engine_pip(ds, list(psi_step = 0.5, alpha = 1e-12), est, ex)                     # psi = 0 passes any tiny alpha
  pool <- engine_pp_fixed_analytic(ds, list(a0 = 1), est, ex)
  expect_equal(full$borrowing$conflict_diagnostics$psi, 0)
  expect_equal(full$estimates$p_control$mean, pool$estimates$p_control$mean, tolerance = 1e-10)
  expect_equal(full$estimates$p_control$sd, pool$estimates$p_control$sd, tolerance = 1e-10)
  conf <- example_dataset(hist = one_hist(16, 80), xc = 30, nc = 30)                     # 20% vs 100%: nothing passes a strict alpha
  none <- engine_pip(conf, list(psi_step = 0.5, alpha = 0.999), est, ex)
  nb <- engine_pp_fixed_analytic(conf, list(a0 = 0), est, ex)
  expect_equal(none$borrowing$conflict_diagnostics$psi, 1)
  expect_equal(none$estimates$p_control$mean, nb$estimates$p_control$mean, tolerance = 1e-10)
  expect_equal(none$estimates$p_control$interval$lower, nb$estimates$p_control$interval$lower, tolerance = 1e-8)
})

test_that("binary: psi rises with conflict and p(psi) is non-decreasing in psi", {
  est <- example_estimand(); ex <- example_execution()
  psi <- vapply(c(13, 18, 22, 24, 26), function(x)
    engine_pip(example_dataset(hist = one_hist(20, 80), xc = x, nc = 30), list(), est, ex)$borrowing$conflict_diagnostics$psi, numeric(1))
  expect_true(all(diff(psi) >= 0)); expect_gt(psi[5], psi[1])
  mono <- vapply(0:30, function(x) all(diff(vapply(seq(0, 1, by = 0.02), function(s) pip_pvalue_binary(x, 30, c(21, 61), c(1, 1), s), 0)) >= -1e-12), TRUE)
  expect_true(all(mono))
})

test_that("binary: several historical studies are pooled into the informative component; bad inputs are rejected", {
  est <- example_estimand(); ex <- example_execution()
  two <- example_dataset(hist = list(list(study_id = "H1", arm = "control", n = 50, x = 12), list(study_id = "H2", arm = "control", n = 30, x = 8)), xc = 24, nc = 30)
  r <- engine_pip(two, list(), est, ex)
  expect_equal(r$borrowing$conflict_diagnostics$psi, 0.24)                               # 20/80 pooled, as runs/2
  expect_equal(r$borrowing$control_prior_mixture[[1]][c("a", "b")], list(a = 21, b = 61))
  expect_error(engine_pip(two, list(alpha = 1.5), est, ex), "alpha")
  expect_error(engine_pip(two, list(psi_step = 0), est, ex), "psi_step")
  expect_error(engine_pip(example_dataset(hist = list()), list(), est, ex), "at least one historical")
})

test_that("binary through the dispatcher: schema blocks, comparison block, decision probabilities", {
  rules <- list(list(name = "sup", quantity = "risk_difference", direction = "greater", threshold = 0, probability = 0.975))
  res <- run_configuration(pip_env(example_dataset(hist = one_hist(20, 80), xc = 24, nc = 30, xt = 26, nt = 30), rules = rules),
                           example_dataset(hist = one_hist(20, 80), xc = 24, nc = 30, xt = 26, nt = 30))
  expect_equal(res$status, "ok")
  expect_true(!is.null(res$borrowing$comparison))
  # P(p_t > p_c) = 0.7461 by numerical integration over the exact posterior mixture (code/exact/check_pip_exact.R);
  # 40,000 draws give a Monte Carlo SE of about 0.002
  expect_lt(abs(res$decision_probabilities[[1]]$posterior_probability - 0.7461), 0.01)
})

test_that("continuous: the p-value equals the authors' closed form when both components share a centre (runs/4)", {
  # authors' setting: theta0 0, informative SD 4, weak SD 400, data SD 1, n 100, mean 1.2
  auth <- function(psi) 2 * (1 - psi * pnorm(1.2 / sqrt(400^2 + 1 / 100)) - (1 - psi) * pnorm(1.2 / sqrt(4^2 + 1 / 100)))
  g <- seq(0, 1, by = 0.01)
  ours <- vapply(g, function(s) pip_pvalue_normal(1.2, 0.1, c(0, 4), c(0, 400), s), numeric(1))
  expect_lt(max(abs(ours - vapply(g, auth, numeric(1)))), 1e-10)
})

test_that("continuous: runs/3 setting gives psi 0.05; psi limits equal FULL_POOL and NO_BORROW", {
  # history N(0.5, 0.3^2) as one arm of n 100, sd 3; weak N(0, 100^2) as the control vague prior; current mean 2.0, n 50, sd 3
  ds <- cont_dataset(hist = list(list(study_id = "H1", arm = "control", n = 100, mean = 0.5, sd = 3)),
                     ctl = list(n = 50, mean = 2.0, sd = 3))
  est <- cont_estimand(c_mean = 0, c_sd = 100); ex <- example_execution()
  r <- engine_pip(ds, list(), est, ex)
  expect_equal(r$borrowing$conflict_diagnostics$psi, 0.05)
  full <- engine_pip(ds, list(psi_step = 0.5, alpha = 1e-12), est, ex)
  pool <- engine_pp_fixed_normal(ds, list(a0 = 1), est, ex)
  expect_equal(full$estimates$mean_control$mean, pool$estimates$mean_control$mean, tolerance = 1e-10)
  expect_equal(full$estimates$mean_control$sd, pool$estimates$mean_control$sd, tolerance = 1e-10)
  far <- cont_dataset(hist = list(list(study_id = "H1", arm = "control", n = 100, mean = 0.5, sd = 3)), ctl = list(n = 50, mean = 8, sd = 3))
  none <- engine_pip(far, list(psi_step = 0.5, alpha = 0.999), est, ex)
  nb <- engine_pp_fixed_normal(far, list(a0 = 0), est, ex)
  expect_equal(none$borrowing$conflict_diagnostics$psi, 1)
  expect_equal(none$estimates$mean_control$mean, nb$estimates$mean_control$mean, tolerance = 1e-10)
  res <- run_configuration(cont_env("PIP", estimand = est), ds)
  expect_equal(res$status, "ok"); expect_true(!is.null(res$borrowing$comparison))
})
