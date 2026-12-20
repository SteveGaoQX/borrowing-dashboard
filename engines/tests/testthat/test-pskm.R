# PSKM (33_engine_pskm.R) against the authors' package psrwe with the paper's simple jackknife, the no-borrowing
# degenerate case against survival::survfit / survdiff, the tests and the input rejections. docs/design/PSKM.md.
skip_if_not_installed("psrwe")
suppressPackageStartupMessages({ library(psrwe); library(survival) })

pskm_dataset <- function() {
  p <- file.path(normalizePath(file.path(root, "..", "examples", "datasets")), "synthetic_pskm_v1.json")
  ds <- read_json_file(p); attr(ds, "base_dir") <- dirname(p); ds
}
pskm_env <- function(A = 40, tau = 12, n_strata = 5, sides = "one_sided", rules = list(), estimand = surv_estimand(log_hr = FALSE))
  list(config = list(config_id = "pskm", method_id = "PSKM", role = "primary", label = "PSKM",
                     params = list(total_borrow = A, tau = tau, n_strata = n_strata, test_sides = sides)),
       estimand = estimand, execution = list(seed = 7, n_draws = 20000, credible_level = 0.95), decision_rules = rules,
       data_hash = "sha256:test", config_hash = "sha256:test", method_version = "1.0")
pskm_modified <- function(edit_records = identity, edit_dataset = identity) {
  ds <- pskm_dataset(); df <- read_participant_level(ds)
  dir <- tempfile("pskm"); dir.create(dir)
  utils::write.csv(edit_records(df), file.path(dir, "p.csv"), row.names = FALSE)
  ds$participant_level$path <- "p.csv"; ds <- edit_dataset(ds); attr(ds, "base_dir") <- dir; ds
}
test_of <- function(r, name) Filter(function(t) identical(t$statistic, name), r$survival$tests)[[1]]

test_that("estimates and jackknife SEs equal psrwe_survkm / survrmst / survlrk with stderr_method sjk", {
  ds <- pskm_dataset()
  af <- pskm_frame(ds)
  for (case in list(list(A = 64, tau = 12, K = 5), list(A = 0, tau = 6, K = 5), list(A = 120, tau = 18, K = 3))) {
    r <- run_configuration(pskm_env(case$A, case$tau, case$K), ds)
    expect_equal(r$status, "ok", info = paste(unlist(case), collapse = " "))
    set.seed(7)
    ps <- psrwe_est(af$frame, v_covs = af$covariates, v_grp = "grp", cur_grp_level = 1, v_arm = "arm", ctl_arm_level = "control",
                    ps_method = "logistic", nstrata = case$K, trim_ab = "both", stra_ctl_only = FALSE)
    bor <- psrwe_borrow(ps, total_borrow = case$A, method = "distance")
    at <- function(f) { o <- f(bor, pred_tp = case$tau, v_time = "time", v_event = "event", stderr_method = "sjk")$Effect$Overall_Estimate
                        o[abs(o$T - case$tau) < 1e-9, ] }
    k <- at(psrwe_survkm); m <- at(psrwe_survrmst); l <- at(psrwe_survlrk)
    expect_equal(r$estimates$survival_difference$estimate, k$Mean, tolerance = 1e-10)
    expect_equal(r$estimates$survival_difference$se, k$StdErr, tolerance = 1e-9)
    expect_equal(r$estimates$rmst_difference$estimate, m$Mean, tolerance = 1e-10)
    expect_equal(r$estimates$rmst_difference$se, m$StdErr, tolerance = 1e-9)
    expect_equal(test_of(r, "logrank")$estimate, l$Mean, tolerance = 1e-10)
    expect_equal(test_of(r, "logrank")$se, l$StdErr, tolerance = 1e-9)
    expect_equal(r$borrowing$weight$value, sum(bor$Borrow$N_Borrow), tolerance = 1e-12)
    # each difference is treatment minus control (same stratum weights for the arms)
    expect_equal(r$estimates$rmst_difference$estimate, r$estimates$rmst_treatment$estimate - r$estimates$rmst_control$estimate, tolerance = 1e-12)
    expect_equal(r$estimates$survival_difference$estimate, r$estimates$survival_treatment$estimate - r$estimates$survival_control$estimate, tolerance = 1e-12)
  }
})

test_that("strata are cut on all current participants (both arms), as in the paper", {
  r <- run_configuration(pskm_env(64, 12, 5), pskm_dataset())
  st <- r$borrowing$ps_diagnostics$strata
  n_cur <- vapply(st, function(s) s$n_current_control + s$n_current_treatment, numeric(1))
  expect_lte(max(n_cur) - min(n_cur), 1)                  # 200 current participants in 5 strata of 40
  expect_match(r$borrowing$ps_diagnostics$stratification, "all current participants")
})

test_that("A = 0 with one stratum is the plain Kaplan-Meier, RMST and log-rank analysis of the current trial", {
  ds <- pskm_dataset(); fr <- pskm_frame(ds)$frame; cur <- fr[fr$grp == 1, ]
  tau <- 12
  r <- run_configuration(pskm_env(0, tau, 1), ds)
  expect_equal(r$status, "ok")
  fit <- survfit(Surv(time, event) ~ arm, data = cur)
  s <- summary(fit, times = tau)
  sv <- setNames(s$surv, sub("arm=", "", as.character(s$strata)))
  expect_equal(r$estimates$survival_control$estimate, sv[["control"]], tolerance = 1e-12)
  expect_equal(r$estimates$survival_treatment$estimate, sv[["treatment"]], tolerance = 1e-12)
  rm <- summary(fit, rmean = tau)$table[, "rmean"]
  expect_equal(r$estimates$rmst_control$estimate, unname(rm["arm=control"]), tolerance = 1e-10)
  expect_equal(r$estimates$rmst_treatment$estimate, unname(rm["arm=treatment"]), tolerance = 1e-10)
  cens <- transform(cur, event = ifelse(time > tau, 0L, event), time = pmin(time, tau))
  sd <- survdiff(Surv(time, event) ~ arm, data = cens)
  expect_equal(test_of(r, "logrank")$estimate, unname(sd$obs[2] - sd$exp[2]), tolerance = 1e-10)   # treated arm O - E
  expect_equal(r$borrowing$weight$value, 0)
})

test_that("tests: one-sided at 0.025 by default, two-sided at 0.05; log-rank favourable when negative; rules", {
  rules <- list(list(name = "rmst_superiority", quantity = "rmst_difference", direction = "greater", threshold = 0, probability = 0.975),
                list(name = "hazard_reduction", quantity = "log_hr", direction = "less", threshold = 0))
  r1 <- run_configuration(pskm_env(64, 12, rules = rules), pskm_dataset())
  r2 <- run_configuration(pskm_env(64, 12, sides = "two_sided", rules = rules), pskm_dataset())
  for (nm in c("rmst_difference", "survival_difference", "logrank")) {
    a <- test_of(r1, nm); b <- test_of(r2, nm)
    expect_equal(a$z, b$z)
    sgn <- if (nm == "logrank") -1 else 1
    expect_equal(a$p_value, pnorm(sgn * a$z, lower.tail = FALSE))
    expect_equal(b$p_value, 2 * pnorm(-abs(b$z)))
    expect_equal(c(a$sides, a$alpha, b$sides, b$alpha), c("one-sided", "0.025", "two-sided", "0.05"))
    expect_equal(a$rejects, sgn * a$z > qnorm(0.975)); expect_equal(b$rejects, abs(b$z) > qnorm(0.975))
  }
  expect_equal(test_of(r1, "logrank")$favourable_direction, "negative")
  expect_length(r1$frequentist_decisions, 1)                  # log_hr is not estimated
  d <- r1$frequentist_decisions[[1]]
  expect_equal(d$quantity, "rmst_difference")
  expect_equal(d$p_value, test_of(r1, "rmst_difference")$p_value)
  expect_equal(r2$frequentist_decisions[[1]]$sides, "two-sided")
  expect_true(any(grepl("log_hr: PSKM does not estimate it", r1$warnings)))
  expect_length(r1$decision_probabilities, 0)
  expect_false(r1$survival$log_hr$computed)
  expect_equal(r1$survival$t_star, 12)
})

test_that("tau is required, positive and within the current follow-up; a different estimand t* is flagged", {
  ds <- pskm_dataset()
  env <- pskm_env(); env$config$params$tau <- NULL
  expect_match(run_configuration(env, ds)$error, "requires params\\$tau.*no default")
  expect_match(run_configuration(pskm_env(tau = 0), ds)$error, "tau must be a number > 0")
  expect_match(run_configuration(pskm_env(tau = 40), ds)$error, "beyond the follow-up of the current trial")
  r <- run_configuration(pskm_env(tau = 12, estimand = surv_estimand(t_star = 18, log_hr = FALSE)), ds)
  expect_true(any(grepl("t\\* = 18 \\(plan", r$warnings)))
  r <- run_configuration(pskm_env(tau = 12), ds)                     # no t* in the plan: the default t* differs too
  expect_true(any(grepl("at t\\* = 27.6378[0-9]* \\(default", r$warnings)))
  r <- run_configuration(pskm_env(tau = 12, estimand = surv_estimand(t_star = 12, log_hr = FALSE)), ds)
  expect_false(any(grepl("different time point", r$warnings)))
})

test_that("rejects data PSKM cannot use and parameters outside their range", {
  no_cov <- pskm_modified(edit_dataset = function(ds) { ds$participant_level$columns$covariates <- NULL; ds })
  expect_match(run_configuration(pskm_env(), no_cov)$error, "needs at least one covariate")
  agg <- pskm_modified(edit_dataset = function(ds) { ds$historical[[1]]$format <- "interval_summary"; ds })
  expect_match(run_configuration(pskm_env(), agg)$error, "every external study as participant-level records")
  miss <- pskm_modified(edit_records = function(df) { df$age_std[3] <- NA; df })
  expect_match(run_configuration(pskm_env(), miss)$error, "covariate 'age_std' has 1 missing")
  short <- pskm_modified(edit_records = function(df) df[-1, ])
  expect_match(run_configuration(pskm_env(), short)$error, "current treatment has 119 records")
  expect_match(run_configuration(pskm_env(A = -1), pskm_dataset())$error, "total_borrow must be a number >= 0")
  expect_match(run_configuration(pskm_env(sides = "both"), pskm_dataset())$error, "test_sides must be")
})

test_that("edge cases: tau before the first event, too few external controls, missing n, small strata", {
  rule <- list(list(name = "rmst_superiority", quantity = "rmst_difference", direction = "greater", threshold = 0, probability = 0.975))
  r <- run_configuration(pskm_env(64, 0.001, rules = rule), pskm_dataset())  # no event before tau: estimates exist, no test
  expect_equal(r$status, "ok")
  expect_equal(r$estimates$rmst_difference$se, 0)
  for (t in r$survival$tests) { expect_null(t$p_value); expect_false(t$rejects); expect_match(t$note, "not tested") }
  expect_length(r$frequentist_decisions, 0)
  expect_true(any(grepl("jackknife SE is 0", r$warnings)))
  few <- pskm_modified(edit_records = function(df) df[df$source == "current" | cumsum(df$source == "historical") <= 20, ],
                       edit_dataset = function(ds) { ds$historical[[1]]$n <- 20; ds })
  expect_match(run_configuration(pskm_env(A = 10), few)$error, "no stratum has at least 10 retained external controls")
  r0 <- run_configuration(pskm_env(A = 0), few)                               # A = 0 needs no overlap
  expect_equal(r0$status, "ok"); expect_equal(r0$borrowing$weight$value, 0)
  st0 <- r0$borrowing$ps_diagnostics$strata                             # defined per-stratum diagnostics, all zero
  expect_true(length(st0) > 0)
  for (k in st0) { expect_equal(k$n_borrow, 0); expect_equal(k$lambda, 0); expect_true(is.finite(k$proportion)) }
  far <- pskm_modified(edit_records = function(df) {                         # all but one external control outside the PS range
    h <- which(df$source == "historical"); df$age_std[h[-1]] <- 40; df })
  expect_match(run_configuration(pskm_env(A = 10, n_strata = 1), far)$error, "1 external control is left")
  rf <- run_configuration(pskm_env(A = 0, n_strata = 1), far)
  expect_equal(rf$status, "ok"); expect_equal(rf$borrowing$weight$value, 0)
  expect_true(any(grepl("run without borrowing", rf$warnings)))
  expect_equal(rf$borrowing$ps_diagnostics$trimming$n_retained, 1)
  expect_false(rf$borrowing$ps_diagnostics$overlap_measured)
  expect_equal(rf$borrowing$ps_diagnostics$strata[[1]]$n_external, 1)
  expect_length(rf$borrowing$ps_diagnostics$smd$rows, 3)
  expect_true(is.finite(rf$borrowing$ps_diagnostics$strata[[1]]$ps_lower) && is.finite(rf$borrowing$ps_diagnostics$strata[[1]]$ps_upper))
  expect_true(is.finite(rf$borrowing$ps_diagnostics$smd$rows[[1]]$before))
  expect_equal(sum(unlist(rf$borrowing$ps_diagnostics$ps_histogram$external_trimmed)), rf$borrowing$ps_diagnostics$trimming$n_trimmed)
  expect_equal(pskm_num(11.999999999), "11.999999999"); expect_equal(pskm_num(12), "12")
  clash <- pskm_modified(edit_dataset = function(ds) { ds$participant_level$columns$covariates <- list("age_std", "time"); ds })
  expect_match(run_configuration(pskm_env(), clash)$error, "covariate time is also a record column")
  no_n <- pskm_modified(edit_dataset = function(ds) { ds$historical[[1]]$n <- NULL; ds })
  expect_match(run_configuration(pskm_env(), no_n)$error, "has no n")
  d <- data.frame(`_strata_` = factor(c(1, 1, 1, 1, 2, 2, 2)), `_grp_` = 1, `_arm_` = c(0, 0, 1, 1, 0, 1, 1), check.names = FALSE)
  expect_error(pskm_check_strata(d, 2), "stratum 2 has fewer than 2 current controls")
  expect_invisible(pskm_check_strata(d[1:4, ], 1))
})

test_that("PSKM runs on a survival endpoint only", {
  r <- run_configuration(pskm_env(), example_dataset())
  expect_equal(r$status, "failed")
  expect_match(r$error, "survival endpoint only")
})

test_that("a risk set used up by tied deaths gives survival exactly 0 and a jackknife SE of exactly 0", {
  # one stratum: 10 current controls and 14 retained external controls (A = 4), all dying at tau; treated alive past tau
  pd <- data.frame(`_strata_` = factor(rep(1, 34)), `_grp_` = c(rep(1, 20), rep(0, 14)), `_arm_` = c(rep(0, 10), rep(1, 10), rep(0, 14)),
                   time = c(rep(5, 10), rep(8, 10), rep(5, 14)), event = c(rep(1, 10), rep(0, 10), rep(1, 14)), check.names = FALSE)
  e <- pskm_estimates(pd, 4, 5)
  expect_identical(unname(e$estimate[["sc"]]), 0)
  expect_identical(unname(e$se[["sc"]]), 0)
  expect_identical(unname(e$se[["km"]]), 0)
  # an arm with no death at a time keeps a factor of exactly 1: 10 current + 20 external controls (A = 4), all censored
  # at tau, treated all dying at tau; the control curve stays exactly 1, so its SE and the survival difference's SE are 0
  pd2 <- data.frame(`_strata_` = factor(rep(1, 40)), `_grp_` = c(rep(1, 20), rep(0, 20)), `_arm_` = c(rep(0, 10), rep(1, 10), rep(0, 20)),
                    time = rep(5, 40), event = c(rep(0, 10), rep(1, 10), rep(0, 20)), check.names = FALSE)
  e2 <- pskm_estimates(pd2, 4, 5)
  expect_identical(unname(e2$estimate[["sc"]]), 1)
  expect_identical(unname(e2$se[["sc"]]), 0)
  expect_identical(unname(e2$se[["km"]]), 0)
  # censored at the same time as the deaths stay in the curve: half the risk set dies, survival exactly 0.5
  s <- pskm_stratum(rep(5, 4), c(1, 1, 0, 0), rep(1, 4), 8, 0, 6)
  expect_equal(unname(s[["sc"]]), 0.5)
})

test_that("follow-up: the control curve counts the borrowed external controls; a stretch they carry alone is named", {
  r <- run_configuration(pskm_env(A = 64, tau = 19), pskm_dataset())
  expect_equal(r$status, "ok")
  expect_false(any(grepl("stratum 1: an arm is followed only", r$warnings)))
  expect_true(any(grepl("stratum 1: the last current control is at 17.2482; from there to 19 the control curve rests on the borrowed external controls only", r$warnings, fixed = TRUE)))
})
