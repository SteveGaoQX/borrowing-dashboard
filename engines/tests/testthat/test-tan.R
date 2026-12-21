# TAN_TWO_STEP (37_engine_tan.R): the engine is wiring around TAN_method() in
# codebase/methods/B9_tan_two_step/code/TAN_method.R, which its smoke test checks against two coxph fits written out
# independently. Here: the engine gives exactly what TAN_method() gives on the same records, refuses what it cannot run,
# and fills the result schema.

tan_ready <- function() all(vapply(c("survival", "dplyr"), requireNamespace, logical(1), quietly = TRUE))
TAN_SKIP <- "survival / dplyr not installed"
tan_ds <- function() {
  p <- file.path(Sys.getenv("BORROWENGINES_ROOT"), "..", "examples", "datasets", "synthetic_pskm_v1.json")
  ds <- read_json_file(p); attr(ds, "base_dir") <- dirname(p); ds
}
tan_cfg <- function(params = list(), estimand = list(t_star = 12), rules = list())
  list(config = list(config_id = "tan", method_id = "TAN_TWO_STEP", role = "comparator", label = "Tan", params = params),
       estimand = estimand, execution = list(seed = 7, n_draws = 1000, credible_level = 0.95), decision_rules = rules,
       data_hash = "sha256:test", config_hash = "sha256:test", method_version = "1.0")
# the records as TAN_method() takes them, built here independently of the engine
tan_direct <- function(ds, c, tau) tan_direct_df(read_participant_level(ds), c, tau)
tan_direct_df <- function(df, c, tau) {
  att <- c("package:dplyr", "package:survival") %in% search()   # TAN_method.R attaches them; detached again below
  on.exit(for (p in c("package:dplyr", "package:survival")[!att]) if (p %in% search()) detach(p, character.only = TRUE))
  d <- data.frame(time = df$time, event = df$event, Z = as.integer(df$source == "current" & df$arm == "treatment"),
                  E = as.integer(df$source == "historical"))
  e <- new.env()
  suppressPackageStartupMessages(sys.source(file.path(Sys.getenv("BORROWENGINES_ROOT"), "..", "codebase", "methods", "B9_tan_two_step", "code", "TAN_method.R"), envir = e))
  e$TAN_method(d, c_adj_TAN = c, rmst_tau = tau, power_eta = 0.975)
}

test_that("TAN_TWO_STEP gives exactly what TAN_method() gives on the same records", {
  skip_if_not(tan_ready(), TAN_SKIP)
  ds <- tan_ds()
  for (cc in c(8.25, 0, 30)) {
    ref <- tan_direct(ds, cc, 12)
    r <- run_configuration(tan_cfg(list(c = cc), rules = list(list(name = "sup", quantity = "log_hr", direction = "less", threshold = 0))), ds)
    expect_equal(r$status, "ok")
    expect_identical(r$estimates$log_hr$estimate, unname(ref$estimate_mean))
    expect_identical(r$estimates$log_hr$se, unname(ref$estimate_se))
    expect_identical(r$borrowing$weight$value, unname(ref$w_TAN))
    expect_identical(r$estimates$rmst_difference$estimate, unname(ref$est_diff))
    # the one-sided rule at 0 is TAN_method's own z statistic
    expect_identical(r$frequentist_decisions[[1]]$statistic, unname(ref$z_score))
    expect_equal(r$frequentist_decisions[[1]]$p_value, pnorm(unname(ref$z_score)), tolerance = 1e-15)
    z <- qnorm(0.975)
    expect_equal(c(r$estimates$log_hr$interval$lower, r$estimates$log_hr$interval$upper),
                 unname(ref$estimate_mean) + c(-1, 1) * z * unname(ref$estimate_se), tolerance = 1e-15)
  }
  # c = 0 pools the external controls with weight 1: the unweighted Cox fit of all records
  r0 <- run_configuration(tan_cfg(list(c = 0)), ds)
  expect_equal(r0$borrowing$weight$value, 1)
  df <- read_participant_level(ds)
  f <- survival::coxph(survival::Surv(time, event) ~ I(as.integer(source == "current" & arm == "treatment")), data = df)
  expect_equal(r0$estimates$log_hr$estimate, unname(coef(f)), tolerance = 1e-9)
  # the default c is the paper's 8.25
  expect_identical(run_configuration(tan_cfg(), ds)$estimates, run_configuration(tan_cfg(list(c = 8.25)), ds)$estimates)
  # the diagnostics: |log HR of external vs trial controls| from step 1
  ctl <- df[!(df$source == "current" & df$arm == "treatment"), ]
  b1 <- unname(coef(survival::coxph(survival::Surv(time, event) ~ I(as.integer(source == "historical")), data = ctl)))
  r <- run_configuration(tan_cfg(), ds)
  expect_equal(r$borrowing$conflict_diagnostics$abs_log_hr_external_vs_trial_control, abs(b1), tolerance = 1e-12)
  expect_equal(r$borrowing$weight$value, exp(-8.25 * abs(b1)), tolerance = 1e-12)
  expect_match(r$estimates$log_hr$se_method, "^robust")
  # c = 0: every weight is 1, coxph's usual variance; the step-1 coefficient is still reported
  expect_equal(r0$borrowing$conflict_diagnostics$log_hr_external_vs_trial_control, b1, tolerance = 1e-12)
  expect_match(r0$estimates$log_hr$se_method, "^model-based")
  expect_equal(r0$estimates$log_hr$se, unname(sqrt(diag(vcov(f)))), tolerance = 1e-9)
})

test_that("TAN_TWO_STEP attaches no package in the engine process", {
  skip_if_not(tan_ready(), TAN_SKIP)
  before <- search()
  TAN_CACHE$e <- NULL
  r <- run_configuration(tan_cfg(), tan_ds())
  expect_equal(r$status, "ok")
  expect_identical(search(), before)
})

test_that("TAN_TWO_STEP's RMST SE is the SD of TAN_method() refitted on resamples of the three groups", {
  skip_if_not(tan_ready(), TAN_SKIP)
  ds <- tan_ds(); B <- 20
  df <- read_participant_level(ds)
  g <- ifelse(df$source == "historical", 3L, ifelse(df$arm == "treatment", 1L, 2L))
  draws <- vapply(seq_len(B), function(b) {
    set.seed(7 + b)
    ii <- unlist(lapply(split(seq_len(nrow(df)), g), function(x) x[sample.int(length(x), length(x), replace = TRUE)]), use.names = FALSE)
    unname(tan_direct_df(df[ii, ], 8.25, 12)$est_diff)
  }, numeric(1))
  r <- run_configuration(tan_cfg(list(n_boot = B)), ds)
  expect_equal(r$estimates$rmst_difference$se, sd(draws), tolerance = 1e-12)
  expect_match(r$estimates$rmst_difference$se_method, sprintf("%d of %d resamples", B, B))
  expect_equal(r$borrowing$conflict_diagnostics$bootstrap$n_ok, B)
  # the bootstrap does not change the log HR, and the same seed gives the same SE
  expect_identical(r$estimates$log_hr, run_configuration(tan_cfg(), ds)$estimates$log_hr)
  expect_identical(r$estimates$rmst_difference, run_configuration(tan_cfg(list(n_boot = B)), ds)$estimates$rmst_difference)
  expect_error(engine_tan(ds, list(n_boot = 1), list(t_star = 12), list(seed = 1)), "n_boot must be at least 2")
})

test_that("TAN_TWO_STEP evaluates rules on log_hr and rmst_difference and fills the survival block", {
  skip_if_not(tan_ready(), TAN_SKIP)
  r <- run_configuration(tan_cfg(rules = list(list(name = "rmst", quantity = "rmst_difference", direction = "greater", threshold = 0),
                                              list(name = "hr", quantity = "log_hr", direction = "greater", threshold = -0.5),
                                              list(name = "pc", quantity = "rmst_control", direction = "greater", threshold = 0))), tan_ds())
  expect_equal(vapply(r$frequentist_decisions, `[[`, "", "quantity"), c("rmst_difference", "log_hr"))
  expect_equal(r$frequentist_decisions[[1]]$p_value,
               pnorm(r$estimates$rmst_difference$estimate / r$estimates$rmst_difference$se, lower.tail = FALSE), tolerance = 1e-15)
  expect_equal(r$frequentist_decisions[[2]]$p_value,
               pnorm((r$estimates$log_hr$estimate + 0.5) / r$estimates$log_hr$se, lower.tail = FALSE), tolerance = 1e-15)
  expect_true(any(grepl("rule 'pc' on rmst_control not evaluated", unlist(r$warnings))))
  expect_true(r$survival$log_hr$computed)
  expect_equal(r$survival$t_star, 12)
  expect_equal(names(r$estimates), c("log_hr", "rmst_difference"))
  expect_equal(r$borrowing$weight$definition, "tan_two_step_weight")
})

test_that("TAN_TWO_STEP refuses what it cannot run", {
  r <- run_configuration(tan_cfg(), example_dataset())
  expect_equal(r$status, "failed")
  expect_match(r$error, "survival endpoint only")
  skip_if_not(tan_ready(), TAN_SKIP)
  ds <- tan_ds()
  # an external study given as interval summaries
  ds2 <- ds; ds2$historical[[1]]$format <- "interval_summary"
  expect_error(engine_tan(ds2, list(), list(t_star = 12), list(seed = 1)), "interval summaries only: EXT1")
  # t* beyond the current trial's follow-up
  df <- read_participant_level(ds)
  mf <- min(max(df$time[df$source == "current" & df$arm == "treatment"]), max(df$time[df$source == "current" & df$arm == "control"]))
  if (mf < tail(surv_breaks(ds), 1))
    expect_error(engine_tan(ds, list(), list(t_star = (mf + tail(surv_breaks(ds), 1)) / 2), list(seed = 1)), "beyond the follow-up")
  expect_error(engine_tan(ds, list(c = -1), list(t_star = 12), list(seed = 1)), "c must be a number >= 0")
})

test_that("TAN_TWO_STEP pools with weight 1 at c = 0 when step 1 has no coefficient, and refuses with c > 0", {
  skip_if_not(tan_ready(), TAN_SKIP)
  ds <- tan_ds(); df <- read_participant_level(ds)
  # every external control censored before the first trial-control event: no external control is at risk at a
  # trial-control event, so step 1's coefficient is NA, and TAN_method() would compute the weight exp(-0 * NA) = NA
  ct <- df$source == "current" & df$arm == "control"; ex <- df$source == "historical"
  first <- min(df$time[ct & df$event == 1])
  df$time[ex] <- seq(0.01, 0.9 * first, length.out = sum(ex)); df$event[ex] <- 0L
  # one treated event before every external censoring time, so the external controls are in a step-2 risk set and
  # pooling them changes the estimate (step 1 only sees the controls, so it stays undefined)
  tr <- which(df$source == "current" & df$arm == "treatment")[1]
  df$time[tr] <- 0.005; df$event[tr] <- 1L
  tmp <- tempfile(fileext = ".csv"); utils::write.csv(df, tmp, row.names = FALSE)
  ds1 <- ds; ds1$participant_level$path <- tmp
  d <- data.frame(time = df$time, event = df$event, Z = as.integer(df$source == "current" & df$arm == "treatment"), E = as.integer(ex))
  expect_true(is.na(stats::coef(suppressWarnings(survival::coxph(survival::Surv(time, event) ~ E, data = d[d$Z == 0, ])))[1]))
  r <- run_configuration(tan_cfg(list(n_boot = 3, c = 0)), ds1)
  expect_equal(r$status, "ok")
  expect_equal(r$borrowing$weight$value, 1)
  # the unweighted Cox fit of all records, external controls included
  expect_equal(r$estimates$log_hr$estimate, unname(stats::coef(survival::coxph(survival::Surv(time, event) ~ Z, data = d))), tolerance = 1e-10)
  # and not the trial-only fit: the external controls are really pooled, not dropped
  expect_gt(abs(r$estimates$log_hr$estimate - unname(stats::coef(survival::coxph(survival::Surv(time, event) ~ Z, data = d[d$E == 0, ])))), 1e-4)
  expect_null(r$borrowing$conflict_diagnostics$log_hr_external_vs_trial_control)
  expect_match(r$borrowing$conflict_diagnostics$log_hr_external_vs_trial_control_note, "step 1 has no log HR")
  expect_equal(r$borrowing$conflict_diagnostics$bootstrap$n_ok, 3)
  expect_false(is.null(r$estimates$rmst_difference))
  expect_error(engine_tan(ds1, list(c = 8.25, n_boot = 3), list(t_star = 12), list(seed = 1)),
               "step 1 \\(external vs trial controls\\) has no log HR on these data.*weight exp\\(-c \\|b\\|\\) is undefined; c = 0 pools")
})

test_that("TAN_TWO_STEP reports a log HR that is not estimable with a warning at the top", {
  skip_if_not(tan_ready(), TAN_SKIP)
  ds <- tan_ds(); df <- read_participant_level(ds)
  # no event among the treated: the step-2 coefficient is minus infinity (coxph stops near -20 with a finite SE)
  df1 <- df; df1$event[df1$source == "current" & df1$arm == "treatment"] <- 0L
  tmp1 <- tempfile(fileext = ".csv"); utils::write.csv(df1, tmp1, row.names = FALSE)
  ds4 <- ds; ds4$participant_level$path <- tmp1
  hr_rule <- list(list(name = "hr", quantity = "log_hr", direction = "less", threshold = 0))
  r <- run_configuration(tan_cfg(list(n_boot = 3), rules = hr_rule), ds4)
  expect_equal(r$status, "ok")
  expect_lt(r$estimates$log_hr$estimate, -10)
  expect_match(r$warnings[[1]], "probably not estimable on these data \\(the treated patients have no event")
  # the numbers are reported, but marked, and no rule is judged on them
  expect_false(r$estimates$log_hr$estimable)
  expect_match(r$estimates$log_hr$not_estimable, "the treated patients have no event")
  expect_length(r$frequentist_decisions, 0)
  expect_true(any(grepl("decision rule 'hr' on log_hr not evaluated, the log_hr is not estimable", unlist(r$warnings))))
  expect_null(r$estimates$rmst_difference)                   # every resample fails the same way: no RMST SE
  expect_equal(r$borrowing$conflict_diagnostics$bootstrap$n_ok, 0)
  # separation with events in every group: every treated patient outlives every control, so no treated event has a
  # control at risk and the step-2 coefficient diverges; coxph warns
  df2 <- df; tr <- df2$source == "current" & df2$arm == "treatment"
  df2$time[tr] <- max(df2$time[!tr]) + seq_len(sum(tr)) / sum(tr)
  tmp2 <- tempfile(fileext = ".csv"); utils::write.csv(df2, tmp2, row.names = FALSE)
  ds5 <- ds; ds5$participant_level$path <- tmp2
  r <- run_configuration(tan_cfg(list(n_boot = 3)), ds5)
  expect_equal(r$status, "ok")
  expect_match(r$warnings[[1]], "probably not estimable on these data \\(coxph: .*infinite")
  # no event among the external controls: step 1 undefined (the weight looks normal)
  df0 <- df; df0$event[df0$source == "historical"] <- 0L
  tmp <- tempfile(fileext = ".csv"); utils::write.csv(df0, tmp, row.names = FALSE)
  ds3 <- ds; ds3$participant_level$path <- tmp
  r <- run_configuration(tan_cfg(list(n_boot = 3)), ds3)
  expect_equal(r$status, "ok")
  expect_match(r$warnings[[1]], "step 1 is undefined: the external patients have no event")
  # with c = 0 the weight is 1 whatever step 1 gives: the pooled fit is judged on its own (Codex review of PR 77)
  r <- run_configuration(tan_cfg(list(n_boot = 3, c = 0), rules = list(list(name = "hr", quantity = "log_hr", direction = "less", threshold = 0))), ds3)
  expect_equal(r$status, "ok")
  expect_equal(r$borrowing$weight$value, 1)
  expect_false(any(grepl("not estimable", unlist(r$warnings))))
  expect_null(r$estimates$log_hr$estimable)
  expect_length(r$frequentist_decisions, 1)
  expect_false(is.null(r$estimates$rmst_difference))
  # step 1's own coxph warning (no external event) is not reported next to the pooled estimate (Codex review of PR 86)
  d3 <- read_participant_level(ds3)
  expect_warning(survival::coxph(survival::Surv(time, event) ~ I(source == "historical"), data = d3[!(d3$source == "current" & d3$arm == "treatment"), ]),
                 "infinite")
  expect_false(any(grepl("infinite|converge", unlist(r$warnings), ignore.case = TRUE)))
  # nor is its coefficient (about -21) reported as a diagnostic; the pooled estimate stays
  expect_null(r$borrowing$conflict_diagnostics$log_hr_external_vs_trial_control)
  expect_null(r$borrowing$conflict_diagnostics$abs_log_hr_external_vs_trial_control)
  expect_match(r$borrowing$conflict_diagnostics$log_hr_external_vs_trial_control_note, "step 1's Cox coefficient .* is not reported: .*infinite")
  # with c = 100 the step-1 coefficient near -21 makes exp(-c |b|) exactly 0, and coxph cannot fit zero weights
  expect_error(engine_tan(ds3, list(c = 100, n_boot = 3), list(t_star = 12), list(seed = 1)),
               "external weight exp\\(-c \\|b\\|\\) is 0 to machine precision \\(c = 100.*use a smaller c")
  # separation inside the trial only: every treated patient outlives every trial control, the external controls do not
  df3 <- df; tr <- df3$source == "current" & df3$arm == "treatment"
  ct <- df3$source == "current" & df3$arm == "control"; ex <- df3$source == "historical"
  df3$time[tr] <- max(df3$time[ct]) + seq_len(sum(tr)) / sum(tr)
  tmp3 <- tempfile(fileext = ".csv"); utils::write.csv(df3, tmp3, row.names = FALSE)
  ds6 <- ds; ds6$participant_level$path <- tmp3
  # with a real weight (the default c gives w = 0.25, and c = 0 pools) the external event times overlap the treated
  # ones and the pooled fit is estimable: no warning, a test, an RMST from the resamples (Codex review of PR 77)
  for (p in list(list(n_boot = 3), list(n_boot = 3, c = 0))) {
    r <- run_configuration(tan_cfg(p, rules = hr_rule), ds6)
    expect_equal(r$status, "ok")
    expect_false(any(grepl("not estimable", unlist(r$warnings))))
    expect_null(r$estimates$log_hr$estimable)
    expect_length(r$frequentist_decisions, 1)
    expect_false(is.null(r$estimates$rmst_difference))
    expect_equal(r$borrowing$conflict_diagnostics$bootstrap$n_ok, 3)
  }
  # with a negligible weight (external follow-up 5 times longer: w about 3e-5) only the nearly-zero-weight external
  # rows keep the step-2 fit finite, without a coxph warning, and the trial-only fit diverges (the edge sweep's case)
  df5 <- df3; df5$time[ex] <- df5$time[ex] * 5
  tmp5 <- tempfile(fileext = ".csv"); utils::write.csv(df5, tmp5, row.names = FALSE)
  ds7 <- ds; ds7$participant_level$path <- tmp5
  r <- run_configuration(tan_cfg(list(n_boot = 3), rules = hr_rule), ds7)
  expect_equal(r$status, "ok")
  expect_lt(r$borrowing$weight$value, 1e-3)
  expect_match(r$warnings[[1]], "trial-only Cox fit's coefficient may be infinite \\(separation in the trial\\) and the external weight .* is negligible")
  expect_false(r$estimates$log_hr$estimable)
  expect_length(r$frequentist_decisions, 0)
})
