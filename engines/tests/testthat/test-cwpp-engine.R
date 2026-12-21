# CWPP (38_engine_cwpp.R): the engine is wiring around fit_adaptive_ph() in
# codebase/methods/B5_case_weighted_pp/code/freq_ppp_repaired.R, which test-cwpp-survival.R and the B5 runs check. Here:
# the engine gives exactly what fit_adaptive_ph() gives on the same records and seed, refuses what it cannot run, and
# fills the result schema.

cwpp_ready <- function() all(vapply(c("survival", "MASS", "ks"), requireNamespace, logical(1), quietly = TRUE))
CWPP_SKIP <- "survival / MASS / ks not installed"
cwpp_ds <- function() {
  p <- file.path(Sys.getenv("BORROWENGINES_ROOT"), "..", "examples", "datasets", "synthetic_pskm_v1.json")
  ds <- read_json_file(p); attr(ds, "base_dir") <- dirname(p); ds
}
cwpp_cfg <- function(params = list(), estimand = list(t_star = 12), rules = list(), seed = 11)
  list(config = list(config_id = "cwpp", method_id = "CWPP", role = "comparator", label = "CWPP", params = params),
       estimand = estimand, execution = list(seed = seed, n_draws = 1000, credible_level = 0.95), decision_rules = rules,
       data_hash = "sha256:test", config_hash = "sha256:test", method_version = "1.0")
# the records as fit_adaptive_ph() takes them, built here independently of the engine
cwpp_direct <- function(ds, cuts, tau, seed, ...) cwpp_direct_df(read_participant_level(ds), cuts, tau, seed, ...)
cwpp_direct_df <- function(df, cuts, tau, seed, ...) {
  att <- c("package:MASS", "package:ks", "package:survival") %in% search()   # freq_ppp_repaired.R attaches them
  on.exit(for (p in c("package:MASS", "package:ks", "package:survival")[!att]) if (p %in% search()) detach(p, character.only = TRUE))
  d <- data.frame(time = df$time, event = df$event, Z = as.integer(df$source == "current" & df$arm == "treatment"),
                  E = as.integer(df$source == "historical"), x1 = df$age_std, x2 = df$stage3, x3 = df$ecog1)
  e <- new.env()
  sys.source(file.path(Sys.getenv("BORROWENGINES_ROOT"), "..", "codebase", "methods", "B5_case_weighted_pp", "code", "freq_ppp_repaired.R"), envir = e)
  if (!is.null(seed)) set.seed(seed)
  suppressMessages(suppressPackageStartupMessages(
    e$fit_adaptive_ph(d, cutpts = cuts, cov.names = c("x1", "x2", "x3"), rmst_tau = tau, power_eta = 0.975, ...)))
}

test_that("CWPP gives exactly what fit_adaptive_ph() gives on the same records and seed", {
  skip_if_not(cwpp_ready(), CWPP_SKIP)
  ds <- cwpp_ds(); df <- read_participant_level(ds)
  cut0 <- median(df$time[df$source == "historical" & df$event == 0])        # the default: median external censoring time
  ref <- cwpp_direct(ds, cut0, 12, seed = 11)
  r <- run_configuration(cwpp_cfg(list(n_boot = 2), rules = list(list(name = "sup", quantity = "log_hr", direction = "less", threshold = 0))), ds)
  expect_equal(r$status, "ok")
  expect_identical(r$estimates$log_hr$estimate, unname(ref$log_HR))
  expect_identical(r$estimates$log_hr$se, unname(ref$se))
  expect_identical(r$borrowing$weight$value, mean(ref$h_vec))
  expect_identical(r$borrowing$conflict_diagnostics$cut_points, cut0)
  expect_identical(r$borrowing$conflict_diagnostics$rmst$difference, ref$rmst$diff)
  expect_identical(r$estimates$rmst_difference$estimate, ref$rmst$diff)
  expect_identical(r$borrowing$conflict_diagnostics$box_p_mean, mean(ref$a0_raw))
  expect_identical(r$frequentist_decisions[[1]]$statistic, unname(ref$z_score))
  # other settings, set by the analyst
  ref2 <- cwpp_direct(ds, c(20, 25), 10, seed = 3, p_star = 3, c_star = 0.495, q = 400, nsamp_param = 2)
  r2 <- run_configuration(cwpp_cfg(list(cut_points = list(25, 20), p_star = 3, c_star = 0.495, q = 400, n_param_draws = 2, n_boot = 2),
                                   estimand = list(t_star = 10), seed = 3), ds)
  expect_equal(r2$status, "ok")
  expect_identical(r2$estimates$log_hr$estimate, unname(ref2$log_HR))
  expect_identical(r2$borrowing$weight$value, mean(ref2$h_vec))
  expect_identical(r2$borrowing$conflict_diagnostics$rmst$difference, ref2$rmst$diff)
})

test_that("CWPP's RMST SE is the SD of fit_adaptive_ph() refitted on resamples of the three groups", {
  skip_if_not(cwpp_ready(), CWPP_SKIP)
  ds <- cwpp_ds(); df <- read_participant_level(ds); B <- 3
  cut0 <- median(df$time[df$source == "historical" & df$event == 0])
  g <- ifelse(df$source == "historical", 3L, ifelse(df$arm == "treatment", 1L, 2L))
  draws <- vapply(seq_len(B), function(b) {
    set.seed(11 + b)
    ii <- unlist(lapply(split(seq_len(nrow(df)), g), function(x) x[sample.int(length(x), length(x), replace = TRUE)]), use.names = FALSE)
    cwpp_direct_df(df[ii, ], cut0, 12, seed = NULL, nsamp_param = 1)$rmst$diff   # no reseed: the engine fits on the stream after the resample
  }, numeric(1))
  r <- run_configuration(cwpp_cfg(list(n_boot = B, n_param_draws = 1)), ds)
  expect_equal(r$status, "ok")
  expect_equal(r$estimates$rmst_difference$se, sd(draws), tolerance = 1e-12)
  expect_equal(r$borrowing$conflict_diagnostics$bootstrap$n_ok, B)
})

test_that("CWPP attaches no package, labels its log HR conditional and evaluates rules on log_hr and rmst_difference", {
  skip_if_not(cwpp_ready(), CWPP_SKIP)
  before <- search(); CWPP_CACHE$e <- NULL
  r <- run_configuration(cwpp_cfg(list(n_boot = 2), rules = list(list(name = "rmst", quantity = "rmst_difference", direction = "greater", threshold = 0),
                                                              list(name = "pc", quantity = "rmst_control", direction = "greater", threshold = 0))), cwpp_ds())
  expect_identical(search(), before)
  expect_equal(r$status, "ok")
  expect_equal(r$survival$log_hr$label, "conditional")
  expect_true(r$survival$log_hr$computed)
  expect_equal(names(r$estimates), c("log_hr", "rmst_difference"))
  expect_equal(r$frequentist_decisions[[1]]$p_value,
               pnorm(r$estimates$rmst_difference$estimate / r$estimates$rmst_difference$se, lower.tail = FALSE), tolerance = 1e-15)
  expect_true(any(grepl("rule 'pc' on rmst_control not evaluated", unlist(r$warnings))))
  expect_equal(r$borrowing$weight$definition, "cwpp_mean_case_weight")
})

test_that("CWPP refuses what it cannot run", {
  r <- run_configuration(cwpp_cfg(), example_dataset())
  expect_equal(r$status, "failed")
  expect_match(r$error, "no binary version")   # example_dataset() is binary; continuous: test-cwpp-continuous.R
  skip_if_not(cwpp_ready(), CWPP_SKIP)
  ds <- cwpp_ds()
  ds2 <- ds; ds2$participant_level$columns$covariates <- list()
  expect_error(engine_cwpp(ds2, list(), list(t_star = 12), list(seed = 1)), "at least one covariate")
  ds3 <- ds; ds3$historical[[1]]$format <- "interval_summary"
  expect_error(engine_cwpp(ds3, list(), list(t_star = 12), list(seed = 1)), "interval summaries only: EXT1")
  # the authors' event cut (median event time, about 6) leaves the first interval without external censoring
  expect_error(engine_cwpp(ds, list(cut_points = list(6)), list(t_star = 12), list(seed = 1)), "no censoring from time 0")
  expect_error(engine_cwpp(ds, list(cut_points = list(100)), list(t_star = 12), list(seed = 1)), "strictly between 0 and the longest follow-up")
  # a cut that only the external follow-up reaches: the trial's event model has one interval only (Codex review of PR 77)
  df <- read_participant_level(ds); cut <- (max(df$time[df$source == "current"]) + max(df$time)) / 2
  expect_true(cut < max(df$time))
  expect_error(engine_cwpp(ds, list(cut_points = list(cut)), list(t_star = 12), list(seed = 1)), "before the end of the current trial's follow-up")
})

test_that("CWPP reports a log HR that is not estimable with a warning at the top", {
  skip_if_not(cwpp_ready(), CWPP_SKIP)
  # every treated patient censored: no finite treatment coefficient; glm stops near -20 with SE about 1000 and no
  # warning of its own
  ds <- cwpp_ds(); df <- read_participant_level(ds); df$event[df$source == "current" & df$arm == "treatment"] <- 0L
  tmp <- tempfile(fileext = ".csv"); utils::write.csv(df, tmp, row.names = FALSE)
  ds4 <- ds; ds4$participant_level$path <- tmp
  r <- run_configuration(cwpp_cfg(list(n_boot = 2), rules = list(list(name = "hr", quantity = "log_hr", direction = "less", threshold = 0))), ds4)
  expect_equal(r$status, "ok")
  expect_lt(r$estimates$log_hr$estimate, -10)
  expect_match(r$warnings[[1]], "probably not estimable on these data \\(the treated patients have no event")
  expect_null(r$estimates$rmst_difference)
  # reported but marked, and no rule is judged on it
  expect_false(r$estimates$log_hr$estimable)
  expect_length(r$frequentist_decisions, 0)
  expect_true(any(grepl("decision rule 'hr' on log_hr not evaluated", unlist(r$warnings))))
  # the trial controls without events stop fit_adaptive_ph() itself; the message says why
  df2 <- read_participant_level(ds); df2$event[df2$source == "current" & df2$arm == "control"] <- 0L
  tmp2 <- tempfile(fileext = ".csv"); utils::write.csv(df2, tmp2, row.names = FALSE)
  ds5 <- ds; ds5$participant_level$path <- tmp2
  expect_error(engine_cwpp(ds5, list(n_boot = 2), list(t_star = 12), list(seed = 1)), "the trial control patients have no event, so fit_adaptive_ph\\(\\) cannot fit")
})
