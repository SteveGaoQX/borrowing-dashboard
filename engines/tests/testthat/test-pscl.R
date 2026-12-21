# PSCL (psrwe) against the independent base-R oracle, degenerate checks, input rejection and diagnostics.
skip_if_not_installed("psrwe")
suppressPackageStartupMessages(library(psrwe))

examples_dir <- normalizePath(file.path(root, "..", "examples", "datasets"))

pscl_dataset <- function(name) {
  p <- file.path(examples_dir, sprintf("synthetic_pscl_%s_v1.json", name))
  ds <- read_json_file(p); attr(ds, "base_dir") <- dirname(p); ds
}

pscl_env <- function(A, n_strata = 5, rules = list()) {
  list(config = list(config_id = "pscl", method_id = "PSCL", role = "primary", label = "PSCL",
                     params = list(total_borrow = A, n_strata = n_strata, stderr_method = "jk")),
       estimand = example_estimand(), execution = example_execution(seed = 7), decision_rules = rules,
       data_hash = "sha256:test", config_hash = "sha256:test", method_version = "1.2")
}

# write a modified copy of an example dataset (records and/or aggregate counts) to a temp dir
modified_dataset <- function(name, edit_records = identity, edit_dataset = identity) {
  ds <- pscl_dataset(name)
  df <- read_participant_level(ds)
  dir <- tempfile("pscl"); dir.create(dir)
  utils::write.csv(edit_records(df), file.path(dir, "p.csv"), row.names = FALSE)
  ds$participant_level$path <- "p.csv"
  ds <- edit_dataset(ds); attr(ds, "base_dir") <- dir; ds
}

test_that("psrwe matches the independent implementation (estimates, SEs, intervals, allocation, strata on all current)", {
  for (name in c("balanced", "imbalanced", "imbalanced_drift")) {
    ds <- pscl_dataset(name)
    af <- pl_analysis_frame(ds, read_participant_level(ds))
    for (A in c(0, 40, 150)) {
      r <- run_configuration(pscl_env(A), ds)
      expect_equal(r$status, "ok", info = paste(name, A))
      st <- r$borrowing$ps_diagnostics$strata
      ovl <- vapply(st, `[[`, numeric(1), "overlap")
      ref <- pscl_reference(af$frame, af$covariates, 5, A, "distance", 0.95, ovl = ovl)
      expect_equal(vapply(st, `[[`, numeric(1), "n_current_control") + vapply(st, `[[`, numeric(1), "n_current_treatment"),
                   ref$strata$n_current_control + ref$strata$n_current_treatment)
      for (q in c("p_control", "p_treatment", "risk_difference")) {
        e <- r$estimates[[q]]
        expect_equal(e$estimate, ref[[q]]$estimate, tolerance = 1e-12, info = paste(name, A, q))
        expect_equal(e$se, ref[[q]]$se, tolerance = 1e-12, info = paste(name, A, q))
        expect_equal(c(e$interval$lower, e$interval$upper), c(ref[[q]]$lower, ref[[q]]$upper), tolerance = 1e-12)
        expect_equal(e$interval$type, "wald_confidence")
        expect_equal(e$basis, "composite_likelihood")
      }
      expect_equal(vapply(st, `[[`, numeric(1), "n_borrow"), ref$strata$n_borrow, tolerance = 1e-12)
      expect_equal(vapply(st, `[[`, numeric(1), "lambda"), ref$strata$lambda, tolerance = 1e-12)
      expect_equal(vapply(st, `[[`, numeric(1), "n_external"), ref$strata$n_external)
      expect_equal(vapply(st, function(x) x$external$estimate, numeric(1)), ref$strata$external, tolerance = 1e-12)
      expect_equal(r$borrowing$ps_diagnostics$trimming$n_trimmed, ref$n_trimmed)
      # overlap computed independently (own kernel-density integration) agrees with psrwe's to quadrature error
      expect_lt(max(abs(ovl - pscl_reference(af$frame, af$covariates, 5, A, "distance")$strata$overlap)), 1e-3)
    }
  }
})

test_that("total_borrow = 0 is the current-only analysis (degenerate check)", {
  ds <- pscl_dataset("imbalanced")
  r0 <- run_configuration(pscl_env(0), ds)
  expect_equal(r0$status, "ok")
  expect_equal(r0$borrowing$weight$value, 0)
  expect_true(all(vapply(r0$borrowing$ps_diagnostics$strata, `[[`, numeric(1), "n_borrow") == 0))
  # strata are weighted by their current-control counts, so without borrowing the control rate is the crude rate
  cc <- ds$current$control
  expect_equal(r0$estimates$p_control$estimate, cc$x / cc$n, tolerance = 1e-14)
  # by hand from the strata psrwe assigned: post-stratified current-only rates, binomial Wald SEs
  df <- read_participant_level(ds)
  af <- pl_analysis_frame(ds, df)
  ps <- psrwe_est(af$frame, v_covs = af$covariates, v_grp = "grp", cur_grp_level = 1, v_arm = "arm", ctl_arm_level = "control", nstrata = 5,
                  stra_ctl_only = FALSE)
  d <- ps$data[ps$data$grp == 1, ]
  by <- split(d, d[["_strata_"]])
  rate <- function(s, a) mean(s$y[s$arm == a]); n <- function(s, a) sum(s$arm == a)
  pc <- vapply(by, rate, 0, "control"); pt <- vapply(by, rate, 0, "treatment")
  nc <- vapply(by, n, 0, "control"); nt <- vapply(by, n, 0, "treatment")
  w <- (nc + nt) / sum(nc + nt)
  expect_equal(r0$estimates$risk_difference$estimate, sum(w * (pt - pc)), tolerance = 1e-14)
  expect_equal(r0$estimates$risk_difference$se, sqrt(sum(w^2 * (pt * (1 - pt) / nt + pc * (1 - pc) / nc))), tolerance = 1e-14)
  expect_equal(r0$estimates$p_control$se, sqrt(sum((nc / sum(nc))^2 * pc * (1 - pc) / nc)), tolerance = 1e-14)
  # and the external outcomes cannot matter: flipping every one of them changes nothing
  flipped <- modified_dataset("imbalanced",
    edit_records = function(x) { h <- x$source == "historical"; x$outcome[h] <- 1L - x$outcome[h]; x },
    edit_dataset = function(z) { z$historical[[1]]$x <- z$historical[[1]]$n - z$historical[[1]]$x; z })
  rf <- run_configuration(pscl_env(0), flipped)
  expect_equal(rf$estimates, r0$estimates)
  # whereas with borrowing they do
  expect_false(isTRUE(all.equal(run_configuration(pscl_env(50), flipped)$estimates, run_configuration(pscl_env(50), ds)$estimates)))
})

test_that("a single stratum is the pooled composite likelihood over the retained external controls (degenerate check)", {
  ds <- pscl_dataset("balanced")
  A <- 40
  r <- run_configuration(pscl_env(A, n_strata = 1), ds)
  expect_equal(r$status, "ok")
  af <- pl_analysis_frame(ds, read_participant_level(ds)); fr <- af$frame
  ps <- stats::glm(stats::reformulate(af$covariates, "grp"), family = stats::binomial(), data = fr)$fitted.values
  cc <- fr$grp == 1 & fr$arm == "control"; cur <- fr$grp == 1
  keep <- fr$grp == 0 & ps > min(ps[cur]) & ps <= max(ps[cur])
  y1 <- fr$y[cc]; y0 <- fr$y[keep]
  expect_equal(r$borrowing$ps_diagnostics$trimming$n_retained, sum(keep))
  expect_equal(r$borrowing$weight$value, A)  # one stratum takes the whole amount
  expect_equal(r$estimates$p_control$estimate, (sum(y1) + A * mean(y0)) / (length(y1) + A), tolerance = 1e-14)
  pt <- mean(fr$y[fr$grp == 1 & fr$arm == "treatment"])
  expect_equal(r$estimates$p_treatment$estimate, pt, tolerance = 1e-14)
  expect_equal(r$estimates$risk_difference$estimate, pt - r$estimates$p_control$estimate, tolerance = 1e-14)
})

test_that("a stratum with too few current controls is refused with a clear message", {
  # strata cut on all current participants: with 7 strata the balanced example has a stratum with one current control
  r <- run_configuration(pscl_env(0, n_strata = 7), pscl_dataset("balanced"))
  expect_equal(r$status, "failed")
  expect_match(r$error, "too few current controls.*Use fewer strata")
  # a saved PSCL 1.1 analysis is not silently rerun with the new strata
  env <- pscl_env(40); env$method_version <- "1.1"
  r11 <- run_configuration(env, pscl_dataset("balanced"))
  expect_equal(r11$status, "failed")
  expect_match(r11$error, "PSCL 1.1 analysis .*commit 55b753b")
})

test_that("borrowing more lowers the control-rate SE when sources agree", {
  ds <- pscl_dataset("balanced")
  se <- vapply(c(0, 25, 75, 150), function(A) run_configuration(pscl_env(A), ds)$estimates$p_control$se, numeric(1))
  expect_true(all(diff(se) < 0))
})

test_that("records that disagree with the dataset or the schema are rejected", {
  cases <- list(
    "outcome must be 0/1" = list(function(x) { x$outcome[1] <- 2L; x }, identity),
    "covariate 'x2' has 1 missing" = list(function(x) { x$x2[5] <- NA; x }, identity),
    "historical rows must be control" = list(function(x) { x$arm[x$source == "historical"][1] <- "treatment"; x }, identity),
    "current control has n=50" = list(identity, function(z) { z$current$control$x <- z$current$control$x + 1; z }),
    "missing column" = list(function(x) { x$x3 <- NULL; x }, identity),
    "source must be" = list(function(x) { x$source[1] <- "external"; x }, identity))
  for (msg in names(cases)) {
    ds <- modified_dataset("balanced", cases[[msg]][[1]], cases[[msg]][[2]])
    r <- run_configuration(pscl_env(30), ds)
    expect_equal(r$status, "failed", info = msg)
    expect_match(r$error, msg, fixed = TRUE, info = msg)
  }
  ds <- pscl_dataset("balanced"); ds$participant_level$path <- "does_not_exist.csv"
  expect_match(run_configuration(pscl_env(30), ds)$error, "file not found")
  ds <- pscl_dataset("balanced"); ds$participant_level <- NULL
  expect_match(run_configuration(pscl_env(30), ds)$error, "participant-level")
})

test_that("diagnostics flag poor overlap and show imbalance removed by stratification", {
  r <- run_configuration(pscl_env(50), pscl_dataset("poor_overlap"))
  expect_equal(r$status, "ok")
  dg <- r$borrowing$ps_diagnostics
  # strata and trimming on all current participants (since 2026-12-18): about a quarter of the external controls trimmed
  # (more than half when strata were cut on the current controls only)
  expect_gt(dg$trimming$n_trimmed / dg$trimming$n_external, 0.2)
  expect_true(any(grepl("poor overlap", r$warnings)))
  rbig <- run_configuration(pscl_env(250), pscl_dataset("poor_overlap"))
  expect_true(any(grepl("realised borrowing", rbig$warnings)))
  expect_lt(rbig$borrowing$weight$value, 250)
  h <- dg$ps_histogram
  expect_equal(length(h$breaks), length(h$current_control) + 1)
  expect_equal(sum(h$external_retained) + sum(h$external_trimmed), dg$trimming$n_external)
  ri <- run_configuration(pscl_env(50), pscl_dataset("imbalanced"))
  smd <- ri$borrowing$ps_diagnostics$smd$rows
  before <- vapply(smd, `[[`, numeric(1), "before"); within <- vapply(smd, `[[`, numeric(1), "within_strata")
  expect_true(all(abs(within) < abs(before)))
  rr <- run_configuration(pscl_env(50, rules = list(list(name = "sup", quantity = "risk_difference", direction = "greater", threshold = 0, probability = 0.975))),
                          pscl_dataset("balanced"))
  expect_length(rr$decision_probabilities, 0)
  expect_true(any(grepl("frequentist", rr$warnings)))
})

test_that("a treatment arm with no (or only) responders is analysed with a zero-SE warning, not refused", {
  for (val in c(0L, 1L)) {
    ds <- modified_dataset("balanced",
      edit_records = function(x) { x$outcome[x$source == "current" & x$arm == "treatment"] <- val; x },
      edit_dataset = function(z) { z$current$treatment$x <- if (val == 1L) z$current$treatment$n else 0L; z })
    r <- run_configuration(pscl_env(30), ds)
    expect_equal(r$status, "ok")
    expect_equal(r$estimates$p_treatment$estimate, as.numeric(val))
    expect_equal(r$estimates$p_treatment$se, 0)
    expect_true(any(grepl("treatment rate 0 or 1", r$warnings)))
  }
  # both current arms at 0: both zero-SE warnings, and the effect SE is 0 wherever nothing is borrowed
  ds <- modified_dataset("balanced",
    edit_records = function(x) { x$outcome[x$source == "current"] <- 0L; x },
    edit_dataset = function(z) { z$current$treatment$x <- 0L; z$current$control$x <- 0L; z })
  r <- run_configuration(pscl_env(0), ds)
  expect_equal(r$status, "ok")
  expect_true(any(grepl("treatment rate 0 or 1", r$warnings)))
  expect_true(any(grepl("control rate 0 or 1", r$warnings)))
  expect_equal(r$estimates$risk_difference$se, 0)
})
