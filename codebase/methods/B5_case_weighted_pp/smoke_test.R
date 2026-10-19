source(file.path(dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)[1]))), "..", "..", "smoke_env.R"))
# B5 — case-weighted power prior (Kwiatkowski, Zhu, Li, Pang, Lieberman, Psioda 2024, Biometrics 80(2):ujae019).
# Smoke test, round 1 (2026-10-19).
#
# Runs the AUTHORS' OWN CODE — the version published with the journal (supplement file 2023-12-31-Code.zip, copied
# unmodified to ./code/supplement_2023-12-31, see code/SOURCE.md) — on the authors' own data-generating process:
# 01A-config-design-matrix.R, 01B-config-output-containers.R, 02A-data-gen.R and 02A1-fit-initial-models.R are source()d
# as they are, and the body of 02-full-sims.R is evaluated from its `for(idx_outer in 1)` loop to the end. Skipped from
# 02-full-sims.R: line 1 `rm(list = ls())` and the user-name / cluster-library block (lines 3-31), which would load
# packages from ../rpkgs on the authors' cluster; the same packages are loaded here from the normal library paths.
#
# The data are simulated by the authors' 02A-data-gen.R: patient covariates age and sex2 (resampled from the 1397 rows in
# args_model-2022.RData), piecewise-exponential event times with equal interval hazards (so exponential), 200 treated +
# 100 concurrent controls (uncensored, as in the paper) + 100 external controls (censored by the authors' censoring model).
#
# The headline estimator (case weights a0_i from Box's p-value, then glm(poisson, weights = a0)) is base R + ks + hesim and
# runs here. The two Stan models (com_cauchy.stan commensurate comparator; com_a0.stan case-weighted commensurate prior)
# need cmdstanr + CmdStan, i.e. compilation, which is not allowed on this Mac: run_com is FALSE here and TRUE on Rockfish
# when cmdstanr is available (02B-commensurate-prior.R then fits com_cauchy.stan exactly as the authors do).
#
# Settings changed from the authors' defaults, and why: none of the method's settings. Only the scenario index (two cells
# of the authors' 2268-cell design, no drift and HR_drift = 3) and run_com are chosen here. The authors' own defaults in
# 01A are already idx_n = 1 (imputations) and idx_a0_n = 1 (compatibility draws), with 1e4 predictive draws per row.
.B5 <- list(row_id = "B5", chosen = "case-weighted-power-priors (authors' journal-supplement code, 2023-12-31)", pkg = "ks")
.B5$res <- tryCatch({
  suppressPackageStartupMessages({ library(survival); library(MASS); library(ks); library(hesim); library(pracma) })
  .B5$src <- file.path(SMOKE_DIR, "code", "supplement_2023-12-31")
  .B5$tmp <- file.path(tempfile("cwpp_"), "code"); dir.create(.B5$tmp, recursive = TRUE)
  dir.create(file.path(dirname(.B5$tmp), "output"))
  invisible(file.copy(list.files(.B5$src, full.names = TRUE), .B5$tmp))
  .B5$owd <- setwd(.B5$tmp)
  .B5$lines <- readLines("02-full-sims.R")
  .B5$start <- grep("^for\\(idx_outer in 1\\)\\{", .B5$lines)
  stopifnot(length(.B5$start) == 1L, grepl("^rm\\(list = ls\\(\\)\\)", .B5$lines[1]))
  .B5$body <- parse(text = .B5$lines[.B5$start:length(.B5$lines)])
  .B5$has_cmdstan <- requireNamespace("cmdstanr", quietly = TRUE) &&
    !inherits(try(cmdstanr::cmdstan_version(), silent = TRUE), "try-error")
  .B5$cells <- list()
  for (.b5idx in c(18L, 21L)) {          # 18: no drift (scale 0); 21: external hazard x3 (scale log 3); X3 = 1, cen = 0, h_n = 100
    ptm <- proc.time()
    source("01A-config-design-matrix.R")
    source("01B-config-output-containers.R")
    run_com <- .B5$has_cmdstan             # Stan comparators only where cmdstanr + CmdStan exist (Rockfish)
    idx_scale <- .b5idx
    for (.b5e in .B5$body) eval(.b5e, globalenv())
    o <- outermost[1, ]
    .B5$cells[[as.character(.b5idx)]] <- list(
      idx_scale = .b5idx, drift_log_scale = scale_list[.b5idx], true_HR = unname(exp(mu2["treat"])),
      n_rows_external = length(a0), mean_a0 = unname(o["mean_a0"]),
      a0_q10 = unname(o["a0_mean_q0.1"]), a0_q50 = unname(o["a0_mean_q0.5"]), a0_q90 = unname(o["a0_mean_q0.9"]),
      HR_case_weighted = unname(o["HR_a0"]), lower_case_weighted = unname(o["lower_a0"]), upper_case_weighted = unname(o["upper_a0"]),
      logHR_case_weighted = unname(o["a0_logHR"]), se_case_weighted = unname(o["SE_a0"]),
      HR_discounted_p3_t0.99 = unname(o["HR_p3.0_t_0.990"]), HR_discounted_p3_t0 = unname(o["HR_p3.0_t_0.000"]),
      HR_noborrow_a0_0 = unname(o["HR_0"]), HR_fullborrow_a0_1 = unname(o["HR_1"]), HR_cox_rct_only = unname(o["HR_cox"]),
      HR_com_cauchy = unname(o["HR_com_cauchy"]),
      events_trt = unname(o["nu_trt"]), events_ctrl = unname(o["nu_ctrl"]), events_ext = unname(o["nu_h"]))
  }
  setwd(.B5$owd)
  c18 <- .B5$cells[["18"]]; c21 <- .B5$cells[["21"]]
  stopifnot(all(is.finite(unlist(c18[c("mean_a0", "HR_case_weighted", "se_case_weighted")]))),
            all(is.finite(unlist(c21[c("mean_a0", "HR_case_weighted", "se_case_weighted")]))))
  list(status = "ok",
       summary = sprintf("authors' code ran (headline glm path; Stan comparators %s). No drift: mean a0 %.3f, HR %.3f [%.3f, %.3f]; drift x3: mean a0 %.3f, HR %.3f [%.3f, %.3f]; true HR %.3f",
                         if (.B5$has_cmdstan) "also run" else "not run: need CmdStan (Rockfish)",
                         c18$mean_a0, c18$HR_case_weighted, c18$lower_case_weighted, c18$upper_case_weighted,
                         c21$mean_a0, c21$HR_case_weighted, c21$lower_case_weighted, c21$upper_case_weighted, c18$true_HR),
       numbers = list(no_drift = c18, drift_x3 = c21,
                      stan_comparators_run = .B5$has_cmdstan,
                      settings = list(idx_n = idx_n, idx_a0_n = idx_a0_n, predictive_draws = 1e4, trt_n = trt_n, ctrl_n = ctrl_n,
                                      shrink_p = 3, discount_t = c(0.99, 0), seed_rule = "set.seed(23 * (mod(idx_scale, 800) * 500 + 1)) as in 02-full-sims.R")))
}, error = function(e) { if (!is.null(.B5$owd)) setwd(.B5$owd); list(status = "failed", summary = "smoke test errored", numbers = list(), error = conditionMessage(e)) })
smoke_write(.B5$row_id, .B5$chosen, .B5$pkg, .B5$res$status, .B5$res$summary, .B5$res$numbers, error = .B5$res$error)
