#!/usr/bin/env Rscript
# Operating characteristics of PSCL by simulation, in-process.
#   Rscript exec/simulate_pscl.R --spec spec.json --reps reps.csv --out oc.json
# reps.csv: participant-level replicates written by scripts/run_oc_pscl.py (column `rep`, then the columns of
#   dynborrow.sim.participants), so the data-generating process has exactly one implementation (Python).
# spec: {cell_id, scenario, gamma, truth: {p_control, p_treatment, risk_difference}, total_borrow: [..],
#        allocation, n_strata, level, anchors: [NO_BORROW, FULL_POOL], n_draws, rule_probability}
# PSCL: the PS model and strata are fitted once per replicate and shared by every total_borrow value.
# Decision rule: PSCL rejects when the lower one-sided (1 - level)/2 Wald bound of the RD exceeds 0;
# the Bayesian anchors when P(RD > 0) > rule_probability. Both target a one-sided 2.5% error at level 0.95.
args <- commandArgs(trailingOnly = TRUE)
get_arg <- function(flag) { i <- match(flag, args); if (is.na(i) || i == length(args)) NULL else args[i + 1] }
root <- Sys.getenv("BORROWENGINES_ROOT", unset = "")
if (!nzchar(root)) {
  this <- sub("^--file=", "", grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE))
  root <- normalizePath(file.path(dirname(this), "..")); Sys.setenv(BORROWENGINES_ROOT = root)
}
if (file.exists(file.path(root, "renv", "activate.R"))) { Sys.setenv(RENV_PATHS_LIBRARY = file.path(root, "renv", "library")); source(file.path(root, "renv", "activate.R")) }
for (f in sort(list.files(file.path(root, "R"), pattern = "\\.R$", full.names = TRUE))) source(f)
suppressPackageStartupMessages(library(psrwe))
spec <- read_json_file(get_arg("--spec")); out_path <- get_arg("--out")
all_reps <- read_records_csv(get_arg("--reps"))          # id, study, source and arm as text (R/03_participant_level.R)
covs <- c("x1", "x2", "x3", "x4")
truth <- spec$truth; level <- spec$level %||% 0.95; z <- stats::qnorm(1 - (1 - level) / 2)
A_grid <- as.numeric(unlist(spec$total_borrow)); S <- as.integer(spec$n_strata %||% 5); alloc <- spec$allocation %||% "distance"
if (!identical(alloc, "distance")) stop("PSCL allocation must be 'distance'")
est_anchor <- list(treatment_prior = list(dist = "beta", a = 1, b = 1), control_vague_prior = list(dist = "beta", a = 1, b = 1))
rules <- list(list(name = "rule", quantity = "risk_difference", direction = "greater", threshold = 0, probability = spec$rule_probability %||% 0.975))

fit_pscl <- function(d) {
  fr <- data.frame(grp = as.integer(d$source == "current"), arm = d$arm, y = d$outcome, d[covs])
  ps <- psrwe_est(fr, v_covs = covs, v_grp = "grp", cur_grp_level = 1, v_arm = "arm", ctl_arm_level = "control",
                  ps_method = "logistic", nstrata = S, trim_ab = "both", stra_ctl_only = FALSE)
  pscl_check_strata(ps, S)          # same refusal as the engine (R/16_engine_pscl.R); counted as a failed replicate
  n_ext <- sum(fr$grp == 0); trimmed <- sum(ps$data[["_grp_"]] == 0 & is.na(ps$data[["_strata_"]]))
  lapply(A_grid, function(A) {
    fit <- psrwe_compl(psrwe_borrow(ps, total_borrow = A, method = alloc), v_outcome = "y", outcome_type = "binary", stderr_method = "jk")
    pc <- fit$Control$Overall_Estimate; rd <- fit$Effect$Overall_Estimate
    c(pc = pc$Mean, pc_se = pc$StdErr, rd = rd$Mean, rd_se = rd$StdErr, borrowed = sum(fit$Borrow$N_Borrow), trimmed_frac = trimmed / n_ext)
  })
}

fit_anchor <- function(d, a0, seed) {
  agg <- function(m) list(n = sum(m), x = sum(d$outcome[m]))
  ds <- list(current = list(treatment = agg(d$source == "current" & d$arm == "treatment"), control = agg(d$source == "current" & d$arm == "control")),
             historical = list(c(list(study_id = "EXT1", arm = "control"), agg(d$source == "historical"))))
  r <- engine_pp_fixed_analytic(ds, list(a0 = a0), est_anchor, list(seed = seed, n_draws = spec$n_draws %||% 4000, credible_level = level), rules)
  c(pc = r$estimates$p_control$mean, pc_lo = r$estimates$p_control$interval$lower, pc_hi = r$estimates$p_control$interval$upper,
    rd = r$estimates$risk_difference$mean, rd_lo = r$estimates$risk_difference$interval$lower, rd_hi = r$estimates$risk_difference$interval$upper,
    prob = r$decision_probabilities[[1]]$posterior_probability)
}

reps <- sort(unique(all_reps$rep)); R <- length(reps)
pscl <- array(NA_real_, c(R, length(A_grid), 6), dimnames = list(NULL, NULL, c("pc", "pc_se", "rd", "rd_se", "borrowed", "trimmed_frac")))
anchors <- list(NO_BORROW = matrix(NA_real_, R, 7), FULL_POOL = matrix(NA_real_, R, 7))
fails <- 0L; t0 <- Sys.time()
for (i in seq_len(R)) {
  d <- all_reps[all_reps$rep == reps[i], ]
  res <- tryCatch(suppressMessages(suppressWarnings(fit_pscl(d))), error = function(e) NULL)
  if (is.null(res)) fails <- fails + 1L else for (k in seq_along(A_grid)) pscl[i, k, ] <- res[[k]]
  anchors$NO_BORROW[i, ] <- fit_anchor(d, 0, reps[i]); anchors$FULL_POOL[i, ] <- fit_anchor(d, 1, reps[i])
}

summ <- function(est, lo, hi, reject, target) {
  ok <- is.finite(est); n <- sum(ok); cov <- mean(lo[ok] <= target & target <= hi[ok]); rej <- mean(reject[ok])
  list(fitted = n, bias = mean(est[ok]) - target, rmse = sqrt(mean((est[ok] - target)^2)), sd_estimate = stats::sd(est[ok]),
       coverage = cov, coverage_mc_se = sqrt(cov * (1 - cov) / n), rejection_rate = rej, rejection_mc_se = sqrt(rej * (1 - rej) / n),
       mean_interval_width = mean(hi[ok] - lo[ok]))
}
results <- list()
for (k in seq_along(A_grid)) {
  m <- pscl[, k, ]
  rd <- summ(m[, "rd"], m[, "rd"] - z * m[, "rd_se"], m[, "rd"] + z * m[, "rd_se"], m[, "rd"] - z * m[, "rd_se"] > 0, truth$risk_difference)
  pc <- summ(m[, "pc"], m[, "pc"] - z * m[, "pc_se"], m[, "pc"] + z * m[, "pc_se"], rep(FALSE, R), truth$p_control)
  results[[length(results) + 1]] <- list(config_id = sprintf("pscl_A%g", A_grid[k]), method_id = "PSCL", total_borrow = A_grid[k],
    rd = rd, p_control = pc[c("bias", "rmse", "sd_estimate", "coverage", "coverage_mc_se")],
    mean_se_rd = mean(m[, "rd_se"], na.rm = TRUE), mean_se_pc = mean(m[, "pc_se"], na.rm = TRUE),
    mean_borrowed = mean(m[, "borrowed"], na.rm = TRUE), mean_trimmed_frac = mean(m[, "trimmed_frac"], na.rm = TRUE), failed = fails)
}
for (nm in names(anchors)) {
  m <- anchors[[nm]]
  rd <- summ(m[, 4], m[, 5], m[, 6], m[, 7] > (spec$rule_probability %||% 0.975), truth$risk_difference)
  pc <- summ(m[, 1], m[, 2], m[, 3], rep(FALSE, R), truth$p_control)
  results[[length(results) + 1]] <- list(config_id = tolower(nm), method_id = nm, rd = rd, p_control = pc[c("bias", "rmse", "sd_estimate", "coverage", "coverage_mc_se")], failed = 0L)
}
for (r in results) cat(sprintf("  %-12s RD bias %+.4f rmse %.4f cover %.3f reject %.3f | pc bias %+.4f%s\n", r$config_id, r$rd$bias, r$rd$rmse,
                               r$rd$coverage, r$rd$rejection_rate, r$p_control$bias,
                               if (!is.null(r$mean_borrowed)) sprintf(" | borrowed %.1f trimmed %.0f%% SE/SD %.2f", r$mean_borrowed, 100 * r$mean_trimmed_frac, r$mean_se_rd / r$rd$sd_estimate) else ""))
out <- list(cell = spec, reps = R, results = results,
            estimator = list(method_id = "PSCL", version = "1.2", strata = "quantiles of the PS of all current participants (stra_ctl_only = FALSE)"),
            provenance = list(r_version = R.version.string, package_versions = package_versions(), timestamp = format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z"),
                              seconds = as.numeric(difftime(Sys.time(), t0, units = "secs"))))
jsonlite::write_json(out, out_path, auto_unbox = TRUE, digits = NA, null = "null", pretty = TRUE)
cat(sprintf("wrote %s (%d reps, %d PSCL failures, %.0fs)\n", out_path, R, fails, out$provenance$seconds))
