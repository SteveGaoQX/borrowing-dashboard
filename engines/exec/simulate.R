#!/usr/bin/env Rscript
# Operating characteristics by simulation, in-process (no per-replicate R start-up).
#   Rscript exec/simulate.R --spec spec.json --out oc.json
# spec: {scenario_id, seed, reps, reps_by_method: {RMAP: 100}, n_treatment, n_control, p_treatment, p_control,
#        historical: [{study_id, n, p}], configurations: [{config_id, method_id, params}],
#        estimand: {...}, execution: {n_draws, credible_level}, rule: {threshold, probability}}
args <- commandArgs(trailingOnly = TRUE)
get_arg <- function(flag) { i <- match(flag, args); if (is.na(i) || i == length(args)) NULL else args[i + 1] }
root <- Sys.getenv("BORROWENGINES_ROOT", unset = "")
if (!nzchar(root)) {
  this <- sub("^--file=", "", grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE))
  root <- normalizePath(file.path(dirname(this), "..")); Sys.setenv(BORROWENGINES_ROOT = root)
}
if (file.exists(file.path(root, "renv", "activate.R"))) { Sys.setenv(RENV_PATHS_LIBRARY = file.path(root, "renv", "library")); source(file.path(root, "renv", "activate.R")) }
for (f in sort(list.files(file.path(root, "R"), pattern = "\\.R$", full.names = TRUE))) source(f)
options(borrowengines.skip_ess = TRUE)
spec <- read_json_file(get_arg("--spec")); out_path <- get_arg("--out")

engine_for <- function(cfg) {
  p <- cfg$params %||% list()
  switch(cfg$method_id,
    NO_BORROW = function(d, est, ex, rules) { r <- engine_pp_fixed_analytic(d, list(a0 = 0), est, ex, rules); r$borrowing$weight <- list(value = 0, definition = "none"); r },
    FULL_POOL = function(d, est, ex, rules) engine_pp_fixed_analytic(d, list(a0 = 1), est, ex, rules),
    PP_FIXED = function(d, est, ex, rules) engine_pp_fixed_analytic(d, p, est, ex, rules),
    NPP = function(d, est, ex, rules) engine_npp_quadrature(d, p, est, ex, rules),
    RMAP = function(d, est, ex, rules) engine_rmap_rbest(d, p, est, ex, rules),
    SAM = function(d, est, ex, rules) engine_sam_samprior(d, p, est, ex, rules),
    TEST_THEN_POOL = function(d, est, ex, rules) engine_test_then_pool(d, p, est, ex, rules),
    DISCOUNT_PRIOR = function(d, est, ex, rules) engine_discount_prior(d, p, est, ex, rules),
    COMMENSURATE = function(d, est, ex, rules) engine_commensurate_rstan(d, p, est, ex, rules),
    stop("no simulation engine for ", cfg$method_id))
}

simulate_dataset <- function(spec, rep_seed) {
  set.seed(rep_seed)
  hist <- lapply(spec$historical, function(h) list(study_id = h$study_id, arm = "control", n = h$n, x = rbinom(1, h$n, h$p)))
  list(schema_version = "0.1", dataset_id = sprintf("%s_rep", spec$scenario_id), endpoint = list(type = "binary", name = "response"),
       design = list(arms = 2, randomized = TRUE),
       current = list(treatment = list(n = spec$n_treatment, x = rbinom(1, spec$n_treatment, spec$p_treatment)),
                      control = list(n = spec$n_control, x = rbinom(1, spec$n_control, spec$p_control))),
       historical = hist, provenance = list(source = "synthetic", created_at = "sim"))
}

true_rd <- spec$p_treatment - spec$p_control
rule <- spec$rule %||% list(threshold = 0, probability = 0.975)
rules <- list(list(name = "rule", quantity = "risk_difference", direction = "greater", threshold = rule$threshold, probability = rule$probability))
est <- spec$estimand; ex <- spec$execution
results <- list(); t_start <- Sys.time()
for (cfg in spec$configurations) {
  reps <- as.integer((spec$reps_by_method %||% list())[[cfg$method_id]] %||% spec$reps)
  fn <- engine_for(cfg)
  rd_mean <- rd_lo <- rd_hi <- pc_mean <- w <- prob <- rep(NA_real_, reps); fails <- 0L; t0 <- Sys.time()
  for (i in seq_len(reps)) {
    rep_seed <- (spec$seed * 1000 + i) %% 2147483647        # keep inside R's integer range for any spec seed
    d <- simulate_dataset(spec, rep_seed)   # same datasets for every configuration
    ex_i <- ex; ex_i$seed <- rep_seed
    r <- tryCatch(suppressMessages(suppressWarnings(fn(d, est, ex_i, rules))), error = function(e) NULL)
    if (is.null(r)) { fails <- fails + 1L; next }
    erd <- r$estimates$risk_difference; epc <- r$estimates$p_control   # Bayesian summaries carry $mean, frequentist ones $estimate
    rd_mean[i] <- erd$mean %||% erd$estimate; rd_lo[i] <- erd$interval$lower; rd_hi[i] <- erd$interval$upper
    pc_mean[i] <- epc$mean %||% epc$estimate; w[i] <- r$borrowing$weight$value %||% NA_real_; prob[i] <- if (length(r$decision_probabilities)) r$decision_probabilities[[1]]$posterior_probability else if (length(r$frequentist_decisions)) 1 - r$frequentist_decisions[[1]]$p_value else NA_real_
  }
  ok <- !is.na(rd_mean); n_ok <- sum(ok)
  reject <- mean(prob[ok] > rule$probability); cover <- mean(rd_lo[ok] <= true_rd & true_rd <= rd_hi[ok])
  results[[length(results) + 1]] <- list(
    config_id = cfg$config_id, method_id = cfg$method_id, params = cfg$params %||% list(), reps = reps, fitted = n_ok, failed = fails,
    bias_rd = mean(rd_mean[ok]) - true_rd, rmse_rd = sqrt(mean((rd_mean[ok] - true_rd)^2)), sd_rd_estimate = sd(rd_mean[ok]),
    bias_pc = mean(pc_mean[ok]) - spec$p_control,
    coverage_rd = cover, coverage_mc_se = sqrt(cover * (1 - cover) / n_ok),
    rejection_rate = reject, rejection_mc_se = sqrt(reject * (1 - reject) / n_ok),
    rejection_is = if (abs(true_rd) < 1e-12) "type_I_error" else "power",
    rejection_rule = if (cfg$method_id %in% c("TEST_THEN_POOL")) sprintf("one-sided test, p < %g", 1 - rule$probability) else sprintf("posterior probability > %g", rule$probability),
    mean_interval_width = mean(rd_hi[ok] - rd_lo[ok]), mean_weight = if (all(is.na(w[ok]))) NULL else mean(w[ok], na.rm = TRUE),
    weight_definition = tryCatch(fn(simulate_dataset(spec, 1), est, ex, rules)$borrowing$weight$definition, error = function(e) NA),
    seconds = as.numeric(difftime(Sys.time(), t0, units = "secs")))
  cat(sprintf("%-14s reps=%d fitted=%d reject=%.3f cover=%.3f bias=%+.4f rmse=%.4f w=%s  (%.1fs)\n", cfg$config_id, reps, n_ok, reject, cover,
              results[[length(results)]]$bias_rd, results[[length(results)]]$rmse_rd, format(results[[length(results)]]$mean_weight %||% NA, digits = 3),
              results[[length(results)]]$seconds))
}
out <- list(scenario = spec[setdiff(names(spec), "configurations")], true_rd = true_rd, results = results,
            provenance = list(r_version = R.version.string, package_versions = package_versions(), timestamp = format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z"),
                              seconds = as.numeric(difftime(Sys.time(), t_start, units = "secs"))))
jsonlite::write_json(out, out_path, auto_unbox = TRUE, digits = NA, null = "null", pretty = TRUE)
cat("wrote", out_path, "\n")
