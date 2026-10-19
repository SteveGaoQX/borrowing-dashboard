source(file.path(dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)[1]))), "..", "..", "smoke_env.R"))
# B2 PSCL smoke test. Runs the platform's validated psrwe adapter (engines/R/16_engine_pscl.R:
# psrwe_est -> psrwe_borrow -> psrwe_compl -> psrwe_ci) on examples/datasets/synthetic_pscl_imbalanced_v1
# (100 treated + 50 control current, 300 external controls, 4 covariates, binary outcome) at total_borrow
# A = 0 and A = 40, and checks it against the independent base-R implementation pscl_reference()
# (engines/R/17_reference_pscl.R) with psrwe's overlap coefficients plugged in, as engines/tests/testthat/test-pscl.R does.
# Deterministic: no MCMC; the seed is passed for completeness. Runtime about 2 s.
ROW <- "B2"; CHOSEN <- "psrwe via engines/R/16_engine_pscl.R (engine_pscl_psrwe)"
res <- tryCatch({
  for (f in sort(list.files(file.path(SMOKE_ROOT, "engines", "R"), pattern = "\\.R$", full.names = TRUE))) source(f)
  suppressPackageStartupMessages(library(psrwe))
  p <- file.path(SMOKE_ROOT, "examples", "datasets", "synthetic_pscl_imbalanced_v1.json")
  ds <- read_json_file(p); attr(ds, "base_dir") <- dirname(p)
  af <- pl_analysis_frame(ds, read_participant_level(ds))
  env <- function(A) list(
    config = list(config_id = "smoke", method_id = "PSCL", role = "primary", label = "PSCL",
                  params = list(total_borrow = A, n_strata = 5, allocation = "distance", stderr_method = "jk")),
    estimand = list(quantities = list("p_control", "p_treatment", "risk_difference"),
                    treatment_prior = list(dist = "beta", a = 1, b = 1), control_vague_prior = list(dist = "beta", a = 1, b = 1)),
    execution = list(seed = 7, n_draws = 1000, credible_level = 0.95), decision_rules = list(),
    data_hash = "sha256:smoke", config_hash = "sha256:smoke", method_version = "1.0")
  out <- list(); maxdiff <- 0
  for (A in c(0, 40)) {
    r <- run_configuration(env(A), ds)
    if (!identical(r$status, "ok")) stop(sprintf("engine failed at A = %g: %s", A, r$error))
    st <- r$borrowing$ps_diagnostics$strata
    ovl <- vapply(st, `[[`, numeric(1), "overlap")
    ref <- pscl_reference(af$frame, af$covariates, 5, A, "distance", 0.95, ovl = ovl)
    for (q in c("p_control", "p_treatment", "risk_difference")) {
      e <- r$estimates[[q]]
      maxdiff <- max(maxdiff, abs(e$estimate - ref[[q]]$estimate), abs(e$se - ref[[q]]$se),
                     abs(e$interval$lower - ref[[q]]$lower), abs(e$interval$upper - ref[[q]]$upper))
    }
    maxdiff <- max(maxdiff, abs(vapply(st, `[[`, numeric(1), "lambda") - ref$strata$lambda))
    tag <- paste0("A", A)
    out[[paste0(tag, "_p_control")]] <- r$estimates$p_control$estimate
    out[[paste0(tag, "_p_control_se")]] <- r$estimates$p_control$se
    out[[paste0(tag, "_risk_difference")]] <- r$estimates$risk_difference$estimate
    out[[paste0(tag, "_risk_difference_ci")]] <- c(r$estimates$risk_difference$interval$lower, r$estimates$risk_difference$interval$upper)
    out[[paste0(tag, "_realised_borrow")]] <- r$borrowing$weight$value
    out[[paste0(tag, "_lambda_s")]] <- vapply(st, `[[`, numeric(1), "lambda")
    out[[paste0(tag, "_n_trimmed")]] <- r$borrowing$ps_diagnostics$trimming$n_trimmed
  }
  out$max_abs_diff_vs_pscl_reference <- maxdiff
  out$truth_p_control <- ds$provenance$truth$p_control
  out$truth_risk_difference <- ds$provenance$truth$risk_difference
  if (maxdiff > 1e-12) stop(sprintf("psrwe adapter disagrees with pscl_reference by %.3g (> 1e-12)", maxdiff))
  list(status = "ok", numbers = out, error = NULL,
       summary = sprintf("PSCL on synthetic_pscl_imbalanced_v1: p_control %.4f (A=0) -> %.4f (A=40, SE %.4f -> %.4f); RD %.4f; equals pscl_reference to %.1e",
                         out$A0_p_control, out$A40_p_control, out$A0_p_control_se, out$A40_p_control_se, out$A40_risk_difference, maxdiff))
}, error = function(e) list(status = "failed", numbers = list(), error = conditionMessage(e), summary = "PSCL smoke test errored"))
smoke_write(ROW, CHOSEN, "psrwe", res$status, res$summary, numbers = res$numbers, error = res$error)
