# B2 runs/1: the platform's PSCL adapter (psrwe) against an independent base-R implementation, binary endpoint.
#   cd codebase/methods/B2_pscl/runs/1 && Rscript run.R            (about 5 s)
#   Rscript run.R --freeze   rewrites expected.json from the independent implementation (only when the reference changes)
# For 3 example datasets x 2 allocation rules x total_borrow A in {0, 40, 150}: the adapter (engines/R/16_engine_pscl.R,
# which calls psrwe) and pscl_reference() (engines/R/17_reference_pscl.R, base R only, no psrwe code) must give the same
# p_control, p_treatment, risk_difference (estimate, jackknife SE, Wald 95 % limits), the same per-stratum borrowed
# amounts A_s and lambda_s, and the same number of trimmed external controls, to 1e-12. The per-stratum overlap
# coefficients are psrwe's (plugged into the reference); they are checked separately against the reference's own
# kernel-density integration, to 1e-3 (quadrature error).
source(file.path("..", "common.R"))
freeze <- "--freeze" %in% commandArgs(TRUE)
q <- c("p_control", "p_treatment", "risk_difference")
cells <- list(); ref_all <- list(); worst <- 0; worst_ovl <- 0; ok <- TRUE
for (name in c("balanced", "imbalanced", "imbalanced_drift")) {
  ds <- dataset(sprintf("synthetic_pscl_%s_v1.json", name))
  af <- pl_analysis_frame(ds, read_participant_level(ds))
  for (alloc in c("distance", "inverse_distance")) for (A in c(0, 40, 150)) {
    key <- sprintf("%s|%s|A=%g", name, alloc, A)
    r <- run_configuration(pscl_env(A, alloc), ds)
    st <- r$borrowing$ps_diagnostics$strata
    ovl <- vapply(st, `[[`, numeric(1), "overlap")
    ref <- pscl_reference(af$frame, af$covariates, 5, A, alloc, 0.95, ovl = ovl)
    ours <- c(unlist(lapply(q, function(k) { e <- r$estimates[[k]]; setNames(c(e$estimate, e$se, e$interval$lower, e$interval$upper), paste(k, c("est", "se", "lo", "hi"))) })),
              setNames(vapply(st, `[[`, numeric(1), "n_borrow"), paste0("A_s", 1:5)),
              setNames(vapply(st, `[[`, numeric(1), "lambda"), paste0("lambda_s", 1:5)),
              n_trimmed = r$borrowing$ps_diagnostics$trimming$n_trimmed)
    theirs <- c(unlist(lapply(q, function(k) setNames(c(ref[[k]]$estimate, ref[[k]]$se, ref[[k]]$lower, ref[[k]]$upper), paste(k, c("est", "se", "lo", "hi"))))),
                setNames(ref$strata$n_borrow, paste0("A_s", 1:5)), setNames(ref$strata$lambda, paste0("lambda_s", 1:5)), n_trimmed = ref$n_trimmed)
    d <- max(abs(ours - theirs)); worst <- max(worst, d)
    dov <- max(abs(ovl - pscl_reference(af$frame, af$covariates, 5, A, alloc)$strata$overlap)); worst_ovl <- max(worst_ovl, dov)
    ok <- ok && r$status == "ok" && d <= 1e-12 && dov <= 1e-3
    cells[[key]] <- list(status = r$status, adapter = as.list(ours), max_abs_diff_vs_reference = d, overlap_max_abs_diff = dov)
    ref_all[[key]] <- as.list(theirs)
  }
}
if (freeze) write_json(list(source = "pscl_reference() (engines/R/17_reference_pscl.R), base R, with psrwe's overlaps plugged in",
                            tolerance = 1e-12, overlap_tolerance = 1e-3, cells = ref_all), "expected.json", auto_unbox = TRUE, digits = NA, pretty = TRUE)
exp <- read_json("expected.json")
d_frozen <- max(vapply(names(cells), function(k) max_abs_diff(cells[[k]]$adapter, exp$cells[[k]]), 0))
ok <- ok && d_frozen <= 1e-12
cat(sprintf("18 configurations: max |adapter - reference| %.2e, vs frozen expected.json %.2e; overlap max diff %.2e\n", worst, d_frozen, worst_ovl))
finish(list(versions = versions(), max_abs_diff_vs_reference = worst, max_abs_diff_vs_expected_json = d_frozen,
            overlap_max_abs_diff = worst_ovl, cells = cells), ok)
