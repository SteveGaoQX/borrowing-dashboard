# B2 runs/5: the PSCL adapter against the independent base-R implementation, continuous endpoint.
#   cd codebase/methods/B2_pscl/runs/5 && Rscript run.R            (a few seconds)
#   Rscript run.R --freeze   rewrites expected.json from the independent implementation
# Dataset synthetic_pscl_continuous_imbalanced_v1 (identity-link outcome, residual SD 6, external covariates shifted
# 0.5 SD), 5 strata, allocation in {distance, inverse_distance}, A in {0, 40, 150}: mean_control, mean_treatment,
# mean_difference (estimate, jackknife SE, Wald 95 % limits) and A_s, lambda_s against
# pscl_reference(outcome_type = "continuous") with psrwe's overlaps, to 1e-12. Plus A = 0 by hand: post-stratified
# current-only means with sample-SD / sqrt(n) SEs, to 1e-12.
source(file.path("..", "common.R"))
freeze <- "--freeze" %in% commandArgs(TRUE)
ds <- dataset("synthetic_pscl_continuous_imbalanced_v1.json")
af <- pl_analysis_frame(ds, read_participant_level(ds))
q <- c("mean_control", "mean_treatment", "mean_difference")
cells <- list(); ref_all <- list(); worst <- 0; ok <- TRUE
for (alloc in c("distance", "inverse_distance")) for (A in c(0, 40, 150)) {
  key <- sprintf("%s|A=%g", alloc, A)
  r <- run_configuration(pscl_env(A, alloc, continuous = TRUE), ds)
  st <- r$borrowing$ps_diagnostics$strata; ovl <- vapply(st, `[[`, numeric(1), "overlap")
  ref <- pscl_reference(af$frame, af$covariates, 5, A, alloc, 0.95, ovl = ovl, outcome_type = "continuous")
  ours <- c(unlist(lapply(q, function(k) { e <- r$estimates[[k]]; setNames(c(e$estimate, e$se, e$interval$lower, e$interval$upper), paste(k, c("est", "se", "lo", "hi"))) })),
            setNames(vapply(st, `[[`, numeric(1), "n_borrow"), paste0("A_s", 1:5)), setNames(vapply(st, `[[`, numeric(1), "lambda"), paste0("lambda_s", 1:5)))
  theirs <- c(unlist(lapply(q, function(k) setNames(c(ref[[k]]$estimate, ref[[k]]$se, ref[[k]]$lower, ref[[k]]$upper), paste(k, c("est", "se", "lo", "hi"))))),
              setNames(ref$strata$n_borrow, paste0("A_s", 1:5)), setNames(ref$strata$lambda, paste0("lambda_s", 1:5)))
  d <- max(abs(ours - theirs)); worst <- max(worst, d); ok <- ok && r$status == "ok" && d <= 1e-12
  cells[[key]] <- list(status = r$status, adapter = as.list(ours), max_abs_diff_vs_reference = d); ref_all[[key]] <- as.list(theirs)
}
# A = 0 by hand
r0 <- run_configuration(pscl_env(0, "distance", continuous = TRUE), ds)
ps <- psrwe::psrwe_est(af$frame, v_covs = af$covariates, v_grp = "grp", cur_grp_level = 1, v_arm = "arm", ctl_arm_level = "control", nstrata = 5)
d0 <- ps$data[ps$data$grp == 1, ]; by <- split(d0, d0[["_strata_"]])
mu <- function(s, a) mean(s$y[s$arm == a]); se <- function(s, a) sd(s$y[s$arm == a]) / sqrt(sum(s$arm == a)); n <- function(s, a) sum(s$arm == a)
nc <- vapply(by, n, 0, "control"); nt <- vapply(by, n, 0, "treatment"); w <- (nc + nt) / sum(nc + nt)
hand <- c(mean_control = sum(nc / sum(nc) * vapply(by, mu, 0, "control")),
          mean_control_se = sqrt(sum((nc / sum(nc))^2 * vapply(by, se, 0, "control")^2)),
          mean_difference_se = sqrt(sum(w^2 * (vapply(by, se, 0, "treatment")^2 + vapply(by, se, 0, "control")^2))))
got <- c(mean_control = r0$estimates$mean_control$estimate, mean_control_se = r0$estimates$mean_control$se,
         mean_difference_se = r0$estimates$mean_difference$se)
d_hand <- max(abs(got - hand)); ok <- ok && d_hand <= 1e-12
if (freeze) write_json(list(source = "pscl_reference(outcome_type = 'continuous') (engines/R/17_reference_pscl.R), base R, with psrwe's overlaps plugged in; A = 0 by hand",
                            tolerance = 1e-12, cells = ref_all, A0_by_hand = as.list(hand)), "expected.json", auto_unbox = TRUE, digits = NA, pretty = TRUE)
exp <- read_json("expected.json")
d_frozen <- max(c(vapply(names(cells), function(k) max_abs_diff(cells[[k]]$adapter, exp$cells[[k]]), 0), max_abs_diff(got, exp$A0_by_hand)))
ok <- ok && d_frozen <= 1e-12
cat(sprintf("6 configurations: max |adapter - reference| %.2e; A = 0 by hand %.2e; vs frozen expected.json %.2e\n", worst, d_hand, d_frozen))
finish(list(versions = versions(), max_abs_diff_vs_reference = worst, A0_max_abs_diff_by_hand = d_hand,
            max_abs_diff_vs_expected_json = d_frozen, cells = cells, A0 = list(adapter = as.list(got), by_hand = as.list(hand))), ok)
