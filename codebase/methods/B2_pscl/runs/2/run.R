# B2 runs/2: degenerate check, total_borrow A = 0 is the post-stratified current-only analysis (binary).
#   cd codebase/methods/B2_pscl/runs/2 && Rscript run.R           (a few seconds)
# Dataset synthetic_pscl_imbalanced_v1, 5 PS strata, jackknife SE. With A = 0 no external control is used, so:
#   (a) p_control = the crude current-control rate (50 controls in 5 quantile strata of 10, so the stratified rate is the
#       crude rate exactly), and the risk difference and SEs are the post-stratified ones computed by hand from the strata
#       psrwe assigned: sum_s w_s (pt_s - pc_s) with w_s = n_s / n, binomial Wald SEs;
#   (b) flipping every external outcome (y -> 1 - y) changes nothing at A = 0, and does change the result at A = 50.
# Tolerance 1e-14.
source(file.path("..", "common.R"))
ds <- dataset("synthetic_pscl_imbalanced_v1.json")
r0 <- run_configuration(pscl_env(0), ds)
df <- read_participant_level(ds); af <- pl_analysis_frame(ds, df)
ps <- psrwe_est(af$frame, v_covs = af$covariates, v_grp = "grp", cur_grp_level = 1, v_arm = "arm", ctl_arm_level = "control", nstrata = 5)
d <- ps$data[ps$data$grp == 1, ]; by <- split(d, d[["_strata_"]])
rate <- function(s, a) mean(s$y[s$arm == a]); n <- function(s, a) sum(s$arm == a)
pc <- vapply(by, rate, 0, "control"); pt <- vapply(by, rate, 0, "treatment")
nc <- vapply(by, n, 0, "control"); nt <- vapply(by, n, 0, "treatment"); w <- (nc + nt) / sum(nc + nt)
cc <- ds$current$control
hand <- list(p_control = cc$x / cc$n, risk_difference = sum(w * (pt - pc)),
             risk_difference_se = sqrt(sum(w^2 * (pt * (1 - pt) / nt + pc * (1 - pc) / nc))),
             p_control_se = sqrt(sum((nc / sum(nc))^2 * pc * (1 - pc) / nc)))
ours <- list(p_control = r0$estimates$p_control$estimate, risk_difference = r0$estimates$risk_difference$estimate,
             risk_difference_se = r0$estimates$risk_difference$se, p_control_se = r0$estimates$p_control$se)
diffs <- mapply(function(a, b) abs(a - b), ours, hand)
# (b) flip every external outcome
tmp <- tempfile("pscl"); dir.create(tmp)
fl <- df; h <- fl$source == "historical"; fl$outcome[h] <- 1L - fl$outcome[h]
utils::write.csv(fl, file.path(tmp, "p.csv"), row.names = FALSE)
dsf <- ds; dsf$participant_level$path <- "p.csv"; dsf$historical[[1]]$x <- dsf$historical[[1]]$n - dsf$historical[[1]]$x; attr(dsf, "base_dir") <- tmp
same_at_0 <- isTRUE(all.equal(run_configuration(pscl_env(0), dsf)$estimates, r0$estimates))
differs_at_50 <- !isTRUE(all.equal(run_configuration(pscl_env(50), dsf)$estimates, run_configuration(pscl_env(50), ds)$estimates))
ok <- r0$status == "ok" && all(diffs <= 1e-14) && r0$borrowing$weight$value == 0 &&
  all(vapply(r0$borrowing$ps_diagnostics$strata, `[[`, numeric(1), "n_borrow") == 0) && same_at_0 && differs_at_50
cat(sprintf("A = 0: max |adapter - by hand| %.2e; flipped external outcomes: unchanged at A = 0 %s, changed at A = 50 %s\n",
            max(diffs), same_at_0, differs_at_50))
finish(list(versions = versions(), adapter = ours, by_hand = hand, abs_diff = as.list(diffs),
            realised_borrowing = r0$borrowing$weight$value, flipped_unchanged_at_A0 = same_at_0, flipped_changes_at_A50 = differs_at_50), ok)
