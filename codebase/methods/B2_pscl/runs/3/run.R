# B2 runs/3: degenerate check, a single PS stratum is the pooled composite likelihood over the retained external controls.
#   cd codebase/methods/B2_pscl/runs/3 && Rscript run.R           (a few seconds)
# Dataset synthetic_pscl_balanced_v1, n_strata = 1, A = 40. psrwe keeps the external controls whose PS lies inside the
# range of the current controls' PS (min < PS <= max, PS from a logistic regression of trial membership on the
# covariates). With one stratum the whole A goes to it and the control rate is (sum y_current + A * mean y_retained) /
# (n_current + A); the treatment rate is the current treated rate. Tolerance 1e-14.
source(file.path("..", "common.R"))
ds <- dataset("synthetic_pscl_balanced_v1.json"); A <- 40
r <- run_configuration(pscl_env(A, n_strata = 1), ds)
af <- pl_analysis_frame(ds, read_participant_level(ds)); fr <- af$frame
ps <- stats::glm(stats::reformulate(af$covariates, "grp"), family = stats::binomial(), data = fr)$fitted.values
cc <- fr$grp == 1 & fr$arm == "control"
keep <- fr$grp == 0 & ps > min(ps[cc]) & ps <= max(ps[cc])
y1 <- fr$y[cc]; y0 <- fr$y[keep]; pt <- mean(fr$y[fr$grp == 1 & fr$arm == "treatment"])
hand <- list(n_retained = sum(keep), realised_borrowing = A, p_control = (sum(y1) + A * mean(y0)) / (length(y1) + A),
             p_treatment = pt, risk_difference = pt - (sum(y1) + A * mean(y0)) / (length(y1) + A))
ours <- list(n_retained = r$borrowing$ps_diagnostics$trimming$n_retained, realised_borrowing = r$borrowing$weight$value,
             p_control = r$estimates$p_control$estimate, p_treatment = r$estimates$p_treatment$estimate,
             risk_difference = r$estimates$risk_difference$estimate)
diffs <- mapply(function(a, b) abs(a - b), ours, hand)
ok <- r$status == "ok" && all(diffs <= 1e-14)
cat(sprintf("one stratum, A = %d: retained %d external controls; max |adapter - closed form| %.2e\n", A, hand$n_retained, max(diffs)))
finish(list(versions = versions(), adapter = ours, closed_form = hand, abs_diff = as.list(diffs)), ok)
