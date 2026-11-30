# B4 runs/4, part 2: the platform's way of setting the cutoff, SAMprior::calibrate_cutoff_bin_2arm, at the paper's
# binary design. That function holds the historical data fixed and finds the cutoff whose exact type I error (all
# treated / control response counts enumerated) is 5% at theta_t = theta_c = the informative prior's mean. The paper
# instead calibrates over repeated draws of the historical data too (Table A1; run.R calib). Here the fixed-history
# cutoff is computed for SAM and PS-SAM_W on the historical data of the first 20 phi = 0 calibration replicates.
# For PS-SAM_W the PS-weighted prior comes from one simulated current cohort and is then frozen (the enumeration does not
# redraw current covariates or refit the PS model), so this is the frozen-prior calculation, not the full procedure.
#   cd codebase/methods/B4_ps_sam/runs/4 && Rscript conditional_cutoff.R      (about 3 min)
# Output: conditional_cutoff.json
source("sim.R")
suppressPackageStartupMessages(library(jsonlite))
out <- list()
for (r in 1:20) {
  set.seed(1e6 + r); d <- gen_data("binary", "S1", 0, 0)       # the same data as calibration replicate r (run.R calib binary)
  wt <- ps_weight(d, c("X1", "X2", "X3"))
  for (m in c("SAM prior", "PS-SAM_W")) {
    p1 <- if (m == "SAM prior") pi1_binary(d$yh) else pi1_binary(wt$y, wt$w)
    C <- suppressMessages(calibrate_cutoff_bin_2arm(if.prior = p1, nf.prior = mixbeta(c(1, 1, 1)), n.t = SETTINGS$n_t,
                          n = SETTINGS$n_c, delta = SETTINGS$binary$delta, method = "SAM"))
    out[[length(out) + 1]] <- data.frame(rep = r, method = m, theta_h = unname(summary(p1)["mean"]),
                                         n_star = unname(p1[2, 1] + p1[3, 1] - 2), cutoff = C$cutoff,
                                         type1_minus_target = C$objective)
  }
}
out <- do.call(rbind, out)
sm <- aggregate(cutoff ~ method, out, function(x) c(min = min(x), median = median(x), max = max(x)))
write_json(list(versions = list(SAMprior = as.character(packageVersion("SAMprior")), RBesT = as.character(packageVersion("RBesT"))),
                per_dataset = out, summary = sm), "conditional_cutoff.json", auto_unbox = TRUE, digits = 6, pretty = TRUE)
print(sm)
