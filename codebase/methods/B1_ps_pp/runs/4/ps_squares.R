# B1 runs/4, sensitivity: Scenario I with squared terms of the continuous covariates (X5-Xp) added to the logistic PS.
# The paper does not give its simulation PS model; in Scenario I the external covariates have a larger variance, which a
# PS linear in X cannot see. No stratification and fixed proportion, 500 data sets (seed 20261204 + 100000 config + r).
#   Rscript ps_squares.R <Scenario I configuration: 1-4 or 9-12>      writes results/ps_squares_<name>.csv (about 5 min)
suppressPackageStartupMessages({ library(psrwe); library(jsonlite) }); source("dgp.R"); source("strategies.R"); source("configs.R")
i <- as.integer(commandArgs(TRUE)[1]); cf <- CONFIGS[i, ]; stopifnot(cf$scen == "I")
tr <- fromJSON("truth.json")[[paste0("p", cf$p)]]; th <- if (cf$outcome == "binary") 0.4 else tr$theta_continuous
fml <- as.formula(paste("grp ~", paste(paste0("X", 1:cf$p), collapse = " + "), "+", paste(sprintf("I(X%d^2)", 5:cf$p), collapse = " + ")))
dir.create("results", showWarnings = FALSE); out <- NULL
for (r in 1:500) {
  set.seed(20261204 + 100000 * i + r); d <- gen_wang(cf$scen, cf$p, cf$N1, cf$outcome, b0 = tr$b0_binary)
  covs <- paste0("X", 1:cf$p)
  for (ns in c(1, 5)) {
    ps <- psrwe_est(d, v_covs = covs, v_grp = "grp", cur_grp_level = 1, ps_fml = fml, nstrata = ns, trim_ab = "both")
    for (A in c(cf$A1, cf$A2)) {
      fp <- fast_post(psrwe_borrow(ps, total_borrow = A, method = "distance"), cf$outcome)
      out <- rbind(out, data.frame(config = cf$name, A = A, strategy = if (ns == 1) "no_stratification" else "fixed_proportion", rep = r,
                                   err = fp[["mean"]] - th, width = fp[["hi"]] - fp[["lo"]], cover = fp[["lo"]] <= th & th <= fp[["hi"]],
                                   n0_trimmed = sum(!is.na(ps$data[["_strata_"]]) & ps$data[["_grp_"]] == 0)))
    }
  }
}
write.csv(out, sprintf("results/ps_squares_%s.csv", cf$name), row.names = FALSE)
