# B1 runs/4: the direct no-stratification and fixed-proportion posteriors of strategies.R against psrwe_powerp(prior_type
# "fixed") itself (Stan, 4 chains x 10,000 iterations), on the first data set of configurations 1, 7, 9 and 15.
#   Rscript check_fast.R      writes results/check_fast.csv
suppressPackageStartupMessages({ library(psrwe); library(jsonlite) }); source("dgp.R"); source("strategies.R"); source("configs.R")
dir.create("results", showWarnings = FALSE); out <- NULL
for (i in c(1, 7, 9, 15)) {
  cf <- CONFIGS[i, ]; tr <- fromJSON("truth.json")[[paste0("p", cf$p)]]; set.seed(20261203 + 100000 * i + 1)
  d <- gen_wang(cf$scen, cf$p, cf$N1, cf$outcome, b0 = tr$b0_binary); covs <- paste0("X", 1:cf$p)
  for (ns in c(1, 5)) {
    ps <- psrwe_est(d, v_covs = covs, v_grp = "grp", cur_grp_level = 1, ps_method = "logistic", nstrata = ns, trim_ab = "both")
    b <- psrwe_borrow(ps, total_borrow = cf$A2, method = "distance")
    set.seed(1); fp <- fast_post(b, cf$outcome)
    f <- suppressWarnings(psrwe_powerp(b, v_outcome = "y", outcome_type = cf$outcome, prior_type = "fixed", chains = 4, iter = 10000, warmup = 2000, refresh = 0, seed = 2))
    sm <- rstan::summary(f$stan_rst$ctl_post, pars = "theta")$summary; th <- rstan::extract(f$stan_rst$ctl_post, "theta")$theta
    out <- rbind(out, data.frame(config = cf$name, strata = ns, A = cf$A2, z_mean = (fp[["mean"]] - sm[, "mean"]) / sm[, "se_mean"],
                                 d_lo = fp[["lo"]] - quantile(th, 0.025), d_hi = fp[["hi"]] - quantile(th, 0.975), post_sd = sm[, "sd"]))
  }
}
write.csv(out, "results/check_fast.csv", row.names = FALSE); print(out)
