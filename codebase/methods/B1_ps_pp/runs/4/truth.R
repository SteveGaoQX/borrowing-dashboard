# B1 runs/4: truth for Wang et al. (2019). Continuous: theta = E(1_p' X | Z = 1) = 4 Phi(1) + (p - 4) (9.37 and 14.37 in
# Table 1). Binary: b0 with E(Y | Z = 1) = 0.4, from 2e6 current-study covariate vectors; theta = 0.4.
#   Rscript truth.R      (about 1 min; writes truth.json)
suppressPackageStartupMessages(library(jsonlite)); source("dgp.R"); set.seed(20261203)
out <- list()
for (p in c(10, 15)) {
  eta <- rowSums(gen_x(2e6, p, 1, "I"))
  b0 <- uniroot(function(b) mean(plogis(b + eta)) - 0.4, c(-30, 0), tol = 1e-12)$root
  out[[paste0("p", p)]] <- list(theta_continuous = 4 * pnorm(1) + p - 4, theta_continuous_mc = mean(eta), b0_binary = b0, theta_binary = 0.4)
}
write_json(out, "truth.json", auto_unbox = TRUE, digits = 10, pretty = TRUE); str(out)
