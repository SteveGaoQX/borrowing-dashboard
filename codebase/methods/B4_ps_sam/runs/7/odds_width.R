# B4 runs/7 (decision 1): prior odds and the width of the vague component are one knob.
# SAM's posterior odds of the vague component are (R / k) * m_V / m_I (R: the likelihood ratio of the PPR weight,
# k: prior odds, m_V, m_I: prior-predictive densities of the current-control mean). For a vague N(mu_V, tau^2) much
# wider than the data, m_V ~ 1 / sqrt(tau^2 + se^2), so (k = 0.003, tau = 711) and (k = 0.3, tau = 7.11) give nearly
# the same posterior weights: 0.3 / 0.003 = 100 and sqrt(711^2 + se^2) / sqrt(7.11^2 + se^2) is about 99.
# Checked here with SAMprior / RBesT against the formula, over current means within +-1 SD of the history.
suppressPackageStartupMessages({ library(SAMprior); library(RBesT) })
sig <- 7.11; nc <- 50; se <- sig / sqrt(nc); mh <- 22.15; nstar <- 250
inf <- mixnorm(c(1, mh, sig / sqrt(nstar)), sigma = sig)
post_w <- function(ybar, k, vague) {
  w <- SAM_weight(if.prior = inf, theta.h = mh, delta = 0.1 * sig, method.w = "PPR", prior.odds = k, m = ybar, n = nc, sigma = sig)
  pr <- mixnorm(c(w, mh, sig / sqrt(nstar)), c(1 - w, vague[1], vague[2]), sigma = sig)
  unname(postmix(pr, m = ybar, se = se)[1, 1])
}
formula_w <- function(ybar, k, vague) {
  R <- exp(max(-0.5 * nc * (0.1 * sig) * (0.1 * sig - 2 * ybar + 2 * mh) / sig^2, -0.5 * nc * (0.1 * sig) * (0.1 * sig + 2 * ybar - 2 * mh) / sig^2))
  mI <- dnorm(ybar, mh, sqrt(sig^2 / nstar + se^2)); mV <- dnorm(ybar, vague[1], sqrt(vague[2]^2 + se^2))
  1 / (1 + (R / k) * mV / mI)
}
y <- mh + seq(-1, 1, by = 0.05) * sig
A <- vapply(y, post_w, 0, k = 0.003, vague = c(0, 711)); B <- vapply(y, post_w, 0, k = 0.3, vague = c(mh, sig))
FA <- vapply(y, formula_w, 0, k = 0.003, vague = c(0, 711)); FB <- vapply(y, formula_w, 0, k = 0.3, vague = c(mh, sig))
cat(sprintf("formula vs RBesT: max |difference| %.2g (A), %.2g (B)\n", max(abs(A - FA)), max(abs(B - FB))))
cat(sprintf("posterior informative weight, A vs B: max |difference| %.3f over +-1 SD; %.3f over +-0.5 SD\n",
            max(abs(A - B)), max(abs(A - B)[abs(y - mh) <= 0.5 * sig + 1e-9])))
print(round(data.frame(drift_sd = (y - mh) / sig, A = A, B = B)[seq(1, length(y), by = 5), ], 3), row.names = FALSE)
jsonlite::write_json(list(formula_vs_rbest = max(abs(c(A - FA, B - FB))), max_diff_1sd = max(abs(A - B)),
                          max_diff_05sd = max(abs(A - B)[abs(y - mh) <= 0.5 * sig + 1e-9])),
                     "odds_width.json", auto_unbox = TRUE, digits = NA, pretty = TRUE)
