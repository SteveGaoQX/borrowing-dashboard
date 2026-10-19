# IN-HOUSE REFERENCE IMPLEMENTATION — NOT VALIDATED, NOT THE AUTHORS' CODE.
# Written 2026-10-19 (round-1 agent) from the paper text only, because the authors' R code in the Biometrics
# Supplementary Material has not been retrieved.
#
# Method: prior-data-conflict calibrated power prior (PDCCPP), Nikolakopoulos, van der Tweel & Roes (2018),
# Biometrics 74(3):874-880, doi:10.1111/biom.12835. Local PDF: stat_ai/borrowing_review/papers/12_Nikolakopoulos2018_*.pdf
#
# Scope exactly as in the paper: normal outcome, KNOWN variance, flat initial prior, ONE historical study.
#   One-sample (section 3.2): X_i ~ N(mu, s2), current mean xbar from n1 obs, historical mean mu0 from n0 obs.
#   Two-group  (section 7, eq. 12): standardized treatment effect with sigma = 1 and n per group; use the same
#     functions with s2 = 2 (variance of a difference of two means is 2/n), mu0 = delta0, xbar = delta_hat.
# The paper defines nothing for binary, count or time-to-event outcomes (its discussion mentions a beta-binomial
# extension without specifying it); these functions refuse nothing but are meaningful only for the normal case.
#
# Equations implemented:
#   eq. (4)/(8)  gamma_hat = min( max{ gamma : ppp(D0, gamma) >= c }, 1 ), with the two-sided prior predictive
#                p-value ppp = 2 min{ P(Xpr >= xbar), P(Xpr <= xbar) }, Xpr | gamma ~ N(mu0, s2/(gamma n0) + s2/n1)
#   eq. (9)      closed form of (8): gamma_hat = (s2/n0) / ( ((xbar - mu0)/z)^2 - s2/n1 ) when xbar lies outside the
#                100(1-c)% prior predictive interval at gamma = 1, else 1; z = z_{1-c/2}, c = 2 (1 - Phi(z))
#   eq. (6)      posterior mu | D1, gamma ~ N( (gamma n0 mu0 + n1 xbar) / (gamma n0 + n1), s2 / (gamma n0 + n1) )
#   eq. (7)      type I error for a FIXED gamma, H0: mu = 0 vs H1: mu > 0, reject if P(mu > 0 | D) > eta
#   eq. (10)     predictive test-then-pool (PTtP): gamma = 1 inside the predictive interval, else 0
#   type I error of the data-dependent rules (eq. 11): computed here by numerical integration over the sampling
#                distribution of xbar under mu = 0 (fine grid), not by the truncated-normal decomposition of eq. 11.

pdccpp_ppp <- function(gamma, xbar, mu0, s2, n0, n1) {
  sdp <- sqrt(s2 / (gamma * n0) + s2 / n1)
  2 * min(pnorm(xbar, mu0, sdp), pnorm(xbar, mu0, sdp, lower.tail = FALSE))
}

# eq. (9), closed form. z = z_{1-c/2} >= 0.
pdccpp_gamma <- function(xbar, mu0, s2, n0, n1, z) {
  stopifnot(z >= 0, s2 > 0, n0 > 0, n1 > 0)
  if (z == 0) return(if (xbar == mu0) 1 else 0)
  q <- ((xbar - mu0) / z)^2 - s2 / n1
  if (q <= s2 / n0) return(1)          # xbar inside the 100(1-c)% predictive interval at gamma = 1
  (s2 / n0) / q
}

# eq. (4)/(8) solved numerically (independent of the closed form): largest gamma in (0, 1] with ppp >= c.
# ppp is decreasing in gamma for xbar != mu0, so this is a root of ppp(gamma) - c.
pdccpp_gamma_numeric <- function(xbar, mu0, s2, n0, n1, z) {
  cc <- 2 * pnorm(z, lower.tail = FALSE)
  if (pdccpp_ppp(1, xbar, mu0, s2, n0, n1) >= cc) return(1)
  f <- function(g) pdccpp_ppp(g, xbar, mu0, s2, n0, n1) - cc
  if (f(1e-12) < 0) return(0)
  uniroot(f, c(1e-12, 1), tol = 1e-14)$root
}

# eq. (6)
pdccpp_posterior <- function(xbar, mu0, s2, n0, n1, gamma) {
  prec_n <- gamma * n0 + n1
  list(mean = (gamma * n0 * mu0 + n1 * xbar) / prec_n, var = s2 / prec_n, ess = gamma * n0)
}

# eq. (10)
pttp_gamma <- function(xbar, mu0, s2, n0, n1, z) {
  sdp <- sqrt(s2 / n0 + s2 / n1)
  if (abs(xbar - mu0) <= z * sdp) 1 else 0
}

# eq. (7): type I error with a fixed gamma (closed form)
typeI_fixed_gamma <- function(gamma, mu0, s2, n0, n1, eta) {
  s <- sqrt(s2)
  pnorm((s * sqrt(gamma * n0 + n1) * qnorm(1 - eta) + gamma * n0 * mu0) / (sqrt(n1) * s))
}

# type I error of a data-dependent rule gamma(xbar): integrate the rejection indicator over xbar ~ N(0, s2/n1).
typeI_rule <- function(rule, mu0, s2, n0, n1, eta, z, n_grid = 400001, width_sd = 10) {
  sd1 <- sqrt(s2 / n1)
  xg <- seq(-width_sd * sd1, width_sd * sd1, length.out = n_grid)
  rej <- vapply(xg, function(x) {
    g <- rule(x, mu0, s2, n0, n1, z)
    p <- pdccpp_posterior(x, mu0, s2, n0, n1, g)
    pnorm(0, p$mean, sqrt(p$var), lower.tail = FALSE) > eta
  }, logical(1))
  sum(rej * dnorm(xg, 0, sd1)) * (xg[2] - xg[1])
}
