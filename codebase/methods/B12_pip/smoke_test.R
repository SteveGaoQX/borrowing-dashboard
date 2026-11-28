source(file.path(dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)[1]))), "..", "..", "smoke_env.R"))
# B12 PIP (Egidi, Pauli & Torelli 2022) as used in the WOW paper: Steve's PIP_functions.R checked three ways.
#  (1) binary: get_psi_binomial (Monte Carlo, S = 2000) vs the exact prior-predictive p-value of the beta-binomial mixture
#  (2) normal: get_psi_normal (Monte Carlo + kernel density) vs the exact HPD-type p-value by numerical integration
#  (3) normal with a common prior mean: the exact p-value equals the authors' closed form (priorconflictcheck.R)
# psi = weight of the WEAK component; the rule picks the smallest psi on the grid whose p-value reaches the threshold.
suppressPackageStartupMessages(library(RBesT))
pip <- new.env(); sys.source(file.path(SMOKE_DIR, "code", "steve_waic_gated", "PIP_functions.R"), envir = pip)

## exact references -------------------------------------------------------------------------------------------------------
bb_pmf <- function(k, n, a, b) exp(lchoose(n, k) + lbeta(k + a, n - k + b) - lbeta(a, b))
exact_p_binomial <- function(psi, y, n, a_inf, b_inf, a_w = 1, b_w = 1) {
  # mass of outcomes no more likely than the observed one. The comparison is not made on the mixture values: under a
  # large conflict the informative part is lost next to psi x the weak part in double precision (fixed 2026-11-27 after
  # Steve's review of PR 3; the same algorithm as code/exact/pip_exact.R and engines/R/29_engine_pip.R)
  k <- 0:n; uniform <- a_w == 1 && b_w == 1
  lI <- lchoose(n, k) + lbeta(k + a_inf, n - k + b_inf) - lbeta(a_inf, b_inf)
  lW <- if (uniform) rep(-log(n + 1), n + 1) else lchoose(n, k) + lbeta(k + a_w, n - k + b_w) - lbeta(a_w, b_w)
  pmf <- psi * exp(lW) + (1 - psi) * exp(lI); i0 <- y + 1
  if (psi == 1) return(sum(pmf[lW <= lW[i0] + 1e-12]))
  if (psi == 0) return(sum(pmf[lI <= lI[i0] + 1e-12]))
  w_equal <- if (uniform) rep(TRUE, n + 1) else if (a_w == b_w) (k == y | k == n - y) else (k == y)
  sum(pmf[ifelse(w_equal, lI <= lI[i0] + 1e-12, psi * (exp(lW) - exp(lW[i0])) + (1 - psi) * (exp(lI) - exp(lI[i0])) <= 0)])
}
exact_p_normal <- function(psi, ybar, n, sigma, mu_inf, tau_inf, mu_w, tau_w) {
  # P(f(Y) <= f(ybar)) for the two-normal prior predictive, exactly: find the region where f > f(ybar) (roots by uniroot on a
  # bracketing grid) and subtract its mass, computed with the mixture CDF
  s_w <- sqrt(tau_w^2 + sigma^2 / n); s_i <- sqrt(tau_inf^2 + sigma^2 / n)
  if (psi * dnorm(ybar, mu_w, s_w) + (1 - psi) * dnorm(ybar, mu_inf, s_i) == 0) return(0)   # density underflow (2026-11-27)
  f <- function(y) psi * dnorm(y, mu_w, s_w) + (1 - psi) * dnorm(y, mu_inf, s_i)
  F <- function(y) psi * pnorm(y, mu_w, s_w) + (1 - psi) * pnorm(y, mu_inf, s_i)
  f0 <- f(ybar); g <- function(y) f(y) - f0
  lo <- min(mu_w - 12 * s_w, mu_inf - 12 * s_i); hi <- max(mu_w + 12 * s_w, mu_inf + 12 * s_i)
  y <- sort(unique(c(seq(lo, hi, length.out = 20001), seq(mu_inf - 12 * s_i, mu_inf + 12 * s_i, length.out = 20001), ybar)))
  gy <- g(y); roots <- numeric(0)
  for (j in which(gy[-1] * gy[-length(gy)] < 0)) roots <- c(roots, uniroot(g, c(y[j], y[j + 1]), tol = 1e-13)$root)
  roots <- sort(unique(c(roots, y[gy == 0])))
  edges <- c(-Inf, roots, Inf); above <- 0
  for (j in seq_len(length(edges) - 1)) {
    mid <- if (is.infinite(edges[j])) edges[j + 1] - 1 else if (is.infinite(edges[j + 1])) edges[j] + 1 else (edges[j] + edges[j + 1]) / 2
    if (g(mid) > 0) above <- above + F(edges[j + 1]) - F(edges[j])
  }
  1 - above
}
authors_p_normal <- function(psi, sbar, n, theta0, sigmap, sigmaq)  # priorconflictcheck.R, data SD 1
  2 * (1 - psi * pnorm(abs(sbar - theta0) / sqrt(sigmaq^2 + 1 / n)) - (1 - psi) * pnorm(abs(sbar - theta0) / sqrt(sigmap^2 + 1 / n)))
pick <- function(grid, p, thr) { ok <- which(p >= thr); if (length(ok)) grid[min(ok)] else 1 }

## (1) binary: history 20/80, current 13/30 (and a conflicting 24/30), threshold 0.05 ------------------------------------
grid_b <- seq(0, 1, by = 0.02)
bin_case <- function(y, n = 30, xh = 20, nh = 80, thr = 0.05) {
  p_ex <- vapply(grid_b, exact_p_binomial, numeric(1), y = y, n = n, a_inf = 1 + xh, b_inf = 1 + nh - xh)
  psi_ex <- pick(grid_b, p_ex, thr)
  psi_mc <- vapply(1:20, function(s) { set.seed(s); pip$get_psi_binomial(y, n, 1 + xh, 1 + nh - xh, threshold = thr)$psi }, numeric(1))
  list(y = y, n = n, psi_exact = psi_ex, p_exact_monotone = all(diff(p_ex) >= -1e-12),
       psi_mc_median = median(psi_mc), psi_mc_range = range(psi_mc), mc_within_one_step = mean(abs(psi_mc - psi_ex) <= 0.02 + 1e-9))
}
b1 <- bin_case(13); b2 <- bin_case(24)

## (2) normal: sigma 3, n 50, history mean 0.5 with SE 0.3, weak N(0, 100^2) (the function defaults), two observed means
grid_n <- seq(0, 1, by = 0.01)
norm_case <- function(ybar, n = 50, sigma = 3, mu_inf = 0.5, tau_inf = 0.3, mu_w = 0, tau_w = 100, thr = 0.05) {
  p_ex <- vapply(grid_n, exact_p_normal, numeric(1), ybar = ybar, n = n, sigma = sigma, mu_inf = mu_inf, tau_inf = tau_inf, mu_w = mu_w, tau_w = tau_w)
  psi_ex <- pick(grid_n, p_ex, thr)
  psi_mc <- vapply(1:10, function(s) { set.seed(s); pip$get_psi_normal(ybar, n, sigma, mu_inf, tau_inf, mu_w, tau_w, threshold = thr)$psi }, numeric(1))
  list(ybar = ybar, psi_exact = psi_ex, p_exact_monotone = all(diff(p_ex) >= -1e-9),
       psi_mc_median = median(psi_mc), psi_mc_range = range(psi_mc), mc_within_two_steps = mean(abs(psi_mc - psi_ex) <= 0.02 + 1e-9))
}
n1 <- norm_case(0.9); n2 <- norm_case(2.0)

## (3) authors' closed form (common prior mean theta0 = 0, informative SD 4, weak SD 400, data SD 1, n = 100) -----------
sbar <- 1.2
p_auth <- vapply(grid_n, authors_p_normal, numeric(1), sbar = sbar, n = 100, theta0 = 0, sigmap = 4, sigmaq = 400)
p_mine <- vapply(grid_n, exact_p_normal, numeric(1), ybar = sbar, n = 100, sigma = 1, mu_inf = 0, tau_inf = 4, mu_w = 0, tau_w = 400)
auth_max_diff <- max(abs(p_auth - p_mine))

## end-to-end posterior of PIP_method_binary at the exact psi equals the conjugate mixture update -------------------------
set.seed(1); res <- pip$PIP_method_binary(13, 30, 20, 80)
post_ok <- abs(summary(res$posterior)["mean"] - summary(postmix(mixbeta(c(res$psi, 1, 1), c(1 - res$psi, 21, 61)), n = 30, r = 13))["mean"]) < 1e-12

numbers <- list(binary_13of30 = b1, binary_24of30 = b2, normal_ybar0.9 = n1, normal_ybar2.0 = n2,
                authors_closed_form_max_abs_diff = auth_max_diff, posterior_equals_conjugate_mixture = unname(post_ok))
str(numbers, give.attr = FALSE)
ok <- auth_max_diff < 1e-8 && post_ok && b1$p_exact_monotone && b2$p_exact_monotone   # the code ran and the exact references agree with the authors' closed form; MC-vs-exact differences are findings, not failures
smoke_write("B12", "PIP_functions.R (WOW, in-house)", "RBesT", if (ok) "ok" else "failed",
            sprintf("binary psi exact %.2f / %.2f, MC median %.2f / %.2f (within one grid step in %d%% / %d%% of 20 seeds); normal psi exact %.2f / %.2f, MC median %.2f / %.2f; authors' closed form reproduced to %.1e",
                    b1$psi_exact, b2$psi_exact, b1$psi_mc_median, b2$psi_mc_median, round(100 * b1$mc_within_one_step), round(100 * b2$mc_within_one_step),
                    n1$psi_exact, n2$psi_exact, n1$psi_mc_median, n2$psi_mc_median, auth_max_diff),
            numbers = numbers)
