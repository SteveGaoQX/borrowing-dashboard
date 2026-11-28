# B12 PIP (Egidi, Pauli & Torelli 2022): exact prior-data conflict p-values and psi selection.
# Written 2026-11-15 (Sijia Zhu, with Claude) as the exact reference that replaces the Monte Carlo p-value of
# ../steve_waic_gated/PIP_functions.R (left untouched). Binary: beta-binomial mixture, exact. Normal: the exact
# HPD-type p-value of the two-normal prior predictive, taken over from ../../smoke_test.R (exact_p_normal).
# exact beta-binomial mixture calculation.
#
# Prior for the current control rate p_c:
#   (1 - psi) * Beta(a0 + x_h, b0 + n_h - x_h)   informative (historical posterior)
#   +   psi   * Beta(a_w, b_w)                    weakly informative
# Conflict check (HPD-type / Box p-value): with m() the prior predictive pmf of X ~ Bin(n, p_c),
#   p(psi) = P_m( m(X) <= m(x_obs) )
# psi is the smallest value on the grid with p(psi) >= alpha (WOW rule, the paper's Eq. 6). With the uniform weak
# component Beta(1, 1) p(psi) was non-decreasing in psi in every case checked, so this equals the author's "smallest
# p-value among passing psi"; with other weak components it need not be monotone (../../runs/10), and the two rules can
# then differ.
# 2026-11-27: pip_binary_pvalue and pip_normal_pvalue fixed after Steve's review of PR 3 (large conflicts; see below).

pip_ldbetabinom <- function(x, n, a, b) {
  lchoose(n, x) + lbeta(x + a, n - x + b) - lbeta(a, b)
}
pip_dbetabinom <- function(x, n, a, b) exp(pip_ldbetabinom(x, n, a, b))

# m(k) = (1 - psi) I(k) + psi W(k). The comparison m(k) <= m(x) is not made on the mixture values: under a large conflict
# I(k) is far below psi W(k) and is lost in double precision (or inside a tolerance), so outcomes more probable than x
# were counted as ties and p came out too large (the version before 2026-11-27 had this error; Steve's review of PR 3).
# Where W(k) = W(x) the weak part cancels and the comparison is I(k) <= I(x) on the log scale; elsewhere it is the sign
# of the difference. rel_tol (log scale) counts exact ties, e.g. of a symmetric pmf, as <=. Same function as the engine
# (engines/R/29_engine_pip.R); checked against exact rational arithmetic (check_pip_exact.R).
pip_binary_pvalue <- function(x, n, inf, weak, psi, rel_tol = 1e-12) {
  k <- 0:n
  uniform <- weak[1] == 1 && weak[2] == 1
  lI <- pip_ldbetabinom(k, n, inf[1], inf[2])
  # uniform weak component: W(x) = 1 / (n + 1) exactly (computing it through lchoose + lbeta leaves rounding noise
  # that splits the exact ties once n is very large, e.g. n = 1e5)
  lW <- if (uniform) rep(-log(n + 1), n + 1) else pip_ldbetabinom(k, n, weak[1], weak[2])
  m <- (1 - psi) * exp(lI) + psi * exp(lW)
  i0 <- x + 1
  if (psi == 1) return(sum(m[lW <= lW[i0] + rel_tol]))
  if (psi == 0) return(sum(m[lI <= lI[i0] + rel_tol]))
  w_equal <- if (uniform) rep(TRUE, n + 1) else if (weak[1] == weak[2]) (k == x | k == n - x) else (k == x)
  le <- ifelse(w_equal,
               lI <= lI[i0] + rel_tol,
               psi * (exp(lW) - exp(lW[i0])) + (1 - psi) * (exp(lI) - exp(lI[i0])) <= 0)
  sum(m[le])
}

pip_binary_exact <- function(x_c, n_c, x_h, n_h,
                                    x_t = NULL, n_t = NULL,
                                    alpha = 0.05,
                                    psi_grid = seq(0, 1, by = 0.02),
                                    base_prior = c(1, 1),   # initial prior for the historical update
                                    weak_prior = c(1, 1),   # weakly informative component
                                    treat_prior = c(1, 1),  # prior for the treatment arm
                                    cred_level = 0.95) {
  stopifnot(
    length(x_c) == 1, length(n_c) == 1, n_c >= 1, x_c >= 0, x_c <= n_c, x_c == round(x_c),
    length(x_h) == 1, length(n_h) == 1, n_h >= 1, x_h >= 0, x_h <= n_h, x_h == round(x_h),
    alpha > 0, alpha < 1, all(psi_grid >= 0 & psi_grid <= 1), !is.unsorted(psi_grid)
  )
  if (!is.null(x_t)) stopifnot(n_t >= 1, x_t >= 0, x_t <= n_t, x_t == round(x_t))

  inf  <- c(base_prior[1] + x_h, base_prior[2] + n_h - x_h)
  weak <- weak_prior

  p_curve <- vapply(psi_grid, function(s) pip_binary_pvalue(x_c, n_c, inf, weak, s), numeric(1))
  pass <- which(p_curve >= alpha)
  # psi = 1 means no borrowing; if even that fails the check, fall back to 1 and flag it
  psi <- if (length(pass)) psi_grid[pass[1]] else 1
  warn <- if (length(pass)) character(0) else
    "no psi on the grid passes the conflict check; psi set to 1 (no borrowing)"

  # conjugate update of the two-component mixture
  w_prior <- c(1 - psi, psi)
  # on the log scale (log-sum-exp), so that marginal likelihoods that underflow to 0 do not give 0 / 0
  lw <- log(w_prior) + c(pip_ldbetabinom(x_c, n_c, inf[1], inf[2]), pip_ldbetabinom(x_c, n_c, weak[1], weak[2]))
  w_post <- exp(lw - max(lw)) / sum(exp(lw - max(lw)))
  a_post <- c(inf[1], weak[1]) + x_c
  b_post <- c(inf[2], weak[2]) + n_c - x_c

  mix_mean <- sum(w_post * a_post / (a_post + b_post))
  mix_m2 <- sum(w_post * a_post * (a_post + 1) / ((a_post + b_post) * (a_post + b_post + 1)))
  mix_cdf <- function(q) sum(w_post * pbeta(q, a_post, b_post))
  mix_q <- function(prob) uniroot(function(q) mix_cdf(q) - prob, c(0, 1), tol = 1e-12)$root
  lo <- (1 - cred_level) / 2

  out <- list(
    method = "B12 PIP binary (exact)",
    psi = psi,
    p_value_at_psi = p_curve[match(psi, psi_grid)],
    p_curve = data.frame(psi = psi_grid, p_value = p_curve),
    prior = list(informative = inf, weak = weak, weights = w_prior),
    posterior_control = list(
      weights = w_post, a = a_post, b = b_post,
      mean = mix_mean, sd = sqrt(mix_m2 - mix_mean^2),
      ci = c(mix_q(lo), mix_q(1 - lo)), ci_type = sprintf("%g%% equal-tailed", 100 * cred_level)
    ),
    warnings = warn
  )

  if (!is.null(x_t)) {
    at <- treat_prior[1] + x_t; bt <- treat_prior[2] + n_t - x_t
    # P(p_t > p_c) = sum_k w_k * integral f_t(u) * F_ck(u) du
    p_sup <- sum(vapply(1:2, function(k) {
      w_post[k] * integrate(function(u) dbeta(u, at, bt) * pbeta(u, a_post[k], b_post[k]),
                            0, 1, rel.tol = 1e-10)$value
    }, numeric(1)))
    out$posterior_treatment <- list(a = at, b = bt, mean = at / (at + bt))
    out$prob_treat_gt_control <- p_sup
  }
  out
}

## normal endpoint (known sigma) -----------------------------------------------------------------------------------------
# P(f(Y) <= f(ybar)) under the two-normal prior predictive f, exactly: find where f > f(ybar) by root finding on a fine
# bracketing grid and subtract that region's mass using the mixture CDF. Same algorithm as exact_p_normal in
# ../../smoke_test.R (Steve, 2026-10-20), which matched the authors' closed form to 1e-14.
pip_normal_pvalue <- function(psi, ybar, n, sigma, mu_inf, tau_inf, mu_w, tau_w) {
  s_w <- sqrt(tau_w^2 + sigma^2 / n); s_i <- sqrt(tau_inf^2 + sigma^2 / n)
  # the mixture density at ybar underflows to 0 when ybar is extremely far from both components: then the p-value is
  # below the smallest double (without this line every y would count as "above" and p = 1; Steve's review of PR 3)
  if (psi * dnorm(ybar, mu_w, s_w) + (1 - psi) * dnorm(ybar, mu_inf, s_i) == 0) return(0)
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

pip_normal_exact <- function(ybar, n, sigma, mu_inf, tau_inf, mu_w = 0, tau_w = 100,
                             alpha = 0.05, psi_grid = seq(0, 1, by = 0.01)) {
  stopifnot(n >= 1, sigma > 0, tau_inf > 0, tau_w > 0, alpha > 0, alpha < 1)
  p <- vapply(psi_grid, pip_normal_pvalue, numeric(1), ybar = ybar, n = n, sigma = sigma,
              mu_inf = mu_inf, tau_inf = tau_inf, mu_w = mu_w, tau_w = tau_w)
  pass <- which(p >= alpha)
  psi <- if (length(pass)) psi_grid[pass[1]] else 1
  list(method = "B12 PIP normal (exact)", psi = psi, p_value_at_psi = p[match(psi, psi_grid)],
       p_curve = data.frame(psi = psi_grid, p_value = p))
}

# the authors' closed form (Egidi et al. 2022 supplement, priorconflictcheck.R): common prior mean theta0, data SD 1
pip_authors_p_normal <- function(psi, sbar, n, theta0, sigmap, sigmaq)
  2 * (1 - psi * pnorm(abs(sbar - theta0) / sqrt(sigmaq^2 + 1 / n)) - (1 - psi) * pnorm(abs(sbar - theta0) / sqrt(sigmap^2 + 1 / n)))
