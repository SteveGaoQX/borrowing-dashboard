# PIP: mixture prior against prior-data conflict (Egidi, Pauli & Torelli 2022, Can J Stat 50:491-510), review row B12.
# Control prior = (1 - psi) x informative + psi x weak, where the informative component is the pooled historical
# control posterior under the plan's control vague prior and the weak component is that vague prior (binary: Beta;
# continuous: normal, arm SDs known). psi is the smallest value on a grid at which the prior-predictive conflict p-value
# of the current control data reaches alpha (the paper's Eq. 6):
#   p(psi) = P_m( m(Y) <= m(y_obs) ),   m = the mixture prior predictive of the current control count (binary,
#   beta-binomial, exact sum) or mean (continuous, two-normal mixture, exact by root finding + mixture CDF).
# Larger psi = more weight on the weak component = less borrowing. The posterior is the conjugate update of the mixture.
# Exact replacement of the Monte Carlo p-value in WOW's PIP_functions.R (codebase/methods/B12_pip/code/exact/, runs/1-4);
# 1.1 (2026-11-27, Steve's review of PR 3): exact under large conflicts too (codebase/methods/B12_pip/runs/10).

pip_ldbetabinom <- function(k, n, a, b) lchoose(n, k) + lbeta(k + a, n - k + b) - lbeta(a, b)
pip_dbetabinom <- function(k, n, a, b) exp(pip_ldbetabinom(k, n, a, b))

# binary: HPD-type p-value of x under the beta-binomial mixture m(k) = (1 - psi) I(k) + psi W(k).
# m(k) <= m(x) is not decided on the mixture values themselves: when the conflict is large, I(k) is far below psi W(k)
# and disappears in double precision (or inside a tolerance), so outcomes more probable than x would be counted as ties
# and the p-value would come out too large (psi too small, too much borrowing). Where W(k) = W(x) the weak part cancels
# and the comparison is I(k) <= I(x) on the log scale; elsewhere it is the sign of the difference. rel_tol (on the log
# scale) counts exact ties, e.g. of a symmetric pmf, as <=. Steve's version (review of PR 3, 2026-11-27), checked against
# exact rational arithmetic.
pip_pvalue_binary <- function(x, n, inf, weak, psi, rel_tol = 1e-12) {
  k <- 0:n
  uniform <- weak[1] == 1 && weak[2] == 1
  lI <- pip_ldbetabinom(k, n, inf[1], inf[2])
  # uniform weak component: W(k) = 1 / (n + 1) exactly (computing it through lchoose + lbeta leaves rounding noise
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

# posterior weights of the kept mixture components from log prior weights and log marginal likelihoods (log-sum-exp),
# so that marginal likelihoods that underflow to 0 in double precision do not give 0 / 0
pip_post_weights <- function(w_prior, log_ml) {
  lw <- log(w_prior) + log_ml
  exp(lw - max(lw)) / sum(exp(lw - max(lw)))
}

# continuous: same p-value for the observed mean under psi N(mw, sw^2 + se^2) + (1 - psi) N(mi, si^2 + se^2)
pip_pvalue_normal <- function(ybar, se, inf, weak, psi) {
  s_w <- sqrt(weak[2]^2 + se^2); s_i <- sqrt(inf[2]^2 + se^2)
  # the mixture density at ybar underflows to 0 when ybar is extremely far from both components: then
  # P(f(Y) <= f(ybar)) is below the smallest double, and without this line every y would count as "above" and p = 1
  if (psi * stats::dnorm(ybar, weak[1], s_w) + (1 - psi) * stats::dnorm(ybar, inf[1], s_i) == 0) return(0)
  f <- function(y) psi * stats::dnorm(y, weak[1], s_w) + (1 - psi) * stats::dnorm(y, inf[1], s_i)
  F <- function(y) psi * stats::pnorm(y, weak[1], s_w) + (1 - psi) * stats::pnorm(y, inf[1], s_i)
  f0 <- f(ybar); g <- function(y) f(y) - f0
  lo <- min(weak[1] - 12 * s_w, inf[1] - 12 * s_i); hi <- max(weak[1] + 12 * s_w, inf[1] + 12 * s_i)
  y <- sort(unique(c(seq(lo, hi, length.out = 20001), seq(inf[1] - 12 * s_i, inf[1] + 12 * s_i, length.out = 20001), ybar)))
  gy <- g(y); roots <- numeric(0)
  for (j in which(gy[-1] * gy[-length(gy)] < 0)) roots <- c(roots, stats::uniroot(g, c(y[j], y[j + 1]), tol = 1e-13)$root)
  roots <- sort(unique(c(roots, y[gy == 0])))
  edges <- c(-Inf, roots, Inf); above <- 0
  for (j in seq_len(length(edges) - 1)) {
    mid <- if (is.infinite(edges[j])) edges[j + 1] - 1 else if (is.infinite(edges[j + 1])) edges[j] + 1 else (edges[j] + edges[j + 1]) / 2
    if (g(mid) > 0) above <- above + F(edges[j + 1]) - F(edges[j])
  }
  max(0, min(1, 1 - above))
}

pip_check_params <- function(params) {
  alpha <- params$alpha %||% 0.05
  step <- params$psi_step %||% 0.02
  if (!is.numeric(alpha) || length(alpha) != 1 || !(alpha > 0 && alpha < 1)) stop("PIP alpha must lie in (0, 1)")
  if (!is.numeric(step) || length(step) != 1 || !(step > 0 && step <= 0.5)) stop("PIP psi_step must lie in (0, 0.5]")
  grid <- unique(pmin(1, c(seq(0, 1, by = step), 1)))
  list(alpha = alpha, step = step, grid = grid)
}

# smallest psi on the grid with p >= alpha; psi = 1 (no borrowing) with a warning when none passes
pip_select <- function(p_curve, grid, alpha) {
  pass <- which(p_curve >= alpha)
  if (length(pass)) list(psi = grid[pass[1]], i = pass[1], warn = character())
  else list(psi = 1, i = length(grid), warn = sprintf("no psi on the grid reaches the conflict threshold alpha = %g; psi set to 1 (no borrowing)", alpha))
}

engine_pip <- function(dataset, params, estimand, execution, rules = list()) {
  if (is_continuous(dataset)) return(engine_pip_normal(dataset, params, estimand, execution, rules))
  hc <- hist_counts(dataset)
  if (hc$H == 0) stop("PIP requires at least one historical study")
  pp <- pip_check_params(params)
  cp <- estimand$control_vague_prior %||% list(a = 1, b = 1)
  inf <- c(cp$a + sum(hc$x), cp$b + sum(hc$n - hc$x))
  weak <- c(cp$a, cp$b)
  xc <- dataset$current$control$x; nc <- dataset$current$control$n
  p_curve <- vapply(pp$grid, function(s) pip_pvalue_binary(xc, nc, inf, weak, s), numeric(1))
  sel <- pip_select(p_curve, pp$grid, pp$alpha); psi <- sel$psi
  w_prior <- c(1 - psi, psi)
  lml <- c(pip_ldbetabinom(xc, nc, inf[1], inf[2]), pip_ldbetabinom(xc, nc, weak[1], weak[2]))
  keep <- w_prior > 0
  w_post <- pip_post_weights(w_prior[keep], lml[keep])
  a_post <- (c(inf[1], weak[1]) + xc)[keep]; b_post <- (c(inf[2], weak[2]) + nc - xc)[keep]
  out <- assemble_from_control_mixture(w_post, a_post, b_post, dataset, estimand, execution, rules, basis_control = "mixture_exact")
  comps <- list(list(weight = 1 - psi, a = inf[1], b = inf[2], component = "informative_pooled_historical"),
                list(weight = psi, a = weak[1], b = weak[2], component = "weak"))
  comps <- comps[w_prior > 0]
  prior_mix <- do.call(RBesT::mixbeta, lapply(comps, function(k) c(k$weight, k$a, k$b)))
  out$borrowing <- pip_borrowing(psi, sel, p_curve, pp, comps, ess_all(prior_mix),
                                 sprintf("pooled historical Beta(%g, %g)", inf[1], inf[2]), sprintf("Beta(%g, %g)", weak[1], weak[2]),
                                 posterior_informative_weight = if (psi < 1) w_post[1] else 0)
  out$warnings <- sel$warn
  out$engine <- engine_meta("exact", "borrowengines", "engine_pip (exact beta-binomial prior-predictive p-value)")
  out
}

engine_pip_normal <- function(dataset, params, estimand, execution, rules = list()) {
  hn <- hist_normal(dataset)
  if (hn$H == 0) stop("PIP requires at least one historical study")
  pp <- pip_check_params(list(alpha = params$alpha, psi_step = params$psi_step %||% 0.01))
  vague <- need_normal_prior(estimand$control_vague_prior, "control_vague_prior")
  # informative component: the pooled historical posterior under the vague prior (the FULL_POOL control prior)
  ip <- pp_fixed_normal_prior(hn, rep(1, hn$H), vague)
  inf <- c(ip$mean, ip$sd); weak <- c(vague$mean, vague$sd)
  cc <- arm_normal(dataset$current$control)
  p_curve <- vapply(pp$grid, function(s) pip_pvalue_normal(cc$mean, cc$se, inf, weak, s), numeric(1))
  sel <- pip_select(p_curve, pp$grid, pp$alpha); psi <- sel$psi
  w_prior <- c(1 - psi, psi); keep <- w_prior > 0
  lml <- c(stats::dnorm(cc$mean, inf[1], sqrt(inf[2]^2 + cc$se^2), log = TRUE),
           stats::dnorm(cc$mean, weak[1], sqrt(weak[2]^2 + cc$se^2), log = TRUE))
  w_post <- pip_post_weights(w_prior[keep], lml[keep])
  upd <- lapply(list(inf, weak)[keep], function(c0) normal_update(c0[1], c0[2], cc$mean, cc$se))
  m_post <- vapply(upd, function(u) u$mean, numeric(1)); s_post <- vapply(upd, function(u) u$sd, numeric(1))
  out <- assemble_from_control_normal_mixture(w_post, m_post, s_post, dataset, estimand, execution, rules, basis_control = "mixture_exact")
  comps <- list(list(weight = 1 - psi, mean = inf[1], sd = inf[2], component = "informative_pooled_historical"),
                list(weight = psi, mean = weak[1], sd = weak[2], component = "weak"))[keep]
  sig <- sigma_ref(dataset)
  prior_mix <- do.call(RBesT::mixnorm, c(lapply(comps, function(k) c(k$weight, k$mean, k$sd)), list(sigma = sig)))
  ess <- lapply(ess_all_normal(prior_mix, sig), function(e) c(e, list(note = sprintf("patients with the current-control SD %.4g", sig))))
  out$borrowing <- pip_borrowing(psi, sel, p_curve, pp, comps, ess,
                                 sprintf("pooled historical N(%.6g, %.6g^2)", inf[1], inf[2]), sprintf("N(%g, %g^2)", weak[1], weak[2]),
                                 posterior_informative_weight = if (psi < 1) w_post[1] else 0)
  out$warnings <- sel$warn
  out$engine <- engine_meta("exact", "borrowengines", "engine_pip_normal (exact two-normal prior-predictive p-value)")
  out
}

pip_borrowing <- function(psi, sel, p_curve, pp, comps, ess, inf_desc, weak_desc, posterior_informative_weight) {
  p_below <- if (sel$i > 1) p_curve[sel$i - 1] else NA_real_
  list(
    prior_ess = ess,
    weight = list(value = 1 - psi, definition = "pip_informative_weight",
                  note = sprintf("1 - psi with psi = %g, the smallest value on a grid of step %g whose prior-predictive conflict p-value reaches alpha = %g (p = %.4g%s); this weight depends on the current data",
                                 psi, pp$step, pp$alpha, p_curve[sel$i], if (is.na(p_below)) "" else sprintf("; one step below p = %.4g", p_below))),
    conflict_diagnostics = list(psi = psi, alpha = pp$alpha, psi_step = pp$step, p_value_at_psi = p_curve[sel$i],
                                p_value_one_step_below = p_below, p_value_at_psi_0 = p_curve[1],
                                p_curve = lapply(seq_along(p_curve), function(i) list(psi = pp$grid[i], p_value = p_curve[i])),
                                informative_prior = inf_desc, weak_prior = weak_desc,
                                posterior_informative_weight = unname(posterior_informative_weight)),
    prior_description = sprintf("PIP mixture prior: (1 - psi) x %s + psi x %s, psi = %g chosen by the prior-predictive conflict check at alpha = %g",
                                inf_desc, weak_desc, psi, pp$alpha),
    control_prior_mixture = comps)
}
