# Posterior summaries that every engine funnels through, so that interval types and
# the basis of each number are labelled the same way everywhere.

beta_summary <- function(a, b, level = 0.95) {
  m <- a / (a + b)
  v <- a * b / ((a + b)^2 * (a + b + 1))
  list(mean = m, median = qbeta(0.5, a, b), sd = sqrt(v),
       interval = list(type = "equal_tailed_credible", level = level,
                       lower = qbeta((1 - level) / 2, a, b), upper = qbeta(1 - (1 - level) / 2, a, b)),
       basis = "closed_form")
}

mixbeta_cdf <- function(q, w, a, b) sum(w * pbeta(q, a, b))

mixbeta_quantile <- function(p, w, a, b) {
  uniroot(function(q) mixbeta_cdf(q, w, a, b) - p, c(0, 1), tol = 1e-10)$root
}

mixbeta_summary <- function(w, a, b, level = 0.95, basis = "mixture_exact") {
  w <- w / sum(w)
  m_i <- a / (a + b)
  v_i <- a * b / ((a + b)^2 * (a + b + 1))
  m <- sum(w * m_i)
  v <- sum(w * (v_i + m_i^2)) - m^2
  list(mean = m, median = mixbeta_quantile(0.5, w, a, b), sd = sqrt(v),
       interval = list(type = "equal_tailed_credible", level = level,
                       lower = mixbeta_quantile((1 - level) / 2, w, a, b),
                       upper = mixbeta_quantile(1 - (1 - level) / 2, w, a, b)),
       basis = basis)
}

rmixbeta <- function(n, w, a, b) {
  k <- sample.int(length(w), n, replace = TRUE, prob = w)
  rbeta(n, a[k], b[k])
}

draw_summary <- function(x, level = 0.95, basis = "monte_carlo") {
  list(mean = mean(x), median = median(x), sd = sd(x),
       interval = list(type = "equal_tailed_credible", level = level,
                       lower = unname(quantile(x, (1 - level) / 2)),
                       upper = unname(quantile(x, 1 - (1 - level) / 2))),
       basis = basis)
}

# ---- decision probabilities ---------------------------------------------------------------------------------------------
# Each entry of decision_probabilities says how its posterior probability was computed (basis): "exact" from the
# posterior itself (closed form, or numerical integration to about 1e-10), with no Monte Carlo error; otherwise the
# share of posterior draws on the rule's side, "monte_carlo" for independent draws or "mcmc" for Markov chain draws, with
# its Monte Carlo SE mc_se (Steve, 2026-11-30: compute what can be computed, draw the rest).
decision_entry <- function(r, p, basis, mc_se = NULL) {
  out <- list(name = r$name, quantity = r$quantity, direction = r$direction, threshold = r$threshold,
              posterior_probability = p, basis = basis)
  if (!identical(basis, "exact")) out["mc_se"] <- list(mc_se)   # null when it cannot be estimated
  out
}

# Monte Carlo SE of a share p of draws: sqrt(p (1 - p) / n_eff), with n_eff the number of draws, or for Markov chain draws
# (chains given, stacked chain by chain) the effective sample size of the 0/1 indicator (survival_ess() in 25_survival.R).
# 0 when every draw falls on one side; NULL when the effective sample size cannot be estimated.
draws_probability_se <- function(hit, p, chains = NULL) {
  if (!is.finite(p)) return(NULL)
  if (p <= 0 || p >= 1) return(0)
  n_eff <- survival_ess(as.numeric(hit), chains)
  if (!is.finite(n_eff)) return(NULL)
  sqrt(p * (1 - p) / n_eff)
}

# Decision probabilities from posterior draws: P(X > threshold) or P(X < threshold) is the share of draws on that side.
# basis: "monte_carlo" (independent draws) or "mcmc" (Markov chain draws, `chains` chains stacked in order; one chain if
# NULL); a list with an entry per quantity and a `default` when the quantities were drawn differently.
decision_probs <- function(rules, draws, basis = "monte_carlo", chains = NULL) {
  if (length(rules) == 0) return(list())
  lapply(rules, function(r) {
    x <- draws[[r$quantity]]
    if (is.null(x)) stop(sprintf("decision rule quantity not available: %s", r$quantity), call. = FALSE)
    b <- if (is.list(basis)) basis[[r$quantity]] %||% basis$default else basis
    hit <- if (identical(r$direction, "greater")) x > r$threshold else x < r$threshold
    p <- mean(hit)
    decision_entry(r, p, b, draws_probability_se(hit, p, if (identical(b, "mcmc")) chains %||% 1L))
  })
}

# Mixture CDF sum_k w_k F_k(x) of Beta(a_k, b_k) components at every x (lower.tail = FALSE: the survival function).
mixbeta_cdf_at <- function(x, w, a, b, lower.tail = TRUE) {
  K <- length(w)
  if (K == 1) return(w * stats::pbeta(x, a, b, lower.tail = lower.tail))
  as.numeric(crossprod(w, matrix(stats::pbeta(rep(x, each = K), a, b, lower.tail = lower.tail), K)))
}

# One tail of the risk difference D = p_t - p_c for independent p_t ~ Beta(at, bt) and p_c ~ sum_k w_k Beta(a_k, b_k)
# (w summing to 1): upper = TRUE gives P(D > d) = int f_t(q) F_c(q - d) dq, FALSE gives P(D < d) = int f_t(q) S_c(q - d) dq.
# Outside [max(0, d), min(1, 1 + d)] the control factor is 0 or 1, so that treatment mass is added in closed form; the
# rest is integrated with integrate() on pieces split at the mean and the mean +- 5 SD of the treatment posterior and of
# each control component (of the whole mixture when it has more than 10 components, as NPP's a0 quadrature has). A Beta
# parameter below 1 makes f_t unbounded at 0 or 1 (no treatment response under a prior parameter below 1); there the
# integral runs in s = q^at or s = (1 - q)^bt, in which f_t(q) dq is bounded. A piece that integrate() cannot bring to
# its tolerance (seen only with Beta parameters far below 1) is an error.
rd_tail <- function(d, w, a, b, at, bt, upper, rel.tol = 1e-10, abs.tol = 1e-13) {
  lo <- max(0, d); hi <- min(1, 1 + d)
  extra <- if (upper) { if (d < 0) stats::pbeta(hi, at, bt, lower.tail = FALSE) else 0 } else { if (d > 0) stats::pbeta(lo, at, bt) else 0 }
  if (hi <= lo) return(extra)
  G <- function(q) mixbeta_cdf_at(q - d, w, a, b, lower.tail = upper)
  mk <- a / (a + b); sk <- sqrt(a * b / ((a + b)^2 * (a + b + 1)))
  if (length(w) > 10) { m1 <- sum(w * mk); sk <- sqrt(max(sum(w * (sk^2 + mk^2)) - m1^2, 0)); mk <- m1 }
  mt <- at / (at + bt); st <- sqrt(at * bt / ((at + bt)^2 * (at + bt + 1)))
  x <- c(mt + c(-5, 0, 5) * st, d + mk, d + mk - 5 * sk, d + mk + 5 * sk)
  x <- sort(x[is.finite(x) & x > lo & x < hi])
  pieces <- function(f, br) {
    br <- sort(br); keep <- c(TRUE, diff(br) > 1e-13)
    br <- c(br[keep][-sum(keep)], br[length(br)])          # drop near-duplicate points, keep both ends
    v <- 0
    for (i in seq_len(length(br) - 1)) {
      r <- stats::integrate(f, br[i], br[i + 1], rel.tol = rel.tol, abs.tol = abs.tol, subdivisions = 1000L, stop.on.error = FALSE)
      if (!identical(r$message, "OK") && !(is.finite(r$abs.error) && r$abs.error <= 1e-9))
        stop(sprintf("integrate() on [%.6g, %.6g]: %s", br[i], br[i + 1], r$message), call. = FALSE)
      v <- v + r$value
    }
    v
  }
  lB <- lbeta(at, bt)
  pw <- function(e, y) if (e == 0) 0 else e * y                     # e * log(.) with 0 * -Inf = 0
  f_q <- function(q) stats::dbeta(q, at, bt) * G(q)
  f_left <- function(s) { q <- s^(1 / at); exp(pw(bt - 1, log1p(-q)) - log(at) - lB) * G(q) }        # q = s^(1 / at)
  f_right <- function(s) { q <- 1 - s^(1 / bt); exp(pw(at - 1, log(q)) - log(bt) - lB) * G(q) }      # 1 - q = s^(1 / bt)
  sl <- at < 1; sr <- bt < 1
  val <- if (!sl && !sr) pieces(f_q, c(lo, x, hi))
    else if (sl && !sr) pieces(f_left, c(lo, x, hi)^at)
    else if (!sl && sr) pieces(f_right, (1 - c(lo, x, hi))^bt)
    else {
      cp <- min(max(mt, lo), hi)                                     # both ends unbounded: split at the treatment mean
      pieces(f_left, c(lo, x[x < cp], cp)^at) + pieces(f_right, (1 - c(cp, x[x > cp], hi))^bt)
    }
  val + extra
}

# P(D > d) (greater) or P(D < d) for the risk difference D of rd_tail(). The tail that a normal approximation puts below
# 1/2 is integrated and the other is one minus it, so the two add to one and the smaller keeps its relative accuracy.
beta_diff_prob <- function(d, w, a, b, at, bt, greater = TRUE) {
  w <- w / sum(w)
  if (d >= 1) return(if (greater) 0 else 1)
  if (d <= -1) return(if (greater) 1 else 0)
  up <- at / (at + bt) - sum(w * a / (a + b)) < d
  v <- min(max(rd_tail(d, w, a, b, at, bt, upper = up), 0), 1)
  if (greater == up) v else 1 - v
}

# Exact decision probabilities when the control posterior is the Beta mixture (w, a, b) and the treatment posterior the
# independent Beta(at, bt): p_control and p_treatment from the Beta CDFs, the risk difference from beta_diff_prob(). If
# that integral fails, the rule is taken from the posterior draws in `draws` instead (basis monte_carlo) with a warning.
decision_probs_beta <- function(rules, w, a, b, at, bt, draws) {
  if (length(rules) == 0) return(list())
  w <- w / sum(w)
  lapply(rules, function(r) {
    gt <- identical(r$direction, "greater"); t <- as.numeric(r$threshold)
    p <- switch(as.character(r$quantity),
                p_control = sum(w * stats::pbeta(t, a, b, lower.tail = !gt)),
                p_treatment = stats::pbeta(t, at, bt, lower.tail = !gt),
                risk_difference = tryCatch(beta_diff_prob(t, w, a, b, at, bt, gt), error = function(e) {
                  warning(sprintf("decision rule %s: the exact probability could not be computed (%s); it is the share of the %d posterior draws instead",
                                  r$name, conditionMessage(e), length(draws$risk_difference)), call. = FALSE)
                  NULL
                }),
                stop(sprintf("decision rule quantity not available: %s", r$quantity), call. = FALSE))
    if (is.null(p)) decision_probs(list(r), draws)[[1]] else decision_entry(r, p, "exact")
  })
}

# Treatment-arm posterior under the plan's convention: Beta prior updated with current treatment data only.
treatment_posterior <- function(dataset, estimand) {
  tp <- estimand$treatment_prior
  xt <- dataset$current$treatment$x
  nt <- dataset$current$treatment$n
  list(a = tp$a + xt, b = tp$b + nt - xt)
}

# Assemble the common output block from a control posterior that is a Beta mixture (w, a, b). The decision probabilities
# are exact (decision_probs_beta); the risk difference summary still comes from n_draws seeded draws.
assemble_from_control_mixture <- function(w, a, b, dataset, estimand, execution, rules, basis_control = "mixture_exact") {
  level <- execution$credible_level %||% 0.95
  nd <- execution$n_draws
  set.seed(execution$seed)
  tpost <- treatment_posterior(dataset, estimand)
  pc <- if (length(w) == 1) rbeta(nd, a, b) else rmixbeta(nd, w, a, b)
  pt <- rbeta(nd, tpost$a, tpost$b)
  rd <- pt - pc
  pc_sum <- if (length(w) == 1) beta_summary(a, b, level) else mixbeta_summary(w, a, b, level, basis = basis_control)
  list(estimates = list(p_control = pc_sum,
                        p_treatment = beta_summary(tpost$a, tpost$b, level),
                        risk_difference = draw_summary(rd, level)),
       decision_probabilities = decision_probs_beta(rules, w, a, b, tpost$a, tpost$b,
                                                    list(p_control = pc, p_treatment = pt, risk_difference = rd)),
       mc_se_mean_rd = sd(rd) / sqrt(nd))
}

# Same, from posterior draws of the control rate: basis "mcmc" (one Markov chain per element of `chains`, stacked in
# order; NPP and BayesPPD return one chain) or "monte_carlo" (independent draws, as bayesDP's). Rules on p_treatment are
# exact (its posterior is the Beta); p_control and the risk difference come from the draws.
assemble_from_control_draws <- function(pc, dataset, estimand, execution, rules, basis = "mcmc", chains = 1L) {
  level <- execution$credible_level %||% 0.95
  nd <- length(pc)
  set.seed(execution$seed)
  tpost <- treatment_posterior(dataset, estimand)
  pt <- rbeta(nd, tpost$a, tpost$b)
  rd <- pt - pc
  draws <- list(p_control = pc, p_treatment = pt, risk_difference = rd)
  dp <- lapply(rules, function(r) {
    if (!identical(r$quantity, "p_treatment")) return(decision_probs(list(r), draws, basis, chains)[[1]])
    decision_entry(r, stats::pbeta(as.numeric(r$threshold), tpost$a, tpost$b, lower.tail = !identical(r$direction, "greater")), "exact")
  })
  list(estimates = list(p_control = draw_summary(pc, level, basis = "mcmc"),
                        p_treatment = beta_summary(tpost$a, tpost$b, level),
                        risk_difference = draw_summary(rd, level)),
       decision_probabilities = dp,
       mc_se_mean_rd = sd(rd) / sqrt(nd))
}
