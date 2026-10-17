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

decision_probs <- function(rules, draws) {
  if (length(rules) == 0) return(list())
  lapply(rules, function(r) {
    x <- draws[[r$quantity]]
    p <- if (identical(r$direction, "greater")) mean(x > r$threshold) else mean(x < r$threshold)
    list(name = r$name, quantity = r$quantity, direction = r$direction,
         threshold = r$threshold, posterior_probability = p)
  })
}

# Treatment-arm posterior under the plan's convention: Beta prior updated with current treatment data only.
treatment_posterior <- function(dataset, estimand) {
  tp <- estimand$treatment_prior
  xt <- dataset$current$treatment$x
  nt <- dataset$current$treatment$n
  list(a = tp$a + xt, b = tp$b + nt - xt)
}

# Assemble the common output block from a control posterior that is a Beta mixture (w, a, b).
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
       decision_probabilities = decision_probs(rules, list(p_control = pc, p_treatment = pt, risk_difference = rd)),
       mc_se_mean_rd = sd(rd) / sqrt(nd))
}

# Same, from posterior draws of the control rate (MCMC engines).
assemble_from_control_draws <- function(pc, dataset, estimand, execution, rules) {
  level <- execution$credible_level %||% 0.95
  nd <- length(pc)
  set.seed(execution$seed)
  tpost <- treatment_posterior(dataset, estimand)
  pt <- rbeta(nd, tpost$a, tpost$b)
  rd <- pt - pc
  list(estimates = list(p_control = draw_summary(pc, level, basis = "mcmc"),
                        p_treatment = beta_summary(tpost$a, tpost$b, level),
                        risk_difference = draw_summary(rd, level)),
       decision_probabilities = decision_probs(rules, list(p_control = pc, p_treatment = pt, risk_difference = rd)),
       mc_se_mean_rd = sd(rd) / sqrt(nd))
}
