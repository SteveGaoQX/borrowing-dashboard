# Exact decision probabilities (01_posterior_summaries.R; Steve, 2026-11-30: compute what can be computed, draw the
# rest). A Beta-mixture control posterior against a Beta treatment posterior gives every binary rule without draws: the
# risk difference by one integral (beta_diff_prob), checked against the finite-sum closed form at threshold 0, the same
# integral with the arms' roles swapped, RBesT::pmixdiff, NPP's a0 integrated directly, and posterior draws. Rules that
# still come from draws carry their basis and Monte Carlo SE.

# P(p_t > p_c) for p_t ~ Beta(at, bt) with integer at and p_c ~ sum_k w_k Beta(a_k, b_k): for integer at,
# P(Beta(at, bt) > p) = (1 - p)^bt sum_{j < at} Gamma(bt + j) / (Gamma(bt) j!) p^j, and E[(1 - p_c)^bt p_c^j] is a ratio of
# Beta functions, so the probability is a finite sum (any a_k, b_k, bt > 0).
closed_form_d0 <- function(w, a, b, at, bt) {
  stopifnot(at == round(at), at >= 1)
  j <- 0:(at - 1); w <- w / sum(w)
  sum(vapply(seq_along(w), function(k) w[k] * sum(exp(lgamma(bt + j) - lgamma(bt) - lgamma(j + 1) + lbeta(a[k] + j, b[k] + bt) - lbeta(a[k], b[k]))), 0))
}
# The same probability integrated over the control arm: p_t - p_c = (1 - p_c) - (1 - p_t), so component k is
# beta_diff_prob() with Beta(b_k, a_k) as the integrated arm and Beta(bt, at) as the other.
swapped <- function(d, w, a, b, at, bt, greater = TRUE) {
  w <- w / sum(w)
  sum(w * vapply(seq_along(w), function(k) beta_diff_prob(d, 1, bt, at, b[k], a[k], greater), 0))
}
# Conjugate update of a Beta-mixture prior with x responders out of n.
beta_mix_post <- function(w, a, b, x, n) {
  lw <- log(w) + lbeta(a + x, b + n - x) - lbeta(a, b)
  list(w = exp(lw - max(lw)) / sum(exp(lw - max(lw))), a = a + x, b = b + n - x)
}

# Studio run 20261129T191541-840a3f: current controls 17/50, treated 50/100, one history 123/300, Beta(1, 1) priors
ex_ds <- function() example_dataset(hist = list(list(study_id = "EXT1", arm = "control", n = 300, x = 123)), xt = 50, nt = 100, xc = 17, nc = 50)
ex_env <- function(method_id, params = list(), rules = list(list(name = "superiority", quantity = "risk_difference", direction = "greater", threshold = 0, probability = 0.975)))
  list(config = list(config_id = tolower(method_id), method_id = method_id, role = "comparator", params = closed_form_anchor(method_id, params), label = method_id),
       estimand = example_estimand(), execution = list(seed = 20261020, n_draws = 20000, credible_level = 0.95), decision_rules = rules,
       data_hash = "sha256:test", config_hash = "sha256:test", method_version = "test")

test_that("the Studio example run: exact P(RD > 0) for no borrowing, full pooling, NPP and SAM", {
  # no borrowing Beta(18, 34) and full pooling Beta(141, 211) against Beta(51, 51)
  nb <- run_configuration(ex_env("NO_BORROW"), ex_ds()); fp <- run_configuration(ex_env("FULL_POOL"), ex_ds())
  expect_equal(nb$decision_probabilities[[1]]$posterior_probability, closed_form_d0(1, 18, 34, 51, 51), tolerance = 1e-10)
  expect_equal(fp$decision_probabilities[[1]]$posterior_probability, closed_form_d0(1, 141, 211, 51, 51), tolerance = 1e-10)
  # NPP: the posterior of a0 integrated directly with integrate(), the closed form given a0 (not the engine's node set)
  npp <- run_configuration(ex_env("NPP", list(a0_prior = list(dist = "beta", a = 1, b = 1), engine = "quadrature", grid_size = 2001)), ex_ds())
  ll <- function(a0) lbeta(1 + 123 * a0 + 17, 1 + 177 * a0 + 33) - lbeta(1 + 123 * a0, 1 + 177 * a0)
  m <- optimize(ll, c(0, 1), maximum = TRUE)$objective
  Z <- integrate(function(u) exp(ll(u) - m), 0, 1, rel.tol = 1e-12)$value
  p_npp <- integrate(function(u) exp(ll(u) - m) * vapply(u, function(v) closed_form_d0(1, 1 + 123 * v + 17, 1 + 177 * v + 33, 51, 51), 0), 0, 1, rel.tol = 1e-12)$value / Z
  expect_equal(npp$decision_probabilities[[1]]$posterior_probability, p_npp, tolerance = 1e-8)
  # SAM: the engine's prior mixture (SAMprior's weight) updated here with the current controls
  sam <- run_configuration(ex_env("SAM", list(delta = 0.15, informative_prior = "pooled_beta", beta_prior_sd = 2, nf_prior = list(dist = "beta", a = 1, b = 1))), ex_ds())
  cpm <- sam$borrowing$control_prior_mixture
  post <- beta_mix_post(vapply(cpm, `[[`, 0, "weight"), vapply(cpm, `[[`, 0, "a"), vapply(cpm, `[[`, 0, "b"), 17, 50)
  expect_equal(sam$decision_probabilities[[1]]$posterior_probability, closed_form_d0(post$w, post$a, post$b, 51, 51), tolerance = 1e-10)
  # the values quoted for this run (20,000 draws had shown 0.9673, 0.96375, 0.9655 and 0.96385)
  p <- vapply(list(nb, fp, npp, sam), function(r) r$decision_probabilities[[1]]$posterior_probability, 0)
  expect_equal(p, c(0.967487, 0.962681, 0.962124, 0.963544), tolerance = 1e-6)
  for (r in list(nb, fp, npp, sam)) {
    expect_equal(r$decision_probabilities[[1]]$basis, "exact")
    expect_false("mc_se" %in% names(r$decision_probabilities[[1]]))
  }
  # the estimates still come from the seeded draws: the risk-difference mean is the draws' mean, within Monte Carlo error of the exact mean
  expect_equal(nb$estimates$risk_difference$basis, "monte_carlo")
  expect_lt(abs(nb$estimates$risk_difference$mean - (51 / 102 - 18 / 52)), 4 * nb$estimates$risk_difference$sd / sqrt(20000))
})

test_that("threshold 0: the integral equals the finite-sum closed form, including mixtures, extreme counts and Beta parameters below 1", {
  cases <- list(
    list(w = 1, a = 18, b = 34, at = 51, bt = 51),
    list(w = c(0.82, 0.18), a = c(141, 18), b = c(211, 34), at = 51, bt = 51),            # informative + vague component
    list(w = c(0.5, 0.3, 0.2), a = c(30.2, 5.5, 250.7), b = c(70.9, 12.1, 749.3), at = 12, bt = 40.5),
    list(w = 1, a = 1, b = 101, at = 1, bt = 61),                                           # no responders in either arm
    list(w = 1, a = 101, b = 1, at = 61, bt = 1),                                           # all responders in both arms
    list(w = 1, a = 0.5, b = 30.5, at = 3, bt = 0.5),                                       # Jeffreys priors: f_c unbounded at 0, f_t at 1
    list(w = c(0.6, 0.4), a = c(0.5, 4), b = c(20.5, 3), at = 1, bt = 0.5),
    list(w = 1, a = 40000, b = 60000, at = 41, bt = 59),                                    # control 100 times more precise
    list(w = 1, a = 41, b = 59, at = 40000, bt = 60000),                                    # treatment 100 times more precise
    list(w = 1, a = 400, b = 600, at = 400, bt = 600))
  for (cs in cases) with(cs, {
    p <- beta_diff_prob(0, w, a, b, at, bt)
    expect_equal(p, closed_form_d0(w, a, b, at, bt), tolerance = 1e-10, info = paste(unlist(cs), collapse = " "))
    expect_lt(abs(beta_diff_prob(0, w, a, b, at, bt, greater = FALSE) + p - 1), 1e-15)
  })
  # 300 random posteriors as the engines make them: counts up to 1000, priors Beta(0.5..2), mixtures of up to 4 components
  set.seed(6); worst <- 0
  for (it in 1:300) {
    K <- sample(1:4, 1); n <- sample(c(5, 20, 50, 200, 1000), K, TRUE); x <- vapply(n, function(m) sample(0:m, 1), 0)
    a0 <- sample(c(0.5, 1, 2), 1); w <- runif(K)
    a <- a0 + x + runif(K, 0, 50) * sample(0:1, K, TRUE); b <- a0 + n - x + runif(K, 0, 50) * sample(0:1, K, TRUE)
    nt <- sample(c(5, 20, 100, 500), 1); xt <- sample(0:nt, 1); at <- 1 + xt; bt <- sample(c(0.5, 1), 1) + nt - xt
    worst <- max(worst, abs(beta_diff_prob(0, w, a, b, at, bt) - closed_form_d0(w, a, b, at, bt)))
  }
  expect_lt(worst, 1e-10)
})

test_that("any threshold and both directions: the swapped integral, a uniform component in closed form, RBesT::pmixdiff", {
  cases <- list(list(w = c(0.82, 0.18), a = c(141, 18), b = c(211, 34), at = 51, bt = 51),
                list(w = 1, a = 0.5, b = 30.5, at = 3.5, bt = 0.5),
                list(w = c(0.7, 0.3), a = c(9.5, 1), b = c(21.5, 1), at = 30.5, bt = 30.5),
                list(w = 1, a = 4000, b = 6000, at = 2.5, bt = 8.5))
  for (cs in cases) with(cs, for (d in c(-0.6, -0.15, -0.05, 0.02, 0.15, 0.3)) {
    info <- sprintf("%s, d = %g", paste(unlist(cs), collapse = " "), d)
    up <- beta_diff_prob(d, w, a, b, at, bt, TRUE); lo <- beta_diff_prob(d, w, a, b, at, bt, FALSE)
    expect_equal(up + lo, 1, tolerance = 1e-15, info = info)
    expect_equal(up, swapped(d, w, a, b, at, bt, TRUE), tolerance = 1e-9, info = info)
    expect_equal(lo, swapped(d, w, a, b, at, bt, FALSE), tolerance = 1e-9, info = info)
  })
  # p_c ~ U(0, 1), the robust component before any data: P(p_t - p_c < d) = E[min(1, max(0, 1 + d - p_t))], in Beta CDFs
  at <- 30.5; bt <- 30.5; mt <- at / (at + bt)
  unif_lo <- function(d) if (d < 0) (1 + d) * pbeta(1 + d, at, bt) - mt * pbeta(1 + d, at + 1, bt) else
    pbeta(d, at, bt) + (1 + d) * pbeta(d, at, bt, lower.tail = FALSE) - mt * pbeta(d, at + 1, bt, lower.tail = FALSE)
  for (d in c(-0.6, -0.2, 0, 0.1, 0.45)) expect_equal(beta_diff_prob(d, 1, 1, 1, at, bt, FALSE), unif_lo(d), tolerance = 1e-10, info = d)
  # RBesT::pmixdiff integrates each component to about 1e-6 (its eps); components with a, b > 1 only (RBesT cuts a
  # component whose density does not vanish at 0 or 1 at its 1e-6 quantiles, which costs it about 1e-5 with a uniform one)
  skip_if_not_installed("RBesT")
  for (cs in cases[c(1, 4)]) with(cs, for (d in c(-0.15, 0.02, 0.15)) {
    mc <- do.call(RBesT::mixbeta, lapply(seq_along(w), function(k) c(w[k], a[k], b[k])))
    expect_lt(abs(beta_diff_prob(d, w, a, b, at, bt, FALSE) - RBesT::pmixdiff(RBesT::mixbeta(c(1, at, bt)), mc, d)), 2e-6)
  })
  # the risk difference lies in (-1, 1)
  expect_equal(c(beta_diff_prob(1, 1, 2, 3, 4, 5), beta_diff_prob(-1, 1, 2, 3, 4, 5), beta_diff_prob(1.5, 1, 2, 3, 4, 5, FALSE), beta_diff_prob(-2, 1, 2, 3, 4, 5, FALSE)), c(0, 1, 1, 0))
})

test_that("Beta parameters far below 1: mass within 1e-16 of 0 or 1, or below the double range, still counts", {
  # identical posteriors give 1/2 whatever their shape: all responders, or none, under a prior parameter of 1e-5 ... 0.05
  for (sh in c(1e-5, 1e-3, 0.05)) {
    expect_equal(beta_diff_prob(0, 1, 101, sh, 101, sh), 0.5, tolerance = 1e-9, info = sh)
    expect_equal(beta_diff_prob(0, 1, sh, 101, sh, 101), 0.5, tolerance = 1e-9, info = sh)
    expect_equal(beta_diff_prob(0, 1, sh, sh, sh, sh), 0.5, tolerance = 1e-9, info = sh)
  }
  # a treatment parameter of 1.2e-5 squeezes the control's whole range into s between 0.999 and 1; with at = 1 the closed
  # form is the single term B(a, b + bt) / B(a, b)
  expect_equal(beta_diff_prob(0, 1, 931.98, 0.3009, 1, 1.19925e-5), exp(lbeta(931.98, 0.3009 + 1.19925e-5) - lbeta(931.98, 0.3009)), tolerance = 1e-10)
  # random posteriors with parameters from 1e-5 to 1000: every value that is returned is right (a refusal falls back to draws)
  set.seed(5); worst <- 0; refused <- 0
  for (it in 1:300) {
    K <- sample(1:3, 1); a <- 10^runif(K, -5, 3); b <- 10^runif(K, -5, 3); w <- runif(K); at <- sample(c(1:5, 51), 1); bt <- 10^runif(1, -5, 3)
    v <- tryCatch(beta_diff_prob(0, w, a, b, at, bt), error = function(e) NA)
    if (is.na(v)) refused <- refused + 1 else worst <- max(worst, abs(v - closed_form_d0(w, a, b, at, bt)))
  }
  expect_lt(worst, 1e-7); expect_lte(refused, 3)
  set.seed(7)
  for (it in 1:40) {
    a <- 10^runif(1, -4, 3); b <- 10^runif(1, -4, 3); at <- 10^runif(1, -4, 3); bt <- 10^runif(1, -4, 3); d <- runif(1, -0.5, 0.5)
    expect_equal(beta_diff_prob(d, 1, a, b, at, bt), swapped(d, 1, a, b, at, bt), tolerance = 1e-8, info = paste(a, b, at, bt, d))
  }
})

test_that("every binary quantity and direction through the engine; a harmful-outcome rule agrees with posterior draws", {
  rules <- list(list(name = "rd_lt", quantity = "risk_difference", direction = "less", threshold = -0.05),
                list(name = "rd_gt", quantity = "risk_difference", direction = "greater", threshold = -0.05),
                list(name = "pc_gt", quantity = "p_control", direction = "greater", threshold = 0.3),
                list(name = "pc_lt", quantity = "p_control", direction = "less", threshold = 0.3),
                list(name = "pt_lt", quantity = "p_treatment", direction = "less", threshold = 0.45))
  pp <- run_configuration(ex_env("PP_FIXED", list(a0 = 0.25, engine = "analytic"), rules), ex_ds())   # control Beta(1 + 17 + 30.75, 1 + 33 + 44.25)
  dp <- setNames(lapply(pp$decision_probabilities, `[[`, "posterior_probability"), vapply(pp$decision_probabilities, `[[`, "", "name"))
  ac <- 1 + 17 + 0.25 * 123; bc <- 1 + 33 + 0.25 * 177
  expect_equal(dp$rd_lt, swapped(-0.05, 1, ac, bc, 51, 51, FALSE), tolerance = 1e-9)
  expect_equal(dp$rd_lt + dp$rd_gt, 1, tolerance = 1e-15)
  expect_equal(dp$pc_gt, pbeta(0.3, ac, bc, lower.tail = FALSE), tolerance = 1e-14)
  expect_equal(dp$pc_lt, pbeta(0.3, ac, bc), tolerance = 1e-14)
  expect_equal(dp$pt_lt, pbeta(0.45, 51, 51), tolerance = 1e-14)
  expect_true(all(vapply(pp$decision_probabilities, `[[`, "", "basis") == "exact"))
  set.seed(1); n <- 1e6; rd <- rbeta(n, 51, 51) - rbeta(n, ac, bc)
  expect_lt(abs(dp$rd_lt - mean(rd < -0.05)), 5 * sqrt(dp$rd_lt * (1 - dp$rd_lt) / n))
  # a rule on a quantity the endpoint does not have is an error, not a silent probability
  bad <- run_configuration(ex_env("NO_BORROW", rules = list(list(name = "x", quantity = "mean_difference", direction = "greater", threshold = 0))), ex_ds())
  expect_equal(bad$status, "failed"); expect_match(bad$error, "not available")
})

test_that("NPP with many quadrature nodes: the whole-mixture integral equals the closed form at threshold 0 and the swapped integral elsewhere", {
  r <- engine_npp_quadrature(ex_ds(), list(grid_size = 1001), example_estimand(), example_execution(),
                             list(list(name = "a", quantity = "risk_difference", direction = "greater", threshold = 0),
                                  list(name = "b", quantity = "risk_difference", direction = "less", threshold = 0.1)))
  llik <- function(a0) lbeta(1 + a0 * 123 + 17, 1 + a0 * 177 + 33) - lbeta(1 + a0 * 123, 1 + a0 * 177)
  nodes <- npp_a0_nodes(llik, 1, 1, 1001); w <- exp(nodes$lw - max(nodes$lw)); w <- w / sum(w)
  a <- 1 + nodes$a0 * 123 + 17; b <- 1 + nodes$a0 * 177 + 33
  expect_gt(length(w), 10)                                                       # the whole-mixture breakpoints are used
  expect_equal(r$decision_probabilities[[1]]$posterior_probability, closed_form_d0(w, a, b, 51, 51), tolerance = 1e-10)
  expect_equal(r$decision_probabilities[[2]]$posterior_probability, swapped(0.1, w, a, b, 51, 51, FALSE), tolerance = 1e-9)
})

test_that("rules computed from draws say so: basis and Monte Carlo SE (independent draws, Markov chains, survival)", {
  hit <- c(rep(c(TRUE, FALSE), 500))
  r1 <- decision_probs(list(list(name = "x", quantity = "q", direction = "greater", threshold = 0)), list(q = ifelse(hit, 1, -1)))[[1]]
  expect_equal(c(r1$posterior_probability, r1$mc_se), c(0.5, sqrt(0.25 / 1000)))
  expect_equal(r1$basis, "monte_carlo")
  # an AR(1) chain: positively correlated draws have fewer effective draws, so a larger SE than independent draws
  set.seed(2); z <- as.numeric(stats::arima.sim(list(ar = 0.9), 8000))
  rule <- list(list(name = "x", quantity = "q", direction = "greater", threshold = 0))
  ind <- decision_probs(rule, list(q = z))[[1]]; ch <- decision_probs(rule, list(q = z), basis = "mcmc", chains = 2)[[1]]
  expect_equal(ch$posterior_probability, ind$posterior_probability)
  expect_equal(ch$basis, "mcmc"); expect_gt(ch$mc_se, 2 * ind$mc_se)
  expect_equal(decision_probs(rule, list(q = rep(1, 100)), basis = "mcmc", chains = 1)[[1]]$mc_se, 0)   # every draw on one side
  # survival: the RMST rule from independent draws
  sr <- run_configuration(surv_env("NO_BORROW", rules = list(list(name = "rmst", quantity = "rmst_difference", direction = "greater", threshold = 0)),
                                   estimand = surv_estimand(log_hr = FALSE)), surv_dataset())
  d <- sr$decision_probabilities[[1]]
  expect_equal(d$basis, "monte_carlo"); expect_equal(d$mc_se, sqrt(d$posterior_probability * (1 - d$posterior_probability) / 40000))
  # continuous normal mixtures are exact
  cr <- run_configuration(cont_env("PP_FIXED", list(a0 = 0.5, engine = "analytic"), list(list(name = "sup", quantity = "mean_difference", direction = "greater", threshold = 0))), cont_dataset())
  expect_equal(cr$decision_probabilities[[1]]$basis, "exact"); expect_false("mc_se" %in% names(cr$decision_probabilities[[1]]))
})

test_that("survival rules: treatment hazards drawn independently are Monte Carlo even when the control's are MCMC", {
  ds <- surv_dataset(); est <- surv_estimand(log_hr = FALSE); ex <- list(seed = 3, n_draws = 4000, credible_level = 0.95)
  b <- c(0, 3, 6, 12); m_t <- gamma_mean_rmst(12, 0.001 + c(6, 4, 3), 0.001 + c(160, 150, 240), b)   # exact posterior mean RMST
  rules <- list(list(name = "t", quantity = "rmst_treatment", direction = "greater", threshold = m_t),
                list(name = "d", quantity = "rmst_difference", direction = "greater", threshold = 0))
  set.seed(1); Lc <- matrix(rgamma(4000 * 3, shape = 20, rate = 400), 4000, 3)   # stands in for two chains of control draws
  out <- assemble_survival(Lc, ds, est, ex, rules, basis = "mcmc", chains = 2)
  expect_equal(vapply(out$decision_probabilities, `[[`, "", "basis"), c("monte_carlo", "mcmc"))
  p <- out$decision_probabilities[[1]]$posterior_probability
  expect_gt(p, 0.2); expect_lt(p, 0.8)
  expect_equal(out$decision_probabilities[[1]]$mc_se, sqrt(p * (1 - p) / 4000))
  # treatment hazards from the same chains (COMMENSURATE_SURV): MCMC
  joint <- assemble_survival(Lc, ds, est, ex, rules, basis = "mcmc", chains = 2, treatment_hazards = 0.8 * Lc)
  expect_equal(vapply(joint$decision_probabilities, `[[`, "", "basis"), c("mcmc", "mcmc"))
})

test_that("draw-based binary engines: bayesDP is Monte Carlo, the NPP package an MCMC chain, p_treatment exact in both", {
  rules <- list(list(name = "rd", quantity = "risk_difference", direction = "greater", threshold = 0),
                list(name = "pt", quantity = "p_treatment", direction = "greater", threshold = 0.45))
  skip_if_not_installed("bayesDP")
  bd <- run_configuration(ex_env("DISCOUNT_PRIOR", list(engine = "bayesDP", number_mcmc = 10000), rules), ex_ds())
  expect_equal(bd$status, "ok")
  d <- bd$decision_probabilities[[1]]
  expect_equal(d$basis, "monte_carlo"); expect_equal(d$mc_se, sqrt(d$posterior_probability * (1 - d$posterior_probability) / 10000))
  expect_equal(bd$decision_probabilities[[2]]$basis, "exact")
  expect_equal(bd$decision_probabilities[[2]]$posterior_probability, pbeta(0.45, 51, 51, lower.tail = FALSE), tolerance = 1e-14)
  skip_if_not_installed("NPP")
  np <- run_configuration(ex_env("NPP", list(engine = "NPP", mcmc = list(n_iter = 20000, burnin = 2000)), rules), ex_ds())
  expect_equal(np$status, "ok")
  d <- np$decision_probabilities[[1]]
  expect_equal(d$basis, "mcmc"); expect_true(is.finite(d$mc_se) && d$mc_se > 0)
  expect_lt(abs(d$posterior_probability - 0.962124), 5 * d$mc_se + 0.002)        # the quadrature engine's exact value
  expect_equal(np$decision_probabilities[[2]]$basis, "exact")
})

test_that("an integral that fails falls back to the draws with a warning", {
  rule <- list(list(name = "rd", quantity = "risk_difference", direction = "greater", threshold = 0))
  set.seed(4); draws <- list(risk_difference = rnorm(5000, 0.1, 0.1))
  expect_warning(r <- decision_probs_beta(rule, 1, NaN, 30, 51, 51, draws)[[1]], "could not be computed")
  expect_equal(r$basis, "monte_carlo")
  expect_equal(r$posterior_probability, mean(draws$risk_difference > 0))
  expect_equal(r$mc_se, sqrt(r$posterior_probability * (1 - r$posterior_probability) / 5000))
})
