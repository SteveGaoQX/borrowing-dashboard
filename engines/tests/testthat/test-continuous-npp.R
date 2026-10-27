# Continuous normalized power prior (stage 3, docs/design/CONTINUOUS_ENDPOINT.md): the closed-form normalising constant
# against numerical integration straight from the definition, the a0 -> 1 / a0 -> 0 limits, behaviour under conflict,
# grid refinement, the plug-in effective prior, several historical arms, and the NPP package (whose normal model
# estimates one common variance, so it is compared where that matters least, see below).

npp_ex <- function(seed = 3, n_draws = 40000) list(seed = seed, n_draws = n_draws, credible_level = 0.95)
npp_one <- function(mean_h, n_h = 150, sd_h = 4, ctl = list(n = 30, mean = 10.4, sd = 4.2))
  cont_dataset(hist = list(list(study_id = "H1", arm = "control", n = n_h, mean = mean_h, sd = sd_h)), ctl = ctl)

# The normalized power prior from its definition, without the conjugate shortcut: for each a0 on the engine's midpoint
# grid, C(a0) = integral of L_h(mu)^a0 pi0(mu) and C*(a0) = integral of L_c(mu) L_h(mu)^a0 pi0(mu), with L_h the product of
# the arms' normal likelihoods (arm by arm, no pooling), each integral by optimize() + integrate() on the log scale;
# p(a0 | D) is proportional to Beta(a0) C*(a0) / C(a0), and E[mu | a0, D], E[mu^2 | a0, D] are integrals too.
npp_reference <- function(ds, vague, a = 1, b = 1, G = 401) {
  h <- ds$historical; cc <- ds$current$control; se_c <- cc$sd / sqrt(cc$n)
  logLh <- function(mu) Reduce(`+`, lapply(h, function(s) dnorm(s$mean, mu, s$sd / sqrt(s$n), log = TRUE)))
  span <- range(c(vague$mean, cc$mean, vapply(h, function(s) s$mean, 0))) + c(-100, 100)
  lint <- function(f) {   # log of the integral of exp(f), f concave
    m <- optimize(f, span, maximum = TRUE, tol = 1e-12)$maximum
    d2 <- (f(m + 1e-3) - 2 * f(m) + f(m - 1e-3)) / 1e-6; s <- 1 / sqrt(-d2)
    f0 <- f(m)
    i <- function(g) integrate(function(x) g(x) * exp(f(x) - f0), m - 40 * s, m + 40 * s, rel.tol = 1e-11, subdivisions = 2000L)$value
    list(log = f0 + log(i(function(x) 1)), m1 = i(function(x) x) / i(function(x) 1), m2 = i(function(x) x^2) / i(function(x) 1))
  }
  grid <- (seq_len(G) - 0.5) / G
  rows <- lapply(grid, function(a0) {
    fh <- function(mu) a0 * logLh(mu) + dnorm(mu, vague$mean, vague$sd, log = TRUE)
    fch <- function(mu) fh(mu) + dnorm(cc$mean, mu, se_c, log = TRUE)
    c0 <- lint(fh); c1 <- lint(fch)
    c(lw = dbeta(a0, a, b, log = TRUE) + c1$log - c0$log, m1 = c1$m1, m2 = c1$m2)
  })
  M <- do.call(rbind, rows)
  w <- exp(M[, "lw"] - max(M[, "lw"])); w <- w / sum(w)
  mu_mean <- sum(w * M[, "m1"])
  list(a0_mean = sum(w * grid), mu_mean = mu_mean, mu_sd = sqrt(sum(w * M[, "m2"]) - mu_mean^2))
}

test_that("continuous NPP equals numerical integration of its definition (arm by arm, no closed-form constant)", {
  for (ds in list(cont_dataset(), npp_one(11.6), npp_one(13, n_h = 60, sd_h = 6))) for (ab in list(c(1, 1), c(2, 5))) {
    est <- cont_estimand()
    r <- engine_npp_quadrature(ds, list(a0_prior = list(dist = "beta", a = ab[1], b = ab[2]), grid_size = 401), est, npp_ex())   # hands over
    ref <- npp_reference(ds, est$control_vague_prior, ab[1], ab[2], G = 401)
    expect_equal(r$borrowing$weight$value, ref$a0_mean, tolerance = 1e-7)
    expect_equal(r$estimates$mean_control$mean, ref$mu_mean, tolerance = 1e-7)
    expect_equal(r$estimates$mean_control$sd, ref$mu_sd, tolerance = 1e-6)
    expect_equal(r$estimates$mean_control$basis, "quadrature")
    expect_equal(r$borrowing$weight$definition, "a0_posterior_mean")
  }
})

test_that("a0 near 1 / near 0 gives FULL_POOL / NO_BORROW; conflict lowers a0; the grid is fine enough", {
  for (ds in list(cont_dataset(), npp_one(13))) {
    fp <- run_configuration(cont_env("FULL_POOL"), ds)$estimates$mean_control
    nb <- run_configuration(cont_env("NO_BORROW"), ds)$estimates$mean_control
    r1 <- run_configuration(cont_env("NPP", list(a0_prior = list(dist = "beta", a = 1e5, b = 1))), ds)
    r0 <- run_configuration(cont_env("NPP", list(a0_prior = list(dist = "beta", a = 1, b = 1e5))), ds)
    # the midpoint grid's end nodes are 1 / (2 G) from 0 and 1 (2.5e-4 with the default 2001 nodes)
    expect_gt(r1$borrowing$weight$value, 0.9995); expect_lt(r0$borrowing$weight$value, 5e-4)
    expect_lt(abs(r1$estimates$mean_control$mean - fp$mean), 0.01 * fp$sd)
    expect_lt(abs(r1$estimates$mean_control$sd / fp$sd - 1), 0.01)
    expect_lt(abs(r0$estimates$mean_control$mean - nb$mean), 0.01 * nb$sd)
    expect_lt(abs(r0$estimates$mean_control$sd / nb$sd - 1), 0.01)
  }
  agree <- run_configuration(cont_env("NPP"), npp_one(10.4)); clash <- run_configuration(cont_env("NPP"), npp_one(13))
  expect_gt(agree$borrowing$weight$value, 0.5); expect_lt(clash$borrowing$weight$value, 0.3)   # z = -3.1: a0 0.23
  expect_lt(agree$estimates$mean_control$sd, clash$estimates$mean_control$sd)
  g1 <- run_configuration(cont_env("NPP", list(grid_size = 501)), npp_one(11.6))
  g2 <- run_configuration(cont_env("NPP", list(grid_size = 4001)), npp_one(11.6))
  expect_lt(abs(g1$estimates$mean_control$mean - g2$estimates$mean_control$mean), 1e-4 * g2$estimates$mean_control$sd)
  expect_lt(abs(g1$borrowing$weight$value - g2$borrowing$weight$value), 1e-4)
})

test_that("plug-in effective prior at the posterior mean of a0, several arms pool by precision, inputs are checked", {
  ds <- cont_dataset()
  r <- run_configuration(cont_env("NPP"), ds)
  expect_equal(r$status, "ok")
  a0 <- r$borrowing$weight$value
  hp <- hist_pooled_normal(hist_normal(ds)); v <- cont_estimand()$control_vague_prior
  P <- 1 / v$sd^2 + a0 * hp$prec
  expect_equal(mix_matrix(r$borrowing$control_prior_mixture), matrix(c(1, (v$mean / v$sd^2 + a0 * hp$prec * hp$mean) / P, sqrt(1 / P)), ncol = 1), tolerance = 1e-12)
  expect_equal(r$borrowing$prior_ess[[1]]$value, ds$current$control$sd^2 * P, tolerance = 1e-12)
  expect_equal(r$borrowing$comparison$borrowed_fraction, a0, tolerance = 1e-6)   # the precision is linear in a0
  # two arms and the single arm with their pooled mean and precision give the same posterior
  one <- cont_dataset(hist = list(list(study_id = "P", arm = "control", n = 100, mean = hp$mean, sd = sqrt(100 / hp$prec))))
  r1 <- run_configuration(cont_env("NPP"), one)
  expect_equal(r1$estimates$mean_control, r$estimates$mean_control, tolerance = 1e-10)
  expect_equal(r1$borrowing$weight$value, a0, tolerance = 1e-10)
  expect_error(engine_npp_quadrature(cont_dataset(hist = list()), list(), cont_estimand(), npp_ex()), "requires at least one")
  expect_error(engine_npp_quadrature(ds, list(engine = "BayesPPD"), cont_estimand(), npp_ex()), "only the quadrature engine")
  for (e in c("BayesPPD", "NPP")) {
    bad <- run_configuration(cont_env("NPP", list(engine = e)), ds)
    expect_equal(bad$status, "failed"); expect_match(bad$error, sprintf("NPP engine '%s' has no continuous-endpoint path", e), fixed = TRUE)
  }
})

test_that("NPP::NormalNPP_MCMC (one shared unknown variance) differs from the engine in the expected direction", {
  skip_if_not_installed("NPP")
  # The package gives the current and historical data one variance (Jeffreys prior), so its a0 also reacts to how well
  # the two sample variances agree; the engine treats the sds as known and reacts to the means only. Same means (0 and
  # 0.5, n 200 and 100): with equal sds the package borrows more, with sds 14 vs 10 much less.
  pkg <- function(sd1) {
    set.seed(2)
    NPP::NormalNPP_MCMC(CompStat = list(n0 = 200, mean0 = 0, var0 = 100 * 199 / 200, n1 = 100, mean1 = 0.5, var1 = sd1^2 * 99 / 100),
                        prior = list(a = 1.5, delta.alpha = 1, delta.beta = 1), MCMCmethod = "IND", nsample = 20000,
                        control.mcmc = list(delta.ini = NULL, burnin = 2000, thin = 1))
  }
  ours <- function(sd1) engine_npp_quadrature(cont_dataset(hist = list(list(study_id = "H1", arm = "control", n = 200, mean = 0, sd = 10)),
                                                           ctl = list(n = 100, mean = 0.5, sd = sd1)), list(), cont_estimand(c_sd = 1e6), npp_ex())
  eq_pkg <- pkg(10); eq <- ours(10); hi_pkg <- pkg(14); hi <- ours(14)
  expect_gt(mean(eq_pkg$delta), eq$borrowing$weight$value + 0.02)
  expect_lt(mean(hi_pkg$delta), hi$borrowing$weight$value - 0.2)
  # with equal sds both borrow about half of the history and the control means stay close
  expect_lt(abs(mean(eq_pkg$mu) - eq$estimates$mean_control$mean), 0.1 * eq$estimates$mean_control$sd)
})
