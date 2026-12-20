# Continuous normalized power prior (stage 3, docs/design/CONTINUOUS_ENDPOINT.md): the closed-form normalising constant
# against numerical integration straight from the definition, the a0 -> 1 / a0 -> 0 limits, behaviour under conflict,
# grid refinement, the plug-in effective prior, several historical arms, and the NPP package (whose normal model
# estimates one common variance, so it is compared where that matters least, see below).

npp_ex <- function(seed = 3, n_draws = 40000) list(seed = seed, n_draws = n_draws, credible_level = 0.95)
npp_one <- function(mean_h, n_h = 150, sd_h = 4, ctl = list(n = 30, mean = 10.4, sd = 4.2))
  cont_dataset(hist = list(list(study_id = "H1", arm = "control", n = n_h, mean = mean_h, sd = sd_h)), ctl = ctl)

# The normalized power prior from its definition, without the conjugate shortcut: C(a0) = integral of L_h(mu)^a0 pi0(mu)
# and C*(a0) = integral of L_c(mu) L_h(mu)^a0 pi0(mu), with L_h the product of the arms' normal likelihoods (arm by arm, no
# pooling), each by optimize() + integrate() on the log scale; p(a0 | D) is proportional to Beta(a0) C*(a0) / C(a0) and is
# integrated over u = logit(a0) with integrate() (adaptive, not the engine's nodes), the Beta mass beyond |u| = 34.5 at
# a0 = 0 and 1; E[mu | a0, D] and E[mu^2 | a0, D] are integrals too.
npp_reference <- function(ds, vague, a = 1, b = 1) {
  h <- ds$historical; cc <- ds$current$control; se_c <- cc$sd / sqrt(cc$n)
  logLh <- function(mu) Reduce(`+`, lapply(h, function(s) dnorm(s$mean, mu, s$sd / sqrt(s$n), log = TRUE)))
  span <- range(c(vague$mean, cc$mean, vapply(h, function(s) s$mean, 0))) + c(-100, 100)
  lint <- function(f) {   # log of the integral of exp(f), f concave, and E[x], E[x^2] under exp(f), on the scale z = (x - m) / s
    m <- optimize(f, span, maximum = TRUE, tol = 1e-12)$maximum
    s <- 1 / sqrt(-(f(m + 1) - 2 * f(m) + f(m - 1)))   # f is a sum of normal log densities, so the difference is exact
    f0 <- f(m)
    i <- function(g) integrate(function(z) g(z) * exp(f(m + s * z) - f0), -40, 40, rel.tol = 1e-11, abs.tol = 1e-12, subdivisions = 2000L,
                                 stop.on.error = FALSE)$value   # E[z] is about 0: an odd integrand, roundoff at 1e-14
    I0 <- i(function(z) 1); z1 <- i(function(z) z) / I0; z2 <- i(function(z) z^2) / I0
    list(log = f0 + log(s * I0), m1 = m + s * z1, m2 = (m + s * z1)^2 + s^2 * (z2 - z1^2))
  }
  one <- function(a0) {
    fh <- function(mu) a0 * logLh(mu) + dnorm(mu, vague$mean, vague$sd, log = TRUE)
    c0 <- lint(fh); c1 <- lint(function(mu) fh(mu) + dnorm(cc$mean, mu, se_c, log = TRUE))
    c(l = c1$log - c0$log, m1 = c1$m1, m2 = c1$m2)
  }
  U <- -qlogis(1e-15)
  lu <- function(u) a * plogis(u, log.p = TRUE) + b * plogis(-u, log.p = TRUE) - lbeta(a, b)   # Beta density x da0 / du
  ev <- function(u) vapply(u, function(x) one(plogis(x)), numeric(3))
  # breakpoints at the prior's quantiles, so that integrate() cannot step over a concentrated prior's narrow band
  br <- sort(unique(pmin(U, pmax(-U, c(-U, qlogis(qbeta(c(1e-10, 1e-4, 0.5, 1 - 1e-4, 1 - 1e-10), a, b)), U)))))
  scan <- sort(c(seq(-U, U, length.out = 141), br, seq(br[2], br[length(br) - 1], length.out = 41)))
  ls <- lu(scan) + ev(scan)["l", ]
  c0 <- max(ls); peak <- scan[which.max(ls)]
  f <- function(u, k = 0) { e <- ev(u); exp(lu(u) + e["l", ] - c0) * (if (k == 0) 1 else e[k, ]) }
  q <- function(k, g = function(u) 1) sum(vapply(seq_len(length(br) - 1), function(j)
    integrate(function(u) f(u, k) * g(u), br[j], br[j + 1], rel.tol = 1e-10, subdivisions = 5000L, stop.on.error = FALSE)$value, 0))
  tails <- rbind(c(pbeta(1e-15, a, b, log.p = TRUE), one(0)), c(pbeta(1 - 1e-15, a, b, lower.tail = FALSE, log.p = TRUE), one(1)))   # log mass, l, m1, m2
  tw <- exp(tails[, 1] + tails[, 2] - c0)   # in logs: a zero prior mass times a large likelihood ratio is 0, not NaN
  Z <- q(0) + sum(tw)
  a0 <- (q(0, plogis) + tw[2]) / Z; a0sq <- (q(0, function(u) plogis(u)^2) + tw[2]) / Z
  m1 <- (q(2) + sum(tw * tails[, 3])) / Z; m2 <- (q(3) + sum(tw * tails[, 4])) / Z
  list(a0_mean = a0, a0_sd = sqrt(a0sq - a0^2), mu_mean = m1, mu_sd = sqrt(m2 - m1^2), peak_a0 = plogis(peak))
}

test_that("continuous NPP equals numerical integration of its definition (arm by arm, no closed-form constant)", {
  # the last case is Codex's (2026-10-27): 10,000 precise historical patients 4 sds away; the a0 posterior sits near 1e-6,
  # far below 1 / (2 x 2001), where a uniform grid in a0 forced borrowing (control mean 0.31 instead of about 0.025)
  codex <- cont_dataset(hist = list(list(study_id = "H1", arm = "control", n = 10000, mean = 4, sd = 1)), ctl = list(n = 30, mean = 0, sd = 1))
  cases <- list(list(cont_dataset(), cont_estimand(), c(1, 1)), list(npp_one(11.6), cont_estimand(), c(2, 5)),
                list(npp_one(13, n_h = 60, sd_h = 6), cont_estimand(), c(1, 1)), list(codex, cont_estimand(c_sd = 100), c(1, 1)),
                list(codex, cont_estimand(c_sd = 100), c(0.5, 0.5)),
                # Codex's second case: a concentrated interior prior, a0 posterior sd about 0.0016 around 0.41
                list(cont_dataset(hist = list(list(study_id = "H1", arm = "control", n = 100, mean = 10, sd = 1)), ctl = list(n = 30, mean = 0, sd = 1)),
                     cont_estimand(c_sd = 1000), c(41000, 59000)))
  for (k in seq_along(cases)) {
    ds <- cases[[k]][[1]]; est <- cases[[k]][[2]]; ab <- cases[[k]][[3]]
    r <- engine_npp_quadrature(ds, list(a0_prior = list(dist = "beta", a = ab[1], b = ab[2])), est, npp_ex())   # hands over
    ref <- npp_reference(ds, est$control_vague_prior, ab[1], ab[2])
    expect_lt(abs(r$borrowing$weight$value - ref$a0_mean), 1e-7 + 1e-6 * ref$a0_mean, label = paste("a0", k))
    expect_lt(abs(r$estimates$mean_control$mean - ref$mu_mean), 1e-6 * ref$mu_sd, label = paste("mean", k))
    expect_equal(r$estimates$mean_control$sd, ref$mu_sd, tolerance = 1e-6, label = paste("sd", k))
    expect_equal(r$estimates$mean_control$basis, "quadrature")
    expect_equal(r$borrowing$conflict_diagnostics$a0_posterior_sd, ref$a0_sd, tolerance = 1e-4, label = paste("a0 sd", k))
  }
  r <- engine_npp_quadrature(codex, list(), cont_estimand(c_sd = 100), npp_ex())
  expect_lt(r$estimates$mean_control$mean, 0.05); expect_lt(r$borrowing$weight$value, 1e-4)
})

test_that("a0 near 1 / near 0 gives FULL_POOL / NO_BORROW; conflict lowers a0; the grid is fine enough", {
  for (ds in list(cont_dataset(), npp_one(13))) {
    fp <- run_configuration(cont_env("FULL_POOL"), ds)$estimates$mean_control
    nb <- run_configuration(cont_env("NO_BORROW"), ds)$estimates$mean_control
    r1 <- run_configuration(cont_env("NPP", list(engine = "quadrature", a0_prior = list(dist = "beta", a = 1e5, b = 1))), ds)
    r0 <- run_configuration(cont_env("NPP", list(engine = "quadrature", a0_prior = list(dist = "beta", a = 1, b = 1e5))), ds)
    # Beta(1e5, 1) / Beta(1, 1e5) put a0 within about 1e-5 of 1 / 0; the bounds leave room for the quadrature
    expect_gt(r1$borrowing$weight$value, 0.9995); expect_lt(r0$borrowing$weight$value, 5e-4)
    expect_lt(abs(r1$estimates$mean_control$mean - fp$mean), 0.01 * fp$sd)
    expect_lt(abs(r1$estimates$mean_control$sd / fp$sd - 1), 0.01)
    expect_lt(abs(r0$estimates$mean_control$mean - nb$mean), 0.01 * nb$sd)
    expect_lt(abs(r0$estimates$mean_control$sd / nb$sd - 1), 0.01)
  }
  agree <- run_configuration(cont_env("NPP", list(engine = "quadrature")), npp_one(10.4)); clash <- run_configuration(cont_env("NPP", list(engine = "quadrature")), npp_one(13))
  expect_gt(agree$borrowing$weight$value, 0.5); expect_lt(clash$borrowing$weight$value, 0.3)   # z = -3.1: a0 0.23
  expect_lt(agree$estimates$mean_control$sd, clash$estimates$mean_control$sd)
  g1 <- run_configuration(cont_env("NPP", list(engine = "quadrature", grid_size = 501)), npp_one(11.6))
  g2 <- run_configuration(cont_env("NPP", list(engine = "quadrature", grid_size = 4001)), npp_one(11.6))
  expect_lt(abs(g1$estimates$mean_control$mean - g2$estimates$mean_control$mean), 1e-4 * g2$estimates$mean_control$sd)
  expect_lt(abs(g1$borrowing$weight$value - g2$borrowing$weight$value), 1e-4)
})

test_that("plug-in effective prior at the posterior mean of a0, several arms pool by precision, inputs are checked", {
  ds <- cont_dataset()
  r <- run_configuration(cont_env("NPP", list(engine = "quadrature")), ds)
  expect_equal(r$status, "ok")
  a0 <- r$borrowing$weight$value
  hp <- hist_pooled_normal(hist_normal(ds)); v <- cont_estimand()$control_vague_prior
  P <- 1 / v$sd^2 + a0 * hp$prec
  expect_equal(mix_matrix(r$borrowing$control_prior_mixture), matrix(c(1, (v$mean / v$sd^2 + a0 * hp$prec * hp$mean) / P, sqrt(1 / P)), ncol = 1), tolerance = 1e-12)
  expect_equal(r$borrowing$prior_ess[[1]]$value, ds$current$control$sd^2 * P, tolerance = 1e-12)
  expect_equal(r$borrowing$comparison$borrowed_fraction, a0, tolerance = 1e-6)   # the precision is linear in a0
  # two arms and the single arm with their pooled mean and precision give the same posterior
  one <- cont_dataset(hist = list(list(study_id = "P", arm = "control", n = 100, mean = hp$mean, sd = sqrt(100 / hp$prec))))
  r1 <- run_configuration(cont_env("NPP", list(engine = "quadrature")), one)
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
