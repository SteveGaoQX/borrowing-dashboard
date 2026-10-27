test_that("quadrature weights are a proper density and p_c lies between the anchors", {
  d <- example_dataset(); est <- example_estimand(); ex <- example_execution()
  r <- engine_npp_quadrature(d, list(), est, ex)
  r0 <- engine_pp_fixed_analytic(d, list(a0 = 0), est, ex)
  r1 <- engine_pp_fixed_analytic(d, list(a0 = 1), est, ex)
  m <- r$estimates$p_control$mean
  expect_true(m > min(r0$estimates$p_control$mean, r1$estimates$p_control$mean))
  expect_true(m < max(r0$estimates$p_control$mean, r1$estimates$p_control$mean))
  expect_true(r$borrowing$weight$value > 0 && r$borrowing$weight$value < 1)
  expect_equal(r$borrowing$weight$definition, "a0_posterior_mean")
})

test_that("concordant history raises a0, conflicting history lowers it", {
  est <- example_estimand(); ex <- example_execution()
  conc <- example_dataset(hist = list(list(study_id = "H1", arm = "control", n = 200, x = 60)), xc = 9, nc = 30)   # 30% vs 30%
  conf <- example_dataset(hist = list(list(study_id = "H1", arm = "control", n = 200, x = 140)), xc = 9, nc = 30)  # 70% vs 30%
  a_conc <- engine_npp_quadrature(conc, list(), est, ex)$borrowing$weight$value
  a_conf <- engine_npp_quadrature(conf, list(), est, ex)$borrowing$weight$value
  expect_gt(a_conc, 0.5)
  expect_lt(a_conf, 0.2)
  expect_gt(a_conc, a_conf)
})

test_that("grid refinement changes the answer by less than 1e-4", {
  d <- example_dataset(); est <- example_estimand(); ex <- example_execution()
  r1 <- engine_npp_quadrature(d, list(grid_size = 501), est, ex)
  r2 <- engine_npp_quadrature(d, list(grid_size = 4001), est, ex)
  expect_equal(r1$estimates$p_control$mean, r2$estimates$p_control$mean, tolerance = 1e-4)
  expect_equal(r1$borrowing$weight$value, r2$borrowing$weight$value, tolerance = 1e-3)
})

# The a0 posterior integrated adaptively over u = logit(a0) with integrate() (breakpoints at the Beta prior's quantiles,
# the prior mass beyond a0 = 1e-15 and 1 - 1e-15 at a0 = 0 and 1): an independent check of the engine's two-pass grid.
npp_binary_reference <- function(d, a = 1, b = 1, cp = list(a = 1, b = 1)) {
  hc <- hist_counts(d); Sx <- sum(hc$x); Sf <- sum(hc$n - hc$x); xc <- d$current$control$x; nc <- d$current$control$n
  llik <- function(a0) lbeta(cp$a + a0 * Sx + xc, cp$b + a0 * Sf + nc - xc) - lbeta(cp$a + a0 * Sx, cp$b + a0 * Sf)
  U <- -qlogis(1e-15); lu <- function(u) a * plogis(u, log.p = TRUE) + b * plogis(-u, log.p = TRUE) - lbeta(a, b)
  br <- sort(unique(pmin(U, pmax(-U, c(-U, qlogis(qbeta(c(1e-10, 1e-4, 0.5, 1 - 1e-4, 1 - 1e-10), a, b)), U)))))
  sc <- sort(c(seq(-U, U, length.out = 2001), seq(br[2], br[length(br) - 1], length.out = 201)))
  c0 <- max(lu(sc) + llik(plogis(sc)))
  mom <- function(a0) { A <- cp$a + a0 * Sx + xc; B <- cp$b + a0 * Sf + nc - xc; m <- A / (A + B); cbind(1, a0, m, A * B / ((A + B)^2 * (A + B + 1)) + m^2) }
  q <- function(k) sum(vapply(seq_len(length(br) - 1), function(j) integrate(function(u) exp(lu(u) + llik(plogis(u)) - c0) * mom(plogis(u))[, k],
                                                                              br[j], br[j + 1], rel.tol = 1e-11, subdivisions = 5000L)$value, 0))
  te <- exp(c(pbeta(1e-15, a, b, log.p = TRUE) + llik(0), pbeta(1 - 1e-15, a, b, lower.tail = FALSE, log.p = TRUE) + llik(1)) - c0)
  s <- vapply(1:4, function(k) q(k) + sum(te * mom(c(0, 1))[, k]), 0)
  list(a0 = s[2] / s[1], mean = s[3] / s[1], sd = sqrt(s[4] / s[1] - (s[3] / s[1])^2))
}

test_that("the two-pass logit grid equals adaptive integration, also for a large conflicting history and a concentrated a0 prior", {
  est <- example_estimand(); ex <- example_execution()
  # big100k: 100,000 historical patients at 50% against 3/30; the midpoint grid used until 2026-10-27 (first node 1/4002)
  # gave a p_c mean of 0.485 (sd 0.054) here instead of 0.407 (sd 0.151)
  cases <- list(list(example_dataset(), 1, 1),
                list(example_dataset(hist = list(list(study_id = "H1", arm = "control", n = 200, x = 140)), xc = 9, nc = 30), 1, 1),
                list(example_dataset(hist = list(list(study_id = "H1", arm = "control", n = 10000, x = 5000)), xc = 3, nc = 30), 1, 1),
                list(example_dataset(hist = list(list(study_id = "H1", arm = "control", n = 100000, x = 50000)), xc = 3, nc = 30), 1, 1),
                list(example_dataset(hist = list(list(study_id = "H1", arm = "control", n = 100000, x = 50000)), xc = 3, nc = 30), 0.5, 0.5),
                list(example_dataset(hist = list(list(study_id = "H1", arm = "control", n = 200, x = 140)), xc = 9, nc = 30), 41000, 59000))
  for (k in seq_along(cases)) {
    cs <- cases[[k]]
    r <- engine_npp_quadrature(cs[[1]], list(a0_prior = list(dist = "beta", a = cs[[2]], b = cs[[3]])), est, ex)
    ref <- npp_binary_reference(cs[[1]], cs[[2]], cs[[3]])
    expect_lt(abs(r$borrowing$weight$value - ref$a0), 1e-7 + 1e-6 * ref$a0, label = paste("a0", k))
    expect_lt(abs(r$estimates$p_control$mean - ref$mean), 1e-6 * ref$sd, label = paste("mean", k))
    expect_equal(r$estimates$p_control$sd, ref$sd, tolerance = 1e-6, label = paste("sd", k))
  }
  big <- engine_npp_quadrature(cases[[4]][[1]], list(), est, ex)$estimates$p_control
  expect_equal(c(big$mean, big$sd), c(0.4066198, 0.1511911), tolerance = 1e-6)
})
