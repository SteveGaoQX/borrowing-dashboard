# A2 Gamma-PWE NPP (engine "quadrature", the previous survival engine, kept as a reference since NPP 2.0; the default
# hdbayes engine: test-survival-power-prior-hdbayes.R): references use adaptive integration, not npp_a0_nodes.
surv_npp_reference <- function(ds, est, a = 1, b = 1) {
  hs <- hist_surv(ds); cc <- arm_surv(ds$current$control)
  sh <- est$control_vague_prior$shape; rt <- est$control_vague_prior$rate
  dh <- colSums(hs$r); th <- colSums(hs$E)
  # Independent log C* - log C calculation from the Gamma integral.
  log_factor <- function(x) {
    A <- sh + x * dh; B <- rt + x * th
    sum(lgamma(A + cc$r) - (A + cc$r) * log(B + cc$E) - lgamma(A) + A * log(B))
  }
  u <- seq(-34, 34, length.out = 1001)
  lp <- function(u) a * plogis(u, log.p = TRUE) + b * plogis(-u, log.p = TRUE) - lbeta(a, b) +
    vapply(plogis(u), log_factor, 0)
  top <- max(lp(u))
  # Quantile breakpoints also resolve concentrated Beta priors.
  br <- sort(unique(c(-34, pmax(-34, pmin(34, qlogis(qbeta(c(1e-10, 1e-5, .5, 1-1e-5, 1-1e-10), a, b)))), 34)))
  q <- function(f) sum(vapply(seq_len(length(br)-1), function(j)
    integrate(function(u) exp(lp(u)-top) * vapply(plogis(u), f, 0), br[j], br[j+1],
              rel.tol = 1e-9, subdivisions = 2000)$value, 0))
  Z <- q(function(x) 1)
  avg <- function(f) q(f) / Z
  ts <- survival_t_star(ds, est)$value; breaks <- surv_breaks(ds)
  list(a0 = avg(identity),
       survival = avg(function(x) gamma_mean_survival(ts, sh+x*dh+cc$r, rt+x*th+cc$E, breaks)),
       rmst = avg(function(x) gamma_mean_rmst(ts, sh+x*dh+cc$r, rt+x*th+cc$E, breaks)))
}

test_that("survival NPP matches adaptive integration for one and several intervals", {
  est <- surv_estimand(log_hr = FALSE, shape = 1, rate = 10)
  one <- surv_dataset(breaks = c(0, 12), ctl = list(r = 10, E = 100), trt = list(r = 8, E = 110),
                      hist = list(list(r = 40, E = 400)))
  multi <- surv_dataset()
  empty <- surv_dataset(ctl = list(r = c(0, 6, 0), E = c(0, 130, 200)))
  conflict <- surv_dataset(breaks = c(0, 12), ctl = list(r = 3, E = 100), trt = list(r = 2, E = 100),
                           hist = list(list(r = 10000, E = 10000)))
  for (ds in list(one, multi, empty, conflict)) {
    r <- run_configuration(surv_env("NPP", list(engine = "quadrature"), estimand = est, n_draws = 60000), ds)
    expect_equal(r$status, "ok", info = r$error)
    ref <- surv_npp_reference(ds, est)
    expect_equal(r$borrowing$weight$value, ref$a0, tolerance = 1e-6)
    for (nm in c("survival", "rmst")) {
      got <- r$estimates[[paste0(nm, "_control")]]
      expect_lt(abs(got$mean - ref[[nm]]), 6 * got$sd / sqrt(60000))
    }
    expect_false(r$survival$log_hr$computed)
    expect_equal(r$survival$curves$control$median[1], 1)
    expect_true(all(diff(r$survival$curves$control$median) <= 0))
    expect_equal(r$borrowing$comparison$borrowed_fraction, ref$a0, tolerance = 1e-6)
    expect_match(r$borrowing$prior_ess[[1]]$note, "plug-in")
  }
})

test_that("Gamma normalization equals direct integration of the likelihood definition", {
  # Integrate raw historical likelihood x proper Gamma prior, then add current data.
  ds <- surv_dataset(breaks = c(0, 12), ctl = list(r = 3, E = 10), trt = list(r = 2, E = 10),
                      hist = list(list(r = 4, E = 15)))
  hs <- hist_surv(ds); cc <- arm_surv(ds$current$control); vague <- list(shape = 2, rate = 3)
  for (a0 in c(0, .2, 1)) {
    f <- function(lam) dgamma(lam, 2, rate = 3) * lam^(4*a0) * exp(-15*a0*lam)
    C <- integrate(f, 0, Inf, rel.tol = 1e-10)$value
    Cs <- integrate(function(lam) f(lam)*lam^3*exp(-10*lam), 0, Inf, rel.tol = 1e-10)$value
    expect_equal(npp_survival_log_marginal(a0, hs, cc, vague), log(Cs/C), tolerance = 1e-8)
    pr <- npp_survival_prior(a0, hs, vague)
    fixed <- pp_fixed_gamma_prior(hs, a0, vague)
    expect_equal(pr, fixed)
  }
})

test_that("NPP borrowing responds to conflict and is stable under grid refinement and pooled histories", {
  est <- surv_estimand(log_hr = FALSE, shape = 1, rate = 10)
  conc <- surv_dataset(); conf <- conc
  conf$historical <- lapply(conf$historical, function(h) { h$interval_events <- lapply(h$interval_events, function(x) x*10); h })
  run <- function(ds, p = list()) engine_npp_quadrature(ds, p, est, example_execution(n_draws = 2000))
  rc <- run(conc); rf <- run(conf)
  expect_gt(rc$borrowing$weight$value, rf$borrowing$weight$value)
  expect_equal(run(conc, list(grid_size = 501))$borrowing$weight$value,
               run(conc, list(grid_size = 4001))$borrowing$weight$value, tolerance = 1e-5)
  hs <- hist_surv(conc); pooled <- conc; pooled$historical <- pooled$historical[1]
  pooled$historical[[1]]$interval_events <- as.list(colSums(hs$r))
  pooled$historical[[1]]$interval_exposure <- as.list(colSums(hs$E))
  expect_equal(run(pooled)$estimates, rc$estimates)
  concentrated <- list(a0_prior = list(dist = "beta", a = 41000, b = 59000))
  expect_equal(run(conc, concentrated)$borrowing$weight$value,
               surv_npp_reference(conc, est, 41000, 59000)$a0, tolerance = 1e-6)
  for (a in c(0, 1)) {
    p <- list(a0_prior = list(dist = "beta", a = if (a == 1) 1e7 else 1, b = if (a == 0) 1e7 else 1))
    got <- run(conc, p)
    fixed <- engine_pp_fixed_survival(conc, list(a0 = a), est, example_execution(n_draws = 60000))
    expect_equal(got$borrowing$weight$value, a, tolerance = 1e-4)
    expect_lt(abs(got$estimates$rmst_control$mean - fixed$estimates$rmst_control$mean),
              6 * got$estimates$rmst_control$sd / sqrt(2000))
  }
})

test_that("survival NPP refuses invalid settings", {
  ds <- surv_dataset(); est <- surv_estimand(log_hr = FALSE)
  run <- function(p = list(), e = est, d = ds, rules = list())
    engine_npp_quadrature(d, p, e, example_execution(n_draws = 1000), rules)
  expect_error(run(list(engine = "NPP")), "quadrature")
  dispatched <- run_configuration(surv_env("NPP", list(engine = "NPP"), estimand = est), ds)
  expect_equal(dispatched$status, "failed")
  expect_match(dispatched$error, "quadrature")
  expect_error(run(list(grid_size = 2)), "grid_size")
  expect_error(run(list(a0_prior = list(dist = "beta", a = 0, b = 1))), "a0_prior")
  ds$historical <- list()
  expect_error(run(d = ds), "historical")
})

test_that("without control information a0 retains its prior", {
  ds <- surv_dataset(ctl = list(r = c(0, 0, 0), E = c(0, 0, 0)))
  est <- surv_estimand(log_hr = FALSE, shape = 1, rate = 10)
  r <- engine_npp_quadrature(ds, list(a0_prior = list(dist = "beta", a = 2, b = 5)),
                              est, example_execution(n_draws = 1000))
  expect_equal(r$borrowing$weight$value, 2/7, tolerance = 1e-6)
  expect_equal(r$borrowing$conflict_diagnostics$a0_posterior_sd, sqrt(2*5/(7^2*8)), tolerance = 1e-6)
})

# The log HR: the closed-form engines' proportional-hazards working model (log_hr_gamma_quadrature), its control prior the
# mixture over the a0 nodes with their posterior weights.
test_that("survival NPP log HR: the PH working model mixed over the a0 posterior", {
  ds <- surv_dataset(); est <- surv_estimand(shape = 1, rate = 10)
  ex <- example_execution(n_draws = 20000)
  npp <- function(p = list(), d = ds) engine_npp_quadrature(d, p, est, ex)
  lh <- function(r) r$estimates$log_hr
  # a0 prior concentrated at 0.5: the fixed power prior at a0 = 0.5
  a <- lh(npp(list(a0_prior = list(dist = "beta", a = 50000, b = 50000))))
  b <- lh(engine_pp_fixed_survival(ds, list(a0 = 0.5), est, ex))
  expect_lt(abs(a$mean - b$mean), 0.002); expect_lt(abs(a$sd / b$sd - 1), 0.005)
  expect_lt(abs(a$interval$lower - b$interval$lower), 0.005); expect_lt(abs(a$interval$upper - b$interval$upper), 0.005)
  # external studies without follow-up carry no information: no borrowing
  empty <- ds; for (h in seq_along(empty$historical)) { empty$historical[[h]]$interval_events <- as.list(c(0, 0, 0)); empty$historical[[h]]$interval_exposure <- as.list(c(0, 0, 0)) }
  a <- lh(npp(d = empty)); b <- lh(engine_pp_fixed_survival(ds, list(a0 = 0), est, ex))   # no borrowing: a0 = 0
  expect_lt(abs(a$mean - b$mean), 1e-6); expect_lt(abs(a$sd - b$sd), 1e-6)
  # a finer a0 grid leaves it unchanged
  a <- lh(npp()); b <- lh(npp(list(grid_size = 8001)))
  expect_lt(abs(a$mean - b$mean), 1e-4); expect_lt(abs(a$sd / b$sd - 1), 1e-3)
  expect_equal(npp()$survival$log_hr$definition, LOG_HR_LABEL)
  # against draws: a0 from its posterior weights, then for that a0 a Gibbs chain of the working model (control hazards
  # given beta are Gamma; beta given the hazards by random-walk Metropolis), the last state kept
  hs <- hist_surv(ds); cc <- arm_surv(ds$current$control); tt <- arm_surv(ds$current$treatment)
  vague <- est$control_vague_prior
  nodes <- npp_a0_nodes(function(x) npp_survival_log_marginal(x, hs, cc, vague), 1, 1, 2001L)
  w <- exp(nodes$lw - max(nodes$lw)); w <- w / sum(w)
  set.seed(7); N <- 20000; K <- hs$K
  a0 <- sample(nodes$a0, N, replace = TRUE, prob = w)
  sh <- outer(a0, colSums(hs$r)) + vague$shape + matrix(cc$r + tt$r, N, K, byrow = TRUE)
  rt0 <- outer(a0, colSums(hs$E)) + vague$rate + matrix(cc$E, N, K, byrow = TRUE)
  beta <- rep(0, N)
  lpb <- function(b, L) dnorm(b, 0, 10, log = TRUE) + b * sum(tt$r) - exp(b) * drop(L %*% tt$E)
  for (it in 1:300) {
    L <- matrix(rgamma(N * K, sh, rt0 + outer(exp(beta), tt$E)), N, K)
    for (m in 1:3) { prop <- beta + rnorm(N, 0, 0.4); acc <- log(runif(N)) < lpb(prop, L) - lpb(beta, L); beta[acc] <- prop[acc] }
  }
  a <- lh(npp())
  expect_lt(abs(mean(beta) - a$mean), 4 * a$sd / sqrt(N)); expect_lt(abs(sd(beta) / a$sd - 1), 0.03)
  qb <- stats::quantile(beta, c(0.025, 0.5, 0.975), names = FALSE)
  expect_lt(max(abs(qb - c(a$interval$lower, a$median, a$interval$upper))), 0.03)
})
