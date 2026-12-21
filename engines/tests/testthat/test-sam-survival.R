# SAM 1.4 on a survival endpoint (39_engine_sam_survival.R): the exponential model of Yang et al. (2023), Web Appendix D.
# References are independent of the engine's helpers: SAMprior::SAM_weight for the weight, numerical integration of
# prior x likelihood for the posterior, closed-form Gamma expectations for RMST, survival and the log HR.

# exponential data: totals over the intervals
sam_ds <- function(ctl_r = c(8, 6, 5), ctl_E = c(150, 130, 200), hist = list(list(r = c(20, 14, 12), E = c(400, 340, 520))),
                   breaks = c(0, 3, 6, 12), trt_r = c(6, 4, 3), trt_E = c(160, 150, 240))
  surv_dataset(breaks = breaks, ctl = list(r = ctl_r, E = ctl_E), trt = list(r = trt_r, E = trt_E), hist = hist)

# posterior of the control hazard by numerical integration of the SAM prior times the exponential likelihood, on the log-hazard
# scale (no singularity at 0 for a shape below 1) in many pieces
sam_pieces <- function(f, lo, hi, n = 600) {
  e <- seq(lo, hi, length.out = n + 1)
  sum(vapply(seq_len(n), function(i) stats::integrate(f, e[i], e[i + 1], rel.tol = 1e-12)$value, 0))
}
sam_numeric_posterior <- function(w, a, b, r, E) {
  # log prior density of eta = log(lambda) plus the log likelihood, shifted by its maximum on a coarse grid
  lk <- function(e) log(w * dgamma(exp(e), a[1], b[1]) + (1 - w) * dgamma(exp(e), a[2], b[2])) + e + r * e - exp(e) * E
  lo <- -300; hi <- log(qgamma(1 - 1e-14, max(a) + r + 1, min(b) + E))
  top <- max(lk(seq(lo, hi, length.out = 20001)))
  kern <- function(e) exp(lk(e) - top)
  Z <- sam_pieces(kern, lo, hi)
  list(mean = sam_pieces(function(e) exp(e) * kern(e), lo, hi) / Z,
       cdf = function(q) sam_pieces(kern, lo, log(q)) / Z)
}

test_that("SAM survival weight equals SAMprior::SAM_weight (LRT and PPR), also with no events, hazard alternatives below 0 and thousands of events", {
  skip_if_not_installed("SAMprior"); skip_if_not_installed("RBesT")
  cases <- list(c(r = 19, E = 480, rh = 46, Eh = 1260, delta = .01), c(r = 0, E = 300, rh = 46, Eh = 1260, delta = .02),
                c(r = 60, E = 480, rh = 46, Eh = 1260, delta = .05), c(r = 3, E = 900, rh = 46, Eh = 1260, delta = .2),
                c(r = 4000, E = 80000, rh = 5000, Eh = 100000, delta = 1e-4), c(r = 5, E = 50, rh = 0, Eh = 100, delta = .05),
                # no events and the lower alternative exactly at hazard 0 (likelihood 1 there, not 0)
                c(r = 0, E = 50, rh = 9.9, Eh = 99.9, delta = 0.1))
  for (cs in cases) for (odds in c(1, .3, 4)) {
    a <- .1 + cs[["rh"]]; b <- .1 + cs[["Eh"]]; lh <- a / b
    mine <- sam_surv_weight(lh, cs[["delta"]], cs[["r"]], cs[["E"]], odds)
    pkg <- suppressMessages(SAMprior::SAM_weight(if.prior = RBesT::mixgamma(c(1, a, b), likelihood = "exp"), theta.h = lh,
                                                 method.w = if (odds == 1) "LRT" else "PPR", prior.odds = odds,
                                                 delta = cs[["delta"]], u = cs[["r"]], w = cs[["E"]]))
    expect_equal(mine$w, unname(as.numeric(pkg)), tolerance = 1e-10, info = paste(c(cs, odds = odds), collapse = " "))
    # the paper's LRT form with the exponential likelihood written out
    L <- function(l) if (l > 0) l^cs[["r"]] * exp(-l * cs[["E"]]) else if (l == 0 && cs[["r"]] == 0) 1 else 0
    if (cs[["r"]] < 100) expect_equal(mine$R, max(L(lh - cs[["delta"]]), L(lh + cs[["delta"]])) / L(lh), tolerance = 1e-9)
  }
})

test_that("SAM survival posterior equals numerical integration of prior x likelihood; one component is the conjugate update", {
  for (cs in list(c(w = .3, r = 19, E = 480), c(w = .9, r = 0, E = 300), c(w = .05, r = 60, E = 480), c(w = .5, r = 2, E = 20))) {
    a <- c(46.1, .1); b <- c(1260.1, .1)
    post <- sam_surv_postmix(log(c(cs[["w"]], 1 - cs[["w"]])), a, b, cs[["r"]], cs[["E"]])
    ref <- sam_numeric_posterior(cs[["w"]], a, b, cs[["r"]], cs[["E"]])
    expect_equal(sum(post$w * post$a / post$b), ref$mean, tolerance = 1e-7)
    for (q in qgamma(c(.1, .5, .9), post$a[1], post$b[1]))
      expect_equal(sum(post$w * pgamma(q, post$a, post$b)), ref$cdf(q), tolerance = 1e-6)
  }
  one <- sam_surv_postmix(log(c(1, 0)), c(46.1, .1), c(1260.1, .1), 19, 480)
  expect_equal(one$w, c(1, 0)); expect_equal(one$a[1], 65.1); expect_equal(one$b[1], 1740.1)
  # a weight that rounds to 1 keeps its vague part: history 100 / 100000, current 70 / 10000, delta 0.028. Reference:
  # posterior informative weight m1 / (m1 + R m0), from the log marginal likelihoods and log R written out here
  a <- c(100.1, .1); b <- c(100000.1, .1); lh <- a[1] / b[1]
  sw <- sam_surv_weight(lh, .028, 70, 10000)
  expect_identical(sw$w, 1)
  expect_lt(lh - .028, 0)     # the lower alternative is a negative hazard: likelihood 0, so R comes from the upper one
  lR <- (70 * log(lh + .028) - (lh + .028) * 1e4) - (70 * log(lh) - lh * 1e4)
  lm <- a * log(b) - lgamma(a) + lgamma(a + 70) - (a + 70) * log(b + 1e4)
  post <- sam_surv_postmix(sw$log_w, a, b, 70, 1e4)
  expect_equal(post$w[1], 1 / (1 + exp(lR + lm[2] - lm[1])), tolerance = 1e-8)
  expect_lt(post$w[1], 1e-5)
})

test_that("SAM survival log-hazard draws stay finite for shapes far below 1 (an arm with no events)", {
  set.seed(1)
  for (cs in list(c(a = .001, b = 5), c(a = .1, b = .1), c(a = 2.5, b = 300))) {
    x <- rloggamma(2e5, cs[["a"]], cs[["b"]])
    expect_true(all(is.finite(x)))
    # log Gamma(a, b) has mean digamma(a) - log(b) and variance trigamma(a)
    expect_lt(abs(mean(x) - (digamma(cs[["a"]]) - log(cs[["b"]]))), 5 * sqrt(trigamma(cs[["a"]]) / 2e5))
    expect_equal(var(x), trigamma(cs[["a"]]), tolerance = .03)
  }
  # shapes of 1 or more use rgamma's own draws
  set.seed(2); x <- rloggamma(10, 3, 2); set.seed(2); expect_equal(x, log(rgamma(10, 3, 2)))
  res <- run_configuration(surv_env("SAM", list(delta = .01)), sam_ds(trt_r = c(0, 0, 0)))
  expect_identical(res$status, "ok")
  expect_true(is.finite(res$estimates$log_hr$mean) && is.finite(res$estimates$log_hr$sd))
  # no events in either arm, equal exposure, flat Gamma(0.001, 0.001) priors and a history far away (informative weight
  # negligible): the two hazards have the same posterior, so P(RMST difference > 0) = P(log HR < 0) = 1/2, although both
  # RMSTs round to t* in most draws
  rules <- list(list(name = "rmst", quantity = "rmst_difference", direction = "greater", threshold = 0),
                list(name = "hr", quantity = "log_hr", direction = "less", threshold = 0))
  none <- sam_ds(ctl_r = c(0, 0, 0), trt_r = c(0, 0, 0), trt_E = c(150, 130, 200), hist = list(list(r = c(100, 100, 100), E = c(300, 300, 400))))
  res <- run_configuration(surv_env("SAM", list(delta = .1, nf_prior = list(dist = "gamma", shape = .001, rate = .001)), rules = rules), none)
  expect_identical(res$status, "ok")
  expect_lt(res$borrowing$conflict_diagnostics$posterior_informative_weight, 1e-10)
  p <- vapply(res$decision_probabilities, function(d) d$posterior_probability, 0)
  expect_identical(p[1], p[2])
  se <- vapply(res$decision_probabilities, function(d) d$mc_se, 0)
  expect_identical(se[1], se[2]); expect_equal(se[1], sqrt(p[1] * (1 - p[1]) / 40000), tolerance = 1e-12)
  expect_lt(abs(p[1] - .5), 5 * sqrt(.25 / 40000))
})

test_that("SAM survival ENE: one Gamma component gives its shape; a mixture equals the ELIR of the log hazard (Fisher's identity, numerical)", {
  expect_equal(sam_surv_ene(list(w = 1, a = 46.1, b = 1260.1)), 46.1)
  mix <- list(w = c(.3, .7), a = c(46.1, .1), b = c(1260.1, .1))
  # Fisher's identity: E[-d2 log p] = E[(d log p)^2] for the density of the log hazard, d log p from a central difference
  logp <- function(e) log(sum(mix$w * dgamma(exp(e), mix$a, mix$b)) * exp(e))
  h <- 1e-5
  integrand <- Vectorize(function(e) ((logp(e + h) - logp(e - h)) / (2 * h))^2 * exp(logp(e)))
  ref <- sam_pieces(integrand, -300, max(log(qgamma(1 - 1e-14, mix$a, mix$b))))
  expect_equal(sam_surv_ene(mix), ref, tolerance = 1e-6)
  expect_lt(sam_surv_ene(mix), 46.1)
  # a narrow informative component inside the wide vague one: history 2000 / 1e6, current 20 / 1e4, delta 4e-4 (weight 0.59)
  a <- c(2000.1, .1); b <- c(1e6 + .1, .1)
  w <- sam_surv_weight(a[1] / b[1], 4e-4, 20, 1e4)$w
  narrow <- list(w = c(w, 1 - w), a = a, b = b)
  logp2 <- function(e) log(sum(narrow$w * dgamma(exp(e), narrow$a, narrow$b)) * exp(e))
  integrand2 <- Vectorize(function(e) ((logp2(e + h) - logp2(e - h)) / (2 * h))^2 * exp(logp2(e)))
  ref2 <- sam_pieces(integrand2, -300, max(log(qgamma(1 - 1e-14, narrow$a, narrow$b))), n = 3000)
  expect_equal(sam_surv_ene(narrow), ref2, tolerance = 1e-5)
  expect_gt(sam_surv_ene(narrow), 1000)
})

test_that("SAM survival run: weight, RMST, survival and log HR match the exponential model's closed forms", {
  skip_if_not_installed("SAMprior"); skip_if_not_installed("RBesT")
  ds <- sam_ds()
  rules <- list(list(name = "sup", quantity = "rmst_difference", direction = "greater", threshold = 0, probability = .975),
                list(name = "hr", quantity = "log_hr", direction = "less", threshold = 0))
  res <- run_configuration(surv_env("SAM", list(delta = .01), rules = rules), ds)
  expect_identical(res$status, "ok")
  rc <- 19; Ec <- 480; rh <- 46; Eh <- 1260; rt <- 13; Et <- 550
  a1 <- .1 + rh; b1 <- .1 + Eh
  w <- sam_surv_weight(a1 / b1, .01, rc, Ec)$w
  expect_equal(res$borrowing$weight$value, w, tolerance = 1e-12)
  post <- sam_surv_postmix(log(c(w, 1 - w)), c(a1, .1), c(b1, .1), rc, Ec)
  t <- 12
  S <- function(t, wts, a, b) sum(wts * (b / (b + t))^a)
  RM <- function(t, wts, a, b) stats::integrate(Vectorize(function(u) S(u, wts, a, b)), 0, t, rel.tol = 1e-10)$value
  at <- .001 + rt; bt <- .001 + Et
  e <- res$estimates
  se <- function(q) e[[q]]$sd / sqrt(40000)
  expect_lt(abs(e$survival_control$mean - S(t, post$w, post$a, post$b)), 5 * se("survival_control"))
  expect_lt(abs(e$rmst_control$mean - RM(t, post$w, post$a, post$b)), 5 * se("rmst_control"))
  expect_lt(abs(e$rmst_treatment$mean - RM(t, 1, at, bt)), 5 * se("rmst_treatment"))
  elog <- function(wts, a, b) sum(wts * (digamma(a) - log(b)))
  expect_lt(abs(e$log_hr$mean - (elog(1, at, bt) - elog(post$w, post$a, post$b))), 5 * se("log_hr"))
  # proportional hazards by construction: P(RMST difference > 0) = P(log HR < 0) draw by draw
  dp <- res$decision_probabilities
  expect_equal(dp[[1]]$posterior_probability, dp[[2]]$posterior_probability)
  # comparison block on the one control hazard
  cmp <- res$borrowing$comparison
  expect_equal(cmp$prior_ess_elir, sam_surv_ene(list(w = c(w, 1 - w), a = c(a1, .1), b = c(b1, .1))))
  expect_equal(cmp$vague_prior_ess_elir, .1); expect_equal(cmp$full_pooling_ess_elir, .1 + rh)
  expect_equal(res$borrowing$conflict_diagnostics$lambda_h, a1 / b1)
})

test_that("SAM survival uses the totals: other time breaks with the same totals give the same weight and control draws", {
  skip_if_not_installed("SAMprior"); skip_if_not_installed("RBesT")
  a <- run_configuration(surv_env("SAM", list(delta = .02)), sam_ds())
  b <- run_configuration(surv_env("SAM", list(delta = .02)),
                         sam_ds(breaks = c(0, 12), ctl_r = 19, ctl_E = 480, trt_r = 13, trt_E = 550, hist = list(list(r = 46, E = 1260))))
  expect_equal(a$borrowing$weight$value, b$borrowing$weight$value)
  expect_equal(a$estimates$rmst_control$mean, b$estimates$rmst_control$mean, tolerance = 1e-12)
  expect_equal(a$estimates$log_hr$mean, b$estimates$log_hr$mean, tolerance = 1e-12)
})

test_that("SAM survival: several historical studies are added up and say so; nf_prior and prior_odds are used; bad inputs are refused", {
  skip_if_not_installed("SAMprior"); skip_if_not_installed("RBesT")
  two <- sam_ds(hist = list(list(r = c(20, 14, 12), E = c(400, 340, 520)), list(r = c(15, 12, 9), E = c(300, 260, 380))))
  res <- run_configuration(surv_env("SAM", list(delta = .01)), two)
  expect_identical(res$status, "ok")
  expect_equal(res$borrowing$conflict_diagnostics$historical_events, 82)
  expect_true(any(grepl("added up", res$warnings)))
  nf <- run_configuration(surv_env("SAM", list(delta = .01, nf_prior = list(dist = "gamma", shape = 1, rate = 20), prior_odds = .5)), sam_ds())
  expect_equal(nf$borrowing$conflict_diagnostics$lambda_h, (1 + 46) / (20 + 1260))
  expect_equal(nf$borrowing$weight$value, sam_surv_weight(47 / 1280, .01, 19, 480, .5)$w, tolerance = 1e-12)
  expect_match(run_configuration(surv_env("SAM", list()), sam_ds())$error, "delta")
  expect_match(run_configuration(surv_env("SAM", list(delta = .01)), sam_ds(hist = list()))$error, "historical")
  expect_match(run_configuration(surv_env("SAM", list(delta = .01)), sam_ds(ctl_r = c(0, 0, 0), ctl_E = c(0, 0, 0)))$error, "exposure")
  expect_match(res$borrowing$conflict_diagnostics$weight_check, "^agrees with SAMprior")
  expect_match(res$engine[["function"]], "SAMprior weight check: agrees")
})
