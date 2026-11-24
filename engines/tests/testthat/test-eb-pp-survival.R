# A3a survival validation for the in-house Gamma piecewise-exponential (PWE) model.
# These checks use mathematical references, not published survival example values.
# Each study has a discount in [0, 1], shared across its time intervals. Hazards
# have independent Gamma(shape, rate) baseline priors; inference fixes fitted powers.
#
# The file has one reusable reference helper and five test_that blocks below.
# Fixtures and exact Gamma survival/RMST expectations come from helper-survival.R.
# hs$r and hs$E are historical event/exposure matrices (studies x intervals),
# cc$r and cc$E are current-control vectors, and vague specifies the Gamma baseline.
# Synthetic interval summaries are used here; this file does not generate or
# reconstruct patient-level censoring records.





# Reference helper: calculate log m(current | history, delta) by integrating raw
# likelihood kernels, without calling the engine's marginal-likelihood formula.
# In each interval this is log C_with_current - log C_history_only. The denominator
# normalizes the powered historical likelihood times the proper baseline prior.
# Historical likelihood constants cancel in that ratio; current likelihood
# constants independent of delta can be omitted for the discount comparisons.
eb_surv_reference_log <- function(delta, hs, cc, vague) {
  sum(vapply(seq_len(hs$K), function(k) {
    D <- sum(delta*hs$r[, k]); T <- sum(delta*hs$E[, k])
    # Log integrand at hazard lam: baseline Gamma density plus discounted history.
    # current=TRUE also includes the current-control event/exposure contribution.
    raw <- function(lam, current) dgamma(lam, vague$shape, rate = vague$rate, log = TRUE) +
      (D + if (current) cc$r[k] else 0)*log(lam) - (T + if (current) cc$E[k] else 0)*lam
    # Numerically integrate either kernel and return its log integral. A and B
    # provide a useful scale only; no closed-form Gamma normalizer is used here.
    lint <- function(current) {
      A <- vague$shape+D+if (current) cc$r[k] else 0
      B <- vague$rate+T+if (current) cc$E[k] else 0
      # Substitute lambda=scale*u, include its Jacobian, and subtract a log-height
      # before exponentiation to resolve narrow peaks and reduce underflow.
      scale <- A/B; mode <- if (A > 1) (A-1)/B else scale
      top <- raw(mode, current)
      q <- integrate(function(u) exp(raw(u*scale, current)-top)*scale, 0, Inf,
                     rel.tol = 1e-10, subdivisions = 2000L)$value
      top+log(q)
    }
    # Independent interval hazards make the joint log marginal a sum of ratios.
    lint(TRUE)-lint(FALSE)
  }, 0))
}

# 1. Check three pieces of engine mathematics at zero, mixed and full powers:
#    - log marginal vs the raw-integral reference (tolerance 1e-8);
#    - analytic gradient vs finite differences of that reference (1e-6);
#    - historical Gamma prior vs the existing fixed-power-prior constructor.
# The last comparison is a consistency check with an existing engine, not another
# independent integration. Gradients are checked only at interior powers.
test_that("Gamma-PWE EB marginal likelihood and gradient agree with independent references", {
  ds <- surv_dataset(); hs <- hist_surv(ds); cc <- arm_surv(ds$current$control)
  pr <- list(shape = 2, rate = 3)
  for (d in list(c(0, 0), c(.2, .7), c(1, 1))) {
    expect_equal(eb_pp_survival_log_marginal(d, hs, cc, pr), eb_surv_reference_log(d, hs, cc, pr), tolerance = 1e-8)
    if (all(d > 0 & d < 1)) {
      # Perturb one study's discount at a time to estimate its partial derivative.
      num <- vapply(seq_along(d), function(h) {
        lo <- hi <- d; lo[h] <- lo[h]-1e-6; hi[h] <- hi[h]+1e-6
        (eb_surv_reference_log(hi, hs, cc, pr)-eb_surv_reference_log(lo, hs, cc, pr))/2e-6
      }, 0)
      expect_equal(eb_pp_survival_gradient(d, hs, cc, pr), num, tolerance = 1e-6)
    }
    expect_equal(eb_pp_survival_prior(d, hs, pr), pp_fixed_gamma_prior(hs, d, pr))
  }
})

# 2. Check the fitted discounts through the likelihood value they achieve.
# Independently optimize the integrated reference for one and several histories;
# the engine must achieve at least the reference's best value minus 1e-7.
# Weight vectors need not be unique, so equal vectors are not required. Multistart
# L-BFGS-B is also used by the engine: independence here is the objective's
# calculation and the search setup, not a different algorithm or a global proof.
test_that("survival EB optimizer matches independent integral-based optimization", {
  pr <- list(shape = 2, rate = 3)
  for (ds in list(surv_dataset(breaks = c(0, 12), ctl = list(r = 3, E = 100),
                               trt = list(r = 2, E = 100), hist = list(list(r = 40, E = 100))),
                  surv_dataset())) {
    hs <- hist_surv(ds); cc <- arm_surv(ds$current$control)
    fit <- eb_pp_survival_fit(hs, cc, pr)
    # Reference objective: direct integration as a function of the trial discounts.
    obj <- function(d) eb_surv_reference_log(d, hs, cc, pr)
    if (hs$H == 1) {
      # Include both boundaries as candidates, not just the interior optimum.
      ref <- optimize(obj, c(0, 1), maximum = TRUE, tol = 1e-9)
      vals <- c(obj(0), obj(1), ref$objective)
    } else {
      # Repeat the integral-based fit from a grid of study-specific starting values.
      st <- as.matrix(expand.grid(rep(list(c(.01, .5, .99)), hs$H)))
      vals <- apply(st, 1, function(s) optim(s, obj, method = "L-BFGS-B", lower = 0, upper = 1,
                                             control = list(fnscale = -1))$value)
    }
    expect_gte(fit$log_marginal, max(vals)-1e-7)
    # A denser scalar scan should leave the fitted objective essentially unchanged.
    # grid_size affects the one-dimensional search, not the multivariate search.
    refined <- eb_pp_survival_fit(hs, cc, pr, grid_size = 1025)
    expect_equal(fit$log_marginal, refined$log_marginal, tolerance = 1e-8)
  }
})

# 3. Check reported control survival/RMST means conditional on the fitted powers.
# Rebuild posterior shapes/rates from discounted events/exposure plus current data.
# The survival reference uses E[exp(-lambda*t)] for a Gamma hazard; the RMST
# reference integrates that expected survival over time. These references are
# existing test helpers, separate from the engine's sampled survival curves.
# Allow six estimated Monte Carlo SEs for the means of 60,000 independent draws.
# This checks the conditional posterior, not uncertainty in estimating the powers.
test_that("survival EB outputs have exact conditional Gamma moments and seeded draws", {
  ds <- surv_dataset(); est <- surv_estimand(shape = 2, rate = 3, log_hr = FALSE)
  env <- surv_env("EB_PP", estimand = est, n_draws = 60000)
  out <- run_configuration(env, ds)
  expect_equal(out$status, "ok", info = out$error)
  hs <- hist_surv(ds); cc <- arm_surv(ds$current$control)
  d <- out$borrowing$conflict_diagnostics$delta_hat
  A <- 2+drop(crossprod(d, hs$r))+cc$r; B <- 3+drop(crossprod(d, hs$E))+cc$E
  ts <- survival_t_star(ds, est)$value; b <- surv_breaks(ds)
  for (nm in c("survival", "rmst")) {
    ref <- if (nm == "survival") gamma_mean_survival(ts, A, B, b) else gamma_mean_rmst(ts, A, B, b)
    got <- out$estimates[[paste0(nm, "_control")]]
    expect_lt(abs(got$mean-ref), 6*got$sd/sqrt(60000))
  }
  # Check the borrowed-event total by its definition, the weight label, exact
  # seed reproducibility, and the requirement that survival cannot increase.
  expect_equal(out$borrowing$comparison$borrowed_events, sum(d*rowSums(hs$r)), tolerance = 1e-8)
  expect_equal(out$borrowing$weight$definition, "eb_marginal_mle_exposure_fraction")
  expect_identical(out$estimates, run_configuration(env, ds)$estimates)
  expect_true(all(diff(out$survival$curves$control$median) <= 0))
  # Holding weights fixed must reproduce the established power-prior engine.
  # EB delegates to that engine, so this is an integration/consistency check;
  # the Gamma-expectation comparison above supplies the mathematical reference.
  fixed <- engine_pp_fixed_survival(ds, list(a0 = d), est, env$execution)
  expect_identical(out$estimates, fixed$estimates)
})

# 4. Check behavior and input rules rather than published numerical answers.
# This fixture must borrow less after historical event rates are increased;
# the original agreement fixture has a full-borrowing optimum. No control
# information makes the likelihood flat: zero powers are our deterministic
# tie-breaking convention, not a uniquely identified EB estimate.
# Also check sparse intervals, consistent changes of time units, and bad inputs.
# Censoring enters through exposure summaries; no censoring mechanism is tested here.
test_that("survival EB handles censoring, empty intervals, flat objectives, conflict and units", {
  pr <- list(shape = 2, rate = 3)
  ds <- surv_dataset(breaks = c(0, 12), ctl = list(r = 10, E = 100), trt = list(r = 8, E = 100),
                     hist = list(list(r = 40, E = 400)))
  # Convenience wrapper: fit a supplied dataset with the same baseline prior.
  # This calls the engine being tested; it is not a reference implementation.
  fit <- function(d) eb_pp_survival_fit(hist_surv(d), arm_surv(d$current$control), pr)
  conc <- fit(ds); conf <- ds; conf$historical[[1]]$interval_events <- list(200)
  expect_gt(conc$delta, fit(conf)$delta)
  expect_equal(conc$delta, 1, tolerance = 1e-6)
  empty <- surv_dataset(ctl = list(r = c(0, 0, 0), E = c(0, 0, 0)))
  expect_true(fit(empty)$flat); expect_equal(fit(empty)$delta, c(0, 0))
  sparse <- surv_dataset(ctl = list(r = c(0, 2, 0), E = c(0, 100, 100)))
  expect_true(all(is.finite(fit(sparse)$delta)))
  # Multiply exposures and the Gamma rate by 10 together, leaving events fixed.
  # Hazards then change units while the dimensionless discounts should not.
  ds2 <- ds; ds2$current$control$interval_exposure <- list(1000)
  ds2$historical[[1]]$interval_exposure <- list(4000)
  scaled <- eb_pp_survival_fit(hist_surv(ds2), arm_surv(ds2$current$control), list(shape = 2, rate = 30))
  expect_equal(scaled$delta, conc$delta, tolerance = 1e-7)
  # Positive events at zero exposure are invalid; histories are required.
  hs <- hist_surv(ds); cc <- arm_surv(ds$current$control); cc$E <- 0
  expect_error(eb_pp_survival_fit(hs, cc, pr), "positive exposure")
  expect_error(eb_pp_survival_fit(hs, arm_surv(ds$current$control), pr, grid_size = 10), "grid_size")
  expect_error(eb_pp_survival_fit(hs, arm_surv(ds$current$control), pr, "separate"), "weight_mode")
  ds$historical <- list()
  expect_error(fit(ds), "historical")
})

# 5. Check that pooled mode returns a common discount, then check the optional
# proportional-hazards (PH) log-HR posterior mean against a separate integral.
# This PH model sets treatment hazard=control hazard*exp(log HR). It is distinct
# from the separate-arm hazard model used for the primary survival/RMST outputs.
# The common-weight assertion checks pooling, not the pooled optimum against a
# separate optimizer. Discount uncertainty is again excluded from the reference.
test_that("survival EB pooled weights and log-HR working model are checked separately", {
  ds <- surv_dataset(); est <- surv_estimand(shape = 2, rate = 3)
  env <- surv_env("EB_PP", list(weight_mode = "pooled"), estimand = est, n_draws = 30000)
  out <- run_configuration(env, ds)
  expect_equal(out$status, "ok", info = out$error)
  expect_true(out$survival$log_hr$computed)
  d <- out$borrowing$conflict_diagnostics$delta_hat
  expect_equal(d[1], d[2], tolerance = 1e-12)
  # A and B describe the historical control prior at the fitted discounts;
  # the current control and treatment data are added inside the PH likelihood.
  A <- 2+drop(crossprod(d, hist_surv(ds)$r)); B <- 3+drop(crossprod(d, hist_surv(ds)$E))
  cc <- arm_surv(ds$current$control); tt <- arm_surv(ds$current$treatment)
  # Log posterior kernel for z=log HR, with N(0, 10^2) prior and the baseline
  # hazards integrated out analytically. Terms constant in z are omitted.
  # This expression is written here without calling the engine's log-HR helper.
  lp <- function(z) dnorm(z, 0, 10, log = TRUE)+z*sum(tt$r)-sum((A+cc$r+tt$r)*log(B+cc$E+exp(z)*tt$E))
  # Subtract a fixed log-height so exponentiation is stable. The vectorized
  # density kernel f is suitable for integrate(); Z subsequently normalizes it.
  top <- optimize(lp, c(-10, 10), maximum = TRUE)$objective
  f <- function(z) vapply(z, function(x) exp(lp(x)-top), 0)
  # For this fixture, [-15, 15] approximates the full real-line integral.
  # Divide the first-moment integral by Z to get the reference posterior mean.
  Z <- integrate(f, -15, 15, rel.tol = 1e-10)$value
  m <- integrate(function(z) z*f(z), -15, 15, rel.tol = 1e-10)$value/Z
  expect_equal(out$estimates$log_hr$mean, m, tolerance = 1e-5)
})
