# DISCOUNT_PRIOR 1.2 on a survival endpoint (40_engine_discount_survival.R): bayesDP 1.3.9 bdpsurvival(method = "fixed"),
# control arm only. Reference: the 1.3.9 survival functions (fixtures/bayesdp_1.3.9_survival_core.R) on the same
# per-interval summaries, the same priors and the same seed, so p_hat, alpha and every draw must be identical; plus the
# closed-form Gamma posterior and the power-prior limits. The reported log HR is the platform's PH working model with the
# discount control prior (equal to PP_FIXED with a0 = alpha); bayesDP's weighted log HR is checked draw for draw too.

bdp139 <- function() {
  skip_if_not_installed("bayesDP")
  e <- new.env(parent = asNamespace("bayesDP"))
  sys.source(test_path("fixtures", "bayesdp_1.3.9_survival_core.R"), envir = e)
  e
}

# one row per interval: bdp_survival_source only sums status and exposure within each interval
bdp_rows <- function(r, E) data.frame(interval = factor(seq_along(r), levels = seq_along(r)), status = r, exposure = E)

disc_ds <- function(ctl_r = c(8, 6, 5), ctl_E = c(150, 130, 200), hist = list(list(r = c(20, 14, 12), E = c(400, 340, 520))),
                    breaks = c(0, 3, 6, 12), trt_r = c(6, 4, 3), trt_E = c(160, 150, 240))
  surv_dataset(breaks = breaks, ctl = list(r = ctl_r, E = ctl_E), trt = list(r = trt_r, E = trt_E), hist = hist)

g01 <- list(dist = "gamma", shape = 0.1, rate = 0.1)

bdp_reference <- function(ds, pr, n, seed, a0 = 0.1) {
  e <- bdp139()
  b <- unlist(ds$endpoint$time_breaks); inner <- b[-c(1, length(b))]
  ctl <- ds$current$control; trt <- ds$current$treatment
  r0 <- Reduce(`+`, lapply(ds$historical, function(h) unlist(h$interval_events)))
  E0 <- Reduce(`+`, lapply(ds$historical, function(h) unlist(h$interval_exposure)))
  set.seed(seed)
  args <- list(surv_time = NULL, discount_function = pr$discount_function, alpha_max = pr$alpha_max, fix_alpha = isTRUE(pr$fix_alpha),
               a0 = a0, b0 = a0, number_mcmc = n, weibull_shape = pr$weibull_shape, weibull_scale = pr$weibull_scale,
               breaks = inner, arm2 = TRUE, method = "fixed")
  pt <- do.call(e$posterior_survival, c(list(S = bdp_rows(unlist(trt$interval_events), unlist(trt$interval_exposure)), S0 = NULL), args))
  pc <- do.call(e$posterior_survival, c(list(S = bdp_rows(unlist(ctl$interval_events), unlist(ctl$interval_exposure)), S0 = bdp_rows(r0, E0)), args))
  list(treatment = pt, control = pc, log_hr = drop(e$bdp_survival_effect(pt, pc)))
}

test_that("DISCOUNT_PRIOR survival equals bayesDP 1.3.9 bdpsurvival(method = 'fixed') draw for draw", {
  est <- surv_estimand(); est$control_vague_prior <- g01; est$treatment_prior <- g01
  rules <- list(list(name = "hr", quantity = "log_hr", direction = "less", threshold = 0))
  cases <- list(list(ds = disc_ds(), pr = list(discount_function = "identity", alpha_max = 1, weibull_shape = 3, weibull_scale = 0.135)),
                list(ds = disc_ds(ctl_r = c(14, 11, 9)), pr = list(discount_function = "weibull", alpha_max = 1, weibull_shape = 3, weibull_scale = 0.135)),
                list(ds = disc_ds(), pr = list(discount_function = "scaledweibull", alpha_max = 0.6, weibull_shape = 2, weibull_scale = 0.3)),
                list(ds = disc_ds(hist = list(list(r = c(20, 14, 12), E = c(400, 340, 520)), list(r = c(9, 8, 0), E = c(200, 180, 0)))),
                     pr = list(discount_function = "identity", alpha_max = 1, weibull_shape = 3, weibull_scale = 0.135, fix_alpha = TRUE)))
  for (cs in cases) {
    n <- 20000
    env <- surv_env("DISCOUNT_PRIOR", c(cs$pr, list(number_mcmc = n)), rules = rules, estimand = est, n_draws = n)
    res <- run_configuration(env, cs$ds)
    expect_identical(res$status, "ok")
    ref <- bdp_reference(cs$ds, cs$pr, n, env$execution$seed)
    # the engine's own draws, through the same helper it uses
    ds <- cs$ds; pr <- discount_surv_params(c(cs$pr, list(number_mcmc = n)))
    r0 <- Reduce(`+`, lapply(ds$historical, function(h) unlist(h$interval_events)))
    E0 <- Reduce(`+`, lapply(ds$historical, function(h) unlist(h$interval_exposure)))
    dr <- discount_surv_draws(pr, g01, g01, arm_surv(ds$current$control), arm_surv(ds$current$treatment), r0, E0, n, env$execution$seed)
    expect_identical(unname(dr$log_lc), unname(ref$control$posterior_log_hazard))
    expect_identical(unname(dr$log_lt), unname(ref$treatment$posterior_log_hazard))
    expect_identical(unname(dr$bayesdp_log_hr), unname(ref$log_hr))
    if (!isTRUE(cs$pr$fix_alpha)) expect_identical(dr$cmp$p_hat, ref$control$p_hat)
    expect_identical(dr$alpha, ref$control$alpha_discount)
    # the run reports those draws
    expect_equal(res$borrowing$weight$value, dr$alpha, tolerance = 0)
    ts <- res$survival$t_star; b <- unlist(ds$endpoint$time_breaks)
    S <- function(lh) exp(-drop(exp(lh) %*% pmax(0, pmin(ts, b[-1]) - b[-length(b)])))
    expect_equal(res$estimates$survival_control$mean, mean(S(ref$control$posterior_log_hazard)), tolerance = 1e-12)
    expect_equal(res$estimates$survival_treatment$mean, mean(S(ref$treatment$posterior_log_hazard)), tolerance = 1e-12)
    expect_equal(res$borrowing$conflict_diagnostics$bayesdp_log_hr$mean, mean(ref$log_hr), tolerance = 1e-12)
    # the reported log HR: PP_FIXED's PH working model with a0 = alpha (one historical study; pooled studies share alpha)
    pp <- run_configuration(surv_env("PP_FIXED", list(a0 = dr$alpha), rules = rules, estimand = est, n_draws = n), ds)
    expect_equal(res$estimates$log_hr, pp$estimates$log_hr, tolerance = 1e-10)
    p1 <- res$decision_probabilities[[1]]$posterior_probability; p2 <- pp$decision_probabilities[[1]]$posterior_probability
    expect_lt(abs(p1 - p2), 5 * sqrt(2 * max(p2 * (1 - p2), 1 / n) / n))   # same distribution, its own random draws
  }
})

test_that("DISCOUNT_PRIOR survival: closed-form control posterior, power-prior limits and the comparison block", {
  ds <- disc_ds()
  r0 <- c(20, 14, 12); E0 <- c(400, 340, 520); rc <- c(8, 6, 5); Ec <- c(150, 130, 200)
  res <- run_configuration(surv_env("DISCOUNT_PRIOR", list(discount_function = "identity")), ds)
  expect_identical(res$status, "ok")
  alpha <- res$borrowing$weight$value
  expect_equal(alpha, res$borrowing$conflict_diagnostics$p_hat_two_sided)            # identity, alpha_max 1
  sh <- .001 + alpha * r0; rt <- .001 + alpha * E0
  # survival at t* = 12 has a closed form per interval: E exp(-lambda len) = (rate / (rate + len))^shape
  exact <- prod(((rt + Ec) / (rt + Ec + c(3, 3, 6)))^(sh + rc))
  expect_lt(abs(res$estimates$survival_control$mean - exact), 5 * res$estimates$survival_control$sd / sqrt(40000))
  cmp <- res$borrowing$comparison
  expect_equal(cmp$prior_ess_elir, sum(sh)); expect_equal(cmp$vague_prior_ess_elir, 3 * .001)
  expect_equal(cmp$full_pooling_ess_elir, 3 * .001 + sum(r0)); expect_equal(cmp$borrowed_fraction, alpha, tolerance = 1e-12)
  # fix_alpha with alpha_max 0 and 1 gives no borrowing and full pooling exactly (same seed, same treatment draws)
  nb <- run_configuration(surv_env("NO_BORROW"), ds); fp <- run_configuration(surv_env("FULL_POOL"), ds)
  d0 <- run_configuration(surv_env("DISCOUNT_PRIOR", list(fix_alpha = TRUE, alpha_max = 0)), ds)
  d1 <- run_configuration(surv_env("DISCOUNT_PRIOR", list(fix_alpha = TRUE, alpha_max = 1)), ds)
  expect_equal(d0$borrowing$comparison$prior_ess_elir, nb$borrowing$comparison$prior_ess_elir)
  expect_equal(d1$borrowing$comparison$prior_ess_elir, fp$borrowing$comparison$prior_ess_elir)
  expect_lt(abs(d0$estimates$rmst_control$mean - nb$estimates$rmst_control$mean), 5 * nb$estimates$rmst_control$sd / sqrt(40000))
  expect_lt(abs(d1$estimates$rmst_control$mean - fp$estimates$rmst_control$mean), 5 * fp$estimates$rmst_control$sd / sqrt(40000))
})

test_that("DISCOUNT_PRIOR survival: RMST superiority with no events in either arm is decided on the hazards, not on ties", {
  # one interval, no events, equal exposure, no borrowing: both arms have the same posterior, so P(RMST difference > 0) = 1/2
  ds <- surv_dataset(breaks = c(0, 12), ctl = list(r = 0, E = 100), trt = list(r = 0, E = 100), hist = list(list(r = 5, E = 50)))
  rules <- list(list(name = "rmst", quantity = "rmst_difference", direction = "greater", threshold = 0))
  res <- run_configuration(surv_env("DISCOUNT_PRIOR", list(fix_alpha = TRUE, alpha_max = 0), rules = rules), ds)
  expect_identical(res$status, "ok")
  dp <- res$decision_probabilities[[1]]
  expect_lt(abs(dp$posterior_probability - 0.5), 5 * dp$mc_se)
  # the tie rule agrees with the plain comparison wherever the RMSTs differ
  set.seed(3); lt <- matrix(log(rgamma(2000 * 2, 3, 30)), ncol = 2); lc <- matrix(log(rgamma(2000 * 2, 3, 30)), ncol = 2)
  b <- c(0, 4, 12)
  expect_identical(discount_rmst_sign(lt, lc, 10, b), sign(rmst_at(exp(lt), 10, b) - rmst_at(exp(lc), 10, b)))
  tiny <- discount_rmst_sign(lt - 800, lc - 800, 10, b)
  c_k <- c(4^2 / 2 + 4 * 6, 6^2 / 2)
  expect_identical(tiny, sign(drop(exp(lc) %*% c_k) - drop(exp(lt) %*% c_k)))
})

test_that("DISCOUNT_PRIOR survival borrows less under conflict and refuses what it cannot do", {
  agree <- run_configuration(surv_env("DISCOUNT_PRIOR", list()), disc_ds(ctl_r = c(7, 5, 4)))
  conflict <- run_configuration(surv_env("DISCOUNT_PRIOR", list()), disc_ds(ctl_r = c(24, 18, 15)))
  expect_gt(agree$borrowing$weight$value, 0.5); expect_lt(conflict$borrowing$weight$value, 0.05)
  two <- run_configuration(surv_env("DISCOUNT_PRIOR", list()), disc_ds(hist = list(list(r = c(20, 14, 12), E = c(400, 340, 520)), list(r = c(9, 8, 6), E = c(200, 180, 150)))))
  expect_equal(two$borrowing$conflict_diagnostics$historical_events, c(29, 22, 18))
  expect_true(any(grepl("pooled", two$warnings)))
  expect_match(run_configuration(surv_env("DISCOUNT_PRIOR", list(p_hat_method = "exact")), disc_ds())$error, "Monte Carlo")
  expect_match(run_configuration(surv_env("DISCOUNT_PRIOR", list(engine = "bayesDP")), disc_ds())$error, "analytic")
  expect_match(run_configuration(surv_env("DISCOUNT_PRIOR", list()), disc_ds(hist = list()))$error, "historical")
})
