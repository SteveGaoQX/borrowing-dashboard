# SURV_EXNEX (docs/design/SURVIVAL_ENDPOINT.md): the vendored survborrowpaper core through the engine, against the
# numbers of Roychoudhury & Neuenschwander (2020) Table 2 / Sec. 3.1 that the 2026-10-27 review reproduced with long
# chains (fixture fiocco_rn2020.json), the limits ex_probability = 1 / 0, and the treatment-arm extension.
# Needs JAGS and rjags (Rockfish: the conda env RWD_survival); skipped elsewhere (CI, the Mac).

skip_if_not_installed("rjags")
skip_if_not_installed("coda")
skip_if_not_installed("RBesT")

FIOCCO_MCMC <- list(chains = 4, adapt = 1000, burnin = 3000, iter = 6000)

# One engine run per model on the Fiocco data with the paper's analysis settings (EX hyperpriors, NEX centres of B.3.2),
# t* = 4 years (the last break); shared by the tests below.
fiocco_runs <- local({
  cache <- list()
  function(m) {
    if (is.null(cache[[m]])) {
      fx <- fiocco_fixture()
      params <- list(ex_probability = if (m == "EX") 1 else 0.5, nex_mean = as.numeric(unlist(fx$nex_mean_paper)), nex_sd = 1,
                     hyperpriors = fx$hyperpriors_ex_analysis, mcmc = FIOCCO_MCMC)
      cache[[m]] <<- run_configuration(surv_env("SURV_EXNEX", params, estimand = surv_estimand(t_star = 4, log_hr = FALSE), seed = 7), fiocco_dataset(fx))
    }
    cache[[m]]
  }
})

# Where a decreasing curve on the grid crosses 0.5 (linear interpolation); NA when it stays above.
crossing <- function(time, s) { k <- which(s <= 0.5)[1]; if (is.na(k)) NA_real_ else approx(s[c(k - 1, k)], time[c(k - 1, k)], xout = 0.5)$y }

test_that("RN2020 Fiocco: EX and EXNEX yearly survival, median survival and posterior ENE as in Table 2 (journal) and the review", {
  fx <- fiocco_fixture()
  for (m in c("EX", "EXNEX")) {
    r <- fiocco_runs(m)
    expect_equal(r$status, "ok")
    expect_false(any(grepl("Rhat", unlist(r$warnings))), info = paste(unlist(r$warnings), collapse = "; "))
    cv <- r$survival$curves
    expect_true(all(vapply(1:4, function(y) min(abs(cv$time - y)), 0) < 1e-9))
    at <- vapply(1:4, function(y) cv$control$median[which.min(abs(cv$time - y))], 0)
    rv <- fx$review_2026_10_27[[m]]; pp <- fx$paper_table2_journal[[m]]
    expect_lt(max(abs(at - as.numeric(unlist(rv$survival_median)))), 0.012, label = sprintf("%s yearly survival vs the review: %s", m, paste(round(at, 3), collapse = " ")))
    expect_lt(max(abs(at - as.numeric(unlist(pp$survival_median)))), 0.02, label = sprintf("%s yearly survival vs RN2020 Table 2", m))
    expect_equal(r$estimates$survival_control$median, at[4], tolerance = 0.01)
    # S(t) decreases in every draw, so P(median survival time <= t) = P(S(t) <= 0.5): the posterior median (2.5% and 97.5%
    # quantiles) of the median survival time is where the median (2.5% and 97.5% bands) of S(t) crosses 0.5
    med <- crossing(cv$time, cv$control$median); lo <- crossing(cv$time, cv$control$lower); hi <- crossing(cv$time, cv$control$upper)
    expect_lt(abs(med - rv$median_survival[[1]]), 0.04, label = sprintf("%s median survival %.3f (review %s, journal %s)", m, med, rv$median_survival[[1]], pp$median_survival[[1]]))
    expect_lt(abs(lo - rv$median_survival[[2]]), 0.05, label = sprintf("%s lower limit %.3f (review %s)", m, lo, rv$median_survival[[2]]))
    if (m == "EX") expect_lt(abs(hi - rv$median_survival[[3]]), 0.1, label = sprintf("EX upper limit %.3f (review %s)", hi, rv$median_survival[[3]]))
    else expect_true(is.na(hi))   # EXNEX upper limit 4.95 lies beyond the last break (4 years): the curves stop there
    expect_equal(r$borrowing$comparison$posterior_ene, rv$posterior_ene, tolerance = 0.05, label = sprintf("%s posterior ENE %.1f", m, r$borrowing$comparison$posterior_ene))
  }
})

test_that("RN2020 Fiocco: prior ENE with the analysis hyperpriors (review 28.1 robust, 63.5 MAP); interval 4 stops borrowing", {
  fx <- fiocco_fixture()
  r <- fiocco_runs("EXNEX"); ex <- fiocco_runs("EX")
  expect_equal(r$borrowing$prior_ess[[1]]$value, fx$review_2026_10_27$robust_prior_ene_ex_hyperpriors, tolerance = 0.05,
               label = sprintf("robust prior ENE %.1f", r$borrowing$prior_ess[[1]]$value))
  expect_equal(r$borrowing$comparison$prior_ess_elir, r$borrowing$prior_ess[[1]]$value)
  expect_equal(r$borrowing$conflict_diagnostics$map_prior_ene, fx$review_2026_10_27$map_prior_ene_ex_hyperpriors, tolerance = 0.04,
               label = sprintf("MAP prior ENE %.1f", r$borrowing$conflict_diagnostics$map_prior_ene))
  expect_equal(ex$borrowing$prior_ess[[1]]$value, ex$borrowing$conflict_diagnostics$map_prior_ene, tolerance = 0.03)   # ex_probability = 1: the MAP prior
  expect_equal(ex$borrowing$conflict_diagnostics$posterior_ex_probability, rep(1, 12))
  pe <- r$borrowing$conflict_diagnostics$posterior_ex_probability
  expect_length(pe, 12); expect_lt(pe[4], 0.15)   # interval 4: no current events where the history has many (review: 0.04)
  expect_gt(r$borrowing$comparison$borrowed_events, 0)
  expect_gt(ex$borrowing$comparison$borrowed_events, r$borrowing$comparison$borrowed_events)
})

# The ENE of this wide-hyperprior MAP prior moves by 2-3 events between independent chains of 24,000-40,000 draws (56.8 and
# 61.1 seen on 2026-10-27; RBesT 1.12.0 and 1.8.2 give identical values on the same draws), so this check uses the review's
# chain length, 4 x 50,000 draws after 20,000 burn-in (about a minute on a Rockfish core).
test_that("RN2020 Fiocco: prior ENE 58.8 (paper 58) for the MAP prior with the paper's MAP-derivation hyperpriors", {
  fx <- fiocco_fixture(); hp <- fx$hyperpriors_map_derivation
  prior <- survival_prior(hp$initial_mean, hp$initial_sd, hp$rho_mean, hp$rho_sd, hp$heterogeneity_sd, hp$time_log_mean, hp$time_log_sd, c(0, 1))
  map <- fit_survival_borrowing(surv_exnex_input(fiocco_dataset(fx)), "MAP_PRIOR", prior,
                                control = list(n_chains = 4L, n_adapt = 2000L, n_burnin = 20000L, n_iter = 50000L, thin = 1L), seed = 101)
  ene <- sum(vapply(seq_len(12), function(k) surv_elir(surv_mixfit(map$theta_draws[, k], 100 + k)), 0))
  expect_equal(ene, fx$review_2026_10_27$map_prior_ene_paper_hyperpriors, tolerance = 0.02, label = sprintf("prior ENE %.1f", ene))
  expect_lt(max(abs(colMeans(map$theta_draws) - as.numeric(unlist(fx$nex_mean_paper)))), 0.06)   # the NEX centres printed in RN2020 B.3.2 (review: <= 0.051)
})

test_that("SURV_EXNEX limits: ex_probability = 1 has no NEX component, ex_probability = 0 equals the NEX prior alone (numerical integration)", {
  # a treatment arm without exposure: under PH a treatment arm also informs the control hazards, and the exact integral
  # below is on the control data alone
  ds <- surv_dataset(trt = list(r = c(0, 0, 0), E = c(0, 0, 0)))
  mc <- list(chains = 2, adapt = 500, burnin = 1000, iter = 3000)
  r1 <- run_configuration(surv_env("SURV_EXNEX", list(ex_probability = 1, mcmc = mc), estimand = surv_estimand(log_hr = FALSE)), ds)
  expect_equal(r1$status, "ok")
  expect_equal(r1$borrowing$conflict_diagnostics$posterior_ex_probability, rep(1, 3))
  expect_false(any(vapply(r1$borrowing$control_prior_mixture, function(k) identical(k$component, "nex"), logical(1))))
  r0 <- run_configuration(surv_env("SURV_EXNEX", list(ex_probability = 0, nex_mean = -3, nex_sd = 1, mcmc = mc), estimand = surv_estimand(log_hr = FALSE)), ds)
  expect_equal(r0$status, "ok")
  expect_equal(r0$borrowing$conflict_diagnostics$posterior_ex_probability, rep(0, 3))
  # with every indicator at NEX the current control's log hazard of interval 1 is N(-3, 1) a priori, updated by that
  # interval's events and exposure only: the exact posterior mean of S(b_1) by integrate() (Monte Carlo tolerance with an
  # effective sample size of 1000 of the 6,000 draws)
  cc <- arm_surv(ds$current$control); b <- surv_breaks(ds)
  f <- function(th) exp(cc$r[1] * th - cc$E[1] * exp(th)) * dnorm(th, -3, 1)
  ES1 <- integrate(function(th) exp(-b[2] * exp(th)) * f(th), -15, 5)$value / integrate(f, -15, 5)$value
  r0b <- run_configuration(surv_env("SURV_EXNEX", list(ex_probability = 0, nex_mean = -3, nex_sd = 1, mcmc = mc), estimand = surv_estimand(t_star = b[2], log_hr = FALSE)), ds)
  expect_lt(abs(r0b$estimates$survival_control$mean - ES1), 4 * r0b$estimates$survival_control$sd / sqrt(1000))
  # the comparison block's ENE of the NEX-only prior is 1 / nex_sd^2 per interval
  expect_equal(r0$borrowing$comparison$prior_ess_elir, 3, tolerance = 1e-6)
})

test_that("SURV_EXNEX: one proportional-hazards fit gives the log HR, RMST and survival of both arms", {
  set.seed(5)
  b <- c(0, 3, 6, 12); lam <- c(0.05, 0.04, 0.03); E_c <- c(600, 520, 800); E_t <- c(1200, 1050, 1600); E_h <- c(900, 800, 1200)
  hr <- exp(-0.5)
  ds <- surv_dataset(breaks = b, ctl = list(r = rpois(3, lam * E_c), E = E_c), trt = list(r = rpois(3, lam * hr * E_t), E = E_t),
                     hist = lapply(1:3, function(i) list(r = rpois(3, lam * E_h), E = E_h)))
  mc <- list(chains = 2, adapt = 500, burnin = 1000, iter = 3000)
  rule <- list(list(name = "hr", quantity = "log_hr", direction = "less", threshold = 0))
  r <- run_configuration(surv_env("SURV_EXNEX", list(mcmc = mc), rule), ds)
  expect_equal(r$status, "ok")
  expect_lt(abs(r$estimates$log_hr$mean - log(hr)), 3 * r$estimates$log_hr$sd)
  expect_equal(r$estimates$log_hr$basis, "mcmc")
  expect_true(r$survival$log_hr$computed)
  expect_false(is.null(r$borrowing$conflict_diagnostics$diagnostics$proportional_hazards))
  expect_gt(r$decision_probabilities[[1]]$posterior_probability, 0.95)
  expect_equal(r$decision_probabilities[[1]]$basis, "mcmc"); expect_true("mc_se" %in% names(r$decision_probabilities[[1]]))   # JAGS draws of the log HR
  expect_false(is.null(r$borrowing$conflict_diagnostics$diagnostics$proportional_hazards$max_rhat))
  # the Monte Carlo SE uses the effective sample size of the correlated MCMC draws, not their number
  nd <- r$survival$n_draws
  expect_gte(r$provenance$mc_se_mean_rmst_difference, 0.999 * r$estimates$rmst_difference$sd / sqrt(nd))
  expect_match(r$borrowing$conflict_diagnostics$model, "^proportional hazards")
  # paired draws: S_t = S_c^exp(beta) in every draw, so the RMST difference is positive exactly when beta < 0
  rr <- c(rule, list(list(name = "rmst", quantity = "rmst_difference", direction = "greater", threshold = 0)))
  r3 <- run_configuration(surv_env("SURV_EXNEX", list(mcmc = mc), rr), ds)
  expect_equal(r3$decision_probabilities[[2]]$posterior_probability, r3$decision_probabilities[[1]]$posterior_probability)
  expect_equal(r3$decision_probabilities[[2]]$basis, "mcmc")
  # the log HR prior shapes both arms, so it is recorded also when log_hr is not requested
  expect_equal(r$borrowing$conflict_diagnostics$treatment_log_hr_prior, list(dist = "normal", mean = 0, sd = 10))
  expect_match(r$borrowing$prior_description, "log HR ~ N\\(0, 10\\^2\\)")
  # the same seed without log_hr: the same fit, so identical estimates; the PH fit always runs
  r2 <- run_configuration(surv_env("SURV_EXNEX", list(mcmc = mc), estimand = surv_estimand(log_hr = FALSE)), ds)
  expect_equal(r2$estimates$rmst_control, r$estimates$rmst_control)
  expect_equal(r2$estimates$rmst_treatment, r$estimates$rmst_treatment)
  expect_null(r2$estimates$log_hr)
  expect_equal(r2$borrowing$conflict_diagnostics$treatment_log_hr_prior$sd, 10)
  expect_false(is.null(r2$borrowing$conflict_diagnostics$diagnostics$proportional_hazards))
  # the PH model text is her EXNEX model with the treatment block before the closing brace
  f <- fit_survival_borrowing(surv_exnex_input(ds), "EXNEX", survival_prior(0, 10, 0, 1, 0.5, log(0.25), 0.707293, c(0, 1)),
                              nex_mean = rep(-3, 3), nex_sd = 1, ex_probability = 0.5, seed = 3,
                              control = list(n_chains = 1L, n_adapt = 100L, n_burnin = 100L, n_iter = 100L, thin = 1L),
                              treatment = list(events = arm_surv(ds$current$treatment)$r, exposure = E_t, beta_prior = c(0, 10)))
  expect_true(startsWith(f$model_source, sub("\\}\\s*$", "", .paper_models$EXNEX)))
  expect_match(f$model_source, "events.trt[k] ~ dpois(exposure.trt[k] * hazard[target_index,k] * exp(beta.trt))", fixed = TRUE)
})

test_that("a saved SURV_EXNEX 1.0 analysis is refused, not rerun with the PH model", {
  env <- surv_env("SURV_EXNEX"); env$method_version <- "1.0"
  r <- run_configuration(env, surv_dataset())
  expect_equal(r$status, "failed")
  expect_match(r$error, "SURV_EXNEX 1.0 analysis was made before SURV_EXNEX 2.0.*commit d7025a8")
})

test_that("a saved SURV_EXNEX 2.0 analysis is refused: 2.1 changed eta's default prior and the STRAT reference's", {
  env <- surv_env("SURV_EXNEX"); env$method_version <- "2.0"
  r <- run_configuration(env, surv_dataset())
  expect_equal(r$status, "failed")
  expect_match(r$error, "SURV_EXNEX 2.0 analysis used one prior of eta.*commit bf3d01f")
})

test_that("eta's default centre is the pooled historical log hazard (RN2020's log 0.31 on Fiocco); no historical events needs a number", {
  hs <- hist_surv(fiocco_dataset())
  expect_equal(surv_exnex_eta_centre("historical_pooled", hs), log(sum(hs$r) / sum(hs$E)))
  expect_equal(round(exp(surv_exnex_eta_centre("historical_pooled", hs)), 2), 0.31)          # the paper's "log(0.31)"
  expect_equal(surv_exnex_eta_centre(-2, hs), -2)
  expect_error(surv_exnex_eta_centre("pooled", hs), "a number or")
  none <- list(r = matrix(0, 2, 3), E = matrix(100, 2, 3))
  expect_error(surv_exnex_eta_centre("historical_pooled", none), "at least one historical event")
  expect_identical(SURV_EXNEX_HYPERPRIORS$initial_mean, "historical_pooled"); expect_equal(SURV_EXNEX_HYPERPRIORS$initial_sd, 1)
})

test_that("default hyperpriors: the analysis uses eta ~ N(log pooled historical hazard, 1), the STRAT reference N(0, 10^2)", {
  ds <- surv_dataset()
  r <- run_configuration(surv_env("SURV_EXNEX", list(mcmc = list(chains = 2, adapt = 200, burnin = 500, iter = 1000))), ds)
  expect_equal(r$status, "ok")
  cd <- r$borrowing$conflict_diagnostics; hs <- hist_surv(ds)
  expect_equal(cd$hyperpriors$initial_mean, log(sum(hs$r) / sum(hs$E)))
  expect_equal(cd$hyperpriors$initial_sd, 1)
  expect_match(cd$eta_centre_source, "historical events")
  expect_equal(cd$strat_eta, list(mean = 0, sd = 10))
  expect_match(r$borrowing$comparison$borrowed_events_reference, "eta ~ N(0, 10^2)", fixed = TRUE)
  # a centre given as a number is used as given, and STRAT still keeps N(0, 10^2)
  r2 <- run_configuration(surv_env("SURV_EXNEX", list(hyperpriors = list(initial_mean = -3, initial_sd = 2), mcmc = list(chains = 2, adapt = 200, burnin = 500, iter = 1000))), ds)
  expect_equal(r2$borrowing$conflict_diagnostics$hyperpriors$initial_mean, -3)
  expect_equal(r2$borrowing$conflict_diagnostics$eta_centre_source, "plan")
  expect_equal(r2$borrowing$conflict_diagnostics$strat_eta, list(mean = 0, sd = 10))
})

test_that("SURV_EXNEX refuses one interval and a dataset without history", {
  r <- run_configuration(surv_env("SURV_EXNEX"), surv_dataset(breaks = c(0, 12), ctl = list(r = 9, E = 400), trt = list(r = 6, E = 420),
                                                               hist = list(list(r = 30, E = 1200))))
  expect_equal(r$status, "failed"); expect_match(r$error, "at least 2 time intervals")
  r <- run_configuration(surv_env("SURV_EXNEX"), surv_dataset(hist = list()))
  expect_equal(r$status, "failed"); expect_match(r$error, "at least one historical study")
})

test_that("a current control with 0 events still runs; the warnings say so first", {
  ds <- surv_dataset(ctl = list(r = c(0, 0, 0), E = c(150, 130, 200)))
  r <- run_configuration(surv_env("SURV_EXNEX", list(mcmc = list(chains = 2, adapt = 200, burnin = 300, iter = 500))), ds)
  expect_equal(r$status, "ok")
  w <- unlist(r$warnings)
  k <- which(startsWith(w, "the current control has 0 events"))
  expect_length(k, 1)
  lead <- which(startsWith(w, "results not reliable") | startsWith(w, "borrowed events not reliable"))
  expect_true(all(seq_len(k) %in% c(lead, k)))   # only not-reliable warnings come before it
})

test_that("one historical study: the EX part is the study's own N(log(r/E), 1/r); 0.5 events where it has none", {
  os <- surv_exnex_one_study(c(20, 0, 7), c(400, 300, 0))
  expect_equal(os$mean[1:2], log(c(20, 0.5) / c(400, 300)))
  expect_equal(os$sd[1:2], 1 / sqrt(c(20, 0.5)))
  expect_true(is.na(os$mean[3])); expect_equal(os$zero_events, 2L); expect_equal(os$no_exposure, 3L)
  ds <- surv_dataset(hist = list(list(r = c(20, 14, 0), E = c(400, 340, 520))))
  r <- run_configuration(surv_env("SURV_EXNEX", list(mcmc = list(chains = 2, adapt = 200, burnin = 500, iter = 1000))), ds)
  expect_equal(r$status, "ok")
  cd <- r$borrowing$conflict_diagnostics
  expect_match(cd$ex_source, "^one historical study")
  expect_equal(cd$nex_mean, log(c(20, 14, 0.5) / c(400, 340, 520)))
  expect_equal(cd$map_prior_ene, 34.5, tolerance = 0.01)            # ELIR of N(m, 1/r) with sigma 1 = r
  expect_null(cd$diagnostics$map_prior)
  expect_setequal(names(cd$diagnostics), c("proportional_hazards", "exnex", "reference"))
  # the no-borrowing reference is the matched one-study model with ex_probability 0, not STRAT's time-smoothed fit
  expect_match(r$borrowing$comparison$borrowed_events_reference, "same NEX prior")
  expect_null(cd$strat_eta)
  # rho_sd / time_log_sd do not enter the one-study model, so they change neither the fit nor the borrowed events
  r2 <- run_configuration(surv_env("SURV_EXNEX", list(hyperpriors = list(rho_sd = 0.1, time_log_sd = 0.1),
                                                     mcmc = list(chains = 2, adapt = 200, burnin = 500, iter = 1000))), ds)
  expect_equal(r2$borrowing$comparison$borrowed_events, r$borrowing$comparison$borrowed_events)
  w <- unlist(r$warnings)
  expect_true(any(startsWith(w, "one historical study: each interval's EX part")))
  expect_true(any(grepl("no events in interval 3: its EX part there uses 0.5 events", w, fixed = TRUE)))
  expect_false(any(grepl("tau_k is driven by its prior", w)))
  # an interval without historical exposure needs a NEX centre from the plan, and then does not borrow
  ds0 <- surv_dataset(hist = list(list(r = c(20, 14, 0), E = c(400, 340, 0))))
  r0 <- run_configuration(surv_env("SURV_EXNEX", list(mcmc = list(chains = 2, adapt = 200, burnin = 500, iter = 1000))), ds0)
  expect_equal(r0$status, "failed"); expect_match(r0$error, "no exposure in interval 3.*give nex_mean")
  r1 <- run_configuration(surv_env("SURV_EXNEX", list(nex_mean = -3, mcmc = list(chains = 2, adapt = 200, burnin = 500, iter = 1000))), ds0)
  expect_equal(r1$status, "ok")
  expect_true(any(grepl("no exposure in interval 3: no borrowing there", unlist(r1$warnings), fixed = TRUE)))
  cd1 <- r1$borrowing$conflict_diagnostics
  expect_equal(cd1$prior_ex_probability, c(0.5, 0.5, 0))                     # not eligible: NEX only
  expect_true(is.na(cd1$posterior_ex_probability[3])); expect_true(all(is.finite(cd1$posterior_ex_probability[1:2])))
  expect_equal(cd1$ex_not_eligible_intervals, 3L)
  # the weight note says the same (no probability, not 0), and interval 3 adds exactly nothing to the borrowed events
  expect_match(r1$borrowing$weight$note, "posterior: [^;]*not reported \\(no historical exposure\\) \\(conflict_diagnostics\\)$")
  # (run_configuration drops the engine-internal survival_ene, so read it from the engine itself)
  e1 <- surv_env("SURV_EXNEX", list(nex_mean = -3, mcmc = list(chains = 2, adapt = 200, burnin = 500, iter = 1000)))
  se1 <- engine_surv_exnex(ds0, e1$config$params, e1$estimand, e1$execution, e1$decision_rules)$borrowing$survival_ene
  expect_length(se1$posterior, 3); expect_length(se1$reference, 3)
  expect_true(all(is.finite(se1$posterior)) && all(is.finite(se1$reference)))
  expect_identical(se1$posterior[3], se1$reference[3])
  expect_false(identical(se1$posterior[1:2], se1$reference[1:2]))     # the exposed intervals (ex_probability 0.5) borrow
  expect_match(r1$engine[["function"]], "matched EXNEX_ONE with ex_probability 0")
  # ex_probability 0 everywhere: the analysis is the reference, so the borrowed events are exactly 0 (not MC noise)
  rz <- run_configuration(surv_env("SURV_EXNEX", list(ex_probability = 0, mcmc = list(chains = 2, adapt = 200, burnin = 500, iter = 1000))), ds)
  expect_equal(rz$status, "ok")
  expect_identical(rz$borrowing$comparison$borrowed_events, 0)
})

test_that("EXNEX_ONE with ex_probability = 1 is the conjugate-by-quadrature posterior of N(m, s^2) prior x Poisson", {
  ds <- surv_dataset(hist = list(list(r = c(20, 14, 9), E = c(400, 340, 520))))
  os <- surv_exnex_one_study(c(20, 14, 9), c(400, 340, 520)); cc <- arm_surv(ds$current$control)
  f <- fit_survival_borrowing(surv_exnex_input(ds), "EXNEX_ONE", survival_prior(0, 10, 0, 1, 0.5, log(0.25), 0.707293, c(0, 1)),
                              nex_mean = os$mean, nex_sd = 1, ex_probability = 1, seed = 5, ex_prior = list(mean = os$mean, sd = os$sd),
                              control = list(n_chains = 2L, n_adapt = 500L, n_burnin = 1000L, n_iter = 10000L, thin = 1L))
  for (k in 1:3) {
    post <- function(t) dnorm(t, os$mean[k], os$sd[k]) * dpois(cc$r[k], cc$E[k] * exp(t))
    z <- integrate(post, -12, 3)$value
    exact <- integrate(function(t) t * post(t), -12, 3)$value / z
    expect_lt(abs(mean(f$theta_draws[, k]) - exact), 0.01)
  }
  expect_equal(unname(f$posterior_ex_probability), c(1, 1, 1))
})

test_that("a saved SURV_EXNEX 2.1 analysis with one historical study is refused", {
  env <- surv_env("SURV_EXNEX"); env$method_version <- "2.1"
  r <- run_configuration(env, surv_dataset(hist = list(list(r = c(20, 14, 9), E = c(400, 340, 520)))))
  expect_equal(r$status, "failed")
  expect_match(r$error, "SURV_EXNEX 2.1 analysis has one historical study.*commit 979b8e6")
})
