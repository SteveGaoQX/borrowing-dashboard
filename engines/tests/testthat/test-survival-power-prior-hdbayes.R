# PP_FIXED 2.0 and NPP 2.0 on a survival endpoint: hdbayes' proportional-hazards power priors
# (35_engine_power_prior_survival.R; docs/design/SURVIVAL_ENDPOINT.md). Checked here: the pseudo-patients carry exactly
# the interval summaries, and hdbayes' own log likelihood of them equals the interval Poisson form; summaries no set of
# whole patients can have are refused; with the priors made equal, the log HR posterior equals the previous engine's
# exact PH quadrature; a0 = 0 equals hdbayes' own pwe.post; external studies are stacked under one a0; hdbayes' log C(a0)
# equals the exact integrals; NPP's a0 falls under conflict; the covariate route on records; dispatch and version
# refusal. Fits need hdbayes, cmdstanr and CmdStan, and run only where Stan programs may be compiled
# (DYNBORROW_LOCAL_STAN=1).

skip_hdbayes_fit <- function() {
  skip_if_not_installed("hdbayes"); skip_if_not_installed("cmdstanr")
  skip_if(Sys.getenv("DYNBORROW_LOCAL_STAN") != "1", "Stan models are not compiled on this machine (set DYNBORROW_LOCAL_STAN=1 where R can build them)")
  skip_if(is.null(tryCatch(cmdstanr::cmdstan_version(error_on_NA = FALSE), error = function(e) NULL)), "CmdStan not available")
}
small_mcmc <- list(chains = 4, warmup = 500, iter = 1500)                                        # 4,000 draws
log_hr_rule <- list(list(name = "hr", quantity = "log_hr", direction = "less", threshold = 0))

test_that("pseudo-patients carry exactly each group's events and exposure per interval; impossible summaries are refused", {
  b <- c(0, 3, 6, 12)
  for (v in list(list(r = c(8, 6, 5), E = c(150, 130, 200)), list(r = c(20, 14, 12), E = c(400, 340, 520)),
                 list(r = c(0, 6, 0), E = c(150, 130, 0)), list(r = c(0, 0, 0), E = c(0, 0, 0)), list(r = c(3, 0, 0), E = c(0.5, 0, 0)))) {
    pr <- pwe_pseudo_records(v$r, v$E, b, "g")
    got <- pwe_interval_stats(pr$time, pr$event, b)
    expect_equal(got$r, v$r); expect_equal(got$E, v$E, tolerance = 1e-12)
    expect_true(all(pr$event %in% c(0, 1)))
  }
  # summaries of real (simulated) patients are always rebuilt, also with follow-up beyond the last break
  set.seed(5)
  for (i in 1:20) {
    n <- sample(5:300, 1); t <- rexp(n, runif(1, 0.02, 0.3)); cens <- runif(n, 0, 20); e <- as.integer(t <= cens)
    tt <- pmin(t, cens); bb <- sort(unique(c(0, round(runif(sample(1:5, 1), 0.5, 15), 2), 16)))
    s <- pwe_interval_stats(tt, e, bb)
    pr <- pwe_pseudo_records(s$r, s$E, bb, "sim")
    got <- pwe_interval_stats(pr$time, pr$event, bb)
    expect_equal(got$r, s$r); expect_equal(got$E, s$E, tolerance = 1e-10)
  }
  # the example dataset's interval summaries (two external studies given only as summaries)
  ex <- example_json("synthetic_survival_v1"); bx <- surv_breaks(ex)
  for (h in ex$historical) {
    pr <- pwe_pseudo_records(as.numeric(unlist(h$interval_events)), as.numeric(unlist(h$interval_exposure)), bx, h$study_id)
    expect_equal(pwe_interval_stats(pr$time, pr$event, bx)$E, as.numeric(unlist(h$interval_exposure)), tolerance = 1e-12)
  }
  # 34 patients must still be followed in (6, 12] to give 200 of exposure there; they spend 102 in (3, 6]
  expect_error(pwe_pseudo_records(c(1, 1, 5), c(150, 100, 200), b, "current control"), "interval 2 .* has exposure 100, less than the 102 .* no set of whole patients")
  expect_error(pwe_pseudo_records(c(1, 2, 0), c(150, 0, 0), b, "x"), "2 events but no exposure of its own")
  # no exposure in the first interval but exposure later: only patients entering late could do that
  expect_error(pwe_pseudo_records(c(0, 6, 0), c(0, 130, 200), b, "x"), "interval 1 .* has exposure 0")
  expect_error(pwe_pseudo_records(c(1.5, 1, 0), c(150, 10, 0), b, "x"), "events whole")
})

test_that("hdbayes' own log likelihood of the pseudo-patients equals the interval Poisson form; the data check catches a wrong row", {
  skip_if_not_installed("hdbayes")
  ds <- surv_dataset(); b <- surv_breaks(ds); K <- length(b) - 1L
  pd <- power_prior_surv_data(ds)
  expect_equal(pd$source, "summary")
  sd <- power_prior_surv_standat(hdbayes:::get.pwe.stan.data.pp, pd, ds, surv_estimand(), list(baseline_sd = 10), a0 = 0.4)
  expect_equal(colnames(sd$X1), "trt"); expect_equal(sd$a0, 0.4)
  hs <- hist_surv(ds); cc <- arm_surv(ds$current$control); tt <- arm_surv(ds$current$treatment)
  set.seed(2)
  for (i in 1:5) {
    lam <- runif(K, 0.005, 0.2); beta <- rnorm(1, 0, 0.7)
    ll_hdbayes <- sum(hdbayes:::pwe_lpdf(sd$y1, beta * sd$X1[, 1], lam, b, sd$intindx, K, sd$death_ind)) +
      sd$a0 * sum(hdbayes:::pwe_lpdf(sd$y0, 0, lam, b, sd$intindx0, K, sd$death_ind0))
    pois <- function(r, E, eta) sum(r * (log(lam) + eta) - exp(eta) * lam * E)
    ll_interval <- pois(cc$r, cc$E, 0) + pois(tt$r, tt$E, beta) + 0.4 * pois(colSums(hs$r), colSums(hs$E), 0)
    expect_equal(ll_hdbayes, ll_interval, tolerance = 1e-10)
  }
  bad <- sd; bad$y1[1] <- bad$y1[1] + 0.01
  expect_error(power_prior_surv_check_data(bad, pd$expected), "hdbayes data check failed for")
  bad <- sd; bad$intindx0[1] <- bad$intindx0[1] - 1L
  expect_error(power_prior_surv_check_data(bad, pd$expected), "external")
})

test_that("dispatch: hdbayes is the survival default, the previous engines stay by name, unknown engines and per-study a0 are refused", {
  ds <- surv_dataset()
  r <- run_configuration(surv_env("PP_FIXED", list(a0 = 0.5, engine = "analytic"), estimand = surv_estimand(log_hr = FALSE)), ds)
  expect_equal(r$engine$name, "analytic")
  r <- run_configuration(surv_env("NPP", list(engine = "quadrature"), estimand = surv_estimand(log_hr = FALSE)), ds)
  expect_equal(r$engine$name, "quadrature")
  r <- run_configuration(surv_env("PP_FIXED", list(a0 = 0.5, engine = "BayesPPD")), ds)
  expect_equal(r$status, "failed"); expect_match(r$error, "engine 'BayesPPD' does not exist; use engine 'hdbayes' or 'analytic'")
  r <- run_configuration(surv_env("PP_FIXED", list(a0 = c(0.2, 0.9))), ds)
  expect_equal(r$status, "failed"); expect_match(r$error, "takes one a0 for all historical studies")
  r <- run_configuration(surv_env("NPP", list()), surv_dataset(hist = list()))
  expect_equal(r$status, "failed"); expect_match(r$error, "at least one historical study")
  r <- run_configuration(surv_env("NPP", list(a0_grid = c(0, 0.5))), ds)
  expect_equal(r$status, "failed"); expect_match(r$error, "a0_grid")
  r <- run_configuration(surv_env("PP_FIXED", list(a0 = 0.5, baseline_prior = list(dist = "gamma", sd = 1))), ds)
  expect_equal(r$status, "failed"); expect_match(r$error, "half_normal")
  # one engine's settings given to the other would be ignored: refused
  r <- run_configuration(surv_env("PP_FIXED", list(a0 = 0.5, engine = "analytic", mcmc = list(chains = 4))), ds)
  expect_equal(r$status, "failed"); expect_match(r$error, "mcmc applies only for engine hdbayes")
  r <- run_configuration(surv_env("NPP", list(grid_size = 2001)), ds)
  expect_equal(r$status, "failed"); expect_match(r$error, "grid_size applies only for engine quadrature")
})

test_that("a saved survival PP_FIXED 1.x / NPP 1.x analysis is refused, binary NPP 1.x without an engine too; survival 2.0 is not", {
  ds <- surv_dataset()
  for (m in list(c("PP_FIXED", "1.2"), c("NPP", "1.3"))) {
    env <- surv_env(m[1], if (m[1] == "PP_FIXED") list(a0 = 0.5) else list()); env$method_version <- m[2]
    r <- run_configuration(env, ds)
    expect_equal(r$status, "failed"); expect_match(r$error, sprintf("this survival %s %s analysis was made before %s 2.0", m[1], m[2], m[1]))
    expect_match(r$error, "commit cbc8de3")
  }
  env <- surv_env("PP_FIXED", list(a0 = 0.5, engine = "analytic"), estimand = surv_estimand(log_hr = FALSE)); env$method_version <- "2.0"
  expect_equal(run_configuration(env, ds)$status, "ok")
  # binary NPP 1.x: refused when it names no engine (the binary default became hdbayes in NPP 3.0), runs on quadrature
  benv <- list(config = list(config_id = "npp", method_id = "NPP", role = "primary", params = list(), label = "npp"),
               estimand = example_estimand(), execution = example_execution(), decision_rules = list(), method_version = "1.3")
  expect_equal(run_configuration(benv, example_dataset())$status, "failed")
  benv$config$params <- list(engine = "quadrature")
  expect_equal(run_configuration(benv, example_dataset())$status, "ok")
})

test_that("with the priors made equal, the hdbayes log HR equals the previous engine's exact PH quadrature (within MCSE)", {
  skip_hdbayes_fit()
  ds <- surv_dataset(); a0 <- 0.5
  # previous engine: control prior Gamma(1 + a0 r_h, 1e-8 + a0 E_h), the posterior of log HR by quadrature (exact);
  # hdbayes: half-normal(0, 1e4) (flat over these hazards: Gamma(1, 0) up to exp(-lambda^2 / 2e8)) x the same L^a0
  e_old <- surv_estimand(); e_old$control_vague_prior <- list(dist = "gamma", shape = 1, rate = 1e-8)
  old <- run_configuration(surv_env("PP_FIXED", list(engine = "analytic", a0 = a0), log_hr_rule, estimand = e_old), ds)
  new <- run_configuration(surv_env("PP_FIXED", list(a0 = a0, baseline_prior = list(dist = "half_normal", sd = 1e4), mcmc = small_mcmc),
                                    log_hr_rule, estimand = e_old, seed = 4), ds)
  expect_equal(new$status, "ok", info = new$error)
  mcse <- new$borrowing$conflict_diagnostics$log_hr_posterior_mcse
  expect_lt(abs(new$estimates$log_hr$mean - old$estimates$log_hr$mean), 4 * mcse)
  expect_equal(new$estimates$log_hr$sd, old$estimates$log_hr$sd, tolerance = 0.05)
  p_old <- old$decision_probabilities[[1]]$posterior_probability
  expect_lt(abs(new$decision_probabilities[[1]]$posterior_probability - p_old), 4 * new$decision_probabilities[[1]]$mc_se + 0.005)
  expect_equal(new$engine$name, "hdbayes"); expect_equal(new$estimates$log_hr$basis, "mcmc")
  expect_equal(new$borrowing$conflict_diagnostics$divergent_transitions, 0L)
  # under PH every draw's RMST difference has the sign of -log HR: the RMST rule at 0 and the log HR rule agree
  both <- run_configuration(surv_env("PP_FIXED", list(a0 = a0, mcmc = small_mcmc),
                                     c(log_hr_rule, list(list(name = "rmst", quantity = "rmst_difference", direction = "greater", threshold = 0))), seed = 4), ds)
  expect_equal(both$decision_probabilities[[1]]$posterior_probability, both$decision_probabilities[[2]]$posterior_probability)
  expect_match(both$borrowing$weight$note, "this proportional-hazards model is NO_BORROW / FULL_POOL")
  expect_equal(both$survival$log_hr$label, "marginal"); expect_equal(both$provenance$n_draws, 4000L)
})

test_that("a0 = 0 equals hdbayes' own pwe.post on the current data; external studies are stacked under one a0", {
  skip_hdbayes_fit()
  ds <- surv_dataset(); est <- surv_estimand()
  r0 <- run_configuration(surv_env("PP_FIXED", list(a0 = 0, mcmc = small_mcmc), log_hr_rule, estimand = est, seed = 5), ds)
  expect_equal(r0$status, "ok", info = r0$error)
  # hdbayes' pwe.post (its data function and its Stan program) on the same rows of the current trial
  pd <- power_prior_surv_data(ds); cs <- hdbayes_setup()
  lhr <- log_hr_prior(est)
  sd <- hdbayes:::get.pwe.stan.data.post(power_prior_surv_formula(character()), list(pd$current), surv_breaks(ds),
                                         beta.mean = lhr$mean, beta.sd = lhr$sd, base.hazard.mean = 0, base.hazard.sd = 10)
  fit <- hdbayes_sample(cs, "pwe_post", sd, power_prior_surv_params(list(mcmc = small_mcmc))$mcmc, 6, "pwe.post")
  post <- cmdstan_draws_by_chain(fit, c("beta[1]", sprintf("lambda[%d]", 1:3))); cmdstan_remove_files(fit)
  m1 <- r0$borrowing$conflict_diagnostics$log_hr_posterior_mcse; m2 <- mcse_mean_chains(post[["beta[1]"]], 4)
  expect_lt(abs(r0$estimates$log_hr$mean - mean(post[["beta[1]"]])), 4 * sqrt(m1^2 + m2^2))
  S_post <- mean(surv_at(do.call(cbind, post[sprintf("lambda[%d]", 1:3)]), r0$survival$t_star, surv_breaks(ds)))
  expect_lt(abs(r0$estimates$survival_control$mean - S_post), 4 * sqrt(2) * r0$estimates$survival_control$sd / sqrt(1000))
  # stacking: two external studies under one a0 = their summed events and exposure as one study
  merged <- surv_dataset(hist = list(list(r = c(35, 26, 21), E = c(700, 600, 900))))
  a <- run_configuration(surv_env("PP_FIXED", list(a0 = c(0.6, 0.6), mcmc = small_mcmc), log_hr_rule, estimand = est, seed = 7), ds)
  m <- run_configuration(surv_env("PP_FIXED", list(a0 = 0.6, mcmc = small_mcmc), log_hr_rule, estimand = est, seed = 8), merged)
  expect_equal(a$borrowing$weight$value, 0.6); expect_match(a$borrowing$weight$note, "one a0 for all historical studies")
  for (q in c("log_hr", "rmst_control", "survival_control")) {
    se <- sqrt(2) * a$estimates[[q]]$sd / sqrt(400)    # a conservative MCSE (ESS >= 400 of 4,000 draws)
    expect_lt(abs(a$estimates[[q]]$mean - m$estimates[[q]]$mean), 4 * se, label = q)
  }
  expect_equal(a$borrowing$comparison$borrowed_fraction, 0.6, tolerance = 1e-12)
})

test_that("anchors on hdbayes: NO_BORROW = pwe.post (also with no history), FULL_POOL = pwe.pp at a0 = 1; analytic stays by name", {
  skip_hdbayes_fit()
  ds <- surv_dataset(); est <- surv_estimand()
  env <- function(m, params, seed) { e <- surv_env(m, c(params, list(mcmc = small_mcmc)), log_hr_rule, estimand = est, seed = seed); e$config$params$engine <- NULL; e }
  nb <- run_configuration(env("NO_BORROW", list(), 5), ds)
  expect_equal(nb$status, "ok", info = nb$error); expect_equal(nb$engine$name, "hdbayes"); expect_match(nb$engine[["function"]], "^pwe.post")
  expect_equal(nb$borrowing$weight$value, 0); expect_match(nb$borrowing$prior_description, "^no borrowing \\(hdbayes pwe.post\\)")
  pp0 <- run_configuration(env("PP_FIXED", list(a0 = 0), 6), ds)
  fp <- run_configuration(env("FULL_POOL", list(), 7), ds); pp1 <- run_configuration(env("PP_FIXED", list(a0 = 1), 8), ds)
  expect_match(fp$borrowing$prior_description, "^full pooling \\(hdbayes pwe.pp at a0 = 1\\)"); expect_equal(fp$borrowing$weight$value, 1)
  for (q in c("log_hr", "rmst_control", "survival_control")) {
    expect_lt(abs(nb$estimates[[q]]$mean - pp0$estimates[[q]]$mean), 4 * sqrt(2) * nb$estimates[[q]]$sd / sqrt(400), label = paste("NO_BORROW", q))
    expect_lt(abs(fp$estimates[[q]]$mean - pp1$estimates[[q]]$mean), 4 * sqrt(2) * fp$estimates[[q]]$sd / sqrt(400), label = paste("FULL_POOL", q))
  }
  # no historical study: NO_BORROW runs, FULL_POOL refuses
  bare <- surv_dataset(hist = list())
  expect_equal(run_configuration(env("NO_BORROW", list(), 9), bare)$status, "ok")
  expect_equal(run_configuration(env("FULL_POOL", list(), 9), bare)$status, "failed")
  # an external summary that cannot be rebuilt as pseudo-patients stops PP_FIXED, not NO_BORROW (it uses no external rows)
  odd <- surv_dataset(hist = list(list(r = c(1, 1, 5), E = c(150, 100, 200))))
  expect_equal(run_configuration(env("PP_FIXED", list(a0 = 0.5), 10), odd)$status, "failed")
  expect_equal(run_configuration(env("NO_BORROW", list(), 10), odd)$status, "ok")
  # engine analytic: the previous closed form (independent Gamma hazards per arm), as before 2.0
  an <- run_configuration(surv_env("NO_BORROW", estimand = est), ds)
  expect_equal(an$engine$name, "analytic"); expect_match(an$borrowing$prior_description, "Gamma")
})

test_that("NPP: hdbayes' log C(a0) equals the exact integrals; a0 falls under conflict; the log HR is given", {
  skip_hdbayes_fit()
  ds <- surv_dataset(); est <- surv_estimand()
  conflict <- surv_dataset(hist = list(list(r = c(60, 42, 36), E = c(400, 340, 520)), list(r = c(45, 36, 27), E = c(330, 260, 380))))   # about three times the hazards
  grid <- c(0, 0.01, 0.05, 0.2, 0.5, 1)
  rc <- run_configuration(surv_env("NPP", list(a0_grid = grid, mcmc = small_mcmc), log_hr_rule, estimand = est, seed = 9), ds)
  rx <- run_configuration(surv_env("NPP", list(a0_grid = grid, mcmc = small_mcmc), log_hr_rule, estimand = est, seed = 9), conflict)
  expect_equal(rc$status, "ok", info = rc$error); expect_equal(rx$status, "ok", info = rx$error)
  cd <- rc$borrowing$conflict_diagnostics
  hs <- hist_surv(ds)
  exact <- vapply(cd$a0_grid, function(a0) sum(vapply(seq_len(hs$K), function(k) {
    r <- sum(hs$r[, k]); E <- sum(hs$E[, k]); m <- r * log(r / E) - r          # log of the likelihood's maximum, for scale
    f <- function(l) exp(log(2) + dnorm(l, 0, 10, log = TRUE) + a0 * (r * log(l) - E * l - m))
    log(integrate(f, 0, Inf, rel.tol = 1e-10)$value) + a0 * m
  }, 0)), 0)
  expect_equal(cd$lognc[1], 0)
  expect_lt(max(abs(cd$lognc - exact)), 0.05)
  expect_lt(cd$lognc_max_rhat, 1.1)
  # current controls in line with the history (hazard ratios about 0.9-1.1) vs a history with about three times the hazards
  expect_gt(cd$a0_posterior_mean, 0.4)
  expect_lt(rx$borrowing$conflict_diagnostics$a0_posterior_mean, 0.25)
  expect_lt(rx$borrowing$conflict_diagnostics$a0_posterior_mean, cd$a0_posterior_mean - 0.2)
  expect_true(rc$survival$log_hr$computed); expect_false(is.null(rc$estimates$log_hr))
  expect_equal(rc$engine$name, "hdbayes")
  expect_equal(rc$borrowing$weight$definition, "a0_posterior_mean")
  # the grid is reused for the same external data: the second run takes no new log C(a0) fits and gives the same numbers
  again <- run_configuration(surv_env("NPP", list(a0_grid = grid, mcmc = small_mcmc), log_hr_rule, estimand = est, seed = 9), ds)
  expect_equal(again$borrowing$conflict_diagnostics$lognc, cd$lognc)
  expect_equal(again$estimates$log_hr$mean, rc$estimates$log_hr$mean)
})

test_that("covariate route: participant-level records with covariates, conditional log HR, RMST averaged over the trial", {
  skip_hdbayes_fit()
  ds <- example_json("synthetic_pskm_v1")
  pd <- power_prior_surv_data(ds)
  expect_equal(pd$source, "participant_level"); expect_equal(ncol(pd$X), 3L); expect_equal(nrow(pd$X), 200L)
  expect_equal(power_prior_surv_data(ds, adjust = FALSE)$source, "summary")
  r <- run_configuration(surv_env("PP_FIXED", list(a0 = 0.5, mcmc = small_mcmc), log_hr_rule, seed = 3), ds)
  expect_equal(r$status, "ok", info = r$error)
  expect_equal(r$survival$log_hr$label, "conditional"); expect_match(r$survival$log_hr$definition, "age_std, stage3, ecog1")
  expect_equal(r$borrowing$conflict_diagnostics$data_source, "participant_level")
  expect_equal(as.character(r$borrowing$conflict_diagnostics$covariates), c("age_std", "stage3", "ecog1"))   # read by the Studio's screening
  s <- r$estimates
  expect_true(s$survival_control$mean > 0 && s$survival_control$mean < 1)
  expect_equal(sign(s$rmst_difference$mean), -sign(s$log_hr$mean))
  # an external study's n is optional on a survival endpoint: without it the records are still used (PSKM needs it)
  non <- ds; for (h in seq_along(non$historical)) non$historical[[h]]$n <- NULL
  expect_equal(power_prior_surv_data(non)$source, "participant_level")
  expect_error(survival_records_frame(non), "has no n")
  # a dataset whose external studies are partly interval summaries: no covariates (synthetic_survival_v1 lists none)
  sv <- example_json("synthetic_survival_v1")
  expect_equal(power_prior_surv_data(sv)$source, "summary")
  # records that disagree with the summaries are not used, and the result says why
  bad <- ds; bad$historical[[1]]$interval_events[[1]] <- bad$historical[[1]]$interval_events[[1]] + 1
  pb <- power_prior_surv_data(bad)
  expect_equal(pb$source, "summary"); expect_match(pb$warnings, "records disagree with the interval summaries of external")
})

test_that("an external study with no follow-up gives no rows; with none left PP_FIXED fits the current data and NPP refuses", {
  zero <- list(r = c(0, 0, 0), E = c(0, 0, 0))
  ds <- surv_dataset(hist = list(list(r = c(20, 15, 12), E = c(400, 350, 500)), zero))
  pd <- power_prior_surv_data(ds)
  expect_equal(sum(pd$external$event), 47); expect_true(all(pd$external$trt == 0))
  only <- surv_dataset(hist = list(zero))
  po <- power_prior_surv_data(only)
  expect_null(po$external); expect_null(po$expected$external); expect_match(po$warnings, "nothing is borrowed")
  expect_true(all(c("time", "event", "trt") %in% names(po$current)))
  r <- run_configuration(surv_env("NPP", list(mcmc = small_mcmc)), only)
  expect_equal(r$status, "failed"); expect_match(r$error, "nothing to discount")
  # the records route decides the same from the summed exposure: every external patient censored at time 0
  pk <- example_json("synthetic_pskm_v1")
  d <- tempfile("pskm0"); dir.create(d)
  rec <- utils::read.csv(file.path(attr(pk, "base_dir"), pk$participant_level$path), colClasses = "character")
  h0 <- rec[[pk$participant_level$columns$source]] == "historical"
  rec[[pk$participant_level$columns$time]][h0] <- "0"; rec[[pk$participant_level$columns$event]][h0] <- "0"
  utils::write.csv(rec, file.path(d, basename(pk$participant_level$path)), row.names = FALSE)
  pk$participant_level$path <- basename(pk$participant_level$path); attr(pk, "base_dir") <- d
  for (h in seq_along(pk$historical)) {
    pk$historical[[h]]$interval_events <- as.list(0 * unlist(pk$historical[[h]]$interval_events))
    pk$historical[[h]]$interval_exposure <- as.list(0 * unlist(pk$historical[[h]]$interval_exposure))
  }
  p0 <- power_prior_surv_data(pk)
  expect_equal(p0$source, "participant_level"); expect_null(p0$external); expect_null(p0$expected$external)
  expect_match(p0$warnings, "nothing is borrowed")
  r <- run_configuration(surv_env("NPP", list(mcmc = small_mcmc)), pk)
  expect_equal(r$status, "failed"); expect_match(r$error, "nothing to discount")
  skip_hdbayes_fit()
  r <- run_configuration(surv_env("PP_FIXED", list(a0 = 0.5, mcmc = small_mcmc), log_hr_rule), only)
  expect_equal(r$status, "ok", info = r$error); expect_true(any(grepl("nothing is borrowed", r$warnings)))
  r <- run_configuration(surv_env("PP_FIXED", list(a0 = 0.5, mcmc = small_mcmc), log_hr_rule), ds)
  expect_equal(r$status, "ok", info = r$error)
})

# The NPP posterior of one interval by numerical integration (half-normal(0, 10) baseline hazard, N(0, 10^2) log HR,
# Beta(1, 1) a0): log lambda on a fine grid, the log HR integrated out of the treatment arm on a grid, C(a0) as the
# one-dimensional integral of the power prior, a0 on a log grid from 1e-12 to 1. Returns E[a0] and E[S_c(t)].
npp_one_interval_reference <- function(rc, Ec, rt, Et, r0, E0, t, hn_sd = 10, lhr = c(0, 10)) {
  lse <- function(x) { m <- max(x); m + log(sum(exp(x - m))) }
  ll <- seq(log(1e-9), log(60), length.out = 40001); lam <- exp(ll); dl <- ll[2] - ll[1]
  lhn <- log(2) + dnorm(lam, 0, hn_sd, log = TRUE) + ll                     # half-normal density on the log-lambda scale
  l0 <- r0 * ll - E0 * lam
  bb <- seq(lhr[1] - 8 * lhr[2], lhr[1] + 8 * lhr[2], length.out = 4001); db <- bb[2] - bb[1]
  lg <- vapply(ll, function(x) { u <- x + bb; lse(rt * u - Et * exp(u) + dnorm(bb, lhr[1], lhr[2], log = TRUE)) + log(db) }, 0)
  lc <- rc * ll - Ec * lam
  la <- c(seq(log(1e-12), log(1e-3), length.out = 1500), seq(log(1e-3), 0, length.out = 1501)[-1]); a <- exp(la)
  post <- numeric(length(a)); sa <- numeric(length(a))
  for (i in seq_along(a)) {
    lj <- lhn + a[i] * l0 - (lse(lhn + a[i] * l0) + log(dl)) + lc + lg
    m <- lse(lj)
    post[i] <- m + la[i]                                                    # Beta(1, 1) prior; Jacobian of log a0
    sa[i] <- sum(exp(lj - m) * exp(-t * lam))
  }
  w <- exp(post - max(post)); w <- w * (c(diff(la), 0) + c(0, diff(la))) / 2; w <- w / sum(w)
  c(a0_mean = sum(w * a), survival_control = sum(w * sa))
}

test_that("NPP: the a0 grid is refined where the a0 posterior sits; E[a0] and S_c match numerical integration", {
  skip_hdbayes_fit()
  # one 24-month interval: control 30 events / 1500 exposure, treatment 20 / 1500, history 5000 / 100000 (2.5 times the hazard)
  ds <- surv_dataset(breaks = c(0, 24), ctl = list(r = 30, E = 1500), trt = list(r = 20, E = 1500), hist = list(list(r = 5000, E = 1e5)))
  ref <- npp_one_interval_reference(30, 1500, 20, 1500, 5000, 1e5, 24)
  expect_equal(unname(ref["a0_mean"]), 0.0017, tolerance = 0.02)
  r <- run_configuration(surv_env("NPP", list(mcmc = list(chains = 4, warmup = 1000, iter = 3000)), n_draws = 8000), ds)
  expect_equal(r$status, "ok", info = r$error)
  cd <- r$borrowing$conflict_diagnostics
  expect_gte(cd$a0_grid_refinements, 1); expect_true(cd$a0_grid_resolved)
  expect_lt(unlist(cd$a0_grid)[2], 0.0025)                                 # values below the default grid's first positive value
  # E[a0]: within 4 MCSE plus 10% (linear interpolation of log C between the refined nodes); the fixed grid gave 0.0075
  expect_lt(abs(cd$a0_posterior_mean - ref[["a0_mean"]]), 4 * cd$a0_posterior_mcse + 0.1 * ref[["a0_mean"]])
  sc <- r$estimates$survival_control
  expect_lt(abs(sc$mean - ref[["survival_control"]]), 4 * sqrt(2) * sc$sd / sqrt(1000) + 0.005)   # the fixed grid gave 0.520 vs 0.577
  # the grid fits' divergences and treedepth hits are kept with log C: a second run (log C from the cache) reports the same
  expect_true(is.numeric(cd$lognc_divergent_transitions) && cd$lognc_divergent_transitions >= 0)
  rc <- run_configuration(surv_env("NPP", list(mcmc = list(chains = 4, warmup = 1000, iter = 3000)), n_draws = 8000), ds)
  expect_identical(rc$borrowing$conflict_diagnostics$lognc_divergent_transitions, cd$lognc_divergent_transitions)
  expect_identical(rc$borrowing$conflict_diagnostics$lognc_max_treedepth_hits, cd$lognc_max_treedepth_hits)
  # a grid whose values all sit in a narrow band (Codex, second round): control 4 events / 100, treatment 3 / 100, an
  # external study with no events in 10000 exposure, grid 0, 1e-4, ..., 2e-3, 1. Numerical integration: E[a0] 0.00997,
  # S_c(10) 0.751; that grid, even with the exact log C interpolated, gives 0.0047 and 0.705, and the interpolated
  # posterior's central 99% holds 18 of its values, so counting values was not enough: the gap 0.002 to 1 is cut
  ds2 <- surv_dataset(breaks = c(0, 10), ctl = list(r = 4, E = 100), trt = list(r = 3, E = 100), hist = list(list(r = 0, E = 1e4)))
  ref2 <- npp_one_interval_reference(4, 100, 3, 100, 0, 1e4, 10)
  expect_equal(unname(ref2["a0_mean"]), 0.00997, tolerance = 0.02)
  r2 <- run_configuration(surv_env("NPP", list(a0_grid = c(0, (1:20) * 1e-4, 1), mcmc = list(chains = 4, warmup = 1000, iter = 3000)),
                                   n_draws = 8000), ds2)
  expect_equal(r2$status, "ok", info = r2$error)
  cd2 <- r2$borrowing$conflict_diagnostics
  expect_gte(cd2$a0_grid_refinements, 1); expect_true(cd2$a0_grid_resolved)
  expect_lte(cd2$lognc_max_interpolation_error, 0.05)
  expect_lt(abs(cd2$a0_posterior_mean - ref2[["a0_mean"]]), 4 * cd2$a0_posterior_mcse + 0.1 * ref2[["a0_mean"]])
  sc2 <- r2$estimates$survival_control
  expect_lt(abs(sc2$mean - ref2[["survival_control"]]), 4 * sqrt(2) * sc2$sd / sqrt(1000) + 0.005)
})

test_that("one interval and no external study run", {
  skip_hdbayes_fit()
  one <- surv_dataset(breaks = c(0, 12), ctl = list(r = 9, E = 400), trt = list(r = 6, E = 420), hist = list(list(r = 30, E = 1200)))
  r <- run_configuration(surv_env("PP_FIXED", list(a0 = 0.5, mcmc = small_mcmc), log_hr_rule), one)
  expect_equal(r$status, "ok", info = r$error)
  f <- tempfile(fileext = ".json"); write_result_json(r, f); unlink(f)
  r <- run_configuration(surv_env("PP_FIXED", list(a0 = 0.5, mcmc = small_mcmc), log_hr_rule), surv_dataset(hist = list()))
  expect_equal(r$status, "ok", info = r$error); expect_equal(r$borrowing$weight$value, 0)
})
