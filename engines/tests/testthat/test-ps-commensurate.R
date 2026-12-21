# PS commensurate prior (PS_COMMENSURATE 1.0, 36_engine_ps_commensurate.R), binary. Four checks: (1) the engine's draws
# are those of a direct psborrow2 fit with the same rows, weights and seed; (2) step 1 (the PS weights, their scaling, the
# patients kept by matching) equals an independent computation; (3) every external weight 0 is the current-only analysis;
# (4) inputs the method cannot use are refused with the reason. psborrow2 tests need psborrow2, cmdstanr and CmdStan, only
# where Stan programs may be compiled (DYNBORROW_LOCAL_STAN=1).

psc_ex <- function(seed = 11) list(seed = seed, n_draws = 4000, credible_level = 0.95)
psc_mc <- list(chains = 2, iter = 2000, warmup = 1000)
psc_skip <- function() {
  skip_if_not_installed("psborrow2"); skip_if_not_installed("cmdstanr")
  skip_if(Sys.getenv("DYNBORROW_LOCAL_STAN") != "1", "Stan models are not compiled on this machine (set DYNBORROW_LOCAL_STAN=1 where R can build them)")
  skip_if(is.null(tryCatch(cmdstanr::cmdstan_version(error_on_NA = FALSE), error = function(e) NULL)), "CmdStan not available")
}
psc_data <- function(covariates = NULL) {
  ds <- example_json("synthetic_pscl_imbalanced_v1")   # 150 current-trial patients (50 controls), 300 external controls, x1..x4
  if (!is.null(covariates)) ds$participant_level$columns$covariates <- as.list(covariates)
  ds
}
psc_frame <- function(ds) pl_analysis_frame(ds, read_participant_level(ds))

# a direct psborrow2 fit of one row per patient with likelihood weights w, the engine's default priors
psc_direct <- function(fr, w, borrowing, seed) {
  M <- cbind(y = fr$y, trt = as.numeric(fr$arm == "treatment"), ext = as.numeric(fr$grp == 0L), w = w)
  an <- cmdstan_cached(cmdstan_setup("psborrow2"), psborrow2::create_analysis_obj(
    data_matrix = M, outcome = psborrow2::outcome_bin_logistic("y", baseline_prior = psborrow2::prior_normal(0, 100), weight_var = "w"),
    borrowing = borrowing, treatment = psborrow2::treatment_details("trt", psborrow2::prior_normal(0, 100)), quiet = TRUE))
  od <- tempfile("psc-direct-"); dir.create(od); on.exit(unlink(od, recursive = TRUE))   # own folder: see commensurate_psborrow2_fit()
  utils::capture.output(fit <- psborrow2::mcmc_sample(an, iter_warmup = 1000, iter_sampling = 1000, chains = 2, seed = seed,
                                                      verbose = FALSE, adapt_delta = 0.99, max_treedepth = 12, output_dir = od))
  dr <- posterior::as_draws_df(fit$draws())
  a <- if ("alpha" %in% names(dr)) dr$alpha else dr[["alpha[1]"]]
  list(p_control = plogis(a), risk_difference = plogis(a + dr$beta_trt) - plogis(a))
}

test_that("check 1: the engine equals a direct psborrow2 fit with the same rows, weights and seed (both routes)", {
  psc_skip()
  ds <- psc_data(); fr <- psc_frame(ds)$frame; covs <- psc_frame(ds)$covariates
  for (route in c("weighting", "matching")) {
    r <- engine_ps_commensurate(ds, list(route = route, mcmc = psc_mc), list(), psc_ex())
    ps <- ps_commensurate_ps(fr, covs)
    w <- if (route == "weighting") ps_commensurate_weights(ps, fr$grp, "n_external") else ps_commensurate_match(fr, covs, 11)
    d <- psc_direct(fr, w, psborrow2::borrowing_hierarchical_commensurate("ext", tau_prior = psborrow2::prior_gamma(1, 1)), 11)
    for (q in c("p_control", "risk_difference")) {
      expect_equal(r$estimates[[q]]$mean, mean(d[[q]]), tolerance = 1e-10, label = paste(route, q, "mean"))
      expect_equal(r$estimates[[q]]$sd, sd(d[[q]]), tolerance = 1e-10, label = paste(route, q, "sd"))
    }
    cd <- r$borrowing$conflict_diagnostics
    expect_lt(cd$max_rhat, 1.05); expect_equal(r$borrowing$ps_diagnostics$route, route)
    # pooled = the external controls in the fit (weight > 0): all 300 when weighting, the 50 kept when matching
    expect_equal(cd$n_external_pooled, sum(w[fr$grp == 0L] > 0)); expect_equal(cd$n_external_cohort, 300L)
    expect_equal(cd$n_external_pooled, if (route == "weighting") 300L else 50L)
    expect_equal(r$n_draws, 2L * 1000L)                                     # the draws kept, not execution$n_draws
    expect_match(r$borrowing$prior_description, "tau ~ Gamma\\(shape 1, rate 1\\)")
  }
})

test_that("check 2: step 1 equals an independent computation (glm weights, n_external and Kish scaling, matching)", {
  ds <- psc_data(); af <- psc_frame(ds); fr <- af$frame
  cur <- as.integer(fr$grp == 1L)
  e <- fitted(glm(stats::reformulate(af$covariates, "cur"), data = data.frame(cur = cur, fr[af$covariates]), family = binomial()))
  ps <- ps_commensurate_ps(fr, af$covariates)
  expect_equal(ps, unname(e), tolerance = 1e-8)
  r <- e[cur == 0] / (1 - e[cur == 0])
  w <- ps_commensurate_weights(ps, fr$grp, "n_external")
  expect_equal(w[cur == 1], rep(1, sum(cur)))
  expect_equal(w[cur == 0], unname(r * 300 / sum(r)), tolerance = 1e-8)
  expect_equal(sum(w[cur == 0]), 300)
  wk <- ps_commensurate_weights(ps, fr$grp, "kish")
  expect_equal(sum(wk[cur == 0]), sum(r)^2 / sum(r^2), tolerance = 1e-8)
  expect_equal(wk[cur == 0] / sum(wk[cur == 0]), w[cur == 0] / 300, tolerance = 1e-10)   # same shape, smaller total
  # matching: N_E - N_CD = 100 - 50 kept, all among MatchIt's optimal 1:1 matches of the 150 current patients
  m <- MatchIt::matchit(stats::reformulate(af$covariates, "cur"), data = data.frame(cur = cur, fr[af$covariates]), method = "optimal", distance = "glm")
  matched <- which(cur == 0 & m$weights > 0)
  expect_length(matched, 150)
  wm <- ps_commensurate_match(fr, af$covariates, 11)
  expect_equal(wm[cur == 1], rep(1, 150))
  expect_equal(sum(wm[cur == 0]), 50); expect_true(all(wm[cur == 0] %in% c(0, 1)))
  expect_true(all(which(wm == 1 & cur == 0) %in% matched))
  expect_identical(ps_commensurate_match(fr, af$covariates, 11), wm)   # same seed, same patients
})

test_that("check 3: every external weight 0 is the current-only analysis (psborrow2 borrowing_none, same priors)", {
  psc_skip()
  ds <- psc_data(); fr <- psc_frame(ds)$frame
  w0 <- as.numeric(fr$grp == 1L)
  pf <- list(data = data.frame(y = fr$y, trt = as.integer(fr$arm == "treatment"), ext = as.integer(fr$grp == 0L)),
             covariates = character(), labels = character(), source = "participant_level",
             n_current = sum(fr$grp == 1L), n_external = sum(fr$grp == 0L), warnings = character(), note = "")
  pr <- commensurate_params(c(PS_COMMENSURATE_DEFAULTS, list(adjust = FALSE, mcmc = list(chains = 4, iter = 3000, warmup = 1000))))
  f <- commensurate_psborrow2_fit(ds, pr, psc_ex(), pf = pf, weights = w0)
  s <- commensurate_psborrow2_summary(f, ds, pr, psc_ex())
  none <- psc_direct(fr, rep(1, nrow(fr)), psborrow2::borrowing_none("ext"), 5)
  for (q in c("p_control", "risk_difference")) {
    expect_lt(abs(s$estimates[[q]]$mean - mean(none[[q]])), 0.1 * sd(none[[q]]), label = paste(q, "mean"))
    expect_lt(abs(s$estimates[[q]]$sd / sd(none[[q]]) - 1), 0.08, label = paste(q, "sd"))
  }
})

test_that("check 4: complete separation of current and external patients is refused before the PS is used", {
  # a binary covariate that tells the two groups apart: glm.fit can still report convergence, the PS go to 0 and 1
  fr <- data.frame(grp = rep(c(1L, 0L), each = 10), arm = rep(c("treatment", "control", "control"), length.out = 20),
                   y = rep(0:1, 10), z = rep(c(1, 0), each = 10), x = sin(1:20))
  expect_error(ps_commensurate_ps(fr, c("z", "x")), "the covariates separate current and external patients")
  fr$z[c(1, 11)] <- fr$z[c(11, 1)]                                       # one patient on each side swapped: overlap
  expect_true(all(is.finite(ps_commensurate_ps(fr, c("z", "x")))))
  # a constant covariate with equal group sizes: every patient has PS 1/2, full overlap, not separation
  fr$k <- 3
  expect_equal(ps_commensurate_ps(fr, "k"), rep(0.5, 20))
  # quasi-complete separation: ranges touch at one end. 100 current and 100 external at x = 0, 10 more current at x = 1;
  # glm.fit converges with PS 0.5 and about 1 - 6e-8 (inside the 0/1 guard), but no external patient has x = 1
  q <- data.frame(grp = c(rep(1L, 100), rep(0L, 100), rep(1L, 10)), x = c(rep(0, 200), rep(1, 10)))
  q$arm <- ifelse(q$grp == 1L, rep(c("treatment", "control"), length.out = 210), "control"); q$y <- 0L
  expect_error(ps_commensurate_ps(q, "x"), "the covariates separate current and external patients")
})

test_that("check 4: inputs the method cannot use are refused with the reason", {
  run <- function(ds, params = list()) engine_ps_commensurate(ds, params, list(), psc_ex())
  expect_error(run(psc_data(covariates = character())), "needs at least one covariate")
  expect_error(run(psc_data(covariates = c("x1", "outcome"))), "covariate outcome is also a record column")
  nopl <- psc_data(); nopl$participant_level <- NULL
  expect_error(run(nopl), "participant-level records")
  expect_error(run(example_json("synthetic_pscl_continuous_imbalanced_v1")), "binary and survival outcomes only")
  expect_error(run(psc_data(), list(route = "nearest")), "route must be")
  expect_error(run(psc_data(), list(weight_scale = "max")), "weight_scale must be")
})

test_that("dispatcher round trip: run_configuration with the default route", {
  psc_skip()
  env <- list(config = list(config_id = "psc", method_id = "PS_COMMENSURATE", role = "comparator", params = list(mcmc = psc_mc), label = "PS commensurate"),
              estimand = example_estimand(), execution = psc_ex(),
              decision_rules = list(list(name = "sup", quantity = "risk_difference", direction = "greater", threshold = 0, probability = 0.975)),
              data_hash = "sha256:test", config_hash = "sha256:test", method_version = "1.0")
  r <- run_configuration(env, psc_data())
  expect_equal(r$status, "ok"); expect_equal(r$engine$name, "psborrow2")
  ps <- r$borrowing$ps_diagnostics
  expect_equal(ps$route, "weighting"); expect_equal(ps$weighting$weight_total, 300)
  expect_equal(vapply(ps$smd$rows, `[[`, "", "covariate"), c("x1", "x2", "x3", "x4"))
  expect_true(all(vapply(ps$smd$rows, function(x) is.finite(x$after_weighting), TRUE)))
  expect_equal(r$provenance$n_draws, 2000L)                               # the draws kept (2 chains x 1000), not execution$n_draws
  expect_true(r$decision_probabilities[[1]]$posterior_probability > 0 && r$decision_probabilities[[1]]$posterior_probability < 1)
})
