# OC simulator (R/80_simulate.R, docs/design/OC_CONTINUOUS.md): data generation for both endpoints and both history
# modes, common random numbers, the known-SD benchmark, spec checks, summaries against closed forms (no borrowing,
# fixed power prior), independence of the configuration order, and the MAP-prior cache (fit once per history, prefit
# and frozen).

sim_cont_spec <- function(configs, reps = 25, history_mode = "fixed", current_sd = "sampled", n_c = 20, drift = 0, seed = 7,
                          direction = "higher_is_better", hist = list(list(study_id = "H1", n = 100, mean = 49, sd = 10),
                                                                      list(study_id = "H2", n = 100, mean = 50, sd = 10),
                                                                      list(study_id = "H3", n = 100, mean = 51, sd = 10))) {
  sign <- if (direction == "higher_is_better") 1 else -1
  mu_c <- 50 - sign * drift * 10
  list(scenario_id = "test_cont", seed = seed, reps = reps, endpoint = list(type = "continuous", name = "score", direction = direction),
       history_mode = history_mode, current_sd = current_sd, engine_seed_offset = 1000000,
       n_treatment = 2 * n_c, n_control = n_c, mean_treatment = mu_c, mean_control = mu_c, sd_treatment = 10, sd_control = 10,
       historical = hist, configurations = configs,
       estimand = list(quantities = list("mean_control", "mean_treatment", "mean_difference"),
                       treatment_prior = list(dist = "normal", mean = 0, sd = 1000), control_vague_prior = list(dist = "normal", mean = 0, sd = 1000)),
       execution = list(n_draws = 4000, credible_level = 0.95), rule = list(threshold = 0, probability = 0.975))
}
cfg <- function(id, method, params = list()) list(config_id = id, method_id = method, params = closed_form_anchor(method, params))
light_mcmc <- list(chains = 2, iter = 1200, warmup = 400)

test_that("continuous replicates come from the sufficient statistics, current trial first, fixed history unchanged", {
  sp <- sim_cont_spec(list(cfg("nb", "NO_BORROW")))
  d <- sim_dataset(sp, 12345)
  set.seed(12345); z <- rnorm(2); u <- runif(2)
  expect_equal(d$current$treatment$mean, 50 + 10 / sqrt(40) * z[1], tolerance = 1e-12)
  expect_equal(d$current$control$mean, 50 + 10 / sqrt(20) * z[2], tolerance = 1e-12)
  expect_equal(d$current$treatment$sd, 10 * sqrt(qchisq(u[1], 39) / 39), tolerance = 1e-12)
  expect_equal(d$current$control$sd, 10 * sqrt(qchisq(u[2], 19) / 19), tolerance = 1e-12)
  expect_identical(lapply(d$historical, `[[`, "mean"), lapply(sp$historical, `[[`, "mean"))
  expect_true(validate_dataset(d)$ok)
  # common random numbers: other sizes and truths, the same standardised deviates; known SD: the same means, sd = sigma
  sp50 <- sim_cont_spec(list(cfg("nb", "NO_BORROW")), n_c = 50, drift = -0.5)
  d50 <- sim_dataset(sp50, 12345)
  expect_equal((d50$current$control$mean - sp50$mean_control) / (10 / sqrt(50)), z[2], tolerance = 1e-12)
  dk <- sim_dataset(sim_cont_spec(list(cfg("nb", "NO_BORROW")), current_sd = "true"), 12345)
  expect_equal(dk$current$control$mean, d$current$control$mean)
  expect_equal(c(dk$current$treatment$sd, dk$current$control$sd), c(10, 10))
  # redraw: the history is drawn after the current trial, around the given study means
  dr <- sim_dataset(sim_cont_spec(list(cfg("nb", "NO_BORROW")), history_mode = "redraw"), 12345)
  expect_equal(dr$current$control$mean, d$current$control$mean)
  expect_false(isTRUE(all.equal(vapply(dr$historical, `[[`, 0, "mean"), c(49, 50, 51))))
})

test_that("the generated arm means and sds have the normal-theory distribution", {
  sp <- sim_cont_spec(list(cfg("nb", "NO_BORROW")))
  draws <- t(vapply(1:4000, function(s) { d <- sim_dataset(sp, s); c(d$current$control$mean, d$current$control$sd^2) }, numeric(2)))
  expect_lt(abs(mean(draws[, 1]) - 50), 4 * sqrt(100 / 20 / 4000))
  expect_lt(abs(var(draws[, 1]) / (100 / 20) - 1), 4 * sqrt(2 / 3999))
  expect_lt(abs(mean(draws[, 2]) / 100 - 1), 4 * sqrt(2 / 19 / 4000))      # E s^2 = sigma^2, Var(s^2 / sigma^2) = 2 / (n - 1)
})

test_that("binary replicates keep the original draw order (redraw) and use the given counts (fixed)", {
  sp <- list(scenario_id = "b", seed = 3, reps = 5, n_treatment = 60, n_control = 30, p_treatment = 0.3, p_control = 0.3,
             historical = list(list(study_id = "H1", n = 100, p = 0.2), list(study_id = "H2", n = 100, p = 0.25)),
             configurations = list(cfg("nb", "NO_BORROW")))
  d <- sim_dataset(sp, 99)
  set.seed(99); xh <- c(rbinom(1, 100, 0.2), rbinom(1, 100, 0.25)); xt <- rbinom(1, 60, 0.3); xc <- rbinom(1, 30, 0.3)
  expect_equal(c(vapply(d$historical, `[[`, 0, "x"), d$current$treatment$x, d$current$control$x), c(xh, xt, xc))
  expect_equal(sim_history_mode(sp), "redraw")
  sp$history_mode <- "fixed"
  expect_error(sim_check_spec(sp, "binary", "fixed"), "needs n, x")
  sp$historical <- list(list(study_id = "H1", n = 100, x = 20), list(study_id = "H2", n = 100, x = 25))
  expect_equal(vapply(sim_dataset(sp, 99)$historical, `[[`, 0, "x"), c(20, 25))
})

test_that("a configuration's own decision threshold and extra paired references (binary, fixed history)", {
  bin <- function(configs, refs = NULL) {
    sp <- list(scenario_id = "thr", seed = 41, reps = 60, engine_seed_offset = 1000000, history_mode = "fixed",
               n_treatment = 40, n_control = 20, p_treatment = 0.45, p_control = 0.3,
               historical = list(list(study_id = "H1", n = 100, x = 30)), configurations = configs,
               estimand = list(quantities = list("p_control", "p_treatment", "risk_difference"),
                               treatment_prior = list(dist = "beta", a = 1, b = 1), control_vague_prior = list(dist = "beta", a = 1, b = 1)),
               execution = list(n_draws = 2000, credible_level = 0.95), rule = list(threshold = 0, probability = 0.975))
    if (!is.null(refs)) sp$paired_references <- refs
    sp
  }
  nb <- cfg("nb", "NO_BORROW"); nb90 <- c(cfg("nb90", "NO_BORROW"), list(rule = list(probability = 0.9))); pp <- cfg("pp", "PP_FIXED", list(a0 = 0.3, engine = "analytic"))
  f <- tempfile(fileext = ".csv")
  o <- simulate_oc(bin(list(nb, nb90, pp), refs = list("nb90", "nb")), reps_out = f, verbose = FALSE)
  reps <- utils::read.csv(f); p <- split(reps$prob, reps$config_id)
  expect_identical(p$nb, p$nb90)                                       # same data and engine seed: the same posterior
  r <- setNames(o$results, vapply(o$results, `[[`, "", "config_id"))
  expect_equal(r$nb$rejection_rate, mean(p$nb > 0.975)); expect_equal(r$nb90$rejection_rate, mean(p$nb90 > 0.9))
  expect_gt(r$nb90$rejection_rate, r$nb$rejection_rate)
  expect_equal(r$nb90$rule_probability, 0.9); expect_null(r$nb$rule_probability); expect_null(r$pp$rule_probability)
  expect_match(r$nb90$rejection_rule, "> 0.9$"); expect_match(r$nb$rejection_rule, "> 0.975$")
  # the default paired reference (nb) is compared at its own threshold, each configuration at its own
  expect_equal(r$nb90$rejection_diff_vs_reference, mean((p$nb90 > 0.9) - (p$nb > 0.975)))
  # extra references: in the listed order, each side at its own threshold, a configuration against itself gives 0
  expect_identical(vapply(r$pp$paired_differences, `[[`, "", "reference"), c("nb90", "nb"))
  expect_equal(r$pp$paired_differences[[1]]$rejection_diff, mean((p$pp > 0.975) - (p$nb90 > 0.9)))
  expect_equal(r$pp$paired_differences[[2]]$rejection_diff, r$pp$rejection_diff_vs_reference)
  expect_equal(r$pp$paired_differences[[2]]$mse_diff, r$pp$mse_diff_vs_reference)
  expect_equal(r$nb90$paired_differences[[1]]$rejection_diff, 0)
  expect_equal(r$nb$paired_differences[[1]]$rejection_diff, -r$nb90$rejection_diff_vs_reference)
  expect_identical(names(r$pp)[length(r$pp)], "seconds")
  # a configuration without its own rule gives the same result as before, field by field (run time aside)
  o0 <- simulate_oc(bin(list(nb, pp)), verbose = FALSE)
  strip <- function(x) x[setdiff(names(x), c("seconds", "paired_differences"))]
  expect_identical(strip(o0$results[[1]]), strip(r$nb)); expect_identical(strip(o0$results[[2]]), strip(r$pp))
  expect_null(o0$results[[2]]$paired_differences)
  # spec checks
  for (bad in list(list(probability = 1.2), list(probability = 0), list(probability = "0.9"), list(threshold = 0.1)))
    expect_error(simulate_oc(bin(list(nb, c(cfg("x", "NO_BORROW"), list(rule = bad)))), verbose = FALSE), "rule must be")
  expect_error(simulate_oc(bin(list(nb), refs = list("nope")), verbose = FALSE), "paired_references")
})

test_that("spec checks: endpoint, history mode, methods without a continuous engine", {
  expect_error(sim_history_mode(list(history_mode = "sometimes")), "fixed' or 'redraw")
  bad <- sim_cont_spec(list(cfg("x", "NOT_A_METHOD")))                       # every ready method has a continuous engine since stage 3b
  expect_false("NOT_A_METHOD" %in% CONTINUOUS_METHODS)
  expect_error(simulate_oc(bad, verbose = FALSE), "no engine for a continuous endpoint")
  nohist <- sim_cont_spec(list(cfg("nb", "NO_BORROW")), hist = list(list(study_id = "H1", n = 100, mean = 50)))
  expect_error(simulate_oc(nohist, verbose = FALSE), "needs n, mean, sd")
  expect_error(simulate_oc(sim_cont_spec(list(cfg("nb", "NO_BORROW")), current_sd = "guessed"), verbose = FALSE), "current_sd")
})

test_that("summaries: no borrowing gains nothing, a fixed power prior gains exactly sigma^2 a0 sum n_h / s_h^2, paired differences", {
  sp <- sim_cont_spec(list(cfg("nb", "NO_BORROW"), cfg("pp", "PP_FIXED", list(a0 = 0.5, engine = "analytic")), cfg("fp", "FULL_POOL")), reps = 40)
  f <- tempfile(fileext = ".csv")
  out <- simulate_oc(sp, reps_out = f, verbose = FALSE)
  res <- setNames(out$results, vapply(out$results, `[[`, "", "config_id"))
  expect_equal(out$endpoint, "continuous"); expect_equal(out$history_mode, "fixed"); expect_equal(out$reference_config, "nb")
  for (r in res) { expect_equal(r$fitted, 40); expect_equal(r$failed, 0); expect_equal(r$failure_rate_upper95, 1 - 0.05^(1 / 40), tolerance = 1e-12) }
  expect_equal(res$nb$mean_precision_gain, 0, tolerance = 1e-6)
  expect_equal(res$pp$mean_precision_gain, 0.5 * 300, tolerance = 1e-8)
  expect_equal(res$fp$mean_precision_gain, 300, tolerance = 1e-8)
  expect_equal(res$pp$precision_gain_mc_se, 0, tolerance = 1e-6)
  expect_equal(res$fp$mean_borrowed_fraction, 1, tolerance = 1e-8)
  expect_equal(res$nb$rejection_diff_vs_reference, 0); expect_equal(res$nb$mse_diff_vs_reference, 0)
  reps <- utils::read.csv(f)
  nb <- reps[reps$config_id == "nb", ]; fp <- reps[reps$config_id == "fp", ]
  expect_equal(res$fp$rejection_diff_vs_reference, mean((fp$prob > 0.975) - (nb$prob > 0.975)))
  expect_equal(res$nb$rejection_rate, mean(nb$prob > 0.975))
  expect_equal(res$fp$rmse, sqrt(mean(fp$est^2)), tolerance = 1e-6)               # true MD = 0
  # ESS in true-SD patients: the full-pooling prior holds 300 patients whatever the observed current-control sd
  expect_equal(res$fp$mean_prior_ess_sigma, 300, tolerance = 1e-3)
  # no borrowing: the posterior mean of the MD is the difference of the arm means (vague priors), up to draw noise
  d1 <- sim_dataset(sp, sp$seed * 1000 + 1)
  se <- sqrt(d1$current$treatment$sd^2 / 40 + d1$current$control$sd^2 / 20)
  expect_lt(abs(nb$est[1] - (d1$current$treatment$mean - d1$current$control$mean)), 5 * se / sqrt(4000))
})

test_that("the paired reference is the NO_BORROW configuration wherever it sits; undefined metrics get their own denominators", {
  o <- simulate_oc(sim_cont_spec(list(cfg("pp", "PP_FIXED", list(a0 = 0.5, engine = "analytic")), cfg("nb", "NO_BORROW")), reps = 12), verbose = FALSE)
  expect_equal(o$reference_config, "nb")
  expect_equal(o$results[[2]]$rejection_diff_vs_reference, 0)
  v <- matrix(NA_real_, 4, length(SIM_FIELDS), dimnames = list(NULL, SIM_FIELDS))
  v[, "est"] <- c(0.1, -0.1, 0.2, 0); v[, "lo"] <- v[, "est"] - 1; v[, "hi"] <- v[, "est"] + 1; v[, "prob"] <- c(0.99, NA, 0.5, 0.2)
  s <- sim_summarise(cfg("x", "PP_FIXED"), v, 4, 0L, 0L, 1, NA, NA, NULL, list(effect = "mean_difference", true_effect = 0, true_control = 0),
                     list(probability = 0.975, direction = "greater", threshold = 0), "continuous", v)
  expect_equal(s$fitted, 4); expect_equal(s$rejection_rate, 1 / 3); expect_equal(s$metric_n$rejection, 3); expect_equal(s$coverage, 1)
  expect_equal(s$paired_n, 3)
})

test_that("each configuration sees the same data and random numbers whatever the configuration order", {
  a <- cfg("sam", "SAM", list(delta = 5, informative_prior = "pooled_normal")); b <- cfg("pp", "PP_FIXED", list(a0 = 0.25, engine = "analytic"))
  o1 <- simulate_oc(sim_cont_spec(list(a, b), reps = 15), verbose = FALSE)
  o2 <- simulate_oc(sim_cont_spec(list(b, a), reps = 15), verbose = FALSE)
  keep <- c("bias", "rmse", "coverage", "rejection_rate", "mean_interval_width", "mean_weight", "mean_precision_gain", "mean_prior_ess")
  expect_identical(o1$results[[1]][keep], o2$results[[2]][keep])
  expect_identical(o1$results[[2]][keep], o2$results[[1]][keep])
})

test_that("lower is better: the rule tests P(MD < 0) and the effect is signed accordingly", {
  sp <- sim_cont_spec(list(cfg("nb", "NO_BORROW")), reps = 20, direction = "lower_is_better")
  sp$mean_treatment <- sp$mean_control - 8
  out <- simulate_oc(sp, verbose = FALSE)
  expect_equal(out$truth$rule$direction, "less")
  expect_match(out$results[[1]]$rejection_rule, "mean_difference < 0")
  expect_equal(out$results[[1]]$rejection_is, "power")
  expect_gt(out$results[[1]]$rejection_rate, 0.5)                                  # 0.8 SD benefit with n = 20 / 40
})

test_that("fixed history: one MAP fit shared by RMAP configurations; prefit cache is frozen; redraw keeps no cache", {
  bp <- list(mean = "historical_mean")
  rm1 <- cfg("rmap_w0.2", "RMAP", list(robust_weight = 0.2, beta_prior = bp, mcmc = light_mcmc)); rm2 <- cfg("rmap_w0.5", "RMAP", list(robust_weight = 0.5, beta_prior = bp, mcmc = light_mcmc))
  sp <- sim_cont_spec(list(cfg("nb", "NO_BORROW"), rm1, rm2), reps = 6)
  out <- simulate_oc(sp, verbose = FALSE)
  expect_length(out$map_priors, 1)
  expect_equal(out$map_priors[[1]]$fit_seed, (sp$seed * 1000 + 1 + sp$engine_seed_offset) %% 2147483647)
  expect_true(all(vapply(out$results, `[[`, 0, "failed") == 0))
  # prefit: a dedicated seed, the identical prior in a second spec with the same history, a report with a refit
  cache <- sim_prefit_map(list(sp, modifyList(sp, list(scenario_id = "other_drift", mean_control = 47, mean_treatment = 47))), seed = 101)
  expect_length(ls(cache), 1)
  fm <- get(ls(cache), envir = cache)
  expect_equal(fm$fit_seed, 101)
  rep <- sim_map_report(cache, check_seed = 202)
  expect_length(rep, 1)
  expect_equal(rep[[1]]$fit_seed, 101); expect_equal(rep[[1]]$check_seed, 202)
  expect_true(is.finite(rep[[1]]$fit$max_quantile_gap_in_sd) && is.finite(rep[[1]]$refit$map_mean))
  f <- tempfile(fileext = ".rds"); saveRDS(cache, f)
  o_pre <- simulate_oc(sp, map_cache = f, verbose = FALSE)
  expect_equal(o_pre$map_priors[[1]]$fit_seed, 101)
  # exec/map_priors.R lists a cache file's priors exactly as a run given the file reports them; a refit of the same
  # history and settings with another seed has the same cache key but other priors, and the listing tells them apart
  expect_identical(sim_map_priors_file(f), o_pre$map_priors)
  f2 <- tempfile(fileext = ".rds"); saveRDS(sim_prefit_map(list(sp), seed = 303), f2)
  expect_identical(ls(readRDS(f2)), ls(cache))
  expect_false(identical(sim_map_priors_file(f2), o_pre$map_priors))
  expect_true(all(vapply(o_pre$results, `[[`, 0, "failed") == 0))
  # a history the frozen cache does not hold: every RMAP replicate fails with a clear message, nothing is refitted
  other <- sim_cont_spec(list(rm1), reps = 3, hist = list(list(study_id = "H1", n = 50, mean = 50, sd = 10), list(study_id = "H2", n = 60, mean = 51, sd = 10)))
  o_miss <- simulate_oc(other, map_cache = f, verbose = FALSE)
  expect_equal(o_miss$results[[1]]$failed, 3)
  expect_match(o_miss$results[[1]]$first_error, "not in the prefit MAP cache")
  expect_error(simulate_oc(sim_cont_spec(list(rm1), reps = 2, history_mode = "redraw"), map_cache = f, verbose = FALSE), "needs history_mode 'fixed'")
  o_red <- simulate_oc(sim_cont_spec(list(rm1), reps = 2, history_mode = "redraw"), verbose = FALSE)
  expect_null(o_red$map_priors)
  expect_null(getOption("borrowengines.map_cache"))                               # the option is restored
})

test_that("one historical study: the direct prior is recorded among the MAP priors, and a cache without it refuses", {
  one <- list(list(study_id = "H1", n = 100, mean = 50, sd = 10))
  rm1 <- cfg("rmap_w0.2", "RMAP", list(robust_weight = 0.2, beta_prior = list(mean = "historical_mean"), mcmc = light_mcmc))
  sp1 <- sim_cont_spec(list(rm1), reps = 3, hist = one)
  out <- simulate_oc(sp1, verbose = FALSE)
  expect_true(all(vapply(out$results, `[[`, 0, "failed") == 0))
  expect_length(out$map_priors, 1)                                              # its identity enters the run's provenance
  expect_equal(out$map_priors[[1]]$endpoint, "normal_single_study")
  expect_equal(c(out$map_priors[[1]]$par1, out$map_priors[[1]]$par2), c(50, 1))  # N(mean_h, sd_h^2 / n_h)
  expect_equal(out$map_priors[[1]]$components, "normal {weight, mean, sd}")
  # a new prefit holds it (so the grid has a digest), with a report whose "refit" is the same prior
  cache <- sim_prefit_map(list(sp1), seed = 101)
  expect_length(ls(cache), 1)
  rep <- sim_map_report(cache, check_seed = 202)
  expect_equal(rep[[1]]$refit$map_mean, rep[[1]]$fit$map_mean)
  f <- tempfile(fileext = ".rds"); saveRDS(cache, f)
  o_pre <- simulate_oc(sp1, map_cache = f, verbose = FALSE)
  expect_true(all(vapply(o_pre$results, `[[`, 0, "failed") == 0))
  expect_identical(sim_map_priors_file(f), o_pre$map_priors)
  # a frozen cache prefit before RMAP 1.7 holds a MAP prior fitted to the one study under the gMAP key: refused
  old <- new.env(parent = emptyenv())
  hn <- hist_normal(sim_dataset(sp1, 101, "continuous", "fixed"))
  k_old <- list("normal", hn, list(tau_prior = list(dist = "HalfNormal", scale = 5)))
  assign(map_cache_name(k_old), list(map_mix = RBesT::mixnorm(c(1, 50, 5), sigma = 10), cache_key = k_old, fit_seed = 101, max_rhat = 1), envir = old)
  f_old <- tempfile(fileext = ".rds"); saveRDS(old, f_old)
  o_old <- simulate_oc(sp1, map_cache = f_old, verbose = FALSE)
  expect_equal(o_old$results[[1]]$failed, 3)
  expect_match(o_old$results[[1]]$first_error, "prefit the cache again")
})

test_that("binary borrowed patients: 0 without borrowing, a0 sum n_h for a fixed power prior, all or none for test-then-pool", {
  sp <- list(scenario_id = "bp", seed = 17, reps = 40, engine_seed_offset = 1000000, history_mode = "fixed",
             n_treatment = 40, n_control = 20, p_treatment = 0.3, p_control = 0.3,
             historical = list(list(study_id = "H1", n = 100, x = 30), list(study_id = "H2", n = 50, x = 14)),
             configurations = list(cfg("nb", "NO_BORROW"), cfg("pp", "PP_FIXED", list(a0 = 0.1, engine = "analytic")),
                                   cfg("ttp0", "TEST_THEN_POOL", list(alpha_test = 0)), cfg("ttp1", "TEST_THEN_POOL", list(alpha_test = 1)),
                                   cfg("sam", "SAM", list(delta = 0.1)), cfg("disc", "DISCOUNT_PRIOR", list(alpha_max = 0.5))),
             estimand = list(quantities = list("p_control", "p_treatment", "risk_difference"),
                             treatment_prior = list(dist = "beta", a = 1, b = 1), control_vague_prior = list(dist = "beta", a = 1, b = 1)),
             execution = list(n_draws = 2000, credible_level = 0.95), rule = list(threshold = 0, probability = 0.975))
  f <- tempfile(fileext = ".csv")
  o <- simulate_oc(sp, reps_out = f, verbose = FALSE)
  r <- setNames(o$results, vapply(o$results, `[[`, "", "config_id"))
  expect_equal(r$nb$mean_borrowed_patients, 0, tolerance = 1e-8)
  expect_equal(r$pp$mean_borrowed_patients, 15, tolerance = 1e-8)                 # a0 x 150 historical patients, every replicate
  expect_equal(r$pp$borrowed_patients_mc_se, 0, tolerance = 1e-6)
  expect_equal(r$ttp0$mean_borrowed_patients, 150, tolerance = 1e-8)              # alpha 0 always pools: no posterior SD, read
  expect_equal(r$ttp1$mean_borrowed_patients, 0, tolerance = 1e-8)                # through the effective prior; alpha 1 never pools
  reps <- utils::read.csv(f)
  for (id in c("sam", "disc", "nb")) {                                             # the moment identity, replicate by replicate
    s <- reps[reps$config_id == id, ]
    expect_equal(s$borrowed, s$ctl * (1 - s$ctl) / s$ctl_sd^2 - 1 - 22, tolerance = 1e-5)
    expect_equal(r[[id]]$mean_borrowed_patients, mean(s$borrowed), tolerance = 1e-6)
  }
  # the discount prior's posterior is Beta(1 + alpha y0 + x, ...): borrowed = alpha x 150 exactly, alpha in [0, 0.5]
  d <- reps[reps$config_id == "disc", ]
  expect_true(all(d$borrowed >= -1e-6 & d$borrowed <= 75 + 1e-6))
  expect_null(r$nb$metric_n)                                                       # defined in every fitted replicate
  # no posterior SD and no usable effective prior: NA for that replicate, not an error
  c0 <- list(estimate = 0.3, se = 0.1)
  d1 <- sim_dataset(sp, 1)
  expect_true(is.na(sim_borrowed_patients(list(borrowing = list(control_prior_mixture = list(list(weight = 0, a = 1, b = 1)))), c0, d1, 2)))
  expect_true(is.na(sim_borrowed_patients(list(borrowing = list()), c0, d1, 2)))
  # binary only: a continuous result does not carry it, and its other fields are as before
  oc <- simulate_oc(sim_cont_spec(list(cfg("nb", "NO_BORROW")), reps = 3), verbose = FALSE)
  expect_null(oc$results[[1]]$mean_borrowed_patients); expect_null(oc$results[[1]]$borrowed_patients_mc_se)
})
