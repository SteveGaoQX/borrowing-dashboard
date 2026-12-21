skip_if_not_installed("BayesPPD")

test_that("BayesPPD fixed-a0 engine matches the closed form exactly", {
  d <- example_dataset(); est <- example_estimand(); ex <- example_execution()
  for (a0 in c(0, 0.3, 1)) {
    ref <- engine_pp_fixed_analytic(d, list(a0 = a0), est, ex)
    pkg <- engine_pp_fixed_bayesppd(d, list(a0 = a0), est, ex)
    expect_equal(pkg$estimates$p_control$mean, ref$estimates$p_control$mean, tolerance = 1e-10)
    expect_equal(pkg$estimates$p_control$interval, ref$estimates$p_control$interval, tolerance = 1e-10)
    expect_equal(pkg$borrowing$prior_ess[[1]]$value, ref$borrowing$prior_ess[[1]]$value, tolerance = 1e-10)
  }
})

test_that("BayesPPD and NPP random-a0 samplers agree with the quadrature reference for one historical study", {
  skip_if_not_installed("NPP")
  d <- example_dataset(hist = list(list(study_id = "H1", arm = "control", n = 150, x = 40)), xc = 9, nc = 30)
  est <- example_estimand(); ex <- example_execution(seed = 11, n_draws = 40000)
  ref <- engine_npp_quadrature(d, list(), est, ex)
  bp <- engine_npp_bayesppd(d, list(mcmc = list(n_iter = 40000, burnin = 4000)), est, ex)
  np <- engine_npp_npp(d, list(mcmc = list(n_iter = 40000, burnin = 4000)), est, ex)
  # tolerance: ~4 Monte Carlo standard errors of a mean of 40000 autocorrelated draws; generous but prespecified
  tol_p <- 0.01; tol_a0 <- 0.03
  expect_equal(bp$estimates$p_control$mean, ref$estimates$p_control$mean, tolerance = tol_p / ref$estimates$p_control$mean)
  expect_equal(np$estimates$p_control$mean, ref$estimates$p_control$mean, tolerance = tol_p / ref$estimates$p_control$mean)
  expect_lt(abs(bp$borrowing$weight$value - ref$borrowing$weight$value), tol_a0)
  expect_lt(abs(np$borrowing$weight$value - ref$borrowing$weight$value), tol_a0)
})

test_that("rMAP engine runs, labels ESS definitions, and robust weight updates under conflict", {
  skip_if_not_installed("RBesT")
  est <- example_estimand(); ex <- example_execution(seed = 5, n_draws = 20000)
  hist3 <- list(list(study_id = "H1", arm = "control", n = 100, x = 30), list(study_id = "H2", arm = "control", n = 80, x = 22),
                list(study_id = "H3", arm = "control", n = 120, x = 38))
  conc <- example_dataset(hist = hist3, xc = 9, nc = 30)
  conf <- example_dataset(hist = hist3, xc = 24, nc = 30)
  p <- list(robust_weight = 0.2, mcmc = list(chains = 2, iter = 3000, warmup = 1000))
  r_conc <- engine_rmap_rbest(conc, p, est, ex)
  r_conf <- engine_rmap_rbest(conf, p, est, ex)
  expect_setequal(vapply(r_conc$borrowing$prior_ess, `[[`, character(1), "definition"), c("elir", "moment", "morita"))
  expect_equal(r_conc$borrowing$weight$definition, "rmap_prespecified_informative_weight")
  expect_gt(r_conc$borrowing$conflict_diagnostics$posterior_informative_weight, r_conf$borrowing$conflict_diagnostics$posterior_informative_weight)
  expect_true(abs(sum(vapply(r_conc$borrowing$control_prior_mixture, `[[`, numeric(1), "weight")) - 1) < 1e-8)
})

test_that("rMAP with one historical study uses the study directly, not a MAP prior (RMAP 1.7)", {
  skip_if_not_installed("RBesT")
  # binary: informative component Beta(1 + x_h, 1 + n_h - x_h), robustified with Beta(1, 1); exact conjugate posterior
  ds <- example_dataset(hist = list(list(study_id = "H1", arm = "control", n = 100, x = 30)), xc = 9, nc = 30)
  r <- engine_rmap_rbest(ds, list(robust_weight = 0.2), example_estimand(), example_execution(seed = 5, n_draws = 20000))
  mix <- r$borrowing$control_prior_mixture
  expect_equal(c(mix[[1]]$weight, mix[[1]]$a, mix[[1]]$b), c(0.8, 31, 71))
  expect_equal(c(mix[[2]]$weight, mix[[2]]$a, mix[[2]]$b), c(0.2, 1, 1))
  post <- RBesT::postmix(RBesT::mixbeta(c(0.8, 31, 71), c(0.2, 1, 1)), r = 9, n = 30)
  expect_equal(r$borrowing$conflict_diagnostics$posterior_informative_weight, unname(post[1, 1]), tolerance = 1e-10)
  expect_match(r$borrowing$prior_description, "one historical study used directly.*not a MAP prior")
  expect_true(any(grepl("not a MAP prior", r$warnings)))
  expect_gt(r$borrowing$conflict_diagnostics$map_ess[[1]]$value, 100)   # ~102 patients, not the ~9 a one-study gMAP gives
  # continuous: N(mean_h, sd_h^2 / n_h) with sigma = sd_h; the intercept prior is not used
  dc <- cont_dataset(hist = list(list(study_id = "H1", arm = "control", n = 100, mean = 10, sd = 4)))
  rc <- engine_rmap_rbest(dc, list(robust_weight = 0.2, beta_prior = list(mean = "historical_mean")), cont_estimand(), list(seed = 3, n_draws = 20000))
  m1 <- rc$borrowing$control_prior_mixture[[1]]
  expect_equal(c(m1$weight, m1$mean, m1$sd), c(0.8, 10, 0.4))
  expect_equal(rc$borrowing$conflict_diagnostics$sigma_historical, 4)
  expect_match(rc$borrowing$prior_description, "one historical study used directly.*beta_prior is not used")
})

test_that("rMAP robust component follows robust_mean by the RBesT rule, Beta(2m, 2(1 - m))", {
  skip_if_not_installed("RBesT")
  map <- RBesT::mixbeta(c(0.6, 20, 60), c(0.4, 5, 12))
  for (m in c(0.5, 0.3, 0.9)) {
    rob <- rmap_robustify(map, 0.2, m)
    expect_equal(rob, RBesT::robustify(map, weight = 0.2, mean = m))
    expect_equal(unname(rob[, ncol(rob)]), c(0.2, 2 * m, 2 * (1 - m)))
    expect_equal(unname(rob[1, 1:2]), 0.8 * c(0.6, 0.4))
  }
  expect_identical(rmap_robustify(map, 0, 0.3), map)   # robust_weight 0 = plain MAP
  # ELIR ESS is undefined for a Beta parameter below 1, which the rule gives for every mean other than 0.5
  expect_error(RBesT::ess(rmap_robustify(map, 0.2, 0.3), method = "elir"), "less than 1")
  expect_error(rmap_check_robust_component(0.2, 0.3), "Beta\\(0.6, 1.4\\).*ELIR")
  expect_error(rmap_check_robust_component(0.2, 0.7), "ELIR")
  expect_true(rmap_check_robust_component(0.2, 0.5))
  expect_true(rmap_check_robust_component(0, 0.3))      # no robust component, nothing to check
  # called directly (no register check), a robust weight outside [0, 1] is refused before any MCMC
  for (bad in list(-0.1, 1.5, NA_real_, "0.2"))
    expect_error(engine_rmap_rbest(example_dataset(), list(robust_weight = bad), example_estimand(), example_execution()), "robust_weight must lie in")
})

test_that("MAP settings whose defaults changed are filled before the cache key; keys that pin the old ones still find them", {
  expect_equal(map_with_defaults(list())[c("tau_prior", "n_components")], list(tau_prior = list(dist = "HalfNormal", scale = 1), n_components = 4L))
  expect_equal(map_with_defaults(list(), tau_scale = 0.5, n_components = 3L)$tau_prior$scale, 0.5)
  given <- list(tau_prior = list(dist = "HalfNormal", scale = 0.25), n_components = 2L)
  expect_identical(map_with_defaults(given)[names(given)], given)                  # explicit values are never replaced
  expect_null(map_with_defaults(list(), tau_scale = NULL)$tau_prior)              # continuous: tau default unchanged
  # a frozen cache made before RMAP 1.3 / 1.4 stored an omitted setting as NULL; it must not answer for the new defaults
  hc <- hist_counts(example_dataset()); keys <- c("tau_prior", "n_components", "mcmc", "beta_prior_sd")
  cache <- new.env(); cache$.frozen <- TRUE
  old_key <- paste(deparse(list("binomial", hc, map_settings(list(), keys)), control = c("keepNA", "keepInteger", "niceNames", "showAttributes", "digits17")), collapse = "")
  assign(old_key, list(stale = TRUE), envir = cache)
  old <- options(borrowengines.map_cache = cache); on.exit(options(old))
  expect_error(fit_map_mixture(hc, list(), list(seed = 1)), "not in the prefit MAP cache")
  # but a key that asks for exactly the old defaults (the benchmarks pin them) is answered by that entry
  pinned <- list(tau_prior = list(dist = "HalfNormal", scale = 0.5), n_components = 3L)
  expect_true(fit_map_mixture(hc, pinned, list(seed = 1))$stale)
  expect_true(fit_map_mixture(hc, list(tau_prior = list(dist = "HalfNormal", scale = 0.5), n_components = 3), list(seed = 1))$stale)
  expect_true(fit_map_mixture(hc, list(tau_prior = list(scale = 0.5), n_components = 3L), list(seed = 1))$stale)   # dist implied
  assign(old_key, list(tau_prior = list(dist = "HalfNormal", scale = 1)), envir = cache)                              # fitted with another tau
  expect_error(fit_map_mixture(hc, pinned, list(seed = 1)), "not in the prefit MAP cache")
  assign(old_key, list(stale = TRUE), envir = cache)
  expect_error(fit_map_mixture(hc, list(tau_prior = list(dist = "HalfNormal", scale = 0.5), n_components = 4L), list(seed = 1)), "not in the prefit MAP cache")
  expect_error(fit_map_mixture(hc, list(tau_prior = list(dist = "HalfNormal", scale = 1), n_components = 3L), list(seed = 1)), "not in the prefit MAP cache")
  # an entry stored with the tau prior written out and n_components NULL (the Track S pilot's prefit file)
  part <- map_settings(list(tau_prior = list(dist = "HalfNormal", scale = 0.5)), keys)
  assign(paste(deparse(list("binomial", hc, part), control = c("keepNA", "keepInteger", "niceNames", "showAttributes", "digits17")), collapse = ""),
         list(pilot = TRUE), envir = cache)
  expect_true(fit_map_mixture(hc, pinned, list(seed = 1))$pilot)
  # the caller leaves dist implied while the entry wrote it out (only n_components omitted): found, not refitted
  expect_true(fit_map_mixture(hc, list(tau_prior = list(scale = 0.5), n_components = 3L), list(seed = 1))$pilot)
  # and the other way round: an entry with dist implied answers a key with it written out
  rm(list = ls(cache), envir = cache)
  imp <- map_settings(list(tau_prior = list(scale = 0.5)), keys)
  assign(paste(deparse(list("binomial", hc, imp), control = c("keepNA", "keepInteger", "niceNames", "showAttributes", "digits17")), collapse = ""),
         list(implied = TRUE), envir = cache)
  expect_true(fit_map_mixture(hc, pinned, list(seed = 1))$implied)
  # an entry with scale written before dist
  rm(list = ls(cache), envir = cache)
  rev <- map_settings(list(tau_prior = list(scale = 0.5, dist = "HalfNormal"), n_components = 3L), keys)
  assign(paste(deparse(list("binomial", hc, rev), control = c("keepNA", "keepInteger", "niceNames", "showAttributes", "digits17")), collapse = ""),
         list(reversed = TRUE), envir = cache)
  expect_true(fit_map_mixture(hc, list(tau_prior = list(scale = 0.5), n_components = 3L), list(seed = 1))$reversed)
  expect_true(fit_map_mixture(hc, pinned, list(seed = 1))$reversed)
  # continuous: only n_components had an old default in the key; a NULL tau prior stays as it is, a written-out one is
  # also tried with dist implied
  expect_length(map_legacy_keys(list("normal", hc, list(tau_prior = NULL, n_components = 3L))), 1)
  expect_length(map_legacy_keys(list("normal", hc, list(tau_prior = list(dist = "HalfNormal", scale = 0.5), n_components = 4L))), 2)
  expect_length(map_legacy_keys(list("normal", hc, list(tau_prior = list(dist = "HalfCauchy", scale = 0.5), n_components = 4L))), 0)
  # continuous intercept prior: {mean: 0, sd: "wide"} is what a NULL meant before RMAP 1.6; any other prior has no alias
  wide <- map_legacy_keys(list("normal", hc, list(tau_prior = NULL, beta_prior = list(mean = 0, sd = "wide"), n_components = 4L)))
  expect_length(wide, 3); expect_null(wide[[2]][[3]]$beta_prior); expect_identical(wide[[3]][[3]]$beta_prior, list()); expect_true("beta_prior" %in% names(wide[[2]][[3]]))
  expect_silent(nohm <- map_legacy_keys(list("normal", hc, list(tau_prior = NULL, beta_prior = list(mean = "historical_mean", sd = "wide"), n_components = 4L))))
  expect_length(nohm, 0)
  # a mean-only prior before 1.6 had sd 100 sigma_h: {mean: -40, sd: "wide"} finds it
  m40 <- map_legacy_keys(list("normal", hc, list(tau_prior = NULL, beta_prior = list(mean = -40, sd = "wide"), n_components = 4L)))
  expect_length(m40, 1); expect_identical(m40[[1]][[3]]$beta_prior, list(mean = -40))
  # {mean: 0, sd: 88} finds an entry written {sd: 88}; a non-zero centre has no such alias
  s88 <- map_legacy_keys(list("normal", hc, list(tau_prior = NULL, beta_prior = list(mean = 0, sd = 88), n_components = 4L)))
  expect_length(s88, 1); expect_identical(s88[[1]][[3]]$beta_prior, list(sd = 88))
  expect_length(map_legacy_keys(list("normal", hc, list(tau_prior = NULL, beta_prior = list(mean = 5, sd = 88), n_components = 4L))), 0)
})

test_that("an old prefit entry is checked against a refit with its own settings, not today's defaults", {
  # sim_map_report() refits each entry with another seed; a NULL setting meant the default of its time
  expect_equal(map_settings_as_fitted("binomial", list(tau_prior = NULL, n_components = NULL, mcmc = NULL)),
               list(tau_prior = list(dist = "HalfNormal", scale = 0.5), n_components = 3L, mcmc = NULL))
  expect_equal(map_settings_as_fitted("normal", list(tau_prior = NULL, beta_prior = NULL, n_components = NULL)),
               list(tau_prior = NULL, beta_prior = NULL, n_components = 3L))
  # a binary fit that recorded its tau prior is refitted with that one
  expect_equal(map_settings_as_fitted("binomial", list(tau_prior = NULL, n_components = 3L), list(dist = "HalfNormal", scale = 1))$tau_prior,
               list(dist = "HalfNormal", scale = 1))
  now <- list(tau_prior = list(dist = "HalfNormal", scale = 1), n_components = 4L)
  expect_identical(map_settings_as_fitted("binomial", now), now)
})

test_that("SAM weight falls under conflict and the engine reproduces SAMprior::SAM_weight", {
  skip_if_not_installed("SAMprior")
  est <- example_estimand(); ex <- example_execution()
  h <- list(list(study_id = "H1", arm = "control", n = 100, x = 40))
  conc <- example_dataset(hist = h, xc = 12, nc = 30)   # 40% vs 40%
  conf <- example_dataset(hist = h, xc = 3, nc = 30)    # 10% vs 40%
  s_conc <- engine_sam_samprior(conc, list(delta = 0.15), est, ex)
  s_conf <- engine_sam_samprior(conf, list(delta = 0.15), est, ex)
  expect_gt(s_conc$borrowing$weight$value, s_conf$borrowing$weight$value)
  expect_lt(s_conf$borrowing$weight$value, 0.1)
  w_direct <- suppressMessages(SAMprior::SAM_weight(if.prior = RBesT::mixbeta(c(1, 41, 61)), delta = 0.15, n = 30, r = 12))
  expect_equal(s_conc$borrowing$weight$value, unname(w_direct), tolerance = 1e-10)
  expect_error(engine_sam_samprior(conc, list(), est, ex), "delta")
})

test_that("binary SAM prior odds (SAM 1.3): odds 1 is the LRT weight unchanged, other odds give w = 1 / (1 + R / odds)", {
  skip_if_not_installed("SAMprior")
  est <- example_estimand(); ex <- example_execution()
  h <- list(list(study_id = "H1", arm = "control", n = 100, x = 40))
  d <- example_dataset(hist = h, xc = 9, nc = 30)
  base <- engine_sam_samprior(d, list(delta = 0.15), est, ex)
  one <- engine_sam_samprior(d, list(delta = 0.15, prior_odds = 1), est, ex)
  expect_identical(one$borrowing$weight$value, base$borrowing$weight$value)          # odds 1 = the LRT weight, bit for bit
  expect_identical(one$decision_probabilities, base$decision_probabilities)
  expect_equal(base$borrowing$conflict_diagnostics$method, "LRT")
  R <- base$borrowing$conflict_diagnostics$likelihood_ratio_R
  # closed form of the LRT (SAMprior::SAM_weight.betaMix) with theta_h = the pooled Beta(41, 61) mean
  th <- 41 / 102
  R_cf <- max(dbinom(9, 30, min(th + 0.15, 0.99)), dbinom(9, 30, max(th - 0.15, 0.01))) / dbinom(9, 30, th)
  expect_equal(R, R_cf, tolerance = 1e-12)
  for (q in c(0.3, 0.1, 0.01, 3)) {
    s <- engine_sam_samprior(d, list(delta = 0.15, prior_odds = q), est, ex)
    expect_equal(s$borrowing$weight$value, 1 / (1 + R / q), tolerance = 1e-12)
    w_pkg <- suppressMessages(SAMprior::SAM_weight(if.prior = RBesT::mixbeta(c(1, 41, 61)), delta = 0.15, n = 30, r = 9, method.w = "PPR", prior.odds = q))
    expect_equal(s$borrowing$weight$value, unname(w_pkg), tolerance = 1e-12)
    expect_equal(s$borrowing$conflict_diagnostics$method, "PPR"); expect_equal(s$borrowing$conflict_diagnostics$prior_odds, q)
  }
  # as delta -> 0 the LRT weight tends to 1/2, the PPR weight to odds / (1 + odds)
  tiny <- engine_sam_samprior(d, list(delta = 1e-6, prior_odds = 0.1), est, ex)
  expect_equal(tiny$borrowing$weight$value, 0.1 / 1.1, tolerance = 1e-4)   # R - 1 is of order 1e-5 at delta = 1e-6
  for (bad in list(0, -1, c(1, 2), Inf)) expect_error(engine_sam_samprior(d, list(delta = 0.15, prior_odds = bad), est, ex), "prior_odds")
})

test_that("SAM 2.0: two or more historical studies use the MAP prior by default, the SAMprior binary vignette's fit", {
  skip_if_not_installed("SAMprior"); skip_if_not_installed("RBesT")
  # the SAMprior binary vignette (Example_binary.Rmd): ASAS20, 9 historical studies, gMAP with tau ~ HalfNormal(1),
  # beta.prior 2, automixfit; current control 10 of 35, delta 0.2
  n <- c(6, 122, 104, 23, 153, 117, 76, 74, 87); r <- c(1, 35, 31, 10, 56, 55, 28, 21, 35)
  h <- lapply(seq_along(n), function(i) list(study_id = paste0("S", i), arm = "control", n = n[i], x = r[i]))
  d <- example_dataset(hist = h, xc = 10, nc = 35)
  est <- example_estimand(); ex <- example_execution(seed = 22)
  s <- engine_sam_samprior(d, list(delta = 0.2), est, ex)
  expect_match(s$borrowing$conflict_diagnostics$informative_prior, "^MAP prior from 9 historical studies .*HalfNormal\\(1\\)")
  # the same pipeline by hand: gMAP as the vignette (and the engine's sampler settings, same seed), automixfit, SAM_weight
  set.seed(22)
  fit <- suppressWarnings(RBesT::gMAP(cbind(r, n - r) ~ 1 | study, data = data.frame(study = factor(paste0("S", seq_along(n))), r = r, n = n),
                                      family = binomial, tau.dist = "HalfNormal", tau.prior = 1, beta.prior = 2,
                                      chains = 4L, iter = 6000L, warmup = 2000L))
  mix <- RBesT::automixfit(fit, Nc = 1:4)
  w_pkg <- unname(as.numeric(suppressMessages(SAMprior::SAM_weight(if.prior = mix, delta = 0.2, n = 35, r = 10))))
  expect_equal(s$borrowing$weight$value, w_pkg, tolerance = 1e-10)
  expect_equal(s$borrowing$conflict_diagnostics$n_components, ncol(mix))
  # pooled on request; one study is the paper's Beta from the study whatever is asked (with a warning for map)
  p <- engine_sam_samprior(d, list(delta = 0.2, informative_prior = "pooled_beta"), est, ex)
  expect_match(p$borrowing$conflict_diagnostics$informative_prior, sprintf("^pooled historical Beta\\(%g, %g\\)", 1 + sum(r), 1 + sum(n - r)))
  one <- example_dataset(hist = h[2], xc = 10, nc = 35)
  o <- engine_sam_samprior(one, list(delta = 0.2), est, ex)
  expect_match(o$borrowing$conflict_diagnostics$informative_prior, "^historical Beta\\(36, 88\\)")
  expect_length(o$warnings, 0)
  om <- engine_sam_samprior(one, list(delta = 0.2, informative_prior = "map"), est, ex)
  expect_identical(om$borrowing$weight$value, o$borrowing$weight$value)
  expect_match(om$warnings, "one historical study")
  # two studies: the MAP prior with the warning that tau rests on its prior
  two <- example_dataset(hist = h[2:3], xc = 10, nc = 35)
  expect_match(engine_sam_samprior(two, list(delta = 0.2, mcmc = list(chains = 2, iter = 2000, warmup = 1000)), est, ex)$warnings,
               "only 2 historical studies", all = FALSE)
})
