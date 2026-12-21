# EB-rMAP (39_engine_eb_rmap.R): the weight is the authors' EBrmap EB_rMAP() / wEB() result, called directly here on the
# same MAP prior; one historical study uses the study itself; the fallback w_EB = 1 when no weight reaches gamma; the
# continuous engine uses the data SD sigma and the authors' vignette settings (Crohn data).

eb_bin_ds <- function(hist, xc, nc = 50, xt = 30, nt = 60)
  list(schema_version = "0.1", dataset_id = "eb", endpoint = list(type = "binary", name = "response"),
       current = list(control = list(n = nc, x = xc), treatment = list(n = nt, x = xt)), historical = hist)
eb_bin_est <- list(primary = "risk_difference", control_vague_prior = list(a = 1, b = 1), treatment_prior = list(a = 1, b = 1), credible_level = 0.95)
eb_h3 <- list(list(study_id = "H1", arm = "control", n = 100, x = 30), list(study_id = "H2", arm = "control", n = 120, x = 40),
              list(study_id = "H3", arm = "control", n = 90, x = 25))

test_that("binary EB-rMAP equals the authors' EB_rMAP / wEB on the same MAP prior, and the update is RBesT postmix", {
  skip_if_not_installed("RBesT")
  ex <- list(seed = 11, n_draws = 4000)
  fm <- fit_map_mixture(hist_counts(eb_bin_ds(eb_h3, 15)), list(), ex)
  ev <- eb_rmap_env()
  tab <- ev$EB_rMAP(fm$map_mix, RBesT::mixbeta(c(1, 1, 1)), ppp_cut = 0.8, n = 50)   # automixfit result: the authors' input as is
  for (xc in c(15, 22, 30)) {
    r <- engine_eb_rmap(eb_bin_ds(eb_h3, xc), list(), eb_bin_est, ex)
    w <- ev$wEB(tab, xc)
    cd <- r$borrowing$conflict_diagnostics
    expect_equal(cd$w_eb, w)
    expect_equal(r$borrowing$weight$value, 1 - w)
    expect_equal(r$borrowing$weight$definition, "eb_rmap_informative_weight")
    expect_equal(cd$gamma, 0.8)
    prior <- if (w > 0) RBesT::robustify(fm$map_mix, weight = w, mean = 0.5, n = 1) else fm$map_mix
    post <- RBesT::postmix(prior, r = xc, n = 50)
    expect_equal(r$estimates$p_control$mean, sum(post[1, ] * post[2, ] / (post[2, ] + post[3, ])), tolerance = 1e-10)
  }
  # 15/50 sits on the history (about 30%): all borrowed; 30/50 conflicts so strongly that even the vague part alone has
  # ppp below 0.8 (Beta(1, 1) predictive: 2 * (1 - 31/51) = 0.78), so the authors' fallback w_EB = 1 applies
  expect_equal(engine_eb_rmap(eb_bin_ds(eb_h3, 15), list(), eb_bin_est, ex)$borrowing$conflict_diagnostics$w_eb, 0)
  r30 <- engine_eb_rmap(eb_bin_ds(eb_h3, 30), list(), eb_bin_est, ex)
  expect_equal(r30$borrowing$conflict_diagnostics$w_eb, 1)
  expect_true(is.na(r30$borrowing$conflict_diagnostics$ppp))
  expect_false(r30$borrowing$conflict_diagnostics$gamma_reached)
  expect_match(r30$warnings, "w_EB = 1", all = FALSE)
  # a lower gamma accepts more borrowing: the vague weight never increases as gamma falls
  ws <- vapply(c(0.9, 0.8, 0.5), function(g) engine_eb_rmap(eb_bin_ds(eb_h3, 22), list(gamma = g), eb_bin_est, ex)$borrowing$conflict_diagnostics$w_eb, 0)
  expect_true(all(diff(ws) <= 0))
})

test_that("binary EB-rMAP with one historical study uses the study's Beta, as the WOW scripts do", {
  skip_if_not_installed("RBesT")
  h1 <- eb_h3[1]
  ev <- eb_rmap_env()
  study <- RBesT::mixbeta(c(1, 31, 71))
  tab <- ev$EB_rMAP(eb_rmap_classed(study, "beta"), RBesT::mixbeta(c(1, 1, 1)), ppp_cut = 0.8, n = 50)
  for (xc in c(15, 24)) {
    r <- engine_eb_rmap(eb_bin_ds(h1, xc), list(), eb_bin_est, list(seed = 3, n_draws = 4000))
    expect_equal(r$borrowing$conflict_diagnostics$w_eb, ev$wEB(tab, xc))
    expect_match(r$borrowing$prior_description, "Beta(1 + 30, 1 + 100 - 30)", fixed = TRUE)
    expect_match(r$warnings, "one historical study", all = FALSE)
    expect_match(r$engine$`function`, "one historical study used directly, no chain-based fit", fixed = TRUE)
    expect_false(grepl("gMAP", r$engine$`function`, fixed = TRUE))            # Studio would read gMAP as MCMC
    expect_false("max_rhat" %in% names(r$borrowing$conflict_diagnostics))    # and an R-hat field, even empty, too
  }
  # the weight at the observed count equals the authors' EB_rMAP table at every count 0..n
  map3 <- fit_map_mixture(hist_counts(eb_bin_ds(eb_h3, 15)), list(), list(seed = 3))$map_mix
  for (mm in list(eb_rmap_classed(study, "beta"), map3)) {
    full <- ev$EB_rMAP(mm, RBesT::mixbeta(c(1, 1, 1)), ppp_cut = 0.8, n = 30)
    pt <- lapply(0:30, function(y) eb_rmap_weight_binary(mm, RBesT::mixbeta(c(1, 1, 1)), 0.8, 30, y))
    expect_equal(vapply(pt, `[[`, 0, "w"), full$wdt$w_eb)
    expect_equal(vapply(pt, `[[`, 0, "ppp"), suppressWarnings(as.numeric(full$wdt$ppp_eb)))
  }
  expect_error(engine_eb_rmap(eb_bin_ds(h1, 15), list(gamma = 1), eb_bin_est, list(seed = 3)), "gamma")
  expect_error(engine_eb_rmap(eb_bin_ds(list(), 15), list(), eb_bin_est, list(seed = 3)), "at least one historical study")
})

test_that("continuous EB-rMAP: the authors' vignette settings (Crohn data), sigma = the data SD, weight at the observed mean", {
  skip_if_not_installed("RBesT")
  ds <- example_json("rbest_crohn")
  seed <- 712
  params <- list(tau_prior = list(dist = "HalfNormal", scale = CROHN_SIGMA / 2), beta_prior = list(mean = 0, sd = CROHN_SIGMA),
                 robust_mean = -50, n_components = 4, sigma = CROHN_SIGMA)
  r <- run_configuration(cont_env("EB_RMAP", params, crohn_rules, crohn_estimand(), seed = seed), ds)
  expect_equal(r$status, "ok")
  cd <- r$borrowing$conflict_diagnostics
  expect_equal(cd$gamma, 0.85)            # the paper's continuous value
  expect_equal(c(cd$sigma, cd$sigma_source), c(CROHN_SIGMA, "analyst"))
  # the vignette's pipeline on the same MAP prior: sigma(map) <- sigma, vague N(-50, sigma^2), EB_rMAP on a grid, wEB
  hn <- hist_normal(ds); cc <- arm_normal(ds$current$control)
  fm <- fit_map_mixture_normal(hn, params, list(seed = seed))
  map <- fm$map_mix; RBesT::sigma(map) <- CROHN_SIGMA
  vague <- RBesT::mixnorm(c(1, -50, 1), sigma = CROHN_SIGMA, param = "mn")
  ev <- eb_rmap_env()
  point <- ev$EB_rMAP(map, vague, ppp_cut = 0.85, n = cc$n, y_range = c(cc$mean, cc$mean), nbreak = 1)
  expect_equal(cd$w_eb, ev$wEB(point, cc$mean))
  grid <- ev$EB_rMAP(map, vague, ppp_cut = 0.85, n = cc$n, y_range = c(-80, -20), nbreak = 601)   # 0.1 apart
  expect_lte(abs(cd$w_eb - ev$wEB(grid, cc$mean)), 0.01)
  w <- cd$w_eb
  post <- RBesT::postmix(RBesT::robustify(map, weight = w, mean = -50, n = 1, sigma = CROHN_SIGMA), m = cc$mean, se = CROHN_SIGMA / sqrt(cc$n))
  expect_equal(r$estimates$mean_control$mean, sum(post[1, ] * post[2, ]), tolerance = 1e-8)
  # sigma defaults to the current control's sample SD
  p2 <- params; p2$sigma <- NULL
  r2 <- run_configuration(cont_env("EB_RMAP", p2, crohn_rules, crohn_estimand(), seed = seed), ds)
  expect_equal(r2$status, "ok")
  expect_equal(c(r2$borrowing$conflict_diagnostics$sigma, r2$borrowing$conflict_diagnostics$sigma_source), c(cc$sd, "current_control_sd"))
  # several historical studies need the intercept prior's centre, as robust MAP does
  p3 <- params; p3$beta_prior <- NULL
  expect_equal(run_configuration(cont_env("EB_RMAP", p3, crohn_rules, crohn_estimand(), seed = seed), ds)$status, "failed")
})

test_that("continuous EB-rMAP with one historical study uses the study itself and needs no intercept prior", {
  skip_if_not_installed("RBesT")
  # MAP part N(10, 0.4^2); predictive SD of the control mean sqrt(0.4^2 + 4.2^2 / 30) = 0.865. With gamma = 0.85 the
  # MAP part alone passes only when the current mean is within 0.19 predictive SDs of 10 (ppp >= 0.85):
  # 10.05 is (all borrowed); 10.4 is not (ppp 0.64), and the vague weight rises until ppp reaches 0.85
  ds <- cont_dataset(hist = list(list(study_id = "H1", arm = "control", n = 100, mean = 10, sd = 4)), ctl = list(n = 30, mean = 10.05, sd = 4.2))
  r <- run_configuration(cont_env("EB_RMAP"), ds)
  expect_equal(r$status, "ok")
  expect_equal(r$borrowing$conflict_diagnostics$w_eb, 0)
  near <- cont_dataset(hist = list(list(study_id = "H1", arm = "control", n = 100, mean = 10, sd = 4)), ctl = list(n = 30, mean = 10.4, sd = 4.2))
  rn <- run_configuration(cont_env("EB_RMAP"), near)
  expect_gt(rn$borrowing$conflict_diagnostics$w_eb, 0)
  expect_gte(rn$borrowing$conflict_diagnostics$ppp, 0.85)
  expect_match(r$borrowing$prior_description, "one historical study used directly", fixed = TRUE)
  far <- cont_dataset(hist = list(list(study_id = "H1", arm = "control", n = 100, mean = 10, sd = 4)), ctl = list(n = 30, mean = 13, sd = 4.2))
  rf <- run_configuration(cont_env("EB_RMAP"), far)
  expect_gt(rf$borrowing$conflict_diagnostics$w_eb, 0.5)
  expect_false("max_rhat" %in% names(r$borrowing$conflict_diagnostics))   # one study: no MCMC, so no R-hat field
  expect_false(grepl("gMAP", r$engine$`function`, fixed = TRUE))
  # no weight reaches gamma: w_EB = 1, but the vague part is centred on the historical mean, so it is not "no borrowing"
  gone <- cont_dataset(hist = list(list(study_id = "H1", arm = "control", n = 100, mean = 10, sd = 4)), ctl = list(n = 30, mean = 40, sd = 4.2))
  rg <- run_configuration(cont_env("EB_RMAP"), gone)
  expect_equal(rg$borrowing$conflict_diagnostics$w_eb, 1)
  wg <- unlist(rg$warnings)
  expect_true(any(grepl("w_EB = 1, the MAP part gets weight 0; the vague part N(10, ", wg, fixed = TRUE)))
  expect_true(any(grepl("worth robust_n = 1 patient and centred on the historical MAP mean, so the historical data", wg, fixed = TRUE)))
  expect_false(any(grepl("no borrowing", wg, fixed = TRUE)))
  # robust_mean set by the analyst: the vague part is centred there, and nothing says history shapes it
  rr <- run_configuration(cont_env("EB_RMAP", list(robust_mean = 10)), gone)
  expect_equal(rr$borrowing$conflict_diagnostics$w_eb, 1)
  wr <- unlist(rr$warnings)
  expect_true(any(grepl("the vague part N(10, ", wr, fixed = TRUE) & grepl("centred on robust_mean as set in the plan", wr, fixed = TRUE)))
  expect_false(any(grepl("historical data still shape", wr, fixed = TRUE)))
})

test_that("binary EB-rMAP: with no weight reaching gamma the vague Beta(1, 1) alone is used, which is no borrowing", {
  skip_if_not_installed("RBesT")
  r <- engine_eb_rmap(eb_bin_ds(eb_h3, 0), list(), eb_bin_est, list(seed = 3, n_draws = 4000))
  expect_equal(r$borrowing$conflict_diagnostics$w_eb, 1)
  expect_match(r$warnings, "w_EB = 1, the vague part Beta(1, 1) only (no borrowing)", fixed = TRUE, all = FALSE)
})
