# Reference runs: reproduce published package examples. These are the validation evidence quoted in the
# method register. Tolerances are prespecified: MCMC-derived quantities get Monte-Carlo-sized tolerances,
# conjugate quantities get 1e-8.

skip_if_not_installed("RBesT")

AS_data <- data.frame(study = paste("Study", 1:8), n = c(107, 44, 51, 39, 139, 20, 78, 35), r = c(23, 12, 19, 9, 39, 6, 9, 10))

test_that("RBesT introduction vignette (ankylosing spondylitis placebo MAP) is reproduced", {
  # vignette settings: set.seed(34563); gMAP(cbind(r, n-r) ~ 1 | study, data=AS, tau.dist='HalfNormal', tau.prior=1, beta.prior=2, family=binomial)
  set.seed(34563)
  map_mcmc <- RBesT::gMAP(cbind(r, n - r) ~ 1 | study, data = AS_data, tau.dist = "HalfNormal", tau.prior = 1, beta.prior = 2, family = binomial)
  s <- summary(map_mcmc)
  expect_lt(abs(unname(s$tau[1, "mean"]) - 0.387), 0.04)            # vignette: 0.387
  expect_lt(abs(unname(s$theta.pred[1, "mean"]) - 0.258), 0.01)     # vignette: 0.258
  map <- RBesT::automixfit(map_mcmc)
  sm <- summary(map)
  expect_lt(abs(unname(sm["mean"]) - 0.2583), 0.01)
  expect_lt(abs(unname(sm["sd"]) - 0.0890), 0.01)
  ess <- c(elir = RBesT::ess(map, method = "elir"), moment = RBesT::ess(map, method = "moment"), morita = RBesT::ess(map, method = "morita"))
  expect_lt(abs(ess[["elir"]] - 35), 3)      # vignette: 35
  expect_lt(abs(ess[["moment"]] - 23), 3)    # vignette: 23
  expect_lt(abs(ess[["morita"]] - 82), 10)   # vignette: 82 (Morita is sensitive to the fitted components)
  map_robust <- RBesT::robustify(map, weight = 0.2, mean = 1 / 2)
  expect_equal(unname(map_robust[1, ncol(map_robust)]), 0.2)
  expect_equal(unname(map_robust[2:3, ncol(map_robust)]), c(1, 1))  # robust component is Beta(1,1)
  expect_lt(abs(RBesT::ess(map_robust) - 25), 3)                   # vignette: 25
  post_placebo <- RBesT::postmix(map_robust, r = 1, n = 6)
  post_treat <- RBesT::postmix(RBesT::mixbeta(c(1, 0.5, 1)), r = 14, n = 24)
  expect_lt(abs(RBesT::pmixdiff(post_treat, post_placebo, 0, lower.tail = FALSE) - 0.9914633), 0.005)  # vignette: 0.9914633
})

test_that("RMAP engine on the vignette dataset agrees with the direct RBesT calls", {
  d <- list(schema_version = "0.1", dataset_id = "rbest_as", endpoint = list(type = "binary", name = "ASAS20"), design = list(arms = 2, randomized = TRUE),
            current = list(treatment = list(n = 24, x = 14), control = list(n = 6, x = 1)),
            historical = lapply(seq_len(8), function(i) list(study_id = AS_data$study[i], arm = "control", n = AS_data$n[i], x = AS_data$r[i])),
            provenance = list(source = "package_example", created_at = "2026-10-17"))
  est <- list(quantities = list("p_control", "p_treatment", "risk_difference"),
              treatment_prior = list(dist = "beta", a = 0.5, b = 1),       # vignette treat_prior = mixbeta(c(1, 0.5, 1))
              control_vague_prior = list(dist = "beta", a = 1, b = 1))
  ex <- list(seed = 34563, n_draws = 100000, credible_level = 0.95)
  r <- engine_rmap_rbest(d, list(tau_prior = list(dist = "HalfNormal", scale = 1), beta_prior_sd = 2, robust_weight = 0.2, n_components = 4), est, ex,
                         rules = list(list(name = "sup", quantity = "risk_difference", direction = "greater", threshold = 0, probability = 0.95)))
  ess <- setNames(vapply(r$borrowing$prior_ess, `[[`, numeric(1), "value"), vapply(r$borrowing$prior_ess, `[[`, character(1), "definition"))
  expect_lt(abs(ess[["elir"]] - 25), 3)
  expect_lt(abs(r$decision_probabilities[[1]]$posterior_probability - 0.9914633), 0.01)
  # exact on the engine's own posterior (its MAP prior updated with 1 / 6): RBesT::pmixdiff, accurate to about 1e-6
  comps <- r$borrowing$control_prior_mixture
  prior <- do.call(RBesT::mixbeta, lapply(comps, function(k) c(k$weight, k$a, k$b)))
  p_rbest <- RBesT::pmixdiff(RBesT::mixbeta(c(1, 0.5 + 14, 1 + 10)), RBesT::postmix(prior, r = 1, n = 6), 0, lower.tail = FALSE)
  expect_lt(abs(r$decision_probabilities[[1]]$posterior_probability - p_rbest), 2e-6)
  expect_equal(r$decision_probabilities[[1]]$basis, "exact")
  expect_equal(r$borrowing$weight$definition, "rmap_prespecified_informative_weight")
  expect_equal(r$borrowing$weight$value, 0.8)
  comps <- r$borrowing$control_prior_mixture
  expect_equal(comps[[length(comps)]]$component, "robust")
  expect_equal(c(comps[[length(comps)]]$a, comps[[length(comps)]]$b), c(1, 1))
})

test_that("SAM engine posterior equals the conjugate mixture update of its own prior", {
  skip_if_not_installed("SAMprior")
  d <- example_dataset(hist = list(list(study_id = "H1", arm = "control", n = 100, x = 40)), xc = 12, nc = 30)
  est <- example_estimand(); ex <- example_execution()
  r <- engine_sam_samprior(d, list(delta = 0.15), est, ex)
  w <- r$borrowing$weight$value
  pri <- list(w = c(w, 1 - w), a = c(41, 1), b = c(61, 1))                  # informative Beta(41,61), vague Beta(1,1)
  lw <- log(pri$w) + lbeta(pri$a + 12, pri$b + 18) - lbeta(pri$a, pri$b)   # conjugate mixture update
  pw <- exp(lw - max(lw)); pw <- pw / sum(pw)
  ref <- mixbeta_summary(pw, pri$a + 12, pri$b + 18)
  expect_equal(r$estimates$p_control$mean, ref$mean, tolerance = 1e-8)
  expect_equal(r$estimates$p_control$interval$lower, ref$interval$lower, tolerance = 1e-8)
  expect_equal(r$borrowing$conflict_diagnostics$posterior_informative_weight, pw[1], tolerance = 1e-8)
  # exact P(RD > 0) of the same mixture against Beta(31, 31): integer treatment parameter, so a finite sum
  rs <- engine_sam_samprior(d, list(delta = 0.15), est, ex, list(list(name = "sup", quantity = "risk_difference", direction = "greater", threshold = 0)))
  j <- 0:30
  p_ref <- sum(pw * vapply(1:2, function(k) sum(exp(lgamma(31 + j) - lgamma(31) - lgamma(j + 1) + lbeta(pri$a[k] + 12 + j, pri$b[k] + 18 + 31) - lbeta(pri$a[k] + 12, pri$b[k] + 18))), 0))
  expect_equal(rs$decision_probabilities[[1]]$posterior_probability, p_ref, tolerance = 1e-10)
  # degenerate check: a huge margin means any current data are 'consistent' -> weight -> 1
  r_big <- engine_sam_samprior(d, list(delta = 0.9), est, ex)
  expect_gt(r_big$borrowing$weight$value, 0.99)
})
