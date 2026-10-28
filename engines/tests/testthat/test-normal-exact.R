# Continuous summaries are exact (04_normal_helpers.R, 2026-10-27): the mean difference is the normal mixture
# sum_k w_k N(m_t - m_k, s_t^2 + s_k^2); its summaries and decision probabilities need no posterior draws.

test_that("normal-mixture control posterior: exact mean difference and decision probabilities", {
  ds <- list(schema_version = "0.1", dataset_id = "exact", endpoint = list(type = "continuous", name = "y", direction = "higher_is_better"),
             design = list(arms = 2, randomized = TRUE), current = list(treatment = list(n = 40, mean = 12.5, sd = 4), control = list(n = 20, mean = 11, sd = 4)),
             historical = list(), provenance = list(source = "synthetic", created_at = "2026-10-27"))
  est <- list(treatment_prior = list(dist = "normal", mean = 0, sd = 1000), control_vague_prior = list(dist = "normal", mean = 0, sd = 1000))
  rules <- list(list(name = "sup", quantity = "mean_difference", direction = "greater", threshold = 0),
                list(name = "ctl", quantity = "mean_control", direction = "less", threshold = 11.5))
  w <- c(0.3, 0.7); m <- c(10, 12); s <- c(1, 2)
  out <- assemble_from_control_normal_mixture(w, m, s, ds, est, list(seed = 1, credible_level = 0.95), rules)
  tp <- treatment_posterior_normal(ds, est)
  set.seed(3); k <- sample.int(2, 4e5, replace = TRUE, prob = w); d <- rnorm(4e5, tp$mean, tp$sd) - rnorm(4e5, m[k], s[k])
  md <- out$estimates$mean_difference
  expect_equal(md$mean, tp$mean - sum(w * m), tolerance = 1e-12)
  expect_equal(c(md$interval$lower, md$median, md$interval$upper), unname(quantile(d, c(0.025, 0.5, 0.975))), tolerance = 0.01)
  expect_equal(out$decision_probabilities[[1]]$posterior_probability, mean(d > 0), tolerance = 0.003)
  expect_equal(out$decision_probabilities[[2]]$posterior_probability, sum(w * pnorm(11.5, m, s)), tolerance = 1e-12)
  expect_equal(md$basis, "mixture_exact"); expect_equal(out$mc_se_mean_rd, 0)
  one <- assemble_from_control_normal_mixture(1, 11, 0.9, ds, est, list(seed = 1, credible_level = 0.95), rules[1])
  sdd <- sqrt(tp$sd^2 + 0.9^2)
  expect_equal(one$decision_probabilities[[1]]$posterior_probability, pnorm(0, tp$mean - 11, sdd, lower.tail = FALSE), tolerance = 1e-12)
  expect_equal(one$estimates$mean_difference$interval$upper, tp$mean - 11 + qnorm(0.975) * sdd, tolerance = 1e-12)
  expect_equal(one$estimates$mean_difference$basis, "closed_form")
})
