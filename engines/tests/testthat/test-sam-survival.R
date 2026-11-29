# A8c exponential SAM: independent mathematical references and six test groups.
# No Table S4 reproduction, OC calibration, PWE or dashboard integration is claimed.
# All Gamma parameters below are shape/rate. Reference helpers never call the
# engine's weight/update/sampling helpers. SAMprior agreement is secondary.
skip_if_not_installed("SAMprior")
skip_if_not_installed("RBesT")

sam_sut <- new.env(parent = globalenv())
sam_sut$mixgamma <- RBesT::mixgamma
sam_sut$SAM_prior <- SAMprior::SAM_prior
sys.source(file.path(root, "..", "codebase", "own_projects", "RWD_survival", "R", "func", "SAM_survival.R"),
           envir = sam_sut)
sam_evidence <- if (exists("sam_validation_collector", inherits = TRUE))
  get("sam_validation_collector", inherits = TRUE) else new.env(parent = emptyenv())
sam_evidence$rows <- list()
sam_evidence$outputs <- list()

# Absolute tolerances are explicit and are also saved by the evidence runner.
sam_compare <- function(actual, expected, tolerance, case, quantity, reference) {
  stopifnot(length(actual) == length(expected))
  for (i in seq_along(actual)) {
    a <- unname(actual[i]); e <- unname(expected[i])
    tol <- rep(tolerance, length.out = length(actual))[i]
    label <- if (length(actual) == 1L) quantity else paste0(quantity, "[", i, "]")
    difference <- abs(a - e)
    sam_evidence$rows[[length(sam_evidence$rows) + 1L]] <- data.frame(
      case = case, quantity = label, actual = a, expected = e,
      absolute_error = difference, absolute_tolerance = tol,
      passed = is.finite(difference) && difference <= tol, reference = reference)
    expect_true(is.finite(difference) && difference <= tol,
                info = sprintf("%s %s: actual %.16g, reference %.16g, error %.3g, tolerance %.3g",
                               case, label, a, e, difference, tol))
  }
}

# Deterministic right-censored participant fixtures. Counts/exposures in each
# specification are the reference, rather than reusing engine-extracted counts.
sam_arm_records <- function(events, exposure, arm) {
  n <- max(events, 20L)
  data.frame(E = as.integer(arm == "history"), C = as.integer(arm == "control"),
             Z = as.integer(arm == "treatment"), time = exposure * seq_len(n) / sum(seq_len(n)),
             event = c(rep(1, events), rep(0, n - events)))
}
sam_records <- function(s) rbind(sam_arm_records(s$dh, s$th, "history"),
                                sam_arm_records(s$dc, s$tc, "control"),
                                sam_arm_records(s$dt, s$tt, "treatment"))
sam_case <- function(dc = 10, dt = 5, dh = 20, th = 200, tc = 100, tt = 100,
                     delta = .05, control_shape = .001, control_rate = .001,
                     treatment_shape = .001, treatment_rate = .001)
  list(dh = dh, th = th, dc = dc, tc = tc, dt = dt, tt = tt, delta = delta,
       control_shape = control_shape, control_rate = control_rate,
       treatment_shape = treatment_shape, treatment_rate = treatment_rate)
sam_cases <- list(
  concordant = sam_case(),
  lower_hazard_conflict = sam_case(dc = 2),
  higher_hazard_conflict = sam_case(dc = 30),
  heavy_censoring = sam_case(dh = 3, th = 300, dc = 1, tc = 200, dt = 1, tt = 300, delta = .005),
  zero_control_events = sam_case(dc = 0, dt = 3),
  zero_treatment_events = sam_case(dt = 0),
  zero_current_events = sam_case(dc = 0, dt = 0),
  zero_hazard_alternative = sam_case(dc = 0, delta = .1),
  negative_hazard_alternative = sam_case(delta = .2),
  package_underflow = sam_case(dh = 100, th = 1000, dc = 5000, tc = 10000, dt = 30, tt = 200, delta = 1e-5),
  nondefault_treatment_prior = sam_case(treatment_shape = 2, treatment_rate = 20))
sam_evidence$cases <- sam_cases
sam_evidence$records <- sam_records
sam_prior_matrix <- function(weights, shape, rate) {
  out <- rbind(w = weights, a = shape, b = rate)
  colnames(out) <- c("comp1", "nf.prior")
  out
}

sam_ref_loglik <- function(lambda, events, exposure) {
  if (lambda < 0) return(-Inf)
  if (lambda == 0) return(if (events == 0) 0 else -Inf)
  events * log(lambda) - exposure * lambda
}
sam_ref_weight <- function(s) {
  theta <- s$dh / s$th
  l0 <- sam_ref_loglik(theta, s$dc, s$tc)
  l1 <- max(sam_ref_loglik(theta + s$delta, s$dc, s$tc),
            sam_ref_loglik(theta - s$delta, s$dc, s$tc))
  1 / (1 + exp(l1 - l0))
}
sam_ref_posterior <- function(weights, shape, rate, events, exposure) {
  # Analytic integral of L times each *normalized* Gamma prior density.
  log_z <- lgamma(shape + events) - lgamma(shape) + shape * log(rate) -
    (shape + events) * log(rate + exposure)
  logs <- log(weights) + log_z
  mass <- exp(logs - max(logs))
  rbind(w = mass / sum(mass), a = shape + events, b = rate + exposure)
}
sam_ref_fit <- function(s) {
  w <- sam_ref_weight(s)
  list(weight = w,
       control = sam_ref_posterior(c(w, 1 - w), c(s$dh, s$control_shape),
                                   c(s$th, s$control_rate), s$dc, s$tc),
       treatment = sam_ref_posterior(c(0, 1), rep(s$treatment_shape, 2),
                                     rep(s$treatment_rate, 2), s$dt, s$tt))
}

# Direct quadrature of prior density times raw likelihood, with a scale and
# log-height for stability; it does not use the Gamma normalizing formula.
# Numerical quadrature is used on regular fixtures; near-singular zero-event
# Gamma(.001, ...) cases are checked using analytic CDF/Beta identities instead.
sam_ref_integral <- function(shape, rate, events, exposure, power = 0, upper = Inf) {
  scale <- (shape + events) / (rate + exposure)
  raw <- function(lambda) dgamma(lambda, shape, rate = rate, log = TRUE) +
    events * log(lambda) - exposure * lambda
  height <- raw(scale)
  q <- integrate(function(u) exp(raw(u * scale) - height) * (u * scale)^power * scale,
                 0, upper / scale, rel.tol = 1e-10, abs.tol = 1e-12,
                 subdivisions = 2000L)$value
  exp(height) * q
}
sam_ref_moment <- function(post, order)
  sum(post["w", ] * exp(lgamma(post["a", ] + order) - lgamma(post["a", ])) / post["b", ]^order)
sam_ref_cdf <- function(q, post)
  vapply(q, function(x) sum(post["w", ] * pgamma(x, post["a", ], rate = post["b", ])), 0)
sam_ref_probability <- function(control, treatment) {
  # If b_t lambda_t and b_c lambda_c are independent unit-rate Gammas,
  # their ratio to their sum is Beta(a_t, a_c). Thus P(lambda_t < lambda_c)
  # is its CDF at b_t / (b_t + b_c), averaged over posterior control weights.
  sum(control["w", ] * pbeta(treatment["b", 1] / (treatment["b", 1] + control["b", ]),
                            treatment["a", 1], control["a", ]))
}
sam_ref_probability_integral <- function(control, treatment) {
  sum(vapply(1:2, function(j) {
    scale <- control["a", j] / control["b", j]
    control["w", j] * integrate(function(u)
      pgamma(u * scale, treatment["a", 1], rate = treatment["b", 1]) *
        dgamma(u * scale, control["a", j], rate = control["b", j]) * scale,
      0, Inf, rel.tol = 1e-10, abs.tol = 1e-12, subdivisions = 2000L)$value
  }, 0))
}

test_that("SAM survival extracts censored events/exposure and matches individual likelihoods", {
  ds <- data.frame(E = rep(c(1, 0, 0), each = 3), C = rep(c(0, 1, 0), each = 3),
                   Z = rep(c(0, 0, 1), each = 3), time = c(1, 2, 3, 1, 2, 4, 2, 3, 5),
                   event = c(1, 0, 1, 0, 1, 0, 1, 1, 0))
  sam_evidence$hand_records <- ds
  fit <- sam_sut$SAM_survival(ds)
  sam_compare(fit$post_SAM["a", ], c(3, 1.001), 0,
              "hand_records", "control_shapes", "hand-counted history/control events plus prior shape")
  sam_compare(fit$post_SAM["b", ], c(13, 7.001), 0,
              "hand_records", "control_rates", "hand-summed observed follow-up, including censoring")
  sam_compare(fit$post_theta_t["a", 2], 2.001, 0,
              "hand_records", "treatment_shape", "hand-counted treatment events plus prior shape")
  sam_compare(fit$post_theta_t["b", 2], 10.001, 0,
              "hand_records", "treatment_rate", "hand-summed treatment follow-up plus prior rate")
  for (arm in c("E", "C", "Z")) {
    r <- ds[ds[[arm]] == 1, ]
    for (lambda in c(.05, .2, .7)) {
      individual <- prod(lambda^r$event * exp(-lambda * r$time))
      aggregate <- exp(sam_ref_loglik(lambda, sum(r$event), sum(r$time)))
      sam_compare(individual, aggregate, 1e-12, paste0("records_", arm, "_", lambda),
                  "likelihood", "product of individual censored exponential contributions")
    }
  }
})

test_that("SAM survival LRT weight matches independent log likelihoods and package on regular cases", {
  for (id in names(sam_cases)) {
    s <- sam_cases[[id]]
    actual <- sam_sut$SAM_survival(sam_records(s), delta = s$delta)$wSAM
    sam_compare(actual, sam_ref_weight(s), 1e-10, id, "SAM_weight", "independent raw log-likelihood ratio")
    if (id != "package_underflow") {
      prior <- RBesT::mixgamma(c(1, s$dh, s$th), param = "ab", likelihood = "exp")
      pkg <- suppressMessages(SAMprior::SAM_weight(if.prior = prior, delta = s$delta, u = s$dc, w = s$tc))
      sam_compare(actual, unname(pkg), 1e-10, id, "package_weight",
                  "secondary consistency: SAMprior::SAM_weight.gammaMix")
    }
  }
  s <- sam_cases$package_underflow
  prior <- RBesT::mixgamma(c(1, s$dh, s$th), param = "ab", likelihood = "exp")
  pkg <- suppressMessages(SAMprior::SAM_weight(if.prior = prior, delta = s$delta, u = s$dc, w = s$tc))
  sam_evidence$upstream_stress_weight <- if (is.finite(pkg)) unname(pkg) else "nonfinite"
  expect_true(is.finite(sam_sut$SAM_survival(sam_records(s), delta = s$delta)$wSAM))
  if (is.finite(pkg))
    sam_compare(unname(pkg), sam_ref_weight(s), 1e-10, "package_underflow", "package_weight",
                "secondary package consistency when upstream computes a finite result")
  expect_gt(sam_ref_weight(s), .4); expect_lt(sam_ref_weight(s), .41)
})

test_that("SAM survival Gamma mixture updates match closed forms and raw numerical integrals", {
  shape <- c(3, 2); rate <- c(10, 5)
  for (events in c(0, 1, 8)) for (w in c(0, .2, .5, 1)) {
    exposure <- 20; id <- paste0("update_D", events, "_w", w)
    prior <- sam_prior_matrix(c(w, 1 - w), shape, rate)
    out <- sam_sut$postmix.gamma_self(prior, c(events, exposure))
    closed <- sam_ref_posterior(c(w, 1 - w), shape, rate, events, exposure)
    sam_compare(as.numeric(out), as.numeric(closed), 1e-10, id, "posterior",
                "Gamma conjugate shapes/rates and normalized marginal weights")
    z <- vapply(1:2, function(j) sam_ref_integral(shape[j], rate[j], events, exposure), 0)
    weights <- c(w, 1 - w) * z; weights <- weights / sum(weights)
    sam_compare(out["w", ], weights, 1e-8, id, "posterior_weights_quadrature",
                "adaptive quadrature of normalized prior times raw likelihood")
    for (order in 1:2) {
      moments <- vapply(1:2, function(j)
        sam_ref_integral(shape[j], rate[j], events, exposure, power = order) / z[j], 0)
      sam_compare(sam_ref_moment(out, order), sum(weights * moments), 1e-8, id,
                  paste0("moment_", order), "independent posterior moment quadrature")
    }
  }
  prior <- sam_prior_matrix(c(.3, .7), c(3, 2), c(10, 5))
  unchanged <- sam_sut$postmix.gamma_self(prior, c(0, 0))
  sam_compare(as.numeric(unchanged), as.numeric(prior), 1e-12,
              "no_current_information", "posterior", "likelihood identically one")
  # The single-Gamma path must not retain a tiny, artificial historical weight.
  pure <- sam_sut$postmix.gamma_self(c(1, 2, 3), c(4, 20))
  sam_compare(pure["w", ], c(0, 1), 0, "single_gamma", "weights", "exact single-component posterior")
})

test_that("SAM survival posterior CDFs and sampling agree with exact Gamma mixtures", {
  for (w in c(0, .3, 1)) {
    prior <- sam_prior_matrix(c(w, 1 - w), c(3, 2), c(10, 5))
    post <- sam_sut$postmix.gamma_self(prior, c(2, 20))
    for (q in c(.03, .1, .3)) {
      integral <- sum(vapply(1:2, function(j)
        post["w", j] * sam_ref_integral(post["a", j], post["b", j], 0, 0, upper = q), 0))
      sam_compare(sam_ref_cdf(q, post), integral, 1e-8, paste0("CDF_w", w, "_q", q),
                  "CDF", "independent Gamma density quadrature")
    }
    set.seed(20261129)
    n <- 60000L; draws <- sam_sut$sample_posterior(post, n)
    mean_ref <- sam_ref_moment(post, 1); variance_ref <- sam_ref_moment(post, 2) - mean_ref^2
    sam_compare(mean(draws), mean_ref, 6 * sqrt(variance_ref / n), paste0("sample_w", w),
                "mean", "exact Gamma-mixture mean, six MCSE")
    fourth_central <- sam_ref_moment(post, 4) - 4 * mean_ref * sam_ref_moment(post, 3) +
      6 * mean_ref^2 * sam_ref_moment(post, 2) - 3 * mean_ref^4
    sam_compare(var(draws), variance_ref, 6 * sqrt((fourth_central - variance_ref^2) / n),
                paste0("sample_w", w), "variance", "exact mixture variance and fourth moment, six MCSE")
    for (q in c(.03, .1, .3)) {
      p <- sam_ref_cdf(q, post)
      sam_compare(mean(draws <= q), p, 6 * sqrt(p * (1 - p) / n) + 1 / n,
                  paste0("sample_w", w, "_q", q), "CDF", "exact Gamma-mixture CDF, six binomial MCSE")
    }
  }
  # Tiny shapes have appreciable mass below exp(-745); comparisons must use log
  # hazards. These CDF thresholds themselves are representable in double precision.
  tiny <- rbind(w = c(.4, .6), a = c(.001, .01), b = c(100, 3))
  set.seed(20261130); n <- 60000L
  logs <- sam_sut$sample_posterior_log(tiny, n)
  expect_true(all(is.finite(logs))); expect_true(any(logs < log(.Machine$double.xmin)))
  for (q in c(1e-300, 1e-100, .001, .1)) {
    p <- sam_ref_cdf(q, tiny)
    sam_compare(mean(logs <= log(q)), p, 6 * sqrt(p * (1 - p) / n) + 1 / n,
                paste0("tiny_shape_q", q), "log_draw_CDF", "exact Gamma-mixture CDF, six binomial MCSE")
  }
})

test_that("SAM survival end-to-end benefit probability matches Beta identity and quadrature", {
  for (i in seq_along(sam_cases)) {
    id <- names(sam_cases)[i]; s <- sam_cases[[i]]; ref <- sam_ref_fit(s)
    set.seed(4000L + i)
    fit <- sam_sut$SAM_survival(sam_records(s), delta = s$delta,
      b0_nf = s$treatment_shape, c0_nf = s$treatment_rate)
    sam_evidence$outputs[[id]] <- fit
    sam_compare(fit$wSAM, ref$weight, 1e-10, id, "end_to_end_weight", "independent likelihood ratio")
    sam_compare(as.numeric(fit$post_SAM), as.numeric(ref$control), 1e-9, id,
                "control_posterior", "independent Gamma conjugacy")
    sam_compare(as.numeric(fit$post_theta_t), as.numeric(ref$treatment), 1e-9, id,
                "treatment_posterior", "independent Gamma conjugacy")
    p <- sam_ref_probability(ref$control, ref$treatment)
    n <- 10000L; tolerance <- 6 * sqrt(p * (1 - p) / n) + 1 / n
    sam_compare(fit$prob_gt_zero, p, tolerance, id, "benefit_probability",
                "exact Beta CDF identity, six binomial MCSE")
    if (s$dc > 0 && s$dt > 0 && id != "package_underflow")
      sam_compare(p, sam_ref_probability_integral(ref$control, ref$treatment), 1e-8,
                  id, "benefit_quadrature", "integral of F_t(lambda) times f_c(lambda)")
    expect_identical(fit$decision, as.integer(fit$prob_gt_zero > .95))
    if (abs(p - .95) > tolerance) expect_identical(fit$decision, as.integer(p > .95))
  }
})

test_that("SAM survival preserves the original API, arm separation and sufficient-statistic invariance", {
  s <- sam_cases$concordant; ds <- sam_records(s)
  set.seed(17); original <- sam_sut$SAM_survival(ds, delta = s$delta)
  set.seed(17); reordered <- sam_sut$SAM_survival(ds[rev(seq_len(nrow(ds))), ], delta = s$delta)
  sam_compare(as.numeric(reordered$post_SAM), as.numeric(original$post_SAM), 1e-10,
              "row_order", "control_posterior", "exchangeability of participant records")
  # Add event-free zero-duration records: individual likelihood contributions are 1.
  extra <- ds[c(1, which(ds$C == 1)[1], which(ds$Z == 1)[1]), ]
  extra$time <- 0; extra$event <- 0
  same <- sam_sut$SAM_survival(rbind(ds, extra), delta = s$delta)
  sam_compare(as.numeric(same$post_SAM), as.numeric(original$post_SAM), 1e-10,
              "same_sufficient_statistics", "control_posterior", "identical event counts and total exposure")
  ds$time[ds$Z == 1] <- ds$time[ds$Z == 1] * 4
  changed <- sam_sut$SAM_survival(ds, delta = s$delta)
  sam_compare(changed$wSAM, original$wSAM, 0, "treatment_separation", "SAM_weight",
              "treatment outcomes do not enter the control LRT")
  sam_compare(as.numeric(changed$post_SAM), as.numeric(original$post_SAM), 0,
              "treatment_separation", "control_posterior", "borrowing on the control arm only")
  custom <- sam_sut$SAM_survival(sam_records(s), delta = s$delta, b0_nf = 2, c0_nf = 20)
  sam_compare(as.numeric(custom$post_SAM), as.numeric(original$post_SAM), 0,
              "prior_separation", "control_posterior", "legacy b0_nf/c0_nf change only treatment prior")
  # The LRT rescales with time and delta. The full posterior also needs both
  # Gamma rates rescaled; check that identity directly through the updater,
  # since the original engine fixes its control vague prior in the chosen units.
  scaled_ds <- sam_records(s); scaled_ds$time <- scaled_ds$time * 10
  scaled <- sam_sut$SAM_survival(scaled_ds, delta = s$delta / 10, c0_nf = .001 * 10)
  sam_compare(scaled$wSAM, original$wSAM, 1e-12, "time_units", "SAM_weight",
              "exponential likelihood under consistent time/hazard rescaling")
  expected <- original$post_SAM; expected["b", ] <- expected["b", ] * 10
  prior <- sam_prior_matrix(c(original$wSAM, 1 - original$wSAM), c(s$dh, .001), c(s$th, .001) * 10)
  scaled_post <- sam_sut$postmix.gamma_self(prior, c(s$dc, s$tc * 10))
  sam_compare(as.numeric(scaled_post), as.numeric(expected), 1e-9,
              "time_units", "control_posterior", "Gamma rates rescale with observed follow-up")
  expect_identical(names(formals(sam_sut$SAM_survival)), c("data", "delta", "a0_nf", "b0_nf", "c0_nf"))
  expect_identical(names(formals(sam_sut$sample_posterior)), c("post_mix_mat", "n"))
  expect_identical(names(original), c("prob_gt_zero", "decision", "wSAM", "post_SAM", "post_theta_t"))
  zero_history <- sam_records(s); zero_history$event[zero_history$E == 1] <- 0
  expect_error(sam_sut$SAM_survival(zero_history))  # improper Gamma(0,T_h), rejected by mixgamma
})
