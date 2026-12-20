# PS power prior (psrwe_powerp, prior_type fixed): the three checks agreed with Steve on 2026-12-20 (binary closed form;
# identical to a direct psrwe call; A = 0 is the stratified analysis without borrowing) and the inputs it must refuse.
skip_if_not_installed("psrwe")
skip_if_not_installed("rstan")
suppressPackageStartupMessages(library(psrwe))

pp_dir <- normalizePath(file.path(root, "..", "examples", "datasets"))
pp_dataset <- function(name) {
  p <- file.path(pp_dir, sprintf("synthetic_pscl_%s_v1.json", name))
  ds <- read_json_file(p); attr(ds, "base_dir") <- dirname(p); ds
}
pp_modified <- function(name, edit_records = identity, edit_dataset = identity) {
  ds <- pp_dataset(name); df <- read_participant_level(ds)
  dir <- tempfile("pspp"); dir.create(dir)
  utils::write.csv(edit_records(df), file.path(dir, "p.csv"), row.names = FALSE)
  ds$participant_level$path <- "p.csv"
  ds <- edit_dataset(ds); attr(ds, "base_dir") <- dir; ds
}
pp_exec <- list(seed = 7, n_draws = 4000, credible_level = 0.95)
pp_run <- function(ds, A, n_strata = 5) engine_ps_pp_psrwe(ds, list(total_borrow = A, n_strata = n_strata), list(), pp_exec)

# the same pipeline called directly, for the strata and borrowing amounts (deterministic) and for check 2
pp_direct <- function(ds, A, n_strata = 5) {
  af <- pl_analysis_frame(ds, read_participant_level(ds))
  set.seed(pp_exec$seed)
  ps <- psrwe_est(af$frame, v_covs = af$covariates, v_grp = "grp", cur_grp_level = 1, v_arm = "arm", ctl_arm_level = "control",
                  ps_method = "logistic", nstrata = n_strata, trim_ab = "both", stra_ctl_only = FALSE)
  bor <- psrwe_borrow(ps, total_borrow = A, method = "distance")
  iter <- PS_PP_MCMC$warmup + max(1000L, as.integer(ceiling(pp_exec$n_draws / PS_PP_MCMC$chains)))
  fit <- suppressWarnings(psrwe_powerp(bor, v_outcome = "y", outcome_type = if (is_continuous(ds)) "continuous" else "binary",
                                       prior_type = "fixed", seed = pp_exec$seed, chains = PS_PP_MCMC$chains, iter = iter,
                                       warmup = PS_PP_MCMC$warmup, control = list(adapt_delta = PS_PP_MCMC$adapt_delta), refresh = 0))
  list(bor = bor, fit = fit)
}

# conjugate posterior of each stratum's rate with power a_s on the external controls: Beta(1 + a x0 + x1, 1 + a (n0 - x0) + n1 - x1)
pp_closed_form <- function(bor) {
  d <- bor$data; st <- as.integer(d[["_strata_"]]); y <- d$y; tb <- bor$Borrow
  cc <- d[["_grp_"]] == 1 & d[["_arm_"]] == 0; ct <- d[["_grp_"]] == 1 & d[["_arm_"]] == 1; ex <- d[["_grp_"]] == 0
  k <- seq_len(nrow(tb)); s <- function(m) vapply(k, function(j) sum(y[m & st %in% j]), 0); n <- function(m) vapply(k, function(j) sum(m & st %in% j), 0)
  a <- tb$Alpha
  ac <- 1 + a * s(ex) + s(cc); bc <- 1 + a * (n(ex) - s(ex)) + n(cc) - s(cc)
  at <- 1 + s(ct); bt <- 1 + n(ct) - s(ct)
  mc <- ac / (ac + bc); mt <- at / (at + bt)
  w <- function(m) m / sum(m)
  list(stratum_control = mc, p_control = sum(w(tb$N_Cur_CTL) * mc), p_treatment = sum(w(tb$N_Cur_TRT) * mt),
       risk_difference = sum(w(tb$N_Current) * (mt - mc)))
}

test_that("check 1, binary: the posterior means equal the conjugate closed form within Monte Carlo error", {
  ds <- pp_dataset("imbalanced")
  for (A in c(40, 150)) {
    r <- pp_run(ds, A); cf <- pp_closed_form(pp_direct(ds, A)$bor)
    for (q in c("p_control", "p_treatment", "risk_difference")) {
      mcse <- r$estimates[[q]]$sd / sqrt(r$borrowing$conflict_diagnostics$min_n_eff)
      expect_lt(abs(r$estimates[[q]]$mean - cf[[q]]) / mcse, 4.5)
    }
    st <- r$borrowing$ps_diagnostics$strata
    z <- vapply(seq_along(st), function(k) (st[[k]]$control$estimate - cf$stratum_control[k]) / (st[[k]]$control$se / sqrt(r$borrowing$conflict_diagnostics$min_n_eff)), 0)
    expect_lt(max(abs(z)), 4.5)
    expect_lt(r$borrowing$conflict_diagnostics$max_rhat, 1.05)
    expect_gt(r$borrowing$conflict_diagnostics$min_n_eff, 1000)   # 4000 draws of the sampled parameters only
    expect_false(any(grepl("effective sample size|R-hat", r$warnings)))
  }
})

test_that("check 2: the engine's numbers are those of a direct psrwe_powerp call (binary and continuous)", {
  for (name in c("imbalanced", "continuous_imbalanced")) {
    ds <- pp_dataset(name); r <- pp_run(ds, 40); d <- pp_direct(ds, 40)
    q <- if (is_continuous(ds)) c("mean_control", "mean_treatment", "mean_difference") else c("p_control", "p_treatment", "risk_difference")
    parts <- c("Control", "Treatment", "Effect")
    for (i in 1:3) {
      o <- d$fit[[parts[i]]]$Overall_Estimate
      expect_equal(r$estimates[[q[i]]]$mean, unname(o[1, "Mean"]), tolerance = 1e-12)
      # control and treatment: the same draws; difference: psrwe pairs the two arms' draws in a shuffled order, the
      # engine in chain order, so its SD agrees within Monte Carlo error only
      expect_equal(r$estimates[[q[i]]]$sd, unname(o[1, "StdErr"]), tolerance = if (i < 3) 1e-12 else 0.05)
    }
    expect_equal(vapply(r$borrowing$ps_diagnostics$strata, `[[`, 0, "lambda"), d$bor$Borrow$Alpha)
  }
})

test_that("check 3: A = 0 is the stratified analysis without borrowing", {
  ds <- pp_dataset("imbalanced"); r0 <- pp_run(ds, 0); cf <- pp_closed_form(pp_direct(ds, 0)$bor)
  expect_equal(r0$borrowing$weight$value, 0)
  for (q in c("p_control", "p_treatment", "risk_difference"))
    expect_lt(abs(r0$estimates[[q]]$mean - cf[[q]]) / (r0$estimates[[q]]$sd / sqrt(r0$borrowing$conflict_diagnostics$min_n_eff)), 4.5)
  # the external outcomes do not enter: flipping all of them leaves every draw unchanged
  flip <- pp_modified("imbalanced", edit_records = function(x) { h <- x$source == "historical"; x$outcome[h] <- 1L - x$outcome[h]; x },
                      edit_dataset = function(ds) { for (i in seq_along(ds$historical)) ds$historical[[i]]$x <- ds$historical[[i]]$n - ds$historical[[i]]$x; ds })
  expect_identical(pp_run(flip, 0)$estimates, r0$estimates)
})

test_that("refuses what psrwe_powerp cannot sample, with the reason", {
  ds <- pp_dataset("imbalanced")
  expect_error(pp_run(ds, 40, n_strata = 10), "stratum .* fewer than 10 external controls .* Use fewer strata")
  nocov <- pp_modified("imbalanced", edit_dataset = function(ds) { ds$participant_level$columns$covariates <- list(); ds })
  expect_error(pp_run(nocov, 40), "needs at least one covariate")
  noipd <- pp_modified("imbalanced", edit_records = function(x) x[x$source == "current", ])
  expect_error(pp_run(noipd, 40), "participant_level")
  expect_error(pp_run(ds, -1), "total_borrow must be a number >= 0")
})

test_that("decision probabilities are shares of psrwe's draws; the run path returns an MCMC result with diagnostics", {
  ds <- pp_dataset("imbalanced"); d <- pp_direct(ds, 40)
  rule <- list(name = "sup", quantity = "risk_difference", direction = "greater", threshold = 0)
  r <- engine_ps_pp_psrwe(ds, list(total_borrow = 40), list(), pp_exec, list(rule))
  # control-arm decisions use exactly psrwe's draws; difference decisions agree within Monte Carlo error
  rc <- list(name = "ctl", quantity = "p_control", direction = "greater", threshold = 0.45)
  r2 <- engine_ps_pp_psrwe(ds, list(total_borrow = 40), list(), pp_exec, list(rc, rule))
  expect_equal(r2$decision_probabilities[[1]]$posterior_probability, mean(d$fit$Control$Overall_Samples > 0.45))
  dp <- r2$decision_probabilities[[2]]
  expect_lt(abs(dp$posterior_probability - mean(d$fit$Effect$Overall_Samples > 0)), 4.5 * dp$mc_se + 0.005)
  expect_identical(r$decision_probabilities[[1]], dp)
  env <- list(config = list(config_id = "pspp", method_id = "PS_PP", role = "primary", label = "PS power prior",
                            params = list(total_borrow = 40, n_strata = 5)),
              estimand = example_estimand(), execution = list(seed = 7, n_draws = 4000, credible_level = 0.95), decision_rules = list(rule),
              data_hash = "sha256:test", config_hash = "sha256:test", method_version = "1.0")
  out <- run_configuration(env, ds)
  expect_equal(out$status, "ok")
  expect_equal(out$estimates$risk_difference$basis, "mcmc")
  expect_true(is.finite(out$borrowing$conflict_diagnostics$max_rhat))
  expect_length(out$borrowing$ps_diagnostics$strata, 5)
  # Monte Carlo SE of the mean difference from the chain-ordered draws, as the other MCMC engines report it
  expect_true(is.finite(out$provenance$mc_se_mean_risk_difference) && out$provenance$mc_se_mean_risk_difference > 0)
  iid <- r$estimates$risk_difference$sd / sqrt(r$n_draws)   # the chain-based SE is near the independent-draws one here
  expect_gt(r$mc_se_mean_rd, 0.5 * iid); expect_lt(r$mc_se_mean_rd, 3 * iid)
})

test_that("one current control in a stratum: allowed where psrwe uses frequencies, refused where it needs a density or an SD", {
  # stratum 1 has 1 current control; external controls 10 per stratum; PS values given directly
  fake <- function(ps1) {
    d <- data.frame(`_strata_` = factor(c(rep(1, 12), rep(2, 13))), `_grp_` = c(rep(0, 10), 1, 1, rep(0, 10), 1, 1, 1),
                    `_arm_` = c(rep(0, 10), 0, 1, rep(0, 10), 0, 0, 1), check.names = FALSE)
    d[["_ps_"]] <- c(ps1, seq(0.2, 0.4, length.out = 13))
    list(data = d)
  }
  few <- c(rep(c(0.1, 0.2, 0.3), length.out = 10), 0.2, 0.3)   # 3 distinct values: frequencies
  many <- seq(0.1, 0.3, length.out = 12)                         # 12 distinct values: kernel density
  expect_invisible(ps_pp_check_strata(fake(few), 2))
  expect_error(ps_pp_check_strata(fake(many), 2), "stratum 1 has 1 current control, fewer than the 2 needed .*kernel density")
  expect_error(ps_pp_check_strata(fake(few), 2, cont = TRUE), "stratum 1 has 1 current control, fewer than the 2 needed .*continuous")
})

test_that("continuous strata with constant outcomes are refused; diagnostics are reproducible", {
  const <- pp_modified("continuous_imbalanced", edit_records = function(x) { cc <- x$source == "current" & x$arm == "control"; x$outcome[cc] <- 1; x },
                       edit_dataset = function(ds) { ds$current$control$mean <- 1; ds$current$control$sd <- 0; ds })
  expect_error(pp_run(const, 40), "current controls all have the same outcome")
  ds <- pp_dataset("continuous_imbalanced")
  a <- pp_run(ds, 40); b <- pp_run(ds, 40)
  expect_identical(a$estimates, b$estimates)
  expect_identical(a$borrowing$ps_diagnostics, b$borrowing$ps_diagnostics)
  expect_true(all(is.finite(a$borrowing$conflict_diagnostics$max_rhat)))
  expect_gt(a$borrowing$conflict_diagnostics$min_n_eff, 1000)
  # psrwe's prior on the stratum means of the groups without borrowing is written out
  expect_match(a$borrowing$prior_description, "N\\(0, 1000\\^2\\) in the treatment arm, and with only")
  expect_match(pp_run(ds, 0)$borrowing$prior_description, "N\\(0, 1000\\^2\\) in the treatment arm and in the control arm \\(total_borrow = 0\\)")
})

test_that("the outcome (or another record column) as a covariate is refused before the PS is fitted", {
  bad <- pp_modified("imbalanced", edit_dataset = function(ds) { ds$participant_level$columns$covariates <- list("x1", "outcome"); ds })
  expect_error(pp_run(bad, 40), "covariate outcome is also a record column")
})
