# Commensurate prior, binary endpoint (COMMENSURATE 2.0). The default engine wraps psborrow2's hierarchical commensurate
# prior (19_engine_commensurate.R) with the helpers of 05_wrapper_helpers.R: patient rows, g-computation over the draws,
# CmdStan. Checked here: the helpers by hand; settings that only the reference engine takes; psborrow2 against our rstan
# program on the same model without covariates; with covariates, the tau -> infinity / tau -> 0 limits against psborrow2's
# own full-borrowing and separate-intercept fits and the risk difference against the g-computation of the draws; the
# dispatcher round trip on a dataset with participant-level records. Our rstan program (commensurate_logit.stan) stays as a
# reference for tests and benchmarks (engine = "rstan"): fixed-tau limits, drop_external, behaviour under conflict.
# psborrow2 tests need psborrow2, cmdstanr and CmdStan; rstan tests need rstan; both only where Stan programs may be
# compiled (DYNBORROW_LOCAL_STAN=1).

com_est <- example_estimand()
com_ex <- function(seed = 3) list(seed = seed, n_draws = 6000, credible_level = 0.95)
com_rule <- list(list(name = "sup", quantity = "risk_difference", direction = "greater", threshold = 0, probability = 0.975))
com_env <- function(params = list(), rules = com_rule, seed = 3)
  list(config = list(config_id = "com", method_id = "COMMENSURATE", role = "comparator", params = params, label = "commensurate"),
       estimand = com_est, execution = com_ex(seed), decision_rules = rules, data_hash = "sha256:test", config_hash = "sha256:test", method_version = "2.0")
fast <- list(mcmc = list(chains = 2, iter = 3000, warmup = 1000))
ref <- c(fast, list(engine = "rstan"))   # the reference engine
# A handful of divergent transitions out of 4,000 post-warmup draws is tolerated: they are reported in the result
# (conflict_diagnostics + warnings) rather than hidden, and the estimates below are checked against anchors anyway.
fast_draws <- 2 * (3000 - 1000); div_tol <- ceiling(0.005 * fast_draws)
conc <- example_dataset(hist = list(list(study_id = "H1", arm = "control", n = 150, x = 45), list(study_id = "H2", arm = "control", n = 150, x = 46)), xc = 9, nc = 30)
conf <- example_dataset(hist = list(list(study_id = "H1", arm = "control", n = 150, x = 105), list(study_id = "H2", arm = "control", n = 150, x = 104)), xc = 9, nc = 30)

local_stan <- function() Sys.getenv("DYNBORROW_LOCAL_STAN") == "1"
skip_rstan <- function() {
  skip_if_not_installed("rstan")
  skip_if(!local_stan(), "Stan models are not compiled on this machine (set DYNBORROW_LOCAL_STAN=1 where R can build them)")
}
skip_cmdstan <- function() {
  skip_if_not_installed("psborrow2"); skip_if_not_installed("cmdstanr")
  skip_if(!local_stan(), "Stan models are not compiled on this machine (set DYNBORROW_LOCAL_STAN=1 where R can build them)")
  skip_if(is.null(tryCatch(cmdstanr::cmdstan_version(error_on_NA = FALSE), error = function(e) NULL)), "CmdStan not available")
}

# synthetic_pscl_imbalanced_v1 (150 current-trial patients, 300 external controls, covariates x1..x4), optionally with
# its records edited and written to a temporary copy
pl_binary <- function(covariates = NULL, edit_records = NULL) {
  ds <- example_json("synthetic_pscl_imbalanced_v1")
  if (!is.null(covariates)) ds$participant_level$columns$covariates <- as.list(covariates)
  if (!is.null(edit_records)) {
    dir <- tempfile("com"); dir.create(dir)
    utils::write.csv(edit_records(read_participant_level(ds)), file.path(dir, "p.csv"), row.names = FALSE)
    ds$participant_level$path <- "p.csv"; attr(ds, "base_dir") <- dir
  }
  ds
}

# ---- helpers (no Stan) ------------------------------------------------------------------------------------------------
test_that("summary data: no patient rows are rebuilt; psborrow2 refuses them and the route names rstan", {
  expect_error(patient_frame(conc, who = "COMMENSURATE (engine psborrow2)"),
               "COMMENSURATE \\(engine psborrow2\\) is fitted to participant-level records, and the dataset has summary data only")
  expect_error(patient_frame(conc, adjust = NA), "adjust must be true or false")
  expect_equal(route_engine("COMMENSURATE", conc), "rstan")
  expect_equal(route_calculation("COMMENSURATE", conc, list(), "rstan"), list(route = "summary", engine = "rstan", endpoint = "binary"))
})

test_that("g-computation: plogis without covariates; with covariates the population mean draw by draw", {
  a <- c(-1, 0.2, 0.7); b <- c(0.5, -0.3, 1.1)
  g0 <- gcomp_draws(a, b)
  expect_identical(g0$control, plogis(a)); expect_identical(g0$treatment, plogis(a + b)); expect_identical(g0$difference, plogis(a + b) - plogis(a))
  X <- cbind(c(0, 1, 2, -1), c(1, 1, 0, 0)); G <- rbind(c(0.3, -0.2), c(0, 0), c(-1, 0.4))
  hand <- t(vapply(1:3, function(s) { eta <- drop(a[s] + X %*% G[s, ]); c(mean(plogis(eta)), mean(plogis(eta + b[s]))) }, numeric(2)))
  g1 <- gcomp_draws(a, b, G, X, block = 2L)      # draws in blocks of 2: the blocking does not change the answer
  expect_equal(unname(cbind(g1$control, g1$treatment)), hand, tolerance = 1e-14)
  expect_equal(g1$difference, hand[, 2] - hand[, 1], tolerance = 1e-14)
  expect_equal(g1$control[2], plogis(a[2]))       # zero slopes: the covariates drop out
  gi <- gcomp_draws(a, b, G, X, link = "identity")
  expect_equal(gi$control, a + drop(G %*% colMeans(X))); expect_identical(gi$difference, b)
  expect_error(gcomp_draws(a, b, G[1:2, ], X), "one row per draw")
})

test_that("MCSE of a mean from chain-ordered draws: posterior::mcse_mean per chain matrix, larger than sd / sqrt(n) for sticky chains", {
  skip_if_not_installed("posterior")
  set.seed(1); ar <- function(n) as.numeric(stats::filter(rnorm(n), 0.9, method = "recursive"))
  x <- c(ar(2000), ar(2000), ar(2000), ar(2000))
  expect_equal(mcse_mean_chains(x, 4), posterior::mcse_mean(matrix(x, ncol = 4)))
  expect_gt(mcse_mean_chains(x, 4), 3 * sd(x) / sqrt(length(x)))           # autocorrelation 0.9: about sqrt(19) times larger
  expect_equal(mcse_mean_chains(x), sd(x) / sqrt(length(x)))                 # no chain structure: the independent-draw formula
})

test_that("compile lock: held by its owner however long; taken over only from a dead owner on this host; released only by its owner", {
  lock <- file.path(tempfile("lk"), ".compile.lock"); dir.create(dirname(lock))
  lk <- compile_lock_acquire(lock)
  expect_true(dir.exists(lock)); expect_equal(compile_lock_owner(lock), lk$token)
  Sys.setFileTime(lock, Sys.time() - 1800)                                   # an old lock whose owner (this process) is alive
  expect_false(compile_lock_stale(lock))
  expect_error(compile_lock_acquire(lock, wait = 0.5), "waited 0 s for the CmdStan compile lock")
  writeLines(paste(Sys.info()[["nodename"]], 999999L, "x", sep = "|"), file.path(lock, "owner"))   # a dead owner
  expect_true(compile_lock_stale(lock))
  compile_lock_release(lk)                                                   # not ours any more: left alone
  expect_true(dir.exists(lock))
  lk2 <- compile_lock_acquire(lock, wait = 5)                                # takes over from the dead owner
  expect_equal(compile_lock_owner(lock), lk2$token)
  writeLines(paste("another-host", 1L, "y", sep = "|"), file.path(lock, "owner"))
  expect_false(compile_lock_stale(lock))                                     # another host: only the very-old rule
  Sys.setFileTime(lock, Sys.time() - 8000); expect_true(compile_lock_stale(lock))
  writeLines(lk2$token, file.path(lock, "owner")); compile_lock_release(lk2)
  expect_false(dir.exists(lock))
})

test_that("compile lock: a stale lock is removed under the .reap lock only; an owner file that cannot be written leaves no lock", {
  lock <- file.path(tempfile("lk"), ".compile.lock"); dir.create(dirname(lock)); reap <- paste0(lock, ".reap")
  dead <- function() { dir.create(lock, showWarnings = FALSE); writeLines(paste(Sys.info()[["nodename"]], 999999L, "x", sep = "|"), file.path(lock, "owner")) }
  dead()
  dir.create(reap)                                                           # another waiter is reaping
  expect_false(compile_lock_reap(lock)); expect_true(dir.exists(lock))       # so this one leaves the lock alone
  Sys.setFileTime(reap, Sys.time() - 120)                                    # however old: only its holder removes it
  expect_false(compile_lock_reap(lock)); expect_true(dir.exists(reap)); expect_true(dir.exists(lock))
  expect_error(compile_lock_acquire(lock, wait = 0.3, poll = 0.1), "\\.reap exists")   # the timeout names it
  unlink(reap, recursive = TRUE)
  expect_true(compile_lock_reap(lock)); expect_false(dir.exists(lock)); expect_false(dir.exists(reap))
  # the race: waiter B judged the dead owner stale, but waiter A has reaped it and taken the lock meanwhile
  dead(); expect_true(compile_lock_stale(lock))                              # B's judgement
  expect_true(compile_lock_reap(lock)); lkA <- compile_lock_acquire(lock)    # A reaps and takes the lock
  expect_false(compile_lock_reap(lock)); expect_equal(compile_lock_owner(lock), lkA$token)   # B re-checks under .reap: not stale
  compile_lock_release(lkA)
  # the owner file cannot be written: the directory is removed and the error raised
  env <- environment(compile_lock_acquire); keep <- get("compile_lock_write_owner", env)
  assign("compile_lock_write_owner", function(lock, token) stop("No space left on device"), envir = env)
  on.exit(assign("compile_lock_write_owner", keep, envir = env), add = TRUE)
  expect_error(compile_lock_acquire(lock), "No space left on device")
  expect_false(dir.exists(lock))
})

test_that("a saved COMMENSURATE 1.x analysis is refused, not rerun with the 2.0 model", {
  for (v in c("1.0", "1.2")) {
    env <- com_env(); env$method_version <- v
    r <- run_configuration(env, example_dataset())
    expect_equal(r$status, "failed")
    expect_match(r$error, sprintf("COMMENSURATE %s analysis was made before COMMENSURATE 2.0, whose default engine and model changed.*commit 55b753b", v))
    expect_no_match(r$error, "our own Stan")
  }
})

test_that("a CmdStan fit with a chain that did not finish is refused", {
  fit_with <- function(codes) list(return_codes = function() codes)
  expect_true(cmdstan_check_chains(fit_with(c(0L, 0L, 0L, 0L))))
  expect_error(cmdstan_check_chains(fit_with(c(0L, 1L, 0L, 0L)), c("", "Chain 2 Exception: x"), "psborrow2 sampling"),
               "psborrow2 sampling: 1 of 4 chains did not finish \\(CmdStan return codes 0, 1, 0, 0\\).*Chain 2 Exception")
  expect_error(cmdstan_check_chains(fit_with(integer())), "all of 0 chains")
  expect_error(cmdstan_check_chains(list(return_codes = function() stop("no codes"))), "did not finish")
})

test_that("participant-level records give the covariates; records that cannot be used are refused", {
  ds <- pl_binary()
  pf <- patient_frame(ds)
  d <- pf$data
  expect_equal(pf$source, "participant_level"); expect_equal(unname(pf$labels), c("x1", "x2", "x3", "x4"))
  expect_equal(c(pf$n_current, pf$n_external), c(150, 300)); expect_length(pf$warnings, 0)
  expect_equal(c(sum(d$y[d$ext == 0 & d$trt == 0]), sum(d$y[d$trt == 1]), sum(d$y[d$ext == 1])), c(22, 55, 132))
  expect_match(pf$note, "covariates x1, x2, x3, x4")
  p0 <- patient_frame(ds, adjust = FALSE)                     # the same records, without covariates
  expect_equal(p0$source, "participant_level"); expect_length(p0$covariates, 0); expect_equal(nrow(p0$data), nrow(d))
  expect_match(p0$note, "adjust = false", fixed = TRUE); expect_length(p0$warnings, 0)
  expect_equal(route_calculation("COMMENSURATE", ds, list(), "psborrow2"), list(route = "records", engine = "psborrow2", endpoint = "binary"))
  bad <- ds; bad$current$control$x <- 23                     # the records no longer match the counts
  expect_error(patient_frame(bad), "is fitted to participant-level records, and .*summaries")
})

test_that("settings: tau_fixed and drop_external send the run to the reference engine; a constant covariate is refused", {
  expect_equal(commensurate_reference_settings(commensurate_params(list(tau_fixed = 1, drop_external = TRUE))), c("tau_fixed", "drop_external"))
  expect_length(commensurate_reference_settings(commensurate_params(list())), 0)
  expect_match(commensurate_reference_note("drop_external", "rstan"), "^drop_external given: ran the reference engine 'rstan'")
  expect_error(engine_commensurate_rstan(conc, list(engine = "nonsense"), com_est, com_ex()), "COMMENSURATE engine 'nonsense' has no binary-endpoint path")
  expect_error(engine_commensurate_rstan(conc, list(engine = "rstan", trt_prior = list(dist = "normal", mean = 0.5, sd = 10)), com_est, com_ex()),
               "centres the treatment prior at 0")
  expect_error(engine_commensurate_psborrow2(conc, list(covariate_prior_scale = 0), com_est, com_ex()), "covariate_prior_scale")
  expect_error(engine_commensurate_rstan(example_dataset(hist = list()), list(), com_est, com_ex()), "requires at least one")
  flat <- pl_binary(edit_records = function(x) { x$x2 <- 1; x })
  expect_error(engine_commensurate_psborrow2(flat, list(), com_est, com_ex()), "covariate\\(s\\) x2 take one value in every record used")
})

# ---- psborrow2 (default engine) -------------------------------------------------------------------------------------
test_that("psborrow2 on the records agrees with rstan on the counts (the calculation for summary data), no covariates", {
  skip_cmdstan(); skip_rstan()
  p <- list(mcmc = list(chains = 4, iter = 6000, warmup = 1000), baseline_prior = list(dist = "normal", mean = 0, sd = 10),
            trt_prior = list(dist = "normal", mean = 0, sd = 10), tau_prior = list(dist = "gamma", shape = 0.001, rate = 0.001),
            adjust = FALSE)
  shifted <- pl_binary(edit_records = function(x) { e <- which(x$source == "historical" & x$outcome == 1)[1:40]; x$outcome[e] <- 0; x })
  shifted$historical[[1]]$x <- shifted$historical[[1]]$x - 40      # a history in conflict, records and counts in step
  for (d in list(pl_binary(), shifted)) {
    a <- engine_commensurate_rstan(d, c(p, list(engine = "rstan")), com_est, com_ex(21))
    b <- engine_commensurate_rstan(d, p, com_est, com_ex(21))   # no engine: psborrow2 on the records
    expect_equal(b$engine$name, "psborrow2"); expect_equal(b$borrowing$conflict_diagnostics$patient_data, "participant_level")
    expect_lt(abs(a$estimates$p_control$mean - b$estimates$p_control$mean), 0.01)
    expect_lt(abs(a$estimates$risk_difference$mean - b$estimates$risk_difference$mean), 0.012)
    expect_lt(abs(a$estimates$p_control$sd - b$estimates$p_control$sd), 0.01)
    expect_lt(abs(log(a$borrowing$weight$value) - log(b$borrowing$weight$value)), 0.5)  # tau posterior median, heavy-tailed
    cd <- b$borrowing$conflict_diagnostics
    if (cd$divergent_transitions > 0) expect_match(paste(b$warnings, collapse = " "), "divergent transitions")
    message(sprintf("psborrow2, %s data, Gamma(0.001, 0.001): %d divergent transitions in %d draws (adapt_delta %.2f), max Rhat %.3f",
                    if (identical(d, shifted)) "conflicting" else "agreeing", cd$divergent_transitions, 4L * 5000L, cd$adapt_delta, cd$max_rhat))
  }
})

test_that("psborrow2 with covariates: the tau limits are psborrow2's full borrowing and separate intercepts; the risk difference is the g-computation of the draws", {
  skip_cmdstan()
  ds <- pl_binary(covariates = c("x1", "x2"))
  mc <- list(chains = 4, iter = 3000, warmup = 1000)
  near <- list(full = list(dist = "gamma", shape = 100, rate = 0.01),    # tau about 10^4: alpha_c - alpha_ext has sd 0.01
               none = list(dist = "gamma", shape = 100, rate = 1e6))     # tau about 10^-4: sd 100, alpha_c left to the data
  # psborrow2 fitted directly: the same rows, the covariates scaled by their sd over all records (as the engine does),
  # priors N(0, 10^2) on the intercept, the treatment and each slope per covariate sd
  pf <- patient_frame(ds); d <- pf$data
  sdk <- apply(as.matrix(d[pf$covariates]), 2, sd)
  M <- cbind(y = d$y, trt = d$trt, ext = d$ext, ext_shift = d$ext, sweep(as.matrix(d[pf$covariates]), 2, sdk, "/"))
  Xcur <- as.matrix(d[d$ext == 0, pf$covariates])
  direct <- function(borrowing, covariates) {
    an <- cmdstan_cached(cmdstan_setup(), psborrow2::create_analysis_obj(
      data_matrix = M, outcome = psborrow2::outcome_bin_logistic("y", baseline_prior = psborrow2::prior_normal(0, 10)),
      borrowing = borrowing, treatment = psborrow2::treatment_details("trt", psborrow2::prior_normal(0, 10)),
      covariates = if (length(covariates)) psborrow2::add_covariates(covariates, psborrow2::prior_normal(0, 10)) else NULL, quiet = TRUE))
    utils::capture.output(fit <- psborrow2::mcmc_sample(an, iter_warmup = 1000, iter_sampling = 2000, chains = 4, seed = 9, verbose = FALSE, adapt_delta = 0.99))   # the engine's default
    dr <- posterior::as_draws_df(fit$draws()); cmdstan_remove_files(fit)
    G <- if (length(intersect(covariates, pf$covariates)))
      sweep(sapply(seq_along(pf$covariates), function(k) dr[[sprintf("beta[%d]", match(pf$covariates[k], covariates))]]), 2, sdk, "/") else NULL
    a <- if ("alpha" %in% names(dr)) dr$alpha else dr[["alpha[1]"]]
    g <- gcomp_draws(a, dr$beta_trt, G, if (is.null(G)) NULL else Xcur)
    list(p_control = g$control, risk_difference = g$difference)
  }
  close_to <- function(r, ref, what) for (q in c("p_control", "risk_difference")) {
    expect_lt(abs(r$estimates[[q]]$mean - mean(ref[[q]])), 0.1 * sd(ref[[q]]), label = paste(what, q, "mean"))
    expect_lt(abs(r$estimates[[q]]$sd / sd(ref[[q]]) - 1), 0.08, label = paste(what, q, "sd"))
  }
  for (lim in names(near)) {
    pr <- commensurate_params(list(tau_prior = near[[lim]], mcmc = mc))
    f <- commensurate_psborrow2_fit(ds, pr, com_ex(5))
    s <- commensurate_psborrow2_summary(f, ds, pr, com_ex(5), com_rule)
    # the reported risk difference is the g-computation over the current-trial participants, computed here by hand
    a <- f$draws[["alpha[1]"]]; b <- f$draws[["beta_trt"]]
    G <- sweep(cbind(f$draws[["beta[1]"]], f$draws[["beta[2]"]]), 2, f$covariate_sd, "/")
    rd <- vapply(seq_along(a), function(i) { eta <- drop(a[i] + Xcur %*% G[i, ]); mean(plogis(eta + b[i])) - mean(plogis(eta)) }, 0)
    expect_equal(s$estimates$risk_difference$mean, mean(rd), tolerance = 1e-12)
    expect_equal(s$estimates$risk_difference$sd, sd(rd), tolerance = 1e-10)
    expect_equal(f$covariate_sd, sdk, ignore_attr = TRUE)
    expect_equal(s$borrowing$conflict_diagnostics$averaging_population, "all 150 current-trial participants (both arms)")
    # tau -> infinity: one intercept for current and external controls (borrowing_full); tau -> 0: separate intercepts,
    # slopes still shared (borrowing_full with the external flag as a covariate). borrowing_none is not this limit when
    # there are covariates: it drops the external patients, who also inform the shared slopes.
    rf <- if (lim == "full") direct(psborrow2::borrowing_full("ext"), pf$covariates)
          else direct(psborrow2::borrowing_full("ext"), c(pf$covariates, "ext_shift"))
    close_to(s, rf, lim)
  }
  # without covariates, tau -> 0 is psborrow2's borrowing_none, which leaves the external patients out
  pr <- commensurate_params(list(tau_prior = near$none, adjust = FALSE, mcmc = mc))
  f0 <- commensurate_psborrow2_fit(ds, pr, com_ex(5)); s0 <- commensurate_psborrow2_summary(f0, ds, pr, com_ex(5))
  expect_null(s0$borrowing$conflict_diagnostics$covariates)
  close_to(s0, direct(psborrow2::borrowing_none("ext"), character()), "none, no covariates")
})

test_that("dispatcher: participant-level records with covariates, default engine; adjust = false; result keys", {
  skip_cmdstan()
  ds <- pl_binary()
  r <- run_configuration(com_env(list(mcmc = list(chains = 2, iter = 2000, warmup = 1000))), ds)   # no engine: psborrow2
  expect_equal(r$status, "ok"); expect_equal(r$engine$name, "psborrow2")
  expect_equal(r$decision_probabilities[[1]]$name, "sup")
  d <- r$decision_probabilities[[1]]
  expect_equal(d$basis, "mcmc"); expect_true(is.finite(d$mc_se) && d$mc_se > 0 && d$mc_se < 0.05)
  expect_equal(r$estimates$p_control$basis, "mcmc")
  cd <- r$borrowing$conflict_diagnostics
  expect_equal(cd$draws_retained, 2L * 1000L)                                   # the draws kept, not execution$n_draws
  expect_true(is.finite(r$provenance$mc_se_mean_risk_difference) && r$provenance$mc_se_mean_risk_difference > 0)
  expect_true(all(c("tau_posterior_median", "logit_gap_posterior_mean", "p_external_posterior_mean", "divergent_transitions", "max_rhat",
                    "min_ess_bulk", "cmdstan_version", "patient_data", "averaging_population") %in% names(cd)))
  expect_equal(cd$patient_data, "participant_level")
  expect_equal(vapply(cd$covariates, `[[`, "", "name"), c("x1", "x2", "x3", "x4"))
  expect_equal(r$borrowing$weight$definition, "commensurate_tau_posterior_median")
  expect_match(r$borrowing$prior_description, "covariates x1, x2, x3, x4")
  expect_null(r$borrowing$prior_ess); expect_null(r$borrowing$comparison)           # no prior ESS (COMMENSURATE 2.0)
  expect_false(any(grepl("covariates not used", r$warnings)))
  r0 <- run_configuration(com_env(list(adjust = FALSE, mcmc = list(chains = 2, iter = 2000, warmup = 1000))), ds)
  expect_equal(r0$status, "ok"); expect_equal(r0$borrowing$conflict_diagnostics$patient_data, "participant_level")
  expect_equal(r0$calculation, list(route = "records", engine = "psborrow2", endpoint = "binary"))
  expect_null(r0$borrowing$conflict_diagnostics$averaging_population)
  expect_match(r0$borrowing$prior_description, "no covariates")
})

# ---- rstan reference engine -------------------------------------------------------------------------------------------
test_that("rstan reference: fixed-tau limits reproduce pooling and no borrowing within Monte Carlo error", {
  skip_rstan()
  pr <- commensurate_params(ref)
  # tau huge: alpha_c == alpha_ext, i.e. one control log-odds fitted to current + external controls together
  r_big <- engine_commensurate_rstan(conc, c(ref, list(tau_fixed = 1e6)), com_est, com_ex())
  f_pool <- commensurate_fit_counts(n_c = 30 + 300, x_c = 9 + 91, n_t = 60, x_t = 30, n_h = 0, x_h = 0, modifyList(pr, list(tau_fixed = 1e6)), seed = 4)
  # tau tiny: the external data no longer inform alpha_c; compare with the same program without external data
  r_small <- engine_commensurate_rstan(conc, c(ref, list(tau_fixed = 1e-6)), com_est, com_ex())
  f_lone <- commensurate_fit_counts(n_c = 30, x_c = 9, n_t = 60, x_t = 30, n_h = 0, x_h = 0, modifyList(pr, list(tau_fixed = 1e-6)), seed = 4)
  expect_lt(abs(r_big$estimates$p_control$mean - mean(f_pool$draws$p_control)), 0.01)
  expect_lt(abs(r_small$estimates$p_control$mean - mean(f_lone$draws$p_control)), 0.015)
  expect_lt(r_big$estimates$p_control$sd, r_small$estimates$p_control$sd)
  expect_lte(r_big$borrowing$conflict_diagnostics$divergent_transitions, div_tol)
  expect_equal(r_big$engine$name, "rstan")
})

test_that("rstan reference, drop_external: the same model without the external likelihood, whatever the history", {
  skip_rstan()
  pr <- commensurate_params(ref)
  p <- c(ref, list(drop_external = TRUE, tau_fixed = 1))
  a <- engine_commensurate_rstan(conc, p, com_est, com_ex())
  b <- engine_commensurate_rstan(conf, p, com_est, com_ex())                      # a conflicting history: nothing changes
  # equal up to rounding: on Apple silicon the two fits differ around the 16th digit; any real use of the history moves them far more
  expect_equal(a$estimates, b$estimates, tolerance = 1e-12); expect_equal(a$decision_probabilities, b$decision_probabilities, tolerance = 1e-12)
  lone <- commensurate_fit_counts(n_c = 30, x_c = 9, n_t = 60, x_t = 30, n_h = 0, x_h = 0, modifyList(pr, list(tau_fixed = 1)), seed = com_ex()$seed)
  expect_equal(a$estimates$p_control$mean, mean(lone$draws$p_control), tolerance = 1e-12)
  expect_match(a$borrowing$conflict_diagnostics$external_likelihood, "dropped")
  expect_match(a$borrowing$prior_description, "DROPPED")
  # all-zero current controls: the proper prior keeps the posterior proper and the fit converges
  z <- example_dataset(hist = conc$historical, xc = 0, nc = 20)
  rz <- engine_commensurate_rstan(z, p, com_est, com_ex())
  expect_lt(rz$borrowing$conflict_diagnostics$max_rhat, 1.05)
  expect_lt(rz$estimates$p_control$mean, 0.1)
  expect_null(engine_commensurate_rstan(conc, ref, com_est, com_ex())$borrowing$conflict_diagnostics$external_likelihood)
  # the benchmark's no-borrowing reference (Track S commensurate_noext): without an engine the summary data get rstan;
  # named psborrow2, the run goes to rstan with a note; the same numbers
  for (eng in list(NULL, "psborrow2")) {
    r <- run_configuration(com_env(c(fast, list(drop_external = TRUE, tau_fixed = 1, engine = eng))), conc)
    expect_equal(r$status, "ok"); expect_equal(r$engine$name, "rstan")
    expect_equal(r$estimates$p_control$mean, engine_commensurate_rstan(conc, p, com_est, com_ex())$estimates$p_control$mean, tolerance = 1e-12)
    if (!is.null(eng)) {
      expect_true(any(grepl("^tau_fixed and drop_external given: ran the reference engine 'rstan'", unlist(r$warnings))))
      expect_match(r$borrowing$conflict_diagnostics$engine_note, "not psborrow2, which has no fixed tau")
    }
  }
  # a dataset with covariates: the reference fits the summary data and says so
  w <- engine_commensurate_rstan(pl_binary(), ref, com_est, com_ex())$warnings
  expect_true("engine 'rstan' is a reference fitted to the summary data: the participant-level covariates are not used" %in% w)
})

test_that("rstan reference, estimated tau: more borrowing under agreement than under conflict; p_c between the anchors", {
  skip_rstan()
  r1 <- engine_commensurate_rstan(conc, ref, com_est, com_ex())
  r2 <- engine_commensurate_rstan(conf, ref, com_est, com_ex())
  expect_equal(r1$borrowing$weight$definition, "commensurate_tau_posterior_median")
  expect_gt(r1$borrowing$weight$value, r2$borrowing$weight$value)
  expect_lt(r1$estimates$p_control$sd, r2$estimates$p_control$sd)
  # conflict: current control 30% vs external 70% -> p_c stays nearer the current data than the external rate
  expect_lt(r2$estimates$p_control$mean, 0.5)
  expect_gt(r1$estimates$p_control$mean, 0.25); expect_lt(r1$estimates$p_control$mean, 0.33)
  expect_true(is.finite(r1$borrowing$conflict_diagnostics$max_rhat))
  expect_lte(r1$borrowing$conflict_diagnostics$max_rhat, 1.05)
  expect_lte(r2$borrowing$conflict_diagnostics$divergent_transitions, div_tol)
  if (r2$borrowing$conflict_diagnostics$divergent_transitions > 0) expect_match(paste(r2$warnings, collapse = " "), "divergent")
  # through the dispatcher: decision probabilities with the MCMC standard error over the chains
  r <- run_configuration(com_env(ref), conc)
  expect_equal(r$status, "ok"); expect_equal(r$engine$name, "rstan")
  d <- r$decision_probabilities[[1]]
  expect_equal(d$basis, "mcmc"); expect_true(is.finite(d$mc_se) && d$mc_se > 0 && d$mc_se < 0.05)
  expect_true(all(c("tau_posterior_median", "logit_gap_posterior_mean", "divergent_transitions") %in% names(r$borrowing$conflict_diagnostics)))
})

test_that("the result records the engine that ran: reference-only settings on records are a calculation from the summaries", {
  ds <- as_records(example_dataset())
  expect_equal(route_calculation("COMMENSURATE", ds, list(), "psborrow2")$route, "records")
  calc <- route_calculation("COMMENSURATE", ds, list(tau_fixed = 1), "rstan")
  expect_equal(calc[c("route", "engine")], list(route = "summary", engine = "rstan"))
  expect_match(calc$records_not_used, "tau_fixed, drop_external")
  expect_equal(route_calculation("COMMENSURATE", ds, list(), "rstan")$records_not_used, "the configuration names engine rstan")
  expect_null(route_calculation("COMMENSURATE", example_dataset(), list(), "rstan")$records_not_used)   # no records at all
})
