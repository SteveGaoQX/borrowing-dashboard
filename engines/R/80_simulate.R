# Operating characteristics by simulation (exec/simulate.R is the command-line entry; docs/design/OC_CONTINUOUS.md has
# the continuous grid). Both endpoints. The historical data are either FIXED, one realised history used unchanged in
# every replicate (the design question "given this history, how do the methods behave?"; the OC are then conditional on
# that history), or REDRAWN in every replicate from generating parameters (the binary grid_v1). Every replicate x
# configuration goes through run_configuration(), the dispatcher of an analysis run, so a method added there (engine and,
# for continuous data, CONTINUOUS_METHODS) can be simulated without changes here.
#
# Spec (JSON):
#   scenario_id, seed, reps, reps_by_method (optional {METHOD: reps}), configurations [{config_id, method_id, params}],
#   estimand, execution {n_draws, credible_level}, rule {threshold, probability, direction (optional)}
#   endpoint      absent or {type: "binary"} | {type: "continuous", name, direction: higher_is_better | lower_is_better}
#   history_mode  "fixed" | "redraw"; absent = "redraw" (the specs written before 2026-10-27, grid_v1 among them)
#   binary        n_treatment, n_control, p_treatment, p_control; historical [{study_id, n, p}] (redraw) or [{study_id, n, x}] (fixed)
#   continuous    n_treatment, n_control and the true mean_treatment, mean_control, sd_treatment, sd_control;
#                 historical [{study_id, n, mean, sd}] = the observed summaries (fixed) or the true study mean and SD (redraw);
#                 current_sd "sampled" (default: arm sds drawn from their sampling distribution, then plugged in by the
#                 engines as known) | "true" (arm sds equal the true SDs: the known-SD benchmark)
#   engine_seed_offset  optional, default 0: the engines' seed is (replicate seed + offset); 0 = the replicate's data seed,
#                 as in the original simulator; a nonzero offset keeps the posterior draws off the data stream
#   configuration rule  optional {probability}: this configuration's own decision threshold, replacing rule.probability
#                 for it alone (2026-10-31, the threshold-calibrated trial-only reference of
#                 docs/design/BENCHMARK_TRACK_S_BINARY.md); absent = the spec's rule, as before
#   paired_references  optional [config_id, ...]: every result also gets paired_differences against each of these
#                 configurations (rejection and squared-error differences over the replicates both fitted, each side
#                 at its own threshold), besides the default paired reference
# Replicate i draws its data with seed (seed * 1000 + i); every configuration starts from the same random-number state
# after the data are drawn and gets the same engine seed, so all configurations see the same datasets and random numbers.

sim_endpoint <- function(spec) {
  e <- spec$endpoint
  (if (is.list(e)) e$type else e) %||% "binary"
}

sim_history_mode <- function(spec) {
  m <- spec$history_mode %||% "redraw"
  if (!(identical(m, "fixed") || identical(m, "redraw"))) stop("history_mode must be 'fixed' or 'redraw'", call. = FALSE)
  m
}

sim_check_spec <- function(spec, ep, mode) {
  need <- function(ok, msg) if (!isTRUE(ok)) stop(msg, call. = FALSE)
  need(ep %in% c("binary", "continuous"), "spec endpoint type must be 'binary' or 'continuous'")
  need(length(spec$configurations) > 0, "spec has no configurations")
  for (cfg in spec$configurations) if (!is.null(cfg$rule)) {
    p <- cfg$rule$probability
    need(is.list(cfg$rule) && identical(names(cfg$rule), "probability") && is.numeric(p) && length(p) == 1 && is.finite(p) && p > 0 && p < 1,
         sprintf("configuration %s: rule must be {probability: a number strictly between 0 and 1}", cfg$config_id %||% "?"))
  }
  ids <- vapply(spec$configurations, function(cfg) as.character(cfg$config_id %||% NA), character(1))
  need(all(unlist(spec$paired_references %||% list()) %in% ids), "paired_references must name configurations of the spec")
  need(is.numeric(spec$seed) && is.numeric(spec$reps) && spec$reps >= 1, "spec needs a numeric seed and reps >= 1")
  has <- function(obj, keys) all(vapply(keys, function(k) !is.null(obj[[k]]), logical(1)))
  if (ep == "binary") {
    need(has(spec, c("n_treatment", "n_control", "p_treatment", "p_control")), "binary spec needs n_treatment, n_control, p_treatment and p_control")
    keys <- c("n", if (mode == "fixed") "x" else "p")
  } else {
    need(has(spec, c("n_treatment", "n_control", "mean_treatment", "mean_control", "sd_treatment", "sd_control")),
         "continuous spec needs n_treatment, n_control, mean_treatment, mean_control, sd_treatment and sd_control")
    need((spec$current_sd %||% "sampled") %in% c("sampled", "true"), "current_sd must be 'sampled' or 'true'")
    keys <- c("n", "mean", "sd")
    for (cfg in spec$configurations) check_continuous_engine(cfg$method_id, cfg$params %||% list())   # 90_run.R: fail before the loop
  }
  need(all(vapply(spec$historical %||% list(), has, logical(1), keys = keys)),
       sprintf("%s history (%s endpoint) needs %s for every historical study", mode, ep, paste(keys, collapse = ", ")))
  invisible(TRUE)
}

# Binary: the draw order of the original simulator (historical counts, then treatment, then control) is kept, so the
# grid_v1 specs (redraw) reproduce exactly; a fixed history uses the given counts and draws nothing for them.
sim_dataset_binary <- function(spec, rep_seed, mode) {
  set.seed(rep_seed)
  hist <- lapply(spec$historical, function(h) list(study_id = h$study_id, arm = "control", n = h$n,
                                                    x = if (mode == "fixed") h$x else stats::rbinom(1, h$n, h$p)))
  list(schema_version = "0.1", dataset_id = sprintf("%s_rep", spec$scenario_id), endpoint = list(type = "binary", name = "response"),
       design = list(arms = 2, randomized = TRUE),
       current = list(treatment = list(n = spec$n_treatment, x = stats::rbinom(1, spec$n_treatment, spec$p_treatment)),
                      control = list(n = spec$n_control, x = stats::rbinom(1, spec$n_control, spec$p_control))),
       historical = hist, provenance = list(source = "synthetic", created_at = "sim"))
}

# Continuous: normal outcomes generated exactly through their sufficient statistics, arm mean = mu + sigma / sqrt(n) Z
# and arm sd = sigma sqrt(qchisq(U, n - 1) / (n - 1)) with Z ~ N(0, 1) and U ~ U(0, 1) independent. The engines then
# plug the arm sd in as the known SD (docs/design/CONTINUOUS_ENDPOINT.md), so the OC include that approximation;
# current_sd = "true" gives the known-SD benchmark (same deviates, arm sd = sigma).
sim_arm_normal <- function(n, mu, sigma, z, u, sd_known = FALSE)
  list(n = n, mean = mu + sigma / sqrt(n) * z, sd = if (sd_known) sigma else sigma * sqrt(stats::qchisq(u, n - 1) / (n - 1)))

# The current trial is drawn first, in a fixed order (Z_t, Z_c, U_t, U_c; the chi-square by inversion, so each draw uses
# a fixed number of uniforms): scenarios that share the seed see the same standardised deviates whatever their sizes,
# history or truth (common random numbers across scenarios). A redrawn history comes after.
sim_dataset_continuous <- function(spec, rep_seed, mode) {
  set.seed(rep_seed)
  z <- stats::rnorm(2); u <- stats::runif(2)
  known <- identical(spec$current_sd, "true")
  trt <- sim_arm_normal(spec$n_treatment, spec$mean_treatment, spec$sd_treatment, z[1], u[1], known)
  ctl <- sim_arm_normal(spec$n_control, spec$mean_control, spec$sd_control, z[2], u[2], known)
  hist <- lapply(spec$historical, function(h) {
    s <- if (mode == "fixed") list(n = h$n, mean = h$mean, sd = h$sd) else {
      zh <- stats::rnorm(1); uh <- stats::runif(1)
      sim_arm_normal(h$n, h$mean, h$sd, zh, uh)
    }
    c(list(study_id = h$study_id, arm = "control"), s)
  })
  ep <- spec$endpoint
  list(schema_version = "0.1", dataset_id = sprintf("%s_rep", spec$scenario_id),
       endpoint = list(type = "continuous", name = ep$name %||% "outcome", direction = ep$direction %||% "higher_is_better"),
       design = list(arms = 2, randomized = TRUE), current = list(treatment = trt, control = ctl),
       historical = hist, provenance = list(source = "synthetic", created_at = "sim"))
}

sim_dataset <- function(spec, rep_seed, ep = sim_endpoint(spec), mode = sim_history_mode(spec)) {
  if (ep == "continuous") sim_dataset_continuous(spec, rep_seed, mode) else sim_dataset_binary(spec, rep_seed, mode)
}

sim_truth <- function(spec, ep) {
  if (ep == "continuous") list(effect = "mean_difference", control = "mean_control",
                               true_effect = spec$mean_treatment - spec$mean_control, true_control = spec$mean_control, sigma = spec$sd_control)
  else list(effect = "risk_difference", control = "p_control", true_effect = spec$p_treatment - spec$p_control, true_control = spec$p_control)
}

# One-sided superiority rule on the effect quantity; a continuous endpoint where lower is better tests P(MD < threshold).
sim_rule <- function(spec, ep) {
  r <- spec$rule %||% list()
  lower <- ep == "continuous" && identical(spec$endpoint$direction, "lower_is_better")
  list(threshold = r$threshold %||% 0, probability = r$probability %||% 0.975, direction = r$direction %||% if (lower) "less" else "greater")
}

sim_rules <- function(truth, rule)
  list(list(name = "rule", quantity = truth$effect, direction = rule$direction, threshold = rule$threshold, probability = rule$probability))

sim_num <- function(x) if (is.null(x) || !length(x)) NA_real_ else as.numeric(x)[1]

SIM_FIELDS <- c("est", "lo", "hi", "ctl", "ctl_sd", "prob", "weight", "post_inf_w", "ess", "ess_sigma", "frac", "precision_gain", "borrowed")

# Binary: how many patients' worth of information the current-control posterior holds beyond the no-borrowing analysis.
# A Beta(a, b) posterior with mean p has p (1 - p) / Var = a + b + 1, and the no-borrowing posterior Beta(a0 + x,
# b0 + n_c - x) under the vague prior Beta(a0, b0) has a + b = n_c + a0 + b0, so
#   borrowed = p (1 - p) / Var - 1 - (n_c + a0 + b0)
# is 0 without borrowing and a0 sum n_h for a fixed power prior; for mixture and MCMC posteriors it is the size of the
# Beta with the same mean and variance (a prior-data conflict that widens the posterior gives a negative value). An
# engine with no posterior SD (test-then-pool) is read through its Beta-equivalent effective control prior
# (borrowing$control_prior_mixture) updated with the current control data: all or none of the historical patients.
sim_borrowed_patients <- function(r, c0, d, vague_ab) {
  n_c <- as.numeric(d$current$control$n)
  p <- sim_num(c0$mean); v <- sim_num(c0$sd)^2
  if (!is.finite(v)) {
    cpm <- r$borrowing$control_prior_mixture
    if (is.null(cpm) || !length(cpm)) return(NA_real_)
    m <- tryCatch(mixture_from_components(cpm), error = function(e) NULL)   # 21_comparison_metrics.R
    if (is.null(m)) return(NA_real_)
    x <- as.numeric(d$current$control$x)
    lw <- log(m$w) + lbeta(m$a + x, m$b + n_c - x) - lbeta(m$a, m$b); w <- exp(lw - max(lw)); w <- w / sum(w)
    a <- m$a + x; b <- m$b + n_c - x; mu <- a / (a + b)
    p <- sum(w * mu); v <- sum(w * (mu * (1 - mu) / (a + b + 1) + mu^2)) - p^2
  }
  if (!(is.finite(p) && p > 0 && p < 1 && is.finite(v) && v > 0)) return(NA_real_)
  p * (1 - p) / v - 1 - (n_c + vague_ab)
}

# Per-replicate numbers of one result (borrowed: binary only, sim_borrowed_patients above). Continuous only:
#   ess_sigma       the comparison block's prior ELIR ESS (patients with the observed current-control sd, which varies
#                   between replicates) re-expressed in patients with the true SD: ELIR is proportional to sigma^2.
#   precision_gain  sigma^2 (1 / Var_post - 1 / Var_nb): the posterior precision of the control mean gained over no
#                   borrowing, in current-control patients with the true SD; Var_post is the total posterior variance
#                   (mixtures included), Var_nb = 1 / (1 / s0^2 + n_c / s_c^2) the vague-prior posterior variance. It is
#                   a precision measure, not a count of patients actually borrowed: a biased posterior can score high,
#                   and a prior-data conflict that widens the posterior gives a negative value. For a fixed power prior it
#                   equals sigma^2 a0 sum_h n_h / s_h^2.
sim_extract <- function(r, d, truth, ep, vague_sd, vague_ab = NA_real_) {
  e <- r$estimates[[truth$effect]]; c0 <- r$estimates[[truth$control]]
  prob <- if (length(r$decision_probabilities)) r$decision_probabilities[[1]]$posterior_probability
          else if (length(r$frequentist_decisions)) 1 - r$frequentist_decisions[[1]]$p_value else NA_real_
  b <- r$borrowing %||% list(); cmp <- b$comparison %||% list()
  ctl_sd <- sim_num(c0$sd); ess <- sim_num(cmp$prior_ess_elir)
  ess_sigma <- precision_gain <- NA_real_
  if (ep == "continuous") {
    s_c <- as.numeric(d$current$control$sd); n_c <- as.numeric(d$current$control$n)
    ess_sigma <- ess * truth$sigma^2 / s_c^2
    if (is.finite(ctl_sd) && ctl_sd > 0) precision_gain <- truth$sigma^2 * (1 / ctl_sd^2 - (1 / vague_sd^2 + n_c / s_c^2))
  }
  c(est = sim_num(e$mean %||% e$estimate), lo = sim_num(e$interval$lower), hi = sim_num(e$interval$upper),
    ctl = sim_num(c0$mean %||% c0$estimate), ctl_sd = ctl_sd, prob = sim_num(prob), weight = sim_num(b$weight$value),
    post_inf_w = sim_num(b$conflict_diagnostics$posterior_informative_weight), ess = ess, ess_sigma = ess_sigma,
    frac = sim_num(cmp$borrowed_fraction), precision_gain = precision_gain,
    borrowed = if (ep == "binary") sim_borrowed_patients(r, c0, d, vague_ab) else NA_real_)
}

# Mean and Monte Carlo SE of the finite values, and how many there were; NULL mean when there are none (the field is
# then left out of the JSON).
sim_mean_se <- function(x) {
  x <- x[is.finite(x)]
  if (!length(x)) return(list(mean = NULL, se = NULL, n = 0L))
  list(mean = mean(x), se = if (length(x) > 1) stats::sd(x) / sqrt(length(x)) else NA_real_, n = length(x))
}

# Paired differences of one configuration's replicates v against a reference's: over the replicates both fitted with a
# decision, rejection (each at its own threshold) and squared error of the effect estimate.
sim_paired <- function(v, ref, rule, ref_rule, truth) {
  both <- is.finite(v[, "est"]) & is.finite(ref[, "est"]) & is.finite(v[, "prob"]) & is.finite(ref[, "prob"])
  d_rej <- (v[both, "prob"] > rule$probability) - (ref[both, "prob"] > ref_rule$probability)
  d_mse <- (v[both, "est"] - truth$true_effect)^2 - (ref[both, "est"] - truth$true_effect)^2
  list(paired_n = sum(both), rejection_diff = mean(d_rej), rejection_diff_mc_se = stats::sd(d_rej) / sqrt(sum(both)),
       mse_diff = mean(d_mse), mse_diff_mc_se = stats::sd(d_mse) / sqrt(sum(both)))
}

sim_summarise <- function(cfg, v, reps, failed, warned, secs, first_error, first_warning, first_ok, truth, rule, ep, ref, ref_rule = rule) {
  ok <- is.finite(v[, "est"]); n_ok <- sum(ok); m <- v[ok, , drop = FALSE]
  q <- failed / reps
  head <- list(config_id = cfg$config_id, method_id = cfg$method_id, params = cfg$params %||% list(),
               rule_probability = if (!is.null(cfg$rule)) rule$probability, reps = reps, fitted = n_ok, failed = failed,
               failure_rate = q, failure_rate_mc_se = sqrt(q * (1 - q) / reps), failure_rate_upper95 = stats::qbeta(0.95, failed + 1, reps - failed),
               first_error = if (failed) first_error, warned = warned, first_warning = if (warned) first_warning)
  if (n_ok == 0) return(c(head[!vapply(head, is.null, logical(1))], list(seconds = secs)))
  head <- head[!vapply(head, is.null, logical(1))]   # rule_probability only for a configuration with its own threshold
  est <- m[, "est"]; err <- est - truth$true_effect
  # each metric over the replicates where it is defined (all fitted replicates in practice; metric_n lists exceptions)
  has_p <- is.finite(m[, "prob"]); has_i <- is.finite(m[, "lo"]) & is.finite(m[, "hi"])
  n_p <- sum(has_p); n_i <- sum(has_i)
  rej <- mean(m[has_p, "prob"] > rule$probability)
  cover <- mean(m[has_i, "lo"] <= truth$true_effect & truth$true_effect <= m[has_i, "hi"]); width <- m[has_i, "hi"] - m[has_i, "lo"]
  rmse <- sqrt(mean(err^2))
  opt <- c(weight = "weight", post_inf_w = "post_inf_w", ess = "ess", ess_sigma = "ess_sigma", frac = "frac", precision_gain = "precision_gain",
           borrowed = "borrowed")
  ms <- lapply(opt, function(f) sim_mean_se(m[, f]))
  # paired differences with the reference configuration (NO_BORROW when present, else the first), over the replicates both fitted
  pd <- sim_paired(v, ref, rule, ref_rule, truth)
  out <- c(head, list(
    bias = mean(est) - truth$true_effect, bias_mc_se = stats::sd(est) / sqrt(n_ok), rmse = rmse,   # mean(est) - truth: the original simulator's arithmetic, bit for bit
    rmse_mc_se = if (rmse > 0) stats::sd(err^2) / (2 * rmse * sqrt(n_ok)) else 0, sd_estimate = stats::sd(est),
    bias_control = mean(m[, "ctl"]) - truth$true_control, bias_control_mc_se = stats::sd(m[, "ctl"]) / sqrt(n_ok),
    coverage = cover, coverage_mc_se = sqrt(cover * (1 - cover) / n_i),
    rejection_rate = rej, rejection_mc_se = sqrt(rej * (1 - rej) / n_p),
    rejection_is = if (abs(truth$true_effect) < 1e-12) "type_I_error" else "power",
    rejection_rule = if (cfg$method_id %in% c("TEST_THEN_POOL")) sprintf("one-sided test, p < %g", 1 - rule$probability)
                     else if (ep == "binary") sprintf("posterior probability > %g", rule$probability)
                     else sprintf("posterior probability of %s %s %g > %g", truth$effect, if (rule$direction == "less") "<" else ">", rule$threshold, rule$probability),
    mean_interval_width = mean(width), width_mc_se = stats::sd(width) / sqrt(n_i),
    mean_weight = ms$weight$mean, weight_mc_se = ms$weight$se,
    weight_definition = if (!is.null(first_ok)) first_ok$borrowing$weight$definition %||% NA else NA,
    mean_posterior_informative_weight = ms$post_inf_w$mean, posterior_informative_weight_mc_se = ms$post_inf_w$se,
    mean_prior_ess = ms$ess$mean, prior_ess_mc_se = ms$ess$se,
    mean_prior_ess_sigma = ms$ess_sigma$mean, prior_ess_sigma_mc_se = ms$ess_sigma$se,
    mean_borrowed_fraction = ms$frac$mean, borrowed_fraction_mc_se = ms$frac$se,
    mean_precision_gain = ms$precision_gain$mean, precision_gain_mc_se = ms$precision_gain$se,
    mean_borrowed_patients = ms$borrowed$mean, borrowed_patients_mc_se = ms$borrowed$se,
    metric_n = c(Filter(function(n) n < n_ok, list(rejection = n_p, coverage_width = n_i)),        # metrics missing in some fitted replicates
                 Filter(function(n) n > 0 && n < n_ok, lapply(ms, `[[`, "n"))),
    paired_n = pd$paired_n,
    rejection_diff_vs_reference = pd$rejection_diff, rejection_diff_mc_se = pd$rejection_diff_mc_se,
    mse_diff_vs_reference = pd$mse_diff, mse_diff_mc_se = pd$mse_diff_mc_se,
    prior_description_first_rep = if (!is.null(first_ok)) first_ok$borrowing$prior_description,
    max_rhat_first_rep = if (!is.null(first_ok)) first_ok$borrowing$conflict_diagnostics$max_rhat,
    seconds = secs))
  if (!length(out$metric_n)) out$metric_n <- NULL
  if (ep == "binary")   # the field names of the original simulator, read by scripts/collect_oc.py and scripts/oc_figure.py
    out <- c(out, list(bias_rd = out$bias, rmse_rd = rmse, sd_rd_estimate = out$sd_estimate, bias_pc = out$bias_control, coverage_rd = cover))
  out[!vapply(out, is.null, logical(1))]
}

# Run every configuration of one scenario. Replicates are the outer loop: one dataset per replicate, shared by every
# configuration, each of which starts from the random-number state right after the data were drawn (as when the original
# simulator redrew the data before each configuration). A fixed history also fixes the MAP prior, which depends on the
# history only: the MAP fit is memoised per (history, MAP settings) through options(borrowengines.map_cache)
# (14_engine_rmap.R). With map_cache = a prefit file (exec/prefit_map.R), every scenario that shares a history uses the
# identical, separately checked MAP prior and a missing one is an error; without it, the first replicate fits it with its
# own engine seed. With a redrawn history the cache is emptied at each replicate, which only shares a fit between
# configurations of the same replicate (identical to refitting it with the same seed).
simulate_oc <- function(spec, reps_out = NULL, map_cache = NULL, verbose = TRUE) {
  ep <- sim_endpoint(spec); mode <- sim_history_mode(spec)
  sim_check_spec(spec, ep, mode)
  truth <- sim_truth(spec, ep); rule <- sim_rule(spec, ep)
  est <- spec$estimand; ex <- spec$execution
  vague_sd <- if (ep == "continuous") need_normal_prior(est$control_vague_prior, "estimand.control_vague_prior")$sd else NA_real_
  vague_ab <- if (ep == "binary") with(est$control_vague_prior %||% list(a = 1, b = 1), as.numeric(a) + as.numeric(b)) else NA_real_
  offset <- as.numeric(spec$engine_seed_offset %||% 0)
  cfgs <- spec$configurations; K <- length(cfgs)
  rule_k <- lapply(cfgs, function(cfg) if (is.null(cfg$rule)) rule else utils::modifyList(rule, list(probability = as.numeric(cfg$rule$probability))))
  rules_k <- lapply(rule_k, function(r) sim_rules(truth, r))
  reps_cfg <- vapply(cfgs, function(cfg) as.integer((spec$reps_by_method %||% list())[[cfg$method_id]] %||% spec$reps), integer(1))
  R <- max(reps_cfg)
  vals <- lapply(seq_len(K), function(k) matrix(NA_real_, R, length(SIM_FIELDS), dimnames = list(NULL, SIM_FIELDS)))
  failed <- warned <- integer(K); secs <- numeric(K); first_error <- first_warning <- rep(NA_character_, K); first_ok <- vector("list", K)
  if (is.null(map_cache)) {
    cache <- new.env(parent = emptyenv())
  } else {
    if (mode != "fixed") stop("a prefit MAP cache needs history_mode 'fixed'", call. = FALSE)
    cache <- readRDS(map_cache); assign(".frozen", TRUE, envir = cache)
  }
  old <- options(borrowengines.map_cache = cache); on.exit(options(old), add = TRUE)
  t_start <- proc.time()[["elapsed"]]
  for (i in seq_len(R)) {
    rep_seed <- (spec$seed * 1000 + i) %% 2147483647        # keep inside R's integer range for any spec seed
    d <- sim_dataset(spec, rep_seed, ep, mode)
    rng <- get(".Random.seed", envir = globalenv())
    if (mode == "redraw") rm(list = ls(cache, all.names = TRUE), envir = cache)
    execution <- utils::modifyList(ex, list(seed = (rep_seed + offset) %% 2147483647))
    for (k in seq_len(K)) {
      if (i > reps_cfg[k]) next
      assign(".Random.seed", rng, envir = globalenv())
      env <- list(config = cfgs[[k]], estimand = est, execution = execution, decision_rules = rules_k[[k]])
      t0 <- proc.time()[["elapsed"]]
      r <- suppressMessages(run_configuration(env, d))
      secs[k] <- secs[k] + proc.time()[["elapsed"]] - t0
      if (length(r$warnings)) { warned[k] <- warned[k] + 1L; if (is.na(first_warning[k])) first_warning[k] <- r$warnings[[1]] }   # failed fits too
      if (!identical(r$status, "ok")) {
        failed[k] <- failed[k] + 1L
        if (is.na(first_error[k])) first_error[k] <- r$error %||% "unknown error"
        next
      }
      if (is.null(first_ok[[k]])) first_ok[[k]] <- r
      vals[[k]][i, ] <- sim_extract(r, d, truth, ep, vague_sd, vague_ab)
    }
    if (verbose && (i %% 500 == 0 || i == R)) cat(sprintf("  replicate %d/%d (%.0fs)\n", i, R, proc.time()[["elapsed"]] - t_start))
  }
  ref_k <- match("NO_BORROW", vapply(cfgs, function(cfg) cfg$method_id, character(1)), nomatch = 1L)   # the paired reference
  ids <- vapply(cfgs, function(cfg) as.character(cfg$config_id), character(1))
  extra <- match(unlist(spec$paired_references %||% list()), ids)
  results <- lapply(seq_len(K), function(k) {
    rk <- seq_len(reps_cfg[k])   # rows of the reference beyond its own reps are NA and drop out of the paired comparison
    r <- sim_summarise(cfgs[[k]], vals[[k]][rk, , drop = FALSE], reps_cfg[k], failed[k], warned[k], secs[k], first_error[k], first_warning[k],
                       first_ok[[k]], truth, rule_k[[k]], ep, vals[[ref_k]][rk, , drop = FALSE], rule_k[[ref_k]])
    if (length(extra) && is.finite(r$fitted) && r$fitted > 0) {
      sec <- r$seconds; r$seconds <- NULL
      r$paired_differences <- lapply(extra, function(j) c(list(reference = ids[j]), sim_paired(vals[[k]][rk, , drop = FALSE], vals[[j]][rk, , drop = FALSE],
                                                                                                 rule_k[[k]], rule_k[[j]], truth)))
      r$seconds <- sec   # seconds stays the last field
    }
    r
  })
  if (verbose) for (r in results)
    cat(sprintf("%-16s reps=%d fitted=%d reject=%.3f cover=%.3f bias=%+.4g rmse=%.4g w=%s ess=%s  (%.1fs)\n", r$config_id, r$reps, r$fitted,
                r$rejection_rate, r$coverage, r$bias, r$rmse, format(r$mean_weight %||% NA, digits = 3), format(r$mean_prior_ess_sigma %||% r$mean_prior_ess %||% NA, digits = 4), r$seconds))
  if (!is.null(reps_out)) {
    tab <- do.call(rbind, lapply(seq_len(K), function(k) data.frame(rep = seq_len(reps_cfg[k]), config_id = cfgs[[k]]$config_id,
                                                                     signif(vals[[k]][seq_len(reps_cfg[k]), , drop = FALSE], 8), check.names = FALSE)))
    con <- if (grepl("\\.gz$", reps_out)) gzfile(reps_out, "w") else file(reps_out, "w")
    utils::write.csv(tab, con, row.names = FALSE); close(con)
  }
  out <- list(scenario = spec[setdiff(names(spec), "configurations")], endpoint = ep, history_mode = mode,
              truth = list(effect = truth$effect, control = truth$control, true_effect = truth$true_effect, true_control = truth$true_control,
                           rule = rule),
              true_rd = if (ep == "binary") truth$true_effect, reference_config = cfgs[[ref_k]]$config_id, results = results,
              map_priors = if (mode == "fixed") sim_map_priors(cache),   # redraw: the cache only held the last replicate's priors
              provenance = list(r_version = R.version.string, package_versions = package_versions(), timestamp = format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z"),
                                seconds = proc.time()[["elapsed"]] - t_start, map_cache = if (!is.null(map_cache)) normalizePath(map_cache)))
  out[!vapply(out, is.null, logical(1))]
}

# The MAP priors a fixed-history run used (one line each), for the record; NULL for a redrawn history or no MAP method.
sim_map_priors <- function(cache) {
  keys <- ls(cache)
  if (!length(keys)) return(NULL)
  lapply(keys, function(k) {
    fm <- get(k, envir = cache); mix <- fm$map_mix; kp <- fm$cache_key
    list(endpoint = kp[[1]], settings = kp[[3]], fit_seed = fm$fit_seed, max_rhat = fm$max_rhat, n_components = ncol(mix),
         weight = unname(mix[1, ]), par1 = unname(mix[2, ]), par2 = unname(mix[3, ]),
         components = if (kp[[1]] %in% c("normal", "normal_single_study")) "normal {weight, mean, sd}" else "beta {weight, a, b}")
  })
}

# The same list for a prefit cache file (exec/map_priors.R): what a run given this file with --map-cache will report, so
# a cache can be checked against the priors a screening run recorded before any certification replicate is drawn.
sim_map_priors_file <- function(path) {
  need_package("RBesT")                     # as in a run, where the robust MAP engine has loaded it
  sim_map_priors(readRDS(path))
}

# ---- MAP prefit (exec/prefit_map.R) -----------------------------------------------------------------------------------
# Every configuration of every fixed-history spec runs once on the fixed history with a dedicated seed; the ones that
# fit a MAP prior (RMAP; SAM with informative_prior = "map") leave it in the cache, which is then saved and loaded frozen
# by every array task. No method list here: whatever the engines fit through fit_map_mixture* ends up in the cache.
sim_prefit_map <- function(specs, seed, cache = new.env(parent = emptyenv())) {
  old <- options(borrowengines.map_cache = cache); on.exit(options(old), add = TRUE)
  for (spec in specs) {
    ep <- sim_endpoint(spec); mode <- sim_history_mode(spec)
    if (mode != "fixed") stop(sprintf("%s: MAP prefit is for fixed-history specs only", spec$scenario_id), call. = FALSE)
    sim_check_spec(spec, ep, mode)
    d <- sim_dataset(spec, seed, ep, mode)                  # the current-trial part does not enter the MAP prior
    rules <- sim_rules(sim_truth(spec, ep), sim_rule(spec, ep))
    for (cfg in spec$configurations) {
      env <- list(config = cfg, estimand = spec$estimand, execution = utils::modifyList(spec$execution, list(seed = seed)), decision_rules = rules)
      r <- suppressMessages(run_configuration(env, d))
      if (!identical(r$status, "ok")) stop(sprintf("prefit run failed for %s / %s: %s", spec$scenario_id, cfg$config_id, r$error), call. = FALSE)
    }
  }
  cache
}

# Checks of each prefit MAP prior: convergence, how well the fitted mixture matches the MCMC predictive draws it
# approximates (quantiles, in MAP-SD units), its mean and ELIR ESS, and the same summaries refitted with another seed.
sim_map_report <- function(cache, check_seed) {
  probs <- c(0.025, 0.25, 0.5, 0.75, 0.975)
  lapply(ls(cache), function(k) {
    fm <- get(k, envir = cache); kp <- fm$cache_key; normal <- kp[[1]] %in% c("normal", "normal_single_study"); mix <- fm$map_mix
    summ <- function(f) {
      mx <- f$map_mix; s <- summary(mx)
      draws <- tryCatch(suppressWarnings(as.matrix(f$map_mcmc)[, "theta_resp_pred"]), error = function(e) NULL)
      qmix <- RBesT::qmix(mx, probs); qmc <- if (!is.null(draws)) unname(stats::quantile(draws, probs)) else rep(NA_real_, length(probs))
      ess <- tryCatch(unname(suppressMessages(if (normal) RBesT::ess(mx, "elir", sigma = f$sigma_h) else RBesT::ess(mx, "elir"))), error = function(e) NA_real_)
      list(map_mean = unname(s["mean"]), map_sd = unname(s["sd"]), quantiles_mixture = qmix, quantiles_mcmc = qmc,
           max_quantile_gap_in_sd = max(abs(qmix - qmc)) / unname(s["sd"]), ess_elir = ess, max_rhat = f$max_rhat,
           tau_median = tryCatch({ tq <- f$summary$tau; unname(tq[1, intersect(c("median", "50%"), colnames(tq))[1]]) }, error = function(e) NA_real_), n_components = ncol(mx))
    }
    # refit with the settings the entry was fitted with (an old entry's NULL meant the defaults of its time), so only the seed differs
    # one historical study (RMAP 1.7): the study itself, no MCMC and no seed, so the "refit" is the same prior
    refit <- if (isTRUE(fm$single_study)) fm else {
      fitted <- map_settings_as_fitted(kp[[1]], kp[[3]], if (normal) NULL else fm$tau_prior)
      if (normal) fit_map_mixture_normal_uncached(kp[[2]], fitted, list(seed = check_seed)) else fit_map_mixture_uncached(kp[[2]], fitted, list(seed = check_seed))
    }
    list(endpoint = kp[[1]], studies = kp[[2]], settings = kp[[3]], fit_seed = fm$fit_seed, probs = probs,
         mixture = list(weight = unname(mix[1, ]), par1 = unname(mix[2, ]), par2 = unname(mix[3, ])),
         sigma_reference = fm$sigma_h, fit = summ(fm), check_seed = check_seed, refit = summ(refit))
  })
}
