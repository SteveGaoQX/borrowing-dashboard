#!/usr/bin/env Rscript
# Operating characteristics of any configuration on participant-level replicates, in-process, every replicate x
# configuration through run_configuration() (the dispatcher of an analysis run), so the numbers are those of the
# platform's engines with the platform's checks (PS_SAM, PSCL, the anchors, ...).
#   Rscript exec/simulate_participant_level.R --spec spec.json --reps reps.csv --out oc.json [--reps-out reps.csv.gz] [--history hist.csv]
# reps.csv: participant-level replicates written by a Python driver (scripts/run_oc_ps_sam.py: column `rep`, then the
#   columns of dynborrow.sim.participants), so the data-generating process has exactly one implementation (Python).
# spec: {cell_id, endpoint: binary | continuous, truth: {true_effect, true_control, sigma}, configurations
#        [{config_id, method_id, params}], estimand, execution {n_draws, credible_level}, rule {threshold, probability}}
# --history: a FIXED set of external-control records (same columns) appended to every replicate, which then holds only the
# current trial (fixed-history designs, scripts/calibrate_oc_covariate.py).
# Each replicate becomes a dataset (aggregate view computed from its records, one external study EXT1, records in a
# temporary CSV); every configuration gets the engine seed = the replicate number, as the anchors of exec/simulate_pscl.R.
# A frequentist engine (PSCL) reports a Wald interval and no posterior probability; its decision is the same one-sided rule
# in Wald form, reject when the lower bound of the (2 probability - 1) interval exceeds the threshold, recorded as
# prob = Phi((estimate - threshold) / SE) with SE = interval width / (2 z), so that prob > probability is that rule.
# The summaries are those of the aggregate simulator (R/80_simulate.R: sim_extract, sim_summarise, paired differences
# against NO_BORROW), plus the propensity-score diagnostics of the methods that report them (PS_SAM).
# Optional spec fields (fair-start benchmark, docs/design/BENCHMARK_TRACK_P.md; absent = the output is exactly as before):
#   reference_config   config_id of the paired reference (default NO_BORROW, else the first configuration)
#   benchmark_outputs  true: each result also reports both failure conventions (R/81_benchmark_decisions.R: decisions,
#                      no_decision, rejection_rate_defined, rejection_rate_all_replicates and its MC SE, the paired
#                      every-replicate difference against the reference with its own MC SE) and mean_effect_se (posterior
#                      SD or frequentist SE); the --reps-out table gains effect_se and keeps 12 significant digits.
args <- commandArgs(trailingOnly = TRUE)
get_arg <- function(flag) { i <- match(flag, args); if (is.na(i) || i == length(args)) NULL else args[i + 1] }
root <- Sys.getenv("BORROWENGINES_ROOT", unset = "")
if (!nzchar(root)) {
  this <- sub("^--file=", "", grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE))
  root <- normalizePath(file.path(dirname(this), "..")); Sys.setenv(BORROWENGINES_ROOT = root)
}
if (file.exists(file.path(root, "renv", "activate.R"))) { Sys.setenv(RENV_PATHS_LIBRARY = file.path(root, "renv", "library")); source(file.path(root, "renv", "activate.R")) }
for (f in sort(list.files(file.path(root, "R"), pattern = "\\.R$", full.names = TRUE))) source(f)
options(borrowengines.skip_ess = TRUE)   # the methods' own ESS variants; the comparison block's ELIR ESS is still computed
spec_path <- get_arg("--spec"); reps_path <- get_arg("--reps"); out_path <- get_arg("--out"); reps_out <- get_arg("--reps-out"); hist_path <- get_arg("--history")
if (is.null(spec_path) || is.null(reps_path) || is.null(out_path)) stop("usage: simulate_participant_level.R --spec <json> --reps <csv> --out <json> [--reps-out <csv[.gz]>] [--history <csv>]")
spec <- read_json_file(spec_path)
all_reps <- read_records_csv(reps_path)                  # id, study, source and arm as text (R/03_participant_level.R)
history <- if (!is.null(hist_path)) read_records_csv(hist_path)
if (!is.null(history) && (any(history$source != "historical") || any(all_reps$source != "current")))
  stop("with --history the replicates must hold current-trial records only and the history external records only")
ep <- spec$endpoint; cont <- identical(ep, "continuous")
covs <- c("x1", "x2", "x3", "x4")
t0 <- spec$truth
truth <- list(effect = if (cont) "mean_difference" else "risk_difference", control = if (cont) "mean_control" else "p_control",
              true_effect = t0$true_effect, true_control = t0$true_control, sigma = t0$sigma)
rule <- list(threshold = spec$rule$threshold %||% 0, probability = spec$rule$probability %||% 0.975, direction = "greater")
rules <- sim_rules(truth, rule)
est <- spec$estimand
vague_sd <- if (cont) need_normal_prior(est$control_vague_prior, "estimand.control_vague_prior")$sd else NA_real_
cfgs <- spec$configurations; K <- length(cfgs)
bench <- isTRUE(spec$benchmark_outputs)
work <- tempfile("pl_rep_"); dir.create(work); on.exit(unlink(work, recursive = TRUE), add = TRUE)
csv <- file.path(work, "rep.participants.csv")

rep_dataset <- function(d) {
  summ <- function(m) {
    y <- d$outcome[m]
    if (cont) list(n = length(y), mean = mean(y), sd = stats::sd(y)) else list(n = length(y), x = as.integer(sum(y)))
  }
  ds <- list(schema_version = "0.1", dataset_id = paste0(spec$cell_id, "_rep"),
             endpoint = if (cont) list(type = "continuous", name = "outcome score", direction = "higher_is_better") else list(type = "binary", name = "response"),
             design = list(arms = 2, randomized = TRUE),
             current = list(treatment = summ(d$source == "current" & d$arm == "treatment"), control = summ(d$source == "current" & d$arm == "control")),
             historical = list(c(list(study_id = "EXT1", arm = "control"), summ(d$source == "historical"), list(endpoint_definition_matches = TRUE))),
             participant_level = list(path = basename(csv), format = "csv",
                                      columns = list(id = "id", source = "source", arm = "arm", outcome = "outcome", covariates = as.list(covs), study = "study")),
             provenance = list(source = "synthetic", created_at = "sim"))
  attr(ds, "base_dir") <- work
  ds
}

# per-replicate extras: the effect's posterior SD (variance calibration) and the propensity-score diagnostics of the
# methods that report them (PS_SAM): Kish n*, trimmed fraction of the external controls, signed SMD of each covariate
# after PS weighting (and the largest |SMD|), and the delta actually used (a rule such as 0.2 x current-control sd varies)
EXTRA_FIELDS <- c("effect_sd", "kish_ess", "trimmed_frac", "max_abs_smd_after", paste0("smd_after_", covs), "delta")
extra_extract <- function(r) {
  b <- r$borrowing %||% list(); p <- b$ps_diagnostics; cd <- b$conflict_diagnostics %||% list()
  out <- stats::setNames(rep(NA_real_, length(EXTRA_FIELDS)), EXTRA_FIELDS)
  out["effect_sd"] <- sim_num(r$estimates[[truth$effect]]$sd); out["delta"] <- sim_num(cd$delta)
  if (is.null(p)) return(out)
  smd <- vapply(p$smd$rows, function(s) sim_num(s$after_weighting), numeric(1))
  names(smd) <- vapply(p$smd$rows, function(s) as.character(s$covariate), character(1))
  out[paste0("smd_after_", covs)] <- smd[covs]
  out[c("kish_ess", "trimmed_frac")] <- c(sim_num(p$weighting$kish_ess), p$trimming$n_trimmed / p$trimming$n_external)
  if (any(is.finite(smd))) out["max_abs_smd_after"] <- max(abs(smd[is.finite(smd)]))
  out
}

wald_prob <- function(r, v) {
  iv <- r$estimates[[truth$effect]]$interval
  if (!identical(iv$type, "wald_confidence") || !all(is.finite(v[c("est", "lo", "hi")]))) return(NA_real_)
  se <- (v[["hi"]] - v[["lo"]]) / (2 * stats::qnorm(1 - (1 - (iv$level %||% 0.95)) / 2))
  if (!(se > 0)) return(NA_real_)                                   # a degenerate interval decides nothing
  if (!isTRUE(abs((iv$level %||% 0.95) - (2 * rule$probability - 1)) < 1e-9)) stop("the Wald interval level must equal 2 x rule probability - 1")
  stats::pnorm((v[["est"]] - rule$threshold) / se)
}

by_rep <- split(all_reps[setdiff(names(all_reps), "rep")], all_reps$rep)
reps <- sort(as.integer(names(by_rep))); R <- length(reps)
vals <- lapply(seq_len(K), function(k) matrix(NA_real_, R, length(SIM_FIELDS), dimnames = list(NULL, SIM_FIELDS)))
psv <- lapply(seq_len(K), function(k) matrix(NA_real_, R, length(EXTRA_FIELDS), dimnames = list(NULL, EXTRA_FIELDS)))
failed <- warned <- integer(K); secs <- numeric(K); first_error <- first_warning <- rep(NA_character_, K); first_ok <- vector("list", K)
errors <- lapply(seq_len(K), function(k) character())
effect_se <- matrix(NA_real_, R, K)                                 # benchmark_outputs: posterior SD or frequentist SE of the effect
t_start <- proc.time()[["elapsed"]]
for (i in seq_len(R)) {
  d <- by_rep[[as.character(reps[i])]]
  if (!is.null(history)) d <- rbind(d, history[names(d)])
  utils::write.csv(d, csv, row.names = FALSE)
  ds <- rep_dataset(d)
  execution <- utils::modifyList(spec$execution, list(seed = as.integer(reps[i])))
  for (k in seq_len(K)) {
    env <- list(config = cfgs[[k]], estimand = est, execution = execution, decision_rules = rules)
    tk <- proc.time()[["elapsed"]]
    r <- suppressMessages(run_configuration(env, ds))
    secs[k] <- secs[k] + proc.time()[["elapsed"]] - tk
    if (length(r$warnings)) { warned[k] <- warned[k] + 1L; if (is.na(first_warning[k])) first_warning[k] <- r$warnings[[1]] }
    if (!identical(r$status, "ok")) {
      failed[k] <- failed[k] + 1L; errors[[k]] <- c(errors[[k]], r$error %||% "unknown error")
      if (is.na(first_error[k])) first_error[k] <- r$error %||% "unknown error"
      next
    }
    if (is.null(first_ok[[k]])) first_ok[[k]] <- r
    vals[[k]][i, ] <- sim_extract(r, ds, truth, ep, vague_sd)
    if (!is.finite(vals[[k]][i, "prob"])) vals[[k]][i, "prob"] <- wald_prob(r, vals[[k]][i, ])
    psv[[k]][i, ] <- extra_extract(r)
    if (bench) { e <- r$estimates[[truth$effect]]; effect_se[i, k] <- sim_num(e$sd %||% e$se) }
  }
  if (i %% 250 == 0 || i == R) cat(sprintf("  replicate %d/%d (%.0fs)\n", i, R, proc.time()[["elapsed"]] - t_start))
}

ref_k <- match("NO_BORROW", vapply(cfgs, function(cfg) cfg$method_id, character(1)), nomatch = 1L)
if (!is.null(spec$reference_config)) {
  ref_k <- match(spec$reference_config, vapply(cfgs, function(cfg) cfg$config_id, character(1)))
  if (is.na(ref_k)) stop(sprintf("reference_config %s is not a configuration of this spec", spec$reference_config))
}
results <- lapply(seq_len(K), function(k) {
  s <- sim_summarise(cfgs[[k]], vals[[k]], R, failed[k], warned[k], secs[k], first_error[k], first_warning[k], first_ok[[k]],
                     truth, rule, ep, vals[[ref_k]])
  ok <- is.finite(vals[[k]][, "est"]); w <- vals[[k]][ok, "weight"]
  extra <- list()
  if (any(is.finite(w)) && identical(cfgs[[k]]$method_id, "PS_SAM"))
    extra$weight_quantiles <- as.list(stats::setNames(unname(stats::quantile(w, c(0.1, 0.25, 0.5, 0.75, 0.9), na.rm = TRUE)), c("q10", "q25", "q50", "q75", "q90")))
  for (f in EXTRA_FIELDS) { m <- sim_mean_se(psv[[k]][ok, f]); if (!is.null(m$mean)) extra[[paste0("mean_", f)]] <- m$mean }
  dl <- psv[[k]][ok, "delta"]; if (sum(is.finite(dl)) > 1) extra$sd_delta <- stats::sd(dl[is.finite(dl)])
  # failures grouped by message, numbers masked
  if (identical(first_ok[[k]]$estimates[[truth$effect]]$interval$type, "wald_confidence"))
    extra$rejection_rule <- sprintf("one-sided Wald test: the lower bound of the %g%% Wald interval > %g", 100 * (2 * rule$probability - 1), rule$threshold)
  if (failed[k]) extra$error_counts <- as.list(table(substr(gsub("[0-9]+(\\.[0-9]+)?(e-?[0-9]+)?", "#", errors[[k]]), 1, 120)))
  if (bench) {
    bd <- bench_decisions(vals[[k]][, "prob"], if (k != ref_k) vals[[ref_k]][, "prob"], rule$probability)
    extra <- c(extra, bd[setdiff(names(bd), "reps")])
    m <- sim_mean_se(effect_se[ok, k]); if (!is.null(m$mean)) extra$mean_effect_se <- m$mean
  }
  c(s[setdiff(names(s), names(extra))], extra)
})
for (r in results)
  cat(sprintf("%-14s fitted=%d reject=%.3f cover=%.3f bias=%+.4g rmse=%.4g ctl_bias=%+.4g w=%s kish=%s trim=%s smd=%s (%.0fs)\n", r$config_id, r$fitted,
              r$rejection_rate %||% NA, r$coverage %||% NA, r$bias %||% NA, r$rmse %||% NA, r$bias_control %||% NA, format(r$mean_weight %||% NA, digits = 3),
              format(r$mean_kish_ess %||% NA, digits = 4), format(r$mean_trimmed_frac %||% NA, digits = 3), format(r$mean_max_abs_smd_after %||% NA, digits = 3), r$seconds))
if (!is.null(reps_out)) {
  tab <- do.call(rbind, lapply(seq_len(K), function(k) data.frame(rep = reps, config_id = cfgs[[k]]$config_id,
                                                                   if (bench) signif(cbind(vals[[k]], psv[[k]], effect_se = effect_se[, k]), 12)
                                                                   else signif(cbind(vals[[k]], psv[[k]]), 8), check.names = FALSE)))
  con <- if (grepl("\\.gz$", reps_out)) gzfile(reps_out, "w") else file(reps_out, "w")
  utils::write.csv(tab, con, row.names = FALSE); close(con)
}
out <- list(cell = spec[setdiff(names(spec), "configurations")], endpoint = ep, reps = R, reference_config = cfgs[[ref_k]]$config_id,
            truth = truth[c("effect", "control", "true_effect", "true_control")], rule = rule, results = results,
            provenance = list(r_version = R.version.string, package_versions = package_versions(c("RBesT", "SAMprior", "MatchIt", "psrwe")),
                              timestamp = format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z"), seconds = proc.time()[["elapsed"]] - t_start))
jsonlite::write_json(out, out_path, auto_unbox = TRUE, digits = NA, null = "null", pretty = TRUE)
cat(sprintf("wrote %s (%d reps, %.0fs)\n", out_path, R, out$provenance$seconds))
