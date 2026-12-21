# Old engines vs hdbayes for PP_FIXED, NPP, NO_BORROW and FULL_POOL (binary, continuous) on the same datasets: the tables
# in docs/design/POWER_PRIOR_HDBAYES.md. Run from engines/:
#   Rscript exec/compare_power_prior_hdbayes.R [out.csv] [pp npp anchors]   (no part named: all three)
# Default MCMC settings of the hdbayes engine (4 chains x 2000 draws), seed 2026.
root <- normalizePath(Sys.getenv("BORROWENGINES_ROOT", unset = getwd()))
Sys.setenv(BORROWENGINES_ROOT = root)
for (f in sort(list.files(file.path(root, "R"), pattern = "\\.R$", full.names = TRUE))) source(f)
out_csv <- commandArgs(trailingOnly = TRUE)[1]
parts <- commandArgs(trailingOnly = TRUE)[-1]
want <- function(part) !length(parts) || part %in% parts

example <- function(name) {
  p <- file.path(root, "..", "examples", "datasets", paste0(name, ".json"))
  ds <- read_json_file(p); attr(ds, "base_dir") <- dirname(p); ds
}
cont <- function(id, hist, ctl = list(n = 30, mean = 10.4, sd = 4.2), trt = list(n = 60, mean = 12.5, sd = 4.5))
  list(schema_version = "0.1", dataset_id = id, endpoint = list(type = "continuous", name = "score", direction = "higher_is_better"),
       design = list(arms = 2, randomized = TRUE), current = list(treatment = trt, control = ctl), historical = hist,
       provenance = list(source = "synthetic", created_at = "2026-12-20"))
h <- function(id, n, mean, sd) list(study_id = id, arm = "control", n = n, mean = mean, sd = sd)
bin_est <- list(quantities = list("p_control", "p_treatment", "risk_difference"), treatment_prior = list(dist = "beta", a = 1, b = 1),
                control_vague_prior = list(dist = "beta", a = 1, b = 1))
cont_est <- function(ds) {   # the example plan's flat priors, N(0, (100 sigma_ref)^2) (plans.py)
  f <- list(dist = "normal", mean = 0, sd = 100 * as.numeric(ds$current$control$sd))
  list(quantities = list("mean_control", "mean_treatment", "mean_difference"), treatment_prior = f, control_vague_prior = f)
}

binary <- list(concordant = example("synthetic_concordant_v1"), conflict = example("synthetic_conflict_v1"),
               as_placebo = example("rbest_as_placebo"), pscl_imbalanced = example("synthetic_pscl_imbalanced_v1"))
continuous <- list(two_studies = cont("two_studies", list(h("H1", 100, 10, 4), h("H2", 80, 11, 5))),
                   conflict = cont("conflict", list(h("H1", 100, 16, 4), h("H2", 80, 15, 4))),
                   unequal_sd = cont("unequal_sd", list(h("H1", 200, 10.4, 8.4))),
                   one_study = cont("one_study", list(h("H1", 150, 11, 4.2))),
                   crohn = example("rbest_crohn"), pscl_continuous = example("synthetic_pscl_continuous_imbalanced_v1"))

run <- function(ds, method, params, est) {
  env <- list(config = list(config_id = "cmp", method_id = method, params = params), estimand = est,
              execution = list(seed = 2026, n_draws = 40000, credible_level = 0.95), decision_rules = list(), method_version = "3.0")
  t0 <- Sys.time(); r <- run_configuration(env, ds); dt <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
  if (!identical(r$status, "ok")) stop(sprintf("%s %s: %s", ds$dataset_id, method, r$error))
  q <- names(r$estimates); e <- r$estimates; cd <- r$borrowing$conflict_diagnostics %||% list()
  a0 <- if (method %in% c("NO_BORROW", "FULL_POOL")) "-" else if (method == "NPP") {
    if (!is.null(cd$a0_posterior_mean_by_study)) paste(sprintf("%.3f", unlist(cd$a0_posterior_mean_by_study)), collapse = "/")
    else sprintf("%.3f (common)", cd$a0_posterior_mean)
  } else paste(format(unlist(params$a0)), collapse = "/")
  data.frame(dataset = ds$dataset_id, method = method, engine = r$engine$name,
             adjust = if (isFALSE(params$adjust)) "no" else if (length(cd$covariates)) "yes" else "-",
             a0 = a0, control_mean = e[[q[1]]]$mean, control_sd = e[[q[1]]]$sd, treatment_mean = e[[q[2]]]$mean,
             treatment_sd = e[[q[2]]]$sd, effect_mean = e[[q[3]]]$mean, effect_sd = e[[q[3]]]$sd,
             outcome_sd_median = cd$outcome_sd_posterior_median %||% NA_real_, divergences = cd$divergent_transitions %||% NA_integer_,
             max_rhat = cd$max_rhat %||% NA_real_, seconds = dt)
}

rows <- list()
if (want("pp")) {
for (nm in names(binary)) {
  ds <- binary[[nm]]
  rows[[length(rows) + 1]] <- run(ds, "PP_FIXED", list(a0 = 0.5, engine = "analytic"), bin_est)
  rows[[length(rows) + 1]] <- run(ds, "PP_FIXED", list(a0 = 0.5, engine = "hdbayes"), bin_est)
  if (!is.null(ds$participant_level)) rows[[length(rows) + 1]] <- run(ds, "PP_FIXED", list(a0 = 0.5, engine = "hdbayes", adjust = FALSE), bin_est)
}
ds <- binary$concordant   # per-study a0
rows[[length(rows) + 1]] <- run(ds, "PP_FIXED", list(a0 = c(0.2, 0.5, 0.8), engine = "analytic"), bin_est)
rows[[length(rows) + 1]] <- run(ds, "PP_FIXED", list(a0 = c(0.2, 0.5, 0.8), engine = "hdbayes"), bin_est)
for (nm in names(continuous)) {
  ds <- continuous[[nm]]; est <- cont_est(ds)
  rows[[length(rows) + 1]] <- run(ds, "PP_FIXED", list(a0 = 0.5, engine = "analytic"), est)
  rows[[length(rows) + 1]] <- run(ds, "PP_FIXED", list(a0 = 0.5, engine = "hdbayes"), est)
  if (!is.null(ds$participant_level)) rows[[length(rows) + 1]] <- run(ds, "PP_FIXED", list(a0 = 0.5, engine = "hdbayes", adjust = FALSE), est)
}
}
if (want("npp")) {
for (nm in names(binary)) {
  ds <- binary[[nm]]
  rows[[length(rows) + 1]] <- run(ds, "NPP", list(engine = "quadrature"), bin_est)
  rows[[length(rows) + 1]] <- run(ds, "NPP", list(engine = "hdbayes"), bin_est)
  if (!is.null(ds$participant_level)) rows[[length(rows) + 1]] <- run(ds, "NPP", list(engine = "hdbayes", adjust = FALSE), bin_est)
}
for (nm in names(continuous)) {
  ds <- continuous[[nm]]; est <- cont_est(ds)
  rows[[length(rows) + 1]] <- run(ds, "NPP", list(engine = "quadrature"), est)
  rows[[length(rows) + 1]] <- run(ds, "NPP", list(engine = "hdbayes"), est)
  if (!is.null(ds$participant_level)) rows[[length(rows) + 1]] <- run(ds, "NPP", list(engine = "hdbayes", adjust = FALSE), est)
}
}
if (want("anchors")) {   # NO_BORROW / FULL_POOL 2.0: hdbayes (glm.post / glm.pp at a0 = 1) against the closed form
for (m in c("NO_BORROW", "FULL_POOL")) for (set in list(binary, continuous)) for (nm in names(set)) {
  ds <- set[[nm]]; est <- if (identical(set, binary)) bin_est else cont_est(ds)
  rows[[length(rows) + 1]] <- run(ds, m, list(engine = "analytic"), est)
  rows[[length(rows) + 1]] <- run(ds, m, list(engine = "hdbayes"), est)
  if (!is.null(ds$participant_level)) rows[[length(rows) + 1]] <- run(ds, m, list(engine = "hdbayes", adjust = FALSE), est)
}
}
tab <- do.call(rbind, rows)
num <- vapply(tab, is.numeric, logical(1))
tab[num] <- lapply(tab[num], function(x) signif(x, 4))
print(tab, row.names = FALSE)
if (!is.na(out_csv)) utils::write.csv(tab, out_csv, row.names = FALSE)
