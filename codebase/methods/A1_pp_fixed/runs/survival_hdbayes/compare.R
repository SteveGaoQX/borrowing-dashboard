# PP_FIXED 2.0 / NPP 2.0 on survival: the hdbayes engine (35_engine_power_prior_survival.R) against the previous engines
# (PP_FIXED engine analytic, NPP engine quadrature) on the survival datasets the tests use and one with conflict.
# Writes compare_results.json and compare_results.md next to this file. From the repository root:
#   Rscript codebase/methods/A1_pp_fixed/runs/survival_hdbayes/compare.R
# Needs hdbayes 0.2.0, cmdstanr and CmdStan, and DYNBORROW_LOCAL_STAN=1. About 3 minutes on the Mac mini.
args <- commandArgs(FALSE)
here <- dirname(normalizePath(sub("^--file=", "", args[grep("^--file=", args)])))
root <- normalizePath(file.path(here, "..", "..", "..", "..", ".."))
for (f in sort(list.files(file.path(root, "engines", "R"), pattern = "\\.R$", full.names = TRUE))) source(f)
source(file.path(root, "engines", "tests", "testthat", "helper-survival.R"))   # surv_dataset, surv_estimand
example <- function(name) { p <- file.path(root, "examples", "datasets", paste0(name, ".json")); d <- read_json_file(p); attr(d, "base_dir") <- dirname(p); d }

datasets <- list(
  test_helper = surv_dataset(),
  synthetic_survival_v1 = example("synthetic_survival_v1"),
  synthetic_pskm_v1 = example("synthetic_pskm_v1"),
  conflict = surv_dataset(hist = list(list(r = c(60, 42, 36), E = c(400, 340, 520)), list(r = c(45, 36, 27), E = c(330, 260, 380)))))
notes <- c(test_helper = "engines/tests/testthat/helper-survival.R surv_dataset(): 3 intervals, two external studies, summaries only",
           synthetic_survival_v1 = "examples/datasets: 6 intervals, three external studies (one with records), no covariates",
           synthetic_pskm_v1 = "examples/datasets: records with covariates age_std, stage3, ecog1 (hdbayes adjusts for them; the previous engines cannot)",
           conflict = "test_helper with external hazards about three times the current control's")
env <- function(method_id, params, log_hr = TRUE, seed = 20261220, shape = 0.001, rate = 0.001)
  list(config = list(config_id = tolower(method_id), method_id = method_id, role = "primary", label = method_id, params = params),
       estimand = surv_estimand(log_hr = log_hr, shape = shape, rate = rate), execution = list(seed = seed, n_draws = 20000, credible_level = 0.95),
       decision_rules = list(), data_hash = "sha256:compare", config_hash = "sha256:compare", method_version = "2.0")
grab <- function(r, label, ds) {
  if (!identical(r$status, "ok")) return(data.frame(dataset = ds, run = label, status = r$status, error = r$error))
  e <- r$estimates; g <- function(q, f) if (is.null(e[[q]])) NA_real_ else e[[q]][[f]]
  cd <- r$borrowing$conflict_diagnostics
  data.frame(dataset = ds, run = label, status = "ok", error = NA_character_, t_star = r$survival$t_star,
             log_hr = g("log_hr", "mean"), log_hr_sd = g("log_hr", "sd"),
             rmst_diff = g("rmst_difference", "mean"), rmst_diff_sd = g("rmst_difference", "sd"),
             surv_c = g("survival_control", "mean"), surv_c_sd = g("survival_control", "sd"),
             surv_t = g("survival_treatment", "mean"),
             a0 = r$borrowing$weight$value, a0_sd = cd$a0_posterior_sd %||% NA_real_,
             mcse_log_hr = cd$log_hr_posterior_mcse %||% NA_real_, mcse_a0 = cd$a0_posterior_mcse %||% NA_real_,
             grid_refinements = cd$a0_grid_refinements %||% NA_integer_,
             data_source = cd$data_source %||% NA_character_, runtime_s = r$provenance$runtime_s)
}
rows <- list()
for (nm in names(datasets)) {
  ds <- datasets[[nm]]
  runs <- list(
    "PP_FIXED a0=0.5, analytic (previous)" = env("PP_FIXED", list(a0 = 0.5, engine = "analytic")),
    "PP_FIXED a0=0.5, hdbayes" = env("PP_FIXED", list(a0 = 0.5)),
    "PP_FIXED a0=0.5, hdbayes, flat baseline (half-normal sd 1e4)" = env("PP_FIXED", list(a0 = 0.5, baseline_prior = list(dist = "half_normal", sd = 1e4))),
    # the previous engine with Gamma(1, 1e-8) priors: flat on the hazard, as hdbayes' half-normal(0, 10) nearly is
    "PP_FIXED a0=0.5, analytic, Gamma(1, 1e-8) priors" = env("PP_FIXED", list(a0 = 0.5, engine = "analytic"), shape = 1, rate = 1e-8),
    "NPP Beta(1,1), quadrature (previous)" = env("NPP", list(engine = "quadrature"), log_hr = FALSE),
    "NPP Beta(1,1), quadrature, Gamma(1, 1e-8) priors" = env("NPP", list(engine = "quadrature"), log_hr = FALSE, shape = 1, rate = 1e-8),
    "NPP Beta(1,1), hdbayes" = env("NPP", list()))
  for (lab in names(runs)) {
    cat(nm, "|", lab, "\n")
    rows[[length(rows) + 1]] <- grab(run_configuration(runs[[lab]], ds), lab, nm)
  }
}
all_cols <- unique(unlist(lapply(rows, names)))
tab <- do.call(rbind, lapply(rows, function(x) { x[setdiff(all_cols, names(x))] <- NA; x[all_cols] }))
jsonlite::write_json(list(created = format(Sys.time(), "%Y-%m-%d %H:%M %Z"), hdbayes = as.character(utils::packageVersion("hdbayes")),
                          cmdstan = as.character(cmdstanr::cmdstan_version()), n_draws = 20000, datasets = as.list(notes), rows = tab),
                     file.path(here, "compare_results.json"), auto_unbox = TRUE, digits = 6, pretty = TRUE, na = "null")
f <- function(x, d = 3) ifelse(is.na(x), "—", formatC(x, format = "f", digits = d))
md <- c("| dataset | run | log HR (sd) | RMST diff (sd) | S_c(t*) | S_t(t*) | a0 (sd) | data | s |", "|---|---|---|---|---|---|---|---|---|")
for (i in seq_len(nrow(tab))) with(tab[i, ], md <<- c(md, if (status != "ok") sprintf("| %s | %s | failed: %s |||||||", dataset, run, error) else
  sprintf("| %s | %s | %s (%s) | %s (%s) | %s | %s | %s%s | %s | %.1f |", dataset, run, f(log_hr), f(log_hr_sd), f(rmst_diff), f(rmst_diff_sd),
          f(surv_c), f(surv_t), f(a0), if (is.na(a0_sd)) "" else sprintf(" (%s)", f(a0_sd)), ifelse(is.na(data_source), "", data_source), runtime_s)))
writeLines(c(sprintf("hdbayes %s, CmdStan %s, 20,000 draws, t* = default; MCSE of the hdbayes log HR about %s.",
                     utils::packageVersion("hdbayes"), cmdstanr::cmdstan_version(), f(max(tab$mcse_log_hr, na.rm = TRUE), 4)), "",
             sprintf("- %s: %s", names(notes), notes), "", md), file.path(here, "compare_results.md"))
cat(md, sep = "\n")
