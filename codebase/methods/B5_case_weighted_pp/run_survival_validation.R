# Validate the existing survival implementation and save four scoped runs.
# Rscript --vanilla codebase/methods/B5_case_weighted_pp/run_survival_validation.R
# Requires installed testthat/jsonlite/survival/MASS/ks and Git. No installation.
arg <- grep("^--file=", commandArgs(), value = TRUE)
if (length(arg) != 1L) stop("Run with Rscript")
repo <- normalizePath(file.path(dirname(normalizePath(sub("^--file=", "", arg))), "..", "..", ".."))
setwd(repo)
if (dir.exists(file.path(repo, "codebase", ".library")))
  .libPaths(c(.libPaths(), file.path(repo, "codebase", ".library")))
for (p in c("testthat", "jsonlite", "survival", "MASS", "ks"))
  if (!requireNamespace(p, quietly = TRUE)) stop("Required package unavailable: ", p)
started <- proc.time()[["elapsed"]]
collector <- new.env(parent = emptyenv())
environment <- new.env(parent = globalenv())
environment$b5_validation_collector <- collector
tests <- testthat::test_dir(file.path(repo, "engines", "tests", "testthat"),
  filter = "^cwpp-survival$", env = environment, reporter = "summary", stop_on_failure = TRUE)
tests <- as.data.frame(tests)
stopifnot(nrow(tests) == 9L, !any(tests$skipped), !any(tests$error), !any(tests$failed > 0))
checks <- do.call(rbind, collector$rows)
stopifnot(all(checks$passed[checks$required]), length(collector$outputs) == 6L)
packages <- c("testthat", "jsonlite", "survival", "MASS", "ks")
versions <- as.list(setNames(vapply(packages, function(p) as.character(packageVersion(p)), ""), packages))
engine <- "codebase/methods/B5_case_weighted_pp/code/freq_ppp_repaired.R"
baseline <- "edf404e"
baseline_engine <- "codebase/own_projects/RWD_survival/R/func/ppp_method/freq_ppp.R"   # the copy before the repairs
object <- paste0(baseline, ":", baseline_engine)
original_source <- system2("git", c("show", object), stdout = TRUE)
if (!is.null(attr(original_source, "status"))) stop("Cannot read baseline source")
original <- collector$load(original_source)
current <- collector$load()
ds <- collector$fixture()
old <- collector$run(ds, raw_weight = .4, sut = original)
new <- collector$run(ds, raw_weight = .4, sut = current)
reference_rmst <- (1 - exp(-.1 * 5)) / .1 + exp(-.1 * 5) * (1 - exp(-.4 * 5)) / .4
repairs <- list(
  terminal_censoring = list(original_count = sum(old$calls[[2]]$data$censor),
    repaired_count = sum(new$calls[[2]]$data$censor),
    raw_terminal_count = sum(ds$E == 1 & ds$event == 0)),
  RMST_zero_included = list(
    original = original$calc_marginal_rmst(0, c(interval1 = log(.1), interval2 = log(.4)), c(0, 5), 10),
    repaired = current$calc_marginal_rmst(0, c(interval1 = log(.1), interval2 = log(.4)), c(0, 5), 10),
    expected = reference_rmst),
  RMST_zero_omitted = list(
    original = original$calc_marginal_rmst(0, c(interval0 = log(.1), interval1 = log(.4)), 5, 10),
    repaired = current$calc_marginal_rmst(0, c(interval0 = log(.1), interval1 = log(.4)), 5, 10),
    expected = reference_rmst),
  RMST_time_scale = list(
    original = original$calc_marginal_rmst(0, c(interval0 = log(1e-12)), 0, 1e12),
    repaired = current$calc_marginal_rmst(0, c(interval0 = log(1e-12)), 0, 1e12),
    expected = -expm1(-1) / 1e-12))
provenance <- list(engine = engine, baseline_revision = baseline, baseline_engine = baseline_engine,
  baseline_blob = system2("git", c("rev-parse", object), stdout = TRUE),
  current_blob = system2("git", c("hash-object", engine), stdout = TRUE),
  R = R.version.string, platform = R.version$platform, packages = versions,
  RNGkind = as.list(RNGkind()), elapsed_seconds = proc.time()[["elapsed"]] - started)
inputs <- list(
  list(records = collector$fixtures$likelihood, cutpoints = c(0, 5), fixed_external_weights = c(0, .25, 1)),
  list(hazards = list(event = c(.2, .4), censoring = c(.1, .05)),
       coefficients = list(x1 = .25, x2 = -.2), observation_covariates = list(x1 = .6, x2 = 1),
       scaled_observations_z = c(.05, .3, 1, 2, 5), predictive_draws = 65536L,
       predictive_seeds = c(72000L, 72001L), p_values = c(1, 1.5, 3), t_values = c(0, .95, .99)),
  list(records = collector$fixtures[c("compatible", "shift", "heavy_censoring")],
       cutpoints = c(0, 5), parameter_draws = 2L, predictive_draws = 2048L,
       fit_seeds = c(73001L, 73002L, 73003L)),
  list(linear_predictors = c(-.5, 0, .7), hazards = c(.1, .4),
       cutpoint_forms = list(c(0, 5), 5), coefficient_label_origins = c(0, 1),
       horizons = c(0, 2, 5, 10), small_hazard = 1e-12, long_horizon = 1e12,
       permutation_records = collector$fixtures$likelihood))
# The settings and seeds each case actually used (test-cwpp-survival.R, b5_run and b5_fixture). Every fit uses cut
# points 0 and 5, covariates x1 and x2, c_star 0.5, q 20, rmst_tau 10 and power_eta 0.975; p_star is 1.5 unless
# a case says otherwise. Fixture seed = b5_fixture(seed); fit seed = set.seed() before fit_adaptive_ph.
fit_common <- list(cutpoints = c(0, 5), cov_names = c("x1", "x2"), c_star = .5, q = 20, rmst_tau = 10,
                   power_eta = .975, p_star = 1.5)
case_settings <- list(
  list(fixed_weight_fits = list(fixture_seed = 61001L, fit_seed = 71001L, external_weights = c(0, .25, 1),
         p_star = 1, discounting = "off (g_c returns 1)", Box_p_values = "replaced by the fixed weight",
         nsamp_param = 1L, nrep = 2048L)),
  list(Box_compatibility = list(predictive_seeds = c(72000L, 72001L), predictive_draws = 65536L,
         fit = "none (functions evaluated directly)"),
       shrinkage_discount = list(p_values = c(1, 1.5, 3), t_values = c(0, .95, .99), fit = "none")),
  list(terminal_censoring = list(fixture_seed = 61001L, fit_seed = 71001L, Box_p_values = "replaced by 0.4",
         nsamp_param = 1L, nrep = 2048L),
       compatible = list(fixture_seed = 61001L, fixture = "external_shift 0, external_censor 0.10",
         fit_seed = 73001L, nsamp_param = 2L, nrep = 2048L),
       shift = list(fixture_seed = 61002L, fixture = "external_shift log(2), external_censor 0.10",
         fit_seed = 73002L, nsamp_param = 2L, nrep = 2048L),
       heavy_censoring = list(fixture_seed = 61003L, fixture = "external_shift 0, external_censor 0.20",
         fit_seed = 73003L, nsamp_param = 2L, nrep = 2048L),
       guard_no_external_censoring = list(fixture_seed = 61009L,
         fixture = "external_censor 0.20; external censorings before time 5 turned into events",
         fit_seed = 73009L, nsamp_param = 1L, nrep = 256L, expected = "stops with the no-censoring message"),
       short_external_followup = list(fixture_seed = 61010L,
         fixture = "external follow-up cut at 4.5 (cut points 0, 5) and, second, at 8 (cut points 0, 3, 9); trial followed to 12",
         fit_seed = 73010L, nsamp_param = 1L, nrep = 256L)),
  list(RMST_integration = list(cutpoint_forms = list(c(0, 5), 5), horizons = c(0, 2, 5, 10),
         fit = "none (calc_marginal_rmst evaluated directly)"),
       permutation = list(fixture_seed = 61001L, fit_seed = 71001L,
         Box_p_values = "replaced by plogis(x1) * 0.8 + 0.1", nsamp_param = 1L, nrep = 2048L)))
titles <- c("Weighted survival likelihood", "Compatibility and calibration functions",
            "Terminal censoring and adaptive pipeline", "Survival integration and invariances")
for (i in 1:4) {
  out <- file.path(repo, "codebase", "methods", "B5_case_weighted_pp", "runs", as.character(i))
  dir.create(out, recursive = TRUE, showWarnings = FALSE)
  write <- function(x, name) jsonlite::write_json(x, file.path(out, name), pretty = TRUE,
    auto_unbox = TRUE, digits = NA, null = "null", dataframe = "rows")
  x <- checks[checks$run == i, ]
  t <- tests[grepl(paste0("^CWPP run ", i, ":"), tests$test), ]
  outputs <- Filter(function(x) x$run == i, collector$outputs)
  write(list(title = titles[i], inputs = inputs[[i]]), "input.json")
  write(list(provenance = provenance, conditional_on_weights = TRUE, cutoff_quantile = .975,
    fit_settings_common = fit_common, cases = case_settings[[i]],
    original_default_draws = list(nsamp_param = 5L, nrep = 10000L),
    reference_discount_mapping = "g_c(A,t/2,400) = authors g(2A,t)",
    tolerance_policy = list(coefficients_absolute = 1e-6, score_absolute = 1e-5,
      SE_absolute = 1e-5, SE_reason = "default glm IRLS covariance approximation",
      RMST_absolute = 1e-8, Box_exact_integral_absolute = 1e-9,
      Box_KDE_accuracy_target = .03, Box_KDE_target_is_diagnostic = TRUE,
      authors_KDE_agreement = "1/65536 with identical predictive draws"),
    scope = "existing numeric-covariate PWE variant; no OC calibration or full-paper equivalence"), "params.json")
  write(list(checks = x[c("case", "quantity", "expected", "absolute_tolerance",
                         "values_compared", "required", "reference")]), "expected.json")
  write(list(title = titles[i], mathematical_checks = "passed",
    accuracy_status = if (any(!x$passed & !x$required)) "target_not_met" else "targets_met",
    test_groups = nrow(t), assertions_passed = sum(t$passed),
    required_numerical_checks = sum(x$required), required_failures = sum(!x$passed & x$required),
    values_compared = sum(x$values_compared),
    approximation_diagnostics = sum(!x$required),
    approximation_targets_not_met = sum(!x$passed & !x$required),
    outputs = outputs, repairs = if (i %in% c(3, 4)) repairs else NULL,
    provenance = provenance), "actual.json")
  utils::write.csv(x, file.path(out, "comparisons.csv"), row.names = FALSE)
  writeLines(trimws(capture.output(sessionInfo()), which = "right"), file.path(out, "sessionInfo.txt"))
}
cat(sprintf("\nB5: %d assertions passed, %d/%d required numerical checks passed; %d/%d approximation targets unmet.\n",
  sum(tests$passed), sum(checks$passed & checks$required), sum(checks$required),
  sum(!checks$passed & !checks$required), sum(!checks$required)))
cat("Saved runs/1-4. Mathematical checks are conditional on the existing model/weights; accuracy flags remain explicit.\n")
