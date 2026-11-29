# Run the six mathematical validation groups and save the reproducible evidence.
# From the repository root:
# Rscript --vanilla codebase/methods/A8c_sam/run_survival_validation.R
# Requires installed testthat, jsonlite, RBesT and SAMprior; never installs packages.
file_arg <- grep("^--file=", commandArgs(), value = TRUE)
if (length(file_arg) != 1L) stop("Run this file with Rscript")
script <- normalizePath(sub("^--file=", "", file_arg))
repo <- normalizePath(file.path(dirname(script), "..", "..", ".."))
setwd(repo)
for (p in c("testthat", "jsonlite", "RBesT", "SAMprior"))
  if (!requireNamespace(p, quietly = TRUE)) stop("Install required package before running: ", p)

collector <- new.env(parent = emptyenv())
test_environment <- new.env(parent = globalenv())
test_environment$sam_validation_collector <- collector
started <- proc.time()[["elapsed"]]
results <- testthat::test_dir(file.path(repo, "engines", "tests", "testthat"),
  filter = "^sam-survival$", env = test_environment, reporter = "summary", stop_on_failure = TRUE)
counts <- as.data.frame(results)
if (nrow(counts) != 6L || any(counts$skipped) || any(counts$error) || any(counts$failed > 0))
  stop("All six mathematical test groups must run and pass before saving evidence")
comparisons <- do.call(rbind, collector$rows)
stopifnot(nrow(comparisons) > 0L, all(comparisons$passed), length(collector$outputs) == 11L)

# Reproduce the two defects against the original script in the recorded Git
# revision. The working script now contains only the three numerical repairs.
original <- new.env(parent = globalenv())
original$mixgamma <- RBesT::mixgamma
original$SAM_weight <- SAMprior::SAM_weight
original$SAM_prior <- SAMprior::SAM_prior
engine_relative <- "codebase/own_projects/RWD_survival/R/func/SAM_survival.R"
engine_path <- file.path(repo, engine_relative)
baseline_revision <- "edf404e"
baseline_object <- paste0(baseline_revision, ":", engine_relative)
baseline_source <- system2("git", c("show", baseline_object), stdout = TRUE)
if (!is.null(attr(baseline_source, "status"))) stop("Cannot read original script from Git: ", baseline_object)
baseline_connection <- textConnection(baseline_source)
source(baseline_connection, local = original)
close(baseline_connection)
stress <- collector$cases$package_underflow
stress_error <- tryCatch({
  original$SAM_survival(collector$records(stress), delta = stress$delta)
  "no error"
}, error = function(e) conditionMessage(e))
zero <- collector$cases$zero_current_events
set.seed(123)
old_zero <- suppressMessages(original$SAM_survival(collector$records(zero), delta = zero$delta))
repaired <- new.env(parent = globalenv())
repaired$mixgamma <- RBesT::mixgamma
repaired$SAM_prior <- SAMprior::SAM_prior
sys.source(engine_path, envir = repaired)
set.seed(123)
new_zero <- repaired$SAM_survival(collector$records(zero), delta = zero$delta)
zero_reference <- comparisons$expected[
  comparisons$case == "zero_current_events" & comparisons$quantity == "benefit_probability"]
stress_reference <- comparisons$expected[
  comparisons$case == "package_underflow" & comparisons$quantity == "SAM_weight"]

out <- file.path(repo, "codebase", "methods", "A8c_sam", "runs", "1")
dir.create(out, recursive = TRUE, showWarnings = FALSE)
write_json <- function(x, name) jsonlite::write_json(x, file.path(out, name),
  pretty = TRUE, auto_unbox = TRUE, digits = NA, null = "null", dataframe = "rows", matrix = "rowmajor")
write_json(list(
  model = "constant-hazard exponential with independent right censoring",
  fixture_rule = paste("For each arm n=max(events,20); observed times=T*(1:n)/sum(1:n);",
                      "first D records have event=1, remainder are censored.",
                      "E/C/Z are mutually exclusive history/control/treatment indicators."),
  hand_counted_records = collector$hand_records,
  scenarios = collector$cases), "input.json")
write_json(list(
  engine = engine_relative, original_revision = baseline_revision,
  historical_prior = "Gamma(D_h,T_h), shape/rate; D_h must be positive",
  vague_control_prior = "Gamma(0.001,0.001), unchanged fixed prototype setting",
  treatment_prior = "Gamma(b0_nf,c0_nf); defaults 0.001,0.001",
  cutoff = .95, probability_draws = 10000L, sampler_draws = 60000L,
  end_to_end_seeds = as.list(setNames(4000L + seq_along(collector$cases), names(collector$cases))),
  sampler_seed = 20261129L, tiny_shape_sampler_seed = 20261130L,
  invariance_seed = 17L, original_defect_seed = 123L,
  tolerances = list(algebra_absolute = 1e-10, quadrature_absolute = 1e-8,
                    probability = "6*sqrt(p*(1-p)/n)+1/n, p from exact Beta CDF",
                    sampler_moments = "6 MCSE using exact variance/fourth central moment",
                    exact_zero_component_weights = 0),
  scope = "mathematical correctness conditional on the SAM weight; no OC calibration or Table S4 reproduction"),
  "params.json")
write_json(list(
  references = c("individual censored likelihood products", "independent log-likelihood ratios",
                 "raw likelihood-times-prior quadrature", "Gamma conjugacy",
                 "Gamma mixture moments/CDFs", "exact Beta identity for hazard comparison",
                 "independent integral of treatment CDF times control density"),
  comparisons = comparisons[c("case", "quantity", "expected", "absolute_tolerance", "reference")]),
  "expected.json")
write_json(list(
  status = "passed", tests = nrow(counts), assertions_passed = sum(counts$passed),
  failed = sum(counts$failed), errors = sum(counts$error), skipped = sum(counts$skipped),
  numerical_comparisons = nrow(comparisons), numerical_failures = sum(!comparisons$passed),
  scenarios = length(collector$outputs), seconds = proc.time()[["elapsed"]] - started,
  versions = as.list(setNames(vapply(c("testthat", "jsonlite", "RBesT", "SAMprior"),
    function(p) as.character(packageVersion(p)), ""), c("testthat", "jsonlite", "RBesT", "SAMprior"))),
  r = R.version.string, platform = R.version$platform,
  source_repairs = list(
    weight_underflow = list(original_error = stress_error,
      upstream_weight = collector$upstream_stress_weight, expected_weight = stress_reference,
      repaired_weight = collector$outputs$package_underflow$wSAM),
    tiny_shape_ties = list(seed = 123L, n_draws = 10000L,
      original_probability = old_zero$prob_gt_zero, repaired_probability = new_zero$prob_gt_zero,
      exact_probability = zero_reference),
    baseline_revision = baseline_revision,
    baseline_git_blob = system2("git", c("rev-parse", baseline_object), stdout = TRUE),
    repaired_script_md5 = unname(tools::md5sum(engine_path))),
  outputs = collector$outputs), "actual.json")
utils::write.csv(comparisons, file.path(out, "comparisons.csv"), row.names = FALSE)
writeLines(trimws(capture.output(sessionInfo()), which = "right"), file.path(out, "sessionInfo.txt"))
cat(sprintf("\nSaved runs/1: %d assertions and %d numerical comparisons passed across %d scenarios.\n",
            sum(counts$passed), nrow(comparisons), length(collector$outputs)))
