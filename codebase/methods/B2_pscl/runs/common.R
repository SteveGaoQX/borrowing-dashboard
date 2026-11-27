# Shared by B2 runs/1, 2, 3, 5: load the platform's engine files (no installation needed) and the example datasets.
# Run each run.R from its own folder: cd runs/<k> && Rscript run.R
repo <- normalizePath(file.path("..", "..", "..", "..", ".."))
Sys.setenv(BORROWENGINES_ROOT = file.path(repo, "engines"))
for (f in sort(list.files(file.path(repo, "engines", "R"), pattern = "\\.R$", full.names = TRUE))) source(f)
suppressPackageStartupMessages({ library(psrwe); library(jsonlite) })
examples_dir <- file.path(repo, "examples", "datasets")

dataset <- function(file) { p <- file.path(examples_dir, file); ds <- read_json_file(p); attr(ds, "base_dir") <- dirname(p); ds }
pscl_env <- function(A, allocation = "distance", n_strata = 5, continuous = FALSE) {
  est <- if (continuous) list(quantities = list("mean_control", "mean_treatment", "mean_difference"),
                              treatment_prior = list(dist = "normal", mean = 0, sd = 1000),
                              control_vague_prior = list(dist = "normal", mean = 0, sd = 1000)) else
    list(quantities = list("p_control", "p_treatment", "risk_difference"),
         treatment_prior = list(dist = "beta", a = 1, b = 1), control_vague_prior = list(dist = "beta", a = 1, b = 1))
  list(config = list(config_id = "pscl", method_id = "PSCL", role = "primary", label = "PSCL",
                     params = list(total_borrow = A, n_strata = n_strata, allocation = allocation, stderr_method = "jk")),
       estimand = est, execution = list(seed = if (continuous) 11 else 7, n_draws = 20000, credible_level = 0.95),
       decision_rules = list(), data_hash = "sha256:runs", config_hash = "sha256:runs", method_version = "1.0")
}
sha256_file <- function(p) { if (nzchar(Sys.which("sha256sum"))) strsplit(system2("sha256sum", shQuote(p), stdout = TRUE), " ")[[1]][1] else NA }
versions <- function() list(R = R.version.string, psrwe = as.character(packageVersion("psrwe")))
# compare a named list of numbers with a frozen copy (expected.json) at a tolerance; returns the max abs difference
max_abs_diff <- function(a, b) max(abs(unlist(a) - unlist(b)))
finish <- function(res, ok) {
  res$pass <- ok
  write_json(res, "actual.json", auto_unbox = TRUE, digits = NA, pretty = TRUE)
  cat(if (ok) "PASS\n" else "FAIL\n"); if (!ok) quit(status = 1)
}
