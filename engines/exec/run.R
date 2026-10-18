#!/usr/bin/env Rscript
# CLI entry used by the Python orchestrator:
#   Rscript exec/run.R --envelope envelope.json --data dataset.json --out result.json
# Sources the package R files directly (no installation step needed during development).
args <- commandArgs(trailingOnly = TRUE)
get_arg <- function(flag) { i <- match(flag, args); if (is.na(i) || i == length(args)) NULL else args[i + 1] }
root <- Sys.getenv("BORROWENGINES_ROOT", unset = "")
if (!nzchar(root)) {
  this <- sub("^--file=", "", grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE))
  root <- normalizePath(file.path(dirname(this), ".."))
  Sys.setenv(BORROWENGINES_ROOT = root)
}
if (file.exists(file.path(root, "renv", "activate.R"))) {
  Sys.setenv(RENV_PATHS_LIBRARY = file.path(root, "renv", "library"))
  source(file.path(root, "renv", "activate.R"))
}
for (f in sort(list.files(file.path(root, "R"), pattern = "\\.R$", full.names = TRUE))) source(f)
suppressPackageStartupMessages({ requireNamespace("jsonlite", quietly = TRUE) })
if ("--selftest" %in% args) {
  cat(jsonlite::toJSON(list(engines_root = root, packages = package_versions()), auto_unbox = TRUE, pretty = TRUE), "\n")
  quit(status = 0)
}
env_path <- get_arg("--envelope"); data_path <- get_arg("--data"); out_path <- get_arg("--out")
if (is.null(env_path) || is.null(data_path) || is.null(out_path)) stop("usage: run.R --envelope <json> --data <json> --out <json>")
envelope <- read_json_file(env_path)
dataset <- read_json_file(data_path)
attr(dataset, "base_dir") <- dirname(normalizePath(data_path))  # participant-level paths are relative to dataset.json
result <- run_configuration(envelope, dataset)
write_result_json(result, out_path)
cat(sprintf("%s %s -> %s\n", result$config_id, result$status, out_path))
quit(status = if (identical(result$status, "ok")) 0 else 3)
