#!/usr/bin/env Rscript
# The MAP priors a prefit cache holds (exec/prefit_map.R), listed exactly as exec/simulate.R reports the priors of a
# fixed-history run given that cache (R/80_simulate.R, sim_map_priors_file), so scripts/certify_calibration.py can
# compare a cache with the digest a screening run recorded before it writes certification specs.
#   Rscript exec/map_priors.R --map-cache map_cache.rds --out map_priors.json
args <- commandArgs(trailingOnly = TRUE)
get_arg <- function(flag) { i <- match(flag, args); if (is.na(i) || i == length(args)) NULL else args[i + 1] }
root <- Sys.getenv("BORROWENGINES_ROOT", unset = "")
if (!nzchar(root)) {
  this <- sub("^--file=", "", grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE))
  root <- normalizePath(file.path(dirname(this), "..")); Sys.setenv(BORROWENGINES_ROOT = root)
}
if (file.exists(file.path(root, "renv", "activate.R"))) { Sys.setenv(RENV_PATHS_LIBRARY = file.path(root, "renv", "library")); source(file.path(root, "renv", "activate.R")) }
for (f in sort(list.files(file.path(root, "R"), pattern = "\\.R$", full.names = TRUE))) source(f)
cache_path <- get_arg("--map-cache"); out_path <- get_arg("--out")
if (is.null(cache_path) || is.null(out_path)) stop("usage: map_priors.R --map-cache <rds> --out <json>")
# the options of exec/simulate.R's output, so the JSON (and its digest) is the one a run reports
jsonlite::write_json(list(map_priors = sim_map_priors_file(cache_path)), out_path, auto_unbox = TRUE, digits = NA, null = "null", pretty = TRUE)
cat("wrote", out_path, "\n")
