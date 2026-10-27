#!/usr/bin/env Rscript
# Operating characteristics by simulation, in-process (no per-replicate R start-up). The logic and the spec format are in
# R/80_simulate.R (binary or continuous endpoint; historical data fixed or redrawn in every replicate).
#   Rscript exec/simulate.R --spec spec.json --out oc.json [--reps-out reps.csv.gz] [--map-cache map_cache.rds]
# --map-cache: MAP priors prefit by exec/prefit_map.R for a fixed history (every scenario then uses the identical prior).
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
spec_path <- get_arg("--spec"); out_path <- get_arg("--out")
if (is.null(spec_path) || is.null(out_path)) stop("usage: simulate.R --spec <json> --out <json> [--reps-out <csv[.gz]>] [--map-cache <rds>]")
out <- simulate_oc(read_json_file(spec_path), reps_out = get_arg("--reps-out"), map_cache = get_arg("--map-cache"))
jsonlite::write_json(out, out_path, auto_unbox = TRUE, digits = NA, null = "null", pretty = TRUE)
cat("wrote", out_path, "\n")
