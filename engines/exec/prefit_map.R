#!/usr/bin/env Rscript
# Prefit the MAP priors of a fixed-history OC grid once, with a dedicated seed (R/80_simulate.R, sim_prefit_map), and
# check them (convergence, mixture vs MCMC quantiles, ESS, a refit with a second seed). The array tasks load the cache
# frozen (exec/simulate.R --map-cache), so every scenario that shares a history uses the identical MAP prior.
#   Rscript exec/prefit_map.R --specs specs.jsonl --out map_cache.rds --report map_priors.json [--seed 101] [--check-seed 202]
# --specs: the spec bundle of scripts/make_oc_grid_continuous.py (one spec per line).
args <- commandArgs(trailingOnly = TRUE)
get_arg <- function(flag) { i <- match(flag, args); if (is.na(i) || i == length(args)) NULL else args[i + 1] }
root <- Sys.getenv("BORROWENGINES_ROOT", unset = "")
if (!nzchar(root)) {
  this <- sub("^--file=", "", grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE))
  root <- normalizePath(file.path(dirname(this), "..")); Sys.setenv(BORROWENGINES_ROOT = root)
}
if (file.exists(file.path(root, "renv", "activate.R"))) { Sys.setenv(RENV_PATHS_LIBRARY = file.path(root, "renv", "library")); source(file.path(root, "renv", "activate.R")) }
for (f in sort(list.files(file.path(root, "R"), pattern = "\\.R$", full.names = TRUE))) source(f)
options(borrowengines.skip_ess = TRUE)
bundle <- get_arg("--specs"); out <- get_arg("--out"); report <- get_arg("--report")
if (is.null(bundle) || is.null(out) || is.null(report)) stop("usage: prefit_map.R --specs <specs.jsonl> --out <rds> --report <json> [--seed N] [--check-seed N]")
seed <- as.integer(get_arg("--seed") %||% 101); check_seed <- as.integer(get_arg("--check-seed") %||% 202)
lines <- readLines(bundle); lines <- lines[nzchar(lines)]
specs <- lapply(lines, jsonlite::fromJSON, simplifyVector = FALSE)
t0 <- Sys.time()
cache <- sim_prefit_map(specs, seed)
saveRDS(cache, out)
rep <- sim_map_report(cache, check_seed)
jsonlite::write_json(list(seed = seed, check_seed = check_seed, n_specs = length(specs), priors = rep,
                          provenance = list(r_version = R.version.string, package_versions = package_versions(), timestamp = format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z"),
                                            seconds = as.numeric(difftime(Sys.time(), t0, units = "secs")))),
                     report, auto_unbox = TRUE, digits = NA, null = "null", pretty = TRUE)
for (p in rep) cat(sprintf("%-7s %d studies, settings %s: mean %.4g sd %.4g, ESS %.1f, Rhat %.3f, mixture-vs-MCMC quantile gap %.3f SD | seed %d refit: mean %.4g sd %.4g ESS %.1f\n",
                           p$endpoint, length(p$studies$n), gsub("\\s+", " ", paste(deparse(p$settings$tau_prior), collapse = "")), p$fit$map_mean, p$fit$map_sd,
                           p$fit$ess_elir, p$fit$max_rhat, p$fit$max_quantile_gap_in_sd, p$check_seed, p$refit$map_mean, p$refit$map_sd, p$refit$ess_elir))
cat(sprintf("wrote %s (%d MAP priors from %d specs) and %s\n", out, length(rep), length(specs), report))
