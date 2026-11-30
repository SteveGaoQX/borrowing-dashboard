# R packages for the PS_SAM low-odds runs on Cannon, at the versions of engines/renv.lock, into R_LIBS_USER.
lib <- Sys.getenv("R_LIBS_USER"); dir.create(lib, recursive = TRUE, showWarnings = FALSE); .libPaths(c(lib, .libPaths()))
options(repos = c(CRAN = "https://cloud.r-project.org"), Ncpus = as.integer(Sys.getenv("SLURM_CPUS_PER_TASK", "4")))
want <- c(SAMprior = "3.0.0", RBesT = "1.12.0", MatchIt = "4.8.1", jsonlite = "2.0.0")
have <- function(p) tryCatch(as.character(packageVersion(p, lib.loc = .libPaths())), error = function(e) NA)
if (!requireNamespace("remotes", quietly = TRUE)) install.packages("remotes", lib = lib)
for (p in names(want)) if (!identical(have(p), want[[p]])) {
  cat("== installing", p, want[[p]], "(had", have(p), ")\n")
  remotes::install_version(p, version = want[[p]], lib = lib, upgrade = "never", dependencies = c("Depends", "Imports", "LinkingTo"))
}
for (p in names(want)) cat(sprintf("%-9s want %-6s have %s\n", p, want[[p]], have(p)))
if (any(vapply(names(want), function(p) !identical(have(p), want[[p]]), TRUE))) quit(status = 1)
