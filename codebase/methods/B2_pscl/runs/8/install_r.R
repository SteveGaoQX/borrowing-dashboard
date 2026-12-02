# psrwe 3.2-2 (engines/renv.lock) and jsonlite into R_LIBS_USER on Cannon (R 4.5.1). psrwe compiles Stan models.
lib <- Sys.getenv("R_LIBS_USER"); dir.create(lib, recursive = TRUE, showWarnings = FALSE); .libPaths(c(lib, .libPaths()))
options(repos = c(CRAN = "https://cloud.r-project.org"), Ncpus = as.integer(Sys.getenv("SLURM_CPUS_PER_TASK", "4")))
want <- c(psrwe = "3.2-2", jsonlite = "2.0.0")
have <- function(p) tryCatch(as.character(packageVersion(p, lib.loc = .libPaths())), error = function(e) NA)
if (!requireNamespace("remotes", quietly = TRUE)) install.packages("remotes", lib = lib)
for (p in names(want)) if (!identical(have(p), as.character(package_version(want[[p]])))) {
  cat("== installing", p, want[[p]], "(had", have(p), ")\n")
  remotes::install_version(p, version = want[[p]], lib = lib, upgrade = "never", dependencies = c("Depends", "Imports", "LinkingTo"))
}
for (p in names(want)) cat(sprintf("%-9s want %-6s have %s\n", p, want[[p]], have(p)))
