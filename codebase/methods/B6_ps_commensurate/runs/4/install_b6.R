# Install psBayesborrow (CRAN, pinned to 1.1.0 as validated in runs/2-3) and its dependencies into R_LIBS_USER.
lib <- Sys.getenv("R_LIBS_USER"); dir.create(lib, showWarnings = FALSE, recursive = TRUE)
options(repos = c(CRAN = "https://cloud.r-project.org"), Ncpus = 4)
need <- c("rstan", "MatchIt", "optmatch", "copula", "e1071", "overlapping", "boot", "jsonlite", "remotes")
miss <- need[!vapply(need, requireNamespace, logical(1), quietly = TRUE)]
if (length(miss)) install.packages(miss, lib = lib)
if (!requireNamespace("psBayesborrow", quietly = TRUE) || packageVersion("psBayesborrow") != "1.1.0")
  remotes::install_version("psBayesborrow", version = "1.1.0", lib = lib, upgrade = "never")
cat("psBayesborrow", as.character(packageVersion("psBayesborrow")), " rstan", as.character(packageVersion("rstan")), "\n")
