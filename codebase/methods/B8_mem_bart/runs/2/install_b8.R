# Installs the two CRAN packages B8 runs/2 needs into the user library on Cannon (skips if present).
lib <- Sys.getenv("R_LIBS_USER"); dir.create(lib, recursive = TRUE, showWarnings = FALSE)
need <- c("BART", "borrowr")[!vapply(c("BART", "borrowr"), requireNamespace, logical(1), quietly = TRUE)]
if (length(need)) install.packages(need, repos = "https://cloud.r-project.org", lib = lib, Ncpus = 4)
library(borrowr)
cat("OK borrowr", as.character(packageVersion("borrowr")), "\n")
