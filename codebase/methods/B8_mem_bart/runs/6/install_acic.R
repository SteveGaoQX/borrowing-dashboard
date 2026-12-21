# R packages for B8 runs/6 on Cannon, into R_LIBS_USER: borrowr 0.2.0 and BART (as runs/2), glmnet, dplyr, and
# aciccomp2016 0.1-0 from GitHub (vdorie/aciccomp, folder 2016, commit 4ec804c; not on CRAN).
lib <- Sys.getenv("R_LIBS_USER"); dir.create(lib, recursive = TRUE, showWarnings = FALSE); .libPaths(c(lib, .libPaths()))
options(repos = c(CRAN = "https://cloud.r-project.org"), Ncpus = 4)
need <- function(p) !requireNamespace(p, quietly = TRUE)
if (need("remotes")) install.packages("remotes", lib = lib)
if (need("borrowr") || as.character(packageVersion("borrowr")) != "0.2.0") remotes::install_version("borrowr", "0.2.0", lib = lib, upgrade = "never")
for (p in c("glmnet", "dplyr")) if (need(p)) install.packages(p, lib = lib)
if (need("aciccomp2016")) remotes::install_github("vdorie/aciccomp/2016@4ec804cd0f0ddc138ef3cad7543ec0d6cd3b5cc8", lib = lib, upgrade = "never")
for (p in c("borrowr", "BART", "glmnet", "dplyr", "aciccomp2016")) cat(sprintf("%-13s %s\n", p, as.character(packageVersion(p))))
