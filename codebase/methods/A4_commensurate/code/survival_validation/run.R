#!/usr/bin/env Rscript
# Run the A4 survival reference suite; fail if either sampler comparison skips.
# Prerequisites: rstan, testthat, coda, jsonlite, posterior, psborrow2 0.0.5.1,
# cmdstanr, and CmdStan 2.40.0. A4_R_LIBRARY can point to a separate R library;
# CMDSTAN can point to a separate CmdStan installation. No global settings changed.
args <- grep("^--file=", commandArgs(), value = TRUE)
if (!length(args)) stop("run this file with Rscript")
here <- dirname(normalizePath(sub("^--file=", "", args[1]), winslash = "/"))
repo <- normalizePath(file.path(here, "..", "..", "..", "..", ".."), winslash = "/")
lib <- Sys.getenv("A4_R_LIBRARY")
if (nzchar(lib)) .libPaths(c(normalizePath(lib, winslash = "/"), .libPaths()))
required <- c("rstan", "testthat", "coda", "jsonlite", "posterior", "psborrow2", "cmdstanr")
missing <- required[!vapply(required, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing)) stop("required packages missing: ", paste(missing, collapse = ", "))
if (as.character(packageVersion("psborrow2")) != "0.0.5.1") stop("psborrow2 0.0.5.1 is required for the checked PWE mapping")
if (is.null(tryCatch(cmdstanr::cmdstan_path(), error = function(e) NULL))) stop("CmdStan is not available; set CMDSTAN")
if (as.character(cmdstanr::cmdstan_version()) != "2.40.0") stop("recorded comparison requires CmdStan 2.40.0")

local({
  # Windows rstan 2.32.7 uses cpp14 flags; this specific installed StanHeaders
  # needs C++17, and Windows assembler needs big-object support. Temporary only.
  if (.Platform$OS.type == "windows") {
    f <- tempfile("a4-makevars-")
    writeLines(c("CXX17FLAGS=-O0 -w -std=gnu++17 -Wa,-mbig-obj",
                 "CXX14FLAGS=-O0 -w -std=gnu++17 -Wa,-mbig-obj",
                 "CXXFLAGS=-O0 -w -std=gnu++17 -Wa,-mbig-obj"), f)
    old <- Sys.getenv("R_MAKEVARS_USER", unset = NA_character_)
    on.exit({ if (is.na(old)) Sys.unsetenv("R_MAKEVARS_USER") else Sys.setenv(R_MAKEVARS_USER = old); unlink(f) }, add = TRUE)
    Sys.setenv(R_MAKEVARS_USER = f)
  }
  Sys.setenv(DYNBORROW_LOCAL_STAN = "1", A4_REPORT_COMPARISON = "1", BORROWENGINES_ROOT = file.path(repo, "engines"))
  results <- testthat::test_dir(file.path(repo, "engines", "tests", "testthat"), filter = "survival-commensurate", reporter = "summary")
  tab <- as.data.frame(results)
  if (any(tab$failed > 0 | tab$error | tab$skipped > 0)) stop("A4 survival suite failed or skipped a required check")
  cat("A4 survival reference suite passed without skipped checks.\n")
})
