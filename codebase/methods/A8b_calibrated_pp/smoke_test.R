source(file.path(dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)[1]))), "..", "..", "smoke_env.R"))
# A8b calibrated power prior (Pan, Yuan & Xia 2017) — no implementation exists anywhere (the authors' promised software is
# not on Yuan's MD Anderson code page; no package; no in-house file; see README.md). This script only records that fact so
# that every row has a smoke_result.json.
smoke_write("A8b", chosen = "none", package = "none", status = "not_run",
            summary = "no implementation of the calibrated power prior found (review table 2026-09-15; re-checked 2026-10-19: Yuan MD Anderson code page, CRAN package list, in-house grep); nothing to run",
            error = "no implementation exists; see README")
