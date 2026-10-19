source(file.path(dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)[1]))), "..", "..", "smoke_env.R"))
# A8 elastic prior (Jiang, Nie & Yuan 2023) — no implementation exists anywhere (no package, no authors' code, no in-house
# file; see README.md). This script only records that fact so that every row has a smoke_result.json.
smoke_write("A8", chosen = "none", package = "none", status = "not_run",
            summary = "no implementation of the elastic prior found (review table 2026-09-15: CRAN, GitHub, MD Anderson, trialdesign.org; re-checked 2026-10-19: in-house grep of ~/Documents/Codex, CRAN package list, Yuan code page); nothing to run",
            error = "no implementation exists; see README")
