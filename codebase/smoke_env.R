# source() this at the top of every codebase/methods/<row>/smoke_test.R.
# Finds the repository root from the script's own location, puts codebase/.library and the engines renv library on
# .libPaths() (on Rockfish, rockfish/env.sh exports RENV_PATHS_LIBRARY and that is used instead), and defines
# smoke_write(), which records the outcome of a smoke test as smoke_result.json next to the script.
#
#   Rscript codebase/methods/A5_rmap/smoke_test.R          # from anywhere; no R_LIBS needed
local({
  arg <- grep("^--file=", commandArgs(), value = TRUE)
  here <- if (length(arg)) dirname(normalizePath(sub("^--file=", "", arg[1]), mustWork = FALSE)) else getwd()
  root <- here
  while (!file.exists(file.path(root, "codebase", "README.md")) && dirname(root) != root) root <- dirname(root)
  rver <- paste0("R-", R.version$major, ".", sub("\\..*", "", R.version$minor))
  arch <- if (Sys.info()[["sysname"]] == "Darwin") file.path("macos", rver, R.version$platform) else file.path(rver, R.version$platform)
  renv_lib <- Sys.getenv("RENV_PATHS_LIBRARY", "")
  if (!nzchar(renv_lib)) {
    cand <- c(file.path(root, "engines", "renv", "library", arch), file.path(root, "engines", "renv", "library", "macos", rver, "aarch64-apple-darwin20"))
    renv_lib <- cand[dir.exists(cand)][1]
  }
  lib <- file.path(root, "codebase", ".library")
  dir.create(lib, showWarnings = FALSE, recursive = TRUE)
  .libPaths(c(lib, if (!is.na(renv_lib) && nzchar(renv_lib)) renv_lib, .libPaths()))
  assign("SMOKE_ROOT", root, envir = globalenv())
  assign("SMOKE_DIR", here, envir = globalenv())
  assign("SMOKE_T0", proc.time()[["elapsed"]], envir = globalenv())
})

# smoke_write(row_id, chosen, package, status, summary, numbers = list(), error = NULL)
#   status: "ok" (ran here) | "failed" (ran here and errored) | "not_run" (cannot run on this machine; say why in error)
smoke_write <- function(row_id, chosen, package, status, summary, numbers = list(), error = NULL, dir = SMOKE_DIR) {
  pv <- tryCatch(as.character(packageVersion(package)), error = function(e) NA_character_)
  out <- list(
    row_id = row_id, chosen = chosen, package = package, package_version = pv,
    status = status, summary = summary, numbers = numbers, error = error,
    where = Sys.info()[["nodename"]], platform = R.version$platform, r_version = R.version.string,
    lib_paths = .libPaths(), date = format(Sys.time(), "%Y-%m-%d %H:%M %Z"),
    runtime_s = round(proc.time()[["elapsed"]] - SMOKE_T0, 1)
  )
  if (!requireNamespace("jsonlite", quietly = TRUE)) stop("jsonlite is needed to write smoke_result.json")
  jsonlite::write_json(out, file.path(dir, "smoke_result.json"), auto_unbox = TRUE, pretty = TRUE, null = "null", digits = 8)
  cat(sprintf("[smoke %s] %s %s (%s) -> %s: %s\n", row_id, status, package, pv, out$where, summary))
  invisible(out)
}
