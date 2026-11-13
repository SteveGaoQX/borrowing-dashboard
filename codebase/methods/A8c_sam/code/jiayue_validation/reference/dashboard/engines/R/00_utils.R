`%||%` <- function(x, y) if (is.null(x)) y else x

read_json_file <- function(path) jsonlite::fromJSON(path, simplifyVector = FALSE)

write_result_json <- function(result, path) {
  jsonlite::write_json(result, path, auto_unbox = TRUE, digits = NA, null = "null", pretty = TRUE)
  invisible(path)
}

package_versions <- function(pkgs = c("RBesT", "BayesPPD", "NPP", "SAMprior", "psrwe", "rstan")) {
  out <- lapply(pkgs, function(p) if (requireNamespace(p, quietly = TRUE)) as.character(packageVersion(p)) else "not installed")
  setNames(out, pkgs)
}

engine_version <- function() {
  desc <- file.path(engines_root(), "DESCRIPTION")
  if (file.exists(desc)) as.character(read.dcf(desc, fields = "Version")[1, 1]) else "0.0.0"
}

engines_root <- function() {
  r <- Sys.getenv("BORROWENGINES_ROOT", unset = "")
  if (nzchar(r)) return(r)
  getwd()
}

engine_meta <- function(name, package, fun) {
  ver <- if (package == "borrowengines") engine_version() else if (requireNamespace(package, quietly = TRUE)) as.character(packageVersion(package)) else "not installed"
  list(name = name, package = package, package_version = ver, `function` = fun)
}

need_package <- function(p) {
  if (!requireNamespace(p, quietly = TRUE)) stop(sprintf("engine package '%s' is not installed in this library", p), call. = FALSE)
}

hist_counts <- function(dataset) {
  h <- dataset$historical %||% list()
  list(H = length(h),
       x = vapply(h, function(s) as.numeric(s$x), numeric(1)),
       n = vapply(h, function(s) as.numeric(s$n), numeric(1)),
       id = vapply(h, function(s) as.character(s$study_id), character(1)))
}
