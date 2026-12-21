# Install the packages that the smoke tests in codebase/methods/*/ need into codebase/.library (git-ignored).
# Mac rule (this Mac only; docs/ADR-002, docs/HANDOFF.md item 8): never compile. CRAN packages are installed as binaries; GitHub-only packages are installed
# from the snapshot in codebase/packages/<name>/ only when they have no src/ directory. Everything else is listed as
# "needs compilation" (Rockfish or any computer with a toolchain). The outcome is written to codebase/LIBRARY_LOG.md (committed) so the status is visible.
#
#   Rscript codebase/setup_library.R            # from the repository root
#
`%||%` <- function(a, b) if (is.null(a)) b else a
arg <- grep("^--file=", commandArgs(), value = TRUE)
script <- if (length(arg)) normalizePath(sub("^--file=", "", arg[1]), mustWork = FALSE) else normalizePath("codebase/setup_library.R", mustWork = FALSE)
root <- normalizePath(file.path(dirname(script), ".."), mustWork = FALSE)
if (!dir.exists(file.path(root, "codebase"))) root <- getwd()
lib <- file.path(root, "codebase", ".library")
renv_lib <- file.path(root, "engines", "renv", "library", "macos", paste0("R-", R.version$major, ".", sub("\\..*", "", R.version$minor)), "aarch64-apple-darwin20")
dir.create(lib, showWarnings = FALSE, recursive = TRUE)
.libPaths(c(lib, if (dir.exists(renv_lib)) renv_lib, .libPaths()))
options(repos = c(CRAN = "https://cloud.r-project.org"), timeout = 600)
cat("library:", lib, "\nlibPaths:", paste(.libPaths(), collapse = "\n          "), "\n")

# CRAN packages wanted for smoke tests that are not in engines/renv (binary only)
cran_wanted <- c("psBayesborrow", "BayesPPDSurv", "borrowr", "bhmbasket", "OncoBayes2", "beastt", "tipmap",
                 "BayesCTDesign", "BayesFBHborrow", "powerprior", "NAPrior", "basket", "rdborrow", "InfluenceBorrowing",
                 "historicalborrow", "MatchIt", "loo", "posterior", "survival",
                 # SelectiveIntegrative (below) uses caret (NAMESPACE import) and nleqslv (srEC's calibration) without
                 # listing them in its DESCRIPTION, so its dependency install does not bring them: installed here first
                 "caret", "nleqslv")
# GitHub-only packages: snapshot folder -> package subfolder (relative to codebase/packages/<name>/)
github_wanted <- list(StudyPrior = "StudyPrior/StudyPrior", EBrmap = "EBrmap", SelectiveIntegrative = "SelectiveIntegrative_Gaochenyin",
                      ElasticIntegrative = "ElasticIntegrative", npowerPrioR = "npowerPrioR",
                      exnexstan = "exnexstan", historicalborrowlong = "historicalborrowlong")

is_installed <- function(p) nzchar(system.file(package = p, lib.loc = .libPaths()))
ver <- function(p) tryCatch(as.character(packageVersion(p, lib.loc = .libPaths())), error = function(e) NA_character_)
log <- list()
note <- function(pkg, outcome, detail = "") log[[length(log) + 1]] <<- data.frame(package = pkg, outcome = outcome, version = ver(pkg) %||% "", detail = detail, stringsAsFactors = FALSE)

avail <- tryCatch(available.packages(type = "binary"), error = function(e) NULL)
for (p in cran_wanted) {
  if (is_installed(p)) { note(p, "already installed", if (dir.exists(file.path(renv_lib, p))) "engines/renv" else "codebase/.library"); next }
  if (is.null(avail) || !(p %in% rownames(avail))) { note(p, "no CRAN binary", "needs a source build (or not on CRAN)"); next }
  res <- tryCatch({ install.packages(p, lib = lib, type = "binary", dependencies = c("Depends", "Imports", "LinkingTo"), quiet = TRUE); is_installed(p) }, error = function(e) FALSE)
  note(p, if (isTRUE(res)) "installed (binary)" else "binary install failed", "")
}

read_deps <- function(desc) {
  d <- read.dcf(desc)
  f <- intersect(c("Depends", "Imports"), colnames(d))
  if (!length(f)) return(character())
  x <- unlist(strsplit(paste(d[1, f], collapse = ","), ","))
  x <- trimws(gsub("\\(.*\\)", "", x)); x <- x[nzchar(x) & x != "R"]
  unique(x)
}
for (p in names(github_wanted)) {
  src <- file.path(root, "codebase", "packages", github_wanted[[p]])
  if (!file.exists(file.path(src, "DESCRIPTION"))) { note(p, "no DESCRIPTION in snapshot", src); next }
  # an installed copy older than the snapshot (e.g. SelectiveIntegrative 2.0 against the Studio's 2.0.1) is replaced
  want <- unname(read.dcf(file.path(src, "DESCRIPTION"), fields = "Version")[1, 1])
  old <- is_installed(p) && package_version(ver(p)) < package_version(want)
  if (is_installed(p) && !old) { note(p, "already installed", "codebase/.library"); next }
  if (dir.exists(file.path(src, "src"))) { note(p, "has src/ (compiled code)", "needs compilation"); next }
  deps <- read_deps(file.path(src, "DESCRIPTION"))
  missing <- deps[!vapply(deps, is_installed, logical(1))]
  if (length(missing)) {
    ok_dep <- missing[missing %in% rownames(avail %||% matrix(nrow = 0, ncol = 0))]
    if (length(ok_dep)) tryCatch(install.packages(ok_dep, lib = lib, type = "binary", quiet = TRUE), error = function(e) NULL)
    still <- missing[!vapply(missing, is_installed, logical(1))]
    if (length(still)) { note(p, "dependency unavailable as binary", paste(still, collapse = ", ")); next }
  }
  res <- tryCatch({ install.packages(src, lib = lib, repos = NULL, type = "source", quiet = TRUE); is_installed(p) }, error = function(e) FALSE)
  # the library searched first must now hold the snapshot's version, or an older copy elsewhere still wins
  if (isTRUE(res) && package_version(ver(p)) < package_version(want)) res <- FALSE
  note(p, if (isTRUE(res)) "installed (pure-R source from snapshot)" else "source install failed",
       if (old) sprintf("the installed copy was older than the snapshot's %s", want) else "")
}

tab <- do.call(rbind, log)
md <- c("# codebase/.library — install log", "",
        sprintf("Generated %s by codebase/setup_library.R on %s (R %s). Library: codebase/.library (git-ignored); engines/renv library is read-only here.",
                format(Sys.time(), "%Y-%m-%d %H:%M %Z"), Sys.info()[["nodename"]], paste(R.version$major, R.version$minor, sep = ".")), "",
        "| package | outcome | version | detail |", "|---|---|---|---|",
        sprintf("| %s | %s | %s | %s |", tab$package, tab$outcome, ifelse(is.na(tab$version), "", tab$version), tab$detail))
writeLines(md, file.path(root, "codebase", "LIBRARY_LOG.md"))
print(tab, row.names = FALSE)
