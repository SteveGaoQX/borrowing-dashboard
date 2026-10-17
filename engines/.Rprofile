# Pin the renv library inside the project. renv relocates the library of an R *package* project to the
# user cache directory by default; we want it next to the lockfile so the engines are self-contained.
local({
  root <- tryCatch(normalizePath(dirname(sys.frame(1)$ofile), mustWork = FALSE), error = function(e) getwd())
  if (!file.exists(file.path(root, "renv", "activate.R"))) root <- getwd()
  Sys.setenv(RENV_PATHS_LIBRARY = file.path(root, "renv", "library"))
  source(file.path(root, "renv", "activate.R"))
})
