# Compare the Python p(psi) (port_cases.csv) with the engine's pip_pvalue_normal (engines/R/29_engine_pip.R).
args <- commandArgs(FALSE); here <- dirname(normalizePath(sub("^--file=", "", args[grepl("^--file=", args)])))
`%||%` <- function(a, b) if (is.null(a)) b else a
source(file.path(here, "..", "..", "..", "..", "..", "engines", "R", "29_engine_pip.R"))
d <- read.csv(file.path(here, "port_cases.csv"))
p_eng <- mapply(function(y, se, im, is, wm, ws, psi) pip_pvalue_normal(y, se, c(im, is), c(wm, ws), psi),
                d$ybar, d$se, d$inf_m, d$inf_s, d$weak_m, d$weak_s, d$psi)
diff <- abs(p_eng - d$p)
cat(sprintf("%d cases, max |difference| %.3g\n", nrow(d), max(diff)))
jsonlite::write_json(list(n_cases = nrow(d), max_abs_diff = max(diff)), file.path(here, "port_check.json"),
                     auto_unbox = TRUE, digits = NA, pretty = TRUE)
