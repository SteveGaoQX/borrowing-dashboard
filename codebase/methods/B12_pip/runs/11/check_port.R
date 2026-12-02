# Compare the Python port's p(psi) (port_cases.csv) with the engine's pip_pvalue_binary (engines/R/29_engine_pip.R).
args <- commandArgs(FALSE); here <- dirname(normalizePath(sub("^--file=", "", args[grepl("^--file=", args)])))
source(file.path(here, "..", "..", "..", "..", "..", "engines", "R", "29_engine_pip.R"))
d <- read.csv(file.path(here, "port_cases.csv"))
p_eng <- mapply(function(x, n, ia, ib, wa, wb, psi) pip_pvalue_binary(x, n, c(ia, ib), c(wa, wb), psi),
                d$x, d$n, d$inf_a, d$inf_b, d$weak_a, d$weak_b, d$psi)
diff <- abs(p_eng - d$p)
cat(sprintf("%d cases, max |difference| %.3g\n", nrow(d), max(diff)))
jsonlite::write_json(list(n_cases = nrow(d), max_abs_diff = max(diff), pass = max(diff) <= 1e-12),
                     file.path(here, "port_check.json"), auto_unbox = TRUE, digits = NA, pretty = TRUE)
