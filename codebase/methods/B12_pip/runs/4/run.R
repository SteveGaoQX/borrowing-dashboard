#   Rscript codebase/methods/B12_pip/runs/4/run.R
suppressMessages(library(jsonlite))
args <- commandArgs(FALSE); here <- dirname(normalizePath(sub("^--file=", "", args[grepl("^--file=", args)])))
source(file.path(here, "..", "..", "code", "exact", "pip_exact.R"))
inp <- fromJSON(file.path(here, "input.json")); par <- fromJSON(file.path(here, "params.json"))
exp <- fromJSON(file.path(here, "expected.json")); g <- par$psi_grid; grid <- seq(g$from, g$to, by = g$by)
ours <- vapply(grid, pip_normal_pvalue, numeric(1), ybar = inp$sbar, n = inp$n, sigma = inp$data_sd,
               mu_inf = inp$theta0, tau_inf = inp$sigmap, mu_w = inp$theta0, tau_w = inp$sigmaq)
auth <- vapply(grid, pip_authors_p_normal, numeric(1), sbar = inp$sbar, n = inp$n, theta0 = inp$theta0,
               sigmap = inp$sigmap, sigmaq = inp$sigmaq)
d <- max(abs(ours - auth)); ok <- d <= exp$tolerance$max_abs_diff
write_json(list(max_abs_diff = d, p_curve = data.frame(psi = grid, ours = ours, authors = auth), pass = ok,
                R = R.version.string, run_at = format(Sys.time(), tz = "UTC", usetz = TRUE)),
           file.path(here, "actual.json"), auto_unbox = TRUE, digits = 15, pretty = TRUE)
cat(sprintf("B12 4: max |ours - authors| = %.2e (tolerance %.0e) -> %s\n", d, exp$tolerance$max_abs_diff, if (ok) "PASS" else "FAIL"))
if (!ok) quit(status = 1)
