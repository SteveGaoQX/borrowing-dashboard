# B12 runs/1 and runs/2 share this logic; this file serves the folder it sits in.
#   Rscript codebase/methods/B12_pip/runs/1/run.R
suppressMessages(library(jsonlite))
args <- commandArgs(FALSE); here <- dirname(normalizePath(sub("^--file=", "", args[grepl("^--file=", args)])))
source(file.path(here, "..", "..", "code", "exact", "pip_exact.R"))
inp <- fromJSON(file.path(here, "input.json")); par <- fromJSON(file.path(here, "params.json"))
exp <- fromJSON(file.path(here, "expected.json")); g <- par$psi_grid
r <- pip_binary_exact(inp$current_control$x, inp$current_control$n, inp$historical_control$x, inp$historical_control$n,
                      alpha = par$alpha, psi_grid = seq(g$from, g$to, by = g$by), weak_prior = par$weak_component)
pc <- r$posterior_control
ok <- abs(r$psi - exp$psi) <= exp$tolerance$psi + 1e-12
write_json(list(psi = r$psi, p_value_at_psi = r$p_value_at_psi,
                p_value_one_step_below = if (r$psi > 0) r$p_curve$p_value[match(r$psi, r$p_curve$psi) - 1] else NA,
                posterior_control = list(weight_on_weak = pc$weights[2], mean = pc$mean, sd = pc$sd, ci95 = pc$ci),
                p_curve = r$p_curve, pass = ok, R = R.version.string,
                run_at = format(Sys.time(), tz = "UTC", usetz = TRUE)),
           file.path(here, "actual.json"), auto_unbox = TRUE, digits = 12, pretty = TRUE)
cat(sprintf("B12 %s: psi %g (expected %g) -> %s\n", basename(here), r$psi, exp$psi, if (ok) "PASS" else "FAIL"))
if (!ok) quit(status = 1)
