# B12 runs/5: Egidi, Pauli & Torelli (2022) Section 3.8, location normal example (closed form, no random numbers
# except the observed mean, which the paper does not report: we scan a range of plausible means).
#   Rscript codebase/methods/B12_pip/runs/5/run.R
args <- commandArgs(FALSE); here <- dirname(normalizePath(sub("^--file=", "", args[grepl("^--file=", args)])))
auth <- file.path(here, "..", "..", "code", "authors_supplement")
suppressPackageStartupMessages(library(jsonlite)); pdf(NULL)   # the authors functions draw histograms
q <- function(expr) { capture.output(f <- suppressWarnings(suppressMessages(expr))); f }
stamp <- function() list(R = R.version.string, run_at = format(Sys.time(), tz = "UTC", usetz = TRUE))
inp <- fromJSON(file.path(here, "input.json")); par <- fromJSON(file.path(here, "params.json"))
# the authors' closed form (code/authors_supplement/priorconflictcheck.R, psi_function), data SD 1
pv <- function(psi, sbar, sq) 2 * (1 - psi * pnorm(abs(sbar - inp$theta0) / sqrt(sq^2 + 1 / inp$n)) -
                                   (1 - psi) * pnorm(abs(sbar - inp$theta0) / sqrt(inp$tau^2 + 1 / inp$n)))
grid <- seq(0, 1, by = par$psi_grid_step)
pick <- function(sbar, sq) { p <- pv(grid, sbar, sq); i <- which(p >= par$alpha)[1]; c(psi = grid[i], p = p[i]) }
sb <- inp$conflict_sample_mean_scan
scan <- lapply(c(code_sd_400 = inp$weak_sd_in_code, text_sd_40 = inp$weak_sd_text_literal), function(sq)
  data.frame(sbar = sb, P_informative = pv(0, sb, sq), psi = sapply(sb, function(s) pick(s, sq)["psi"]),
             P_at_psi = sapply(sb, function(s) pick(s, sq)["p"])))
act <- c(list(scan = scan,
              P_informative_at_sbar_10 = pv(0, 10, inp$weak_sd_in_code),
              psi_at_sbar_10 = unname(pick(10, inp$weak_sd_in_code)["psi"]),
              no_conflict_sbar_giving_P_0.985 = sqrt(inp$tau^2 + 1 / inp$n) * qnorm(1 - 0.985 / 2),
              predictive_prior_P = 2 * (1 - pnorm(0))), stamp())   # predictive prior p_T is centred at the observed mean
ok <- all(scan$code_sd_400$psi == 0.25) && round(act$P_informative_at_sbar_10, 2) == 0.01
act$pass <- ok
write_json(act, file.path(here, "actual.json"), auto_unbox = TRUE, digits = 8, pretty = TRUE)
cat(sprintf("B12 runs/5 (Section 3.8): psi %s over sbar %s (paper 0.25); P_p at sbar 10 = %.4f (paper 0.01) -> %s\n",
            paste(unique(scan$code_sd_400$psi), collapse = "/"), paste(range(sb), collapse = "-"), act$P_informative_at_sbar_10, if (ok) "PASS" else "FAIL"))
if (!ok) quit(status = 1)
