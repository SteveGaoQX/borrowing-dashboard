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
chk <- function(criterion, paper, ours, pass, gap = NA) list(criterion = criterion, paper = paper, ours = ours, pass = pass, gap = gap)
p10 <- unname(pick(10, inp$weak_sd_in_code)); pp_psi <- grid[which(rep(act$predictive_prior_P, length(grid)) >= par$alpha)[1]]
se <- 1 / sqrt(inp$n); nc <- act$no_conflict_sbar_giving_P_0.985
checks <- list(
  chk("P value of the informative prior under conflict, sample mean 10, to 2 decimals", 0.01, round(act$P_informative_at_sbar_10, 4),
      round(act$P_informative_at_sbar_10, 2) == 0.01),
  chk("psi of the reference mixture, exact on the 0.01 grid, at every scanned sample mean 9.7-10.3", 0.25,
      unique(scan$code_sd_400$psi), all(scan$code_sd_400$psi == 0.25)),
  chk("P value at the selected psi, sample mean 10, to 2 decimals", 0.25, round(p10[2], 4), round(p10[2], 2) == 0.25),
  chk("psi of the predictive prior, exact", 0, pp_psi, pp_psi == 0),
  chk("P value of the predictive prior, exact", 1, act$predictive_prior_P, act$predictive_prior_P == 1),
  chk("P value of the informative prior without conflict: the paper gives no sample mean, so checked only as compatible: the sample mean that gives 0.985 lies within 2 SE of theta0",
      0.985, sprintf("0.985 at sample mean %.3f (2 SE = %.2f)", nc, 2 * se), abs(nc) <= 2 * se))
pv_ <- vapply(checks, function(x) isTRUE(x$pass), TRUE)
ok <- all(pv_)
act$checks <- checks
act$n_checks <- length(checks); act$n_passed <- sum(pv_)
act$verdict <- if (ok) "reproduced" else if (any(pv_)) "partially reproduced" else "not reproduced"
act$pass <- ok
write_json(act, file.path(here, "actual.json"), auto_unbox = TRUE, digits = 8, pretty = TRUE)
cat(sprintf("B12 runs/5 (Section 3.8): psi %s over sbar %s (paper 0.25); P_p at sbar 10 = %.4f (paper 0.01); %d/%d criteria -> %s\n",
            paste(unique(scan$code_sd_400$psi), collapse = "/"), paste(range(sb), collapse = "-"), act$P_informative_at_sbar_10,
            act$n_passed, act$n_checks, if (ok) "PASS" else toupper(act$verdict)))
if (!ok) quit(status = 1)
