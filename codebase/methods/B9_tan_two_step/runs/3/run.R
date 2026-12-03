# B9 runs/3: Tan et al. (2022) Section 3 with the chosen code (tan_exp_twostep), against the paper's text and figures.
#   cd codebase/methods/B9_tan_two_step/runs/3 && Rscript run.R [cores]      (about 15 CPU minutes; 97 s on 8 Cannon cores)
# Data: dgp.R (Web Appendix C.1). Cells: HR_exp 0.7, 0.78, 0.85, 1 x HR_RWD 0.5, 0.6, ..., 2.0; R = 5,000 data sets each
# (the paper used 1,000). On every data set: the two-step with c = 8.25 (the paper's choice, Table C.1) and with c = 6, 8
# and 12 (Figure 3), and no borrowing (the exponential model on the trial alone). Reject when z < qnorm(0.025), i.e. the
# paper's beta + 1.96 se < 0. Events borrowed = w x external events at the analysis.
# Expected values: expected.json (digitize.py reads the figures). Writes cells.csv and actual.json.
source("../common.R"); source("dgp.R"); library(parallel)
R <- 5000; CS <- c(8.25, 6, 8, 12); HR_E <- c(0.7, 0.78, 0.85, 1); HR_R <- round(seq(0.5, 2, 0.1), 1)
cells <- expand.grid(hr_rwd = HR_R, hr_e = HR_E)[, 2:1]
a <- as.integer(commandArgs(TRUE)); cores <- if (length(a) >= 1) a[1] else max(1, detectCores() - 1)
if (length(a) >= 2) R <- a[2]                                     # fewer data sets for a quick try
one_cell <- function(i) {
  set.seed(20261203 + i)
  m <- t(replicate(R, {
    d <- gen_tan(cells$hr_e[i], cells$hr_rwd[i])
    ts <- lapply(CS, function(cc) tan(d, cc))
    stopifnot(all(vapply(ts, `[[`, "", "status") == "ok"))
    nb <- no_borrow(d)
    c(vapply(ts, `[[`, 0, "reject"), vapply(ts, `[[`, 0, "eff_ext_events"), ts[[1]]$beta_h, nb[["beta"]] / nb[["se"]] < qnorm(0.025))
  }))
  k <- length(CS)
  data.frame(cells[i, ], reps = R, setNames(as.list(colMeans(m[, 1:k])), paste0("reject_c", CS)),
             setNames(as.list(colMeans(m[, k + 1:k])), paste0("borrowed_c", CS)), setNames(as.list(apply(m[, k + 1:k], 2, sd)), paste0("borrowed_sd_c", CS)),
             mean_beta_c8.25 = mean(m[, 2 * k + 1]), reject_no_borrowing = mean(m[, 2 * k + 2]), check.names = FALSE)
}
t0 <- Sys.time()
res <- do.call(rbind, mclapply(seq_len(nrow(cells)), one_cell, mc.cores = cores, mc.set.seed = FALSE))
write.csv(res, "cells.csv", row.names = FALSE)
cat(sprintf("%d cells x %d data sets in %.0f s\n", nrow(res), R, as.numeric(difftime(Sys.time(), t0, units = "secs"))))

## compare with the paper
ex <- fromJSON("expected.json", simplifyVector = FALSE); checks <- list()
add <- function(name, ours, paper, lim) {
  x <- list(check = name, ours = round(ours, 5), paper = paper, limit = round(lim, 5), pass = abs(ours - paper) <= lim)
  if (!x$pass) x$gap <- round(abs(ours - paper) - lim, 5)
  checks[[length(checks) + 1]] <<- x
}
rate_lim <- function(p, q, e = 0) 3 * sqrt(p * (1 - p) / 1000 + q * (1 - q) / R + e^2)
cell <- function(he, hr) res[abs(res$hr_e - he) < 1e-9 & abs(res$hr_rwd - hr) < 1e-9, ]
q <- cell(0.78, 1)$reject_c8.25; add("text: two-step power, HR_exp 0.78, no bias", q, ex$text$two_step_power_HRexp_0.78_HRRWD_1, rate_lim(0.885, q))
q <- cell(0.78, 1)$reject_no_borrowing; add("text: no-borrowing power, HR_exp 0.78", q, ex$text$no_borrowing_power_HRexp_0.78_HRRWD_1, rate_lim(0.741, q))
t1 <- res[res$hr_e == 1, ]; q <- max(t1$reject_c8.25)
add(sprintf("text: two-step maximum type I error over HR_RWD (ours at %.1f)", t1$hr_rwd[which.max(t1$reject_c8.25)]), q, ex$text$two_step_max_type_I_HRexp_1, rate_lim(0.097, q))
for (p in ex$figures) {
  he <- as.numeric(sub(".*HRexp_", "", p$panel)); r <- cell(he, p$HR_RWD)
  cc <- sub("two_step_c", "", p$curve)
  if (startsWith(p$panel, "events")) {
    q <- r[[paste0("borrowed_c", cc)]]; sdv <- r[[paste0("borrowed_sd_c", cc)]]
    lim <- 3 * sqrt(sdv^2 / 1000 + sdv^2 / R + p$reading_error^2)
  } else {
    q <- if (p$curve == "no_borrowing") r$reject_no_borrowing else r[[paste0("reject_c", cc)]]
    lim <- rate_lim(min(max(p$value, 0), 1), q, p$reading_error)
  }
  add(sprintf("Figure %s, %s, %s, HR_RWD %.1f", sub("gr", "", p$figure), p$panel, p$curve, p$HR_RWD), q, p$value, lim)
}
np <- sum(vapply(checks, `[[`, TRUE, "pass")); n <- length(checks)
verdict <- if (np == n) "reproduced" else if (np > 0) "partly reproduced" else "not reproduced"
write_json(list(versions = versions(), n_checks = n, n_passed = np, verdict = verdict, pass = np == n, rule = ex$pass_rule,
                replicates_per_cell = R, checks = checks), "actual.json", auto_unbox = TRUE, digits = NA, pretty = TRUE)
cat(sprintf("B9 runs/3: %d/%d -> %s\n", np, n, verdict))
for (x in checks) if (!x$pass) cat(sprintf("  not passed: %s: ours %.4f, paper %.4f, limit %.4f\n", x$check, x$ours, x$paper, x$limit))
