# B6 runs/4: summarise the replicate files written by run.R into actual.json and print the check.
#   Rscript summarise.R <results dir> [out json]
# Per scenario and method: rejection rate (type I error when p_CT = 0.20, power when p_CT = 0.35), mean and empirical SD
# of the posterior mean of the log-OR, bias against the true conditional log-OR, mean posterior SD, divergent draws per
# fit. rule_checks: every rule in expected.json, one entry per scenario (and prior): (1) the commensurate rejection rate
# and (2) mean between the two fences (noborrow, fullborrow), allowing 2 Monte Carlo SE; (3) noborrow's type I error
# within 2 MC SE of 0.025 (scenarios with p_CT = 0.2); (4) with driftOR = 1, fullborrow unbiased (within 2 MC SE) and
# with a smaller empirical SD than noborrow. verdict and pass count every check.
suppressPackageStartupMessages(library(jsonlite))
args <- commandArgs(TRUE); dir <- args[1]; outf <- if (length(args) >= 2) args[2] else "actual.json"
fs <- list.files(dir, "^runs4_sc\\d+_rep.*\\.rds$", full.names = TRUE)
stopifnot(length(fs) > 0)
L <- lapply(fs, readRDS)
sc_tab <- unique(do.call(rbind, lapply(L, function(x) data.frame(scenario = x$scenario, driftOR = x$driftOR, p_CT = x$p_CT))))
allres <- do.call(rbind, lapply(L, function(x) cbind(scenario = x$scenario, x$results)))
allres <- allres[!duplicated(allres[, c("scenario", "rep", "method")]), ]
# True treatment log-OR: trial.simulation.bin puts the conditional treatment effect at
# t.theta = logit(out.prob.CT) - logit(out.prob.CC) (intercept set at the covariate means), the same conditional
# log-OR that commensurate.bin estimates; out.prob.CC = 0.2 in every scenario.
true_lor <- function(p_CT) log(p_CT / (1 - p_CT)) - log(0.2 / 0.8)
summ <- list(); checks <- list()
for (i in seq_len(nrow(sc_tab))) {
  s <- sc_tab[i, ]; d <- allres[allres$scenario == s$scenario, ]
  per <- lapply(split(d, d$method), function(m) {
    n <- nrow(m); rr <- mean(m$reject)
    list(n = n, reject = rr, reject_mcse = sqrt(rr * (1 - rr) / n), mean = mean(m$mean), emp_sd = sd(m$mean),
         bias = mean(m$mean) - true_lor(s$p_CT), mean_post_sd = mean(m$sd),
         divergent_per_fit = mean(m$divergent), fits_with_divergence = mean(m$divergent > 0))
  })
  summ[[sprintf("sc%d", s$scenario)]] <- c(list(driftOR = s$driftOR, p_CT = s$p_CT), list(methods = per))
  nb <- per$noborrow; fb <- per$fullborrow
  between <- function(x, a, b, se) x >= min(a, b) - 2 * se && x <= max(a, b) + 2 * se
  ck <- list()
  for (cm in setdiff(names(per), c("noborrow", "fullborrow"))) {
    c0 <- per[[cm]]
    se_r <- sqrt(c0$reject_mcse^2 + max(nb$reject_mcse, fb$reject_mcse)^2)
    se_m <- c0$emp_sd / sqrt(c0$n)
    ck[[cm]] <- list(reject_between_fences = between(c0$reject, nb$reject, fb$reject, se_r),
                     mean_between_fences = between(c0$mean, nb$mean, fb$mean, 2 * se_m))
  }
  checks[[sprintf("sc%d", s$scenario)]] <- ck
}
rc <- list()
add <- function(criterion, ours, limit, pass, gap = NA) rc[[length(rc) + 1]] <<- list(criterion = criterion, ours = ours, limit = limit, pass = pass, gap = gap)
for (k in names(summ)) { s <- summ[[k]]; per <- s$methods; nb <- per$noborrow; fb <- per$fullborrow
  for (cm in names(checks[[k]])) {
    add(sprintf("%s (driftOR %.3g, p_CT %.2f), %s: rejection rate between the fences within 2 MC SE", k, s$driftOR, s$p_CT, cm),
        round(per[[cm]]$reject, 4), round(c(nb$reject, fb$reject), 4), checks[[k]][[cm]]$reject_between_fences)
    add(sprintf("%s (driftOR %.3g, p_CT %.2f), %s: mean posterior log-OR between the fences within 2 MC SE", k, s$driftOR, s$p_CT, cm),
        round(per[[cm]]$mean, 4), round(c(nb$mean, fb$mean), 4), checks[[k]][[cm]]$mean_between_fences) }
  if (abs(s$p_CT - 0.2) < 1e-9) { tol <- 2 * sqrt(0.025 * 0.975 / nb$n); d <- abs(nb$reject - 0.025)
    add(sprintf("%s (driftOR %.3g, null): noborrow type I error within 2 MC SE (%.3f) of 0.025", k, s$driftOR, tol),
        round(nb$reject, 4), round(c(0.025 - tol, 0.025 + tol), 4), d <= tol, if (d <= tol) NA else round(d - tol, 4)) }
  if (abs(s$driftOR - 1) < 1e-9) { tb <- 2 * fb$emp_sd / sqrt(fb$n)
    add(sprintf("%s (driftOR 1, p_CT %.2f): fullborrow bias within 2 MC SE (%.4f) of 0", k, s$p_CT, tb), round(fb$bias, 4), round(tb, 4),
        abs(fb$bias) <= tb, if (abs(fb$bias) <= tb) NA else round(abs(fb$bias) - tb, 4))
    add(sprintf("%s (driftOR 1, p_CT %.2f): fullborrow empirical SD smaller than noborrow's", k, s$p_CT), round(fb$emp_sd, 4),
        round(nb$emp_sd, 4), fb$emp_sd < nb$emp_sd) } }
pv <- vapply(rc, function(x) isTRUE(x$pass), TRUE)
res <- list(package = L[[1]]$package, chains = L[[1]]$chains, iter = L[[1]]$iter, files = length(fs),
            scenarios = summ, checks = checks, rule_checks = rc, n_checks = length(rc), n_passed = sum(pv),
            verdict = if (all(pv)) "passed" else if (any(pv)) "partly passed" else "not passed", pass = all(pv))
write_json(res, outf, auto_unbox = TRUE, digits = 6, pretty = TRUE, na = "null")
for (k in names(summ)) {
  s <- summ[[k]]
  cat(sprintf("\n%s  driftOR %.3g  p_CT %.2f\n", k, s$driftOR, s$p_CT))
  for (m in names(s$methods)) with(s$methods[[m]], cat(sprintf("  %-12s n %4d  reject %.3f (%.3f)  mean %.3f  empSD %.3f  postSD %.3f  div/fit %.1f\n",
                                                             m, n, reject, reject_mcse, mean, emp_sd, mean_post_sd, divergent_per_fit)))
  for (m in names(checks[[k]])) cat(sprintf("  check %-10s reject between fences: %s   mean between fences: %s\n", m,
                                            checks[[k]][[m]]$reject_between_fences, checks[[k]][[m]]$mean_between_fences))
}
cat(sprintf("\nB6 runs/4: %d/%d checks -> %s\n", sum(pv), length(pv), toupper(res$verdict)))
for (x in rc[!pv]) cat(sprintf("  not passed: %s: %s (limit %s)\n", x$criterion, format(x$ours), paste(format(x$limit), collapse = " to ")))
