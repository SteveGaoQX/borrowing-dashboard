# B12 runs/8: Section 4.3, linear regression on the prostate data (lasso2::Prostate). The authors' psi selection
# (code/authors_supplement/prostate_function.R) over several seeds, and the LASSO variance estimate.
#   Rscript codebase/methods/B12_pip/runs/8/run.R          # about 7 minutes; needs lasso2 (archived on CRAN) and mvtnorm
args <- commandArgs(FALSE); here <- dirname(normalizePath(sub("^--file=", "", args[grepl("^--file=", args)])))
auth <- file.path(here, "..", "..", "code", "authors_supplement")
suppressPackageStartupMessages(library(jsonlite)); pdf(NULL)   # the authors functions draw histograms
q <- function(expr) { capture.output(f <- suppressWarnings(suppressMessages(expr))); f }
stamp <- function() list(R = R.version.string, run_at = format(Sys.time(), tz = "UTC", usetz = TRUE))
suppressPackageStartupMessages({ library(lasso2); library(mvtnorm) })
par <- fromJSON(file.path(here, "params.json")); exp <- fromJSON(file.path(here, "expected.json"))
data(Prostate); N <- dim(Prostate)[1]; X <- cbind(rep(1, N), Prostate[, 1:8]); p <- dim(Prostate)[2]; y <- Prostate[, p]
mod.lasso <- l1ce(lpsa ~ ., data = Prostate); summ <- summary(mod.lasso)     # summ is read as a global by prior_pred_mix
source(file.path(auth, "prostate_function.R"))
sigma2_hat <- sum(summ$residuals^2) / N
r <- as.data.frame(t(sapply(par$seeds, function(s) { set.seed(s)
  rr <- prior_pred_mix(y = y, N = N, S = par$S, X = X, p = p, threshold = par$alpha, prior_inf_location = 0,
                       prior_noninf_location = 0, prior_inf_sd = 1, prior_noninf_sd = 10)
  c(seed = s, psi_authors_rule = rr$psi, psi_eq6_rule = seq(0, 1, by = 0.1)[which(rr$p_value >= par$alpha)[1]],
    p_at_psi_0 = rr$p_value[1]) })))
chk <- function(criterion, paper, ours, pass, gap = NA) list(criterion = criterion, paper = paper, ours = ours, pass = pass, gap = gap)
ev <- exp$values; z6 <- sum(r$psi_eq6_rule == 0); za <- sum(r$psi_authors_rule == 0)
checks <- list(
  chk("LASSO residual variance within 0.01", ev$sigma2_hat_lasso, round(sigma2_hat, 4), abs(sigma2_hat - ev$sigma2_hat_lasso) <= 0.01),
  chk(sprintf("psi of the reference mixture = 0 in every seed under the paper rule (Eq. 6), %d seeds", nrow(r)), ev$psi_reference_mixture,
      sprintf("0 in %d/%d seeds", z6, nrow(r)), z6 == nrow(r)),
  chk("psi of the predictive mixture = 0 in every seed under the paper rule (the authors' code reuses the reference-mixture psi)",
      ev$psi_predictive_mixture, sprintf("0 in %d/%d seeds", z6, nrow(r)), z6 == nrow(r)))
pv_ <- vapply(checks, function(x) isTRUE(x$pass), TRUE); ok <- all(pv_)
act <- c(list(N = N, sigma2_hat = sigma2_hat, predictive_prior_mean = sum(y) / (N * sigma2_hat),
              lasso_coefficients = as.list(summ$coefficients[, 1]), by_seed = r, checks = checks, n_checks = length(checks),
              n_passed = sum(pv_), verdict = if (ok) "reproduced" else if (any(pv_)) "partially reproduced" else "not reproduced", pass = ok,
              psi_authors_rule_share_zero = za / nrow(r), lasso2 = as.character(packageVersion("lasso2"))), stamp())
write_json(act, file.path(here, "actual.json"), auto_unbox = TRUE, digits = 8, pretty = TRUE, na = "null")
cat(sprintf("B12 runs/8 (Section 4.3): sigma2_hat %.3f (paper 0.52); psi by Eq. 6 = 0 in %d/%d seeds, by the code's rule in %d/%d (paper 0); %d/%d criteria -> %s\n",
            sigma2_hat, z6, nrow(r), za, nrow(r), sum(pv_), length(checks), if (ok) "PASS" else toupper(act$verdict)))
if (!ok) quit(status = 1)
