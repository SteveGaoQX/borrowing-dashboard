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
checks <- list(sigma2_hat_close = abs(sigma2_hat - exp$values$sigma2_hat_lasso) <= 0.01,
               psi_eq6_all_zero = all(r$psi_eq6_rule == 0),
               psi_authors_rule_share_zero = mean(r$psi_authors_rule == 0))
act <- c(list(N = N, sigma2_hat = sigma2_hat, predictive_prior_mean = sum(y) / (N * sigma2_hat),
              lasso_coefficients = as.list(summ$coefficients[, 1]), by_seed = r, checks = checks,
              lasso2 = as.character(packageVersion("lasso2"))), stamp())
ok <- checks$sigma2_hat_close && checks$psi_eq6_all_zero
act$pass <- ok
write_json(act, file.path(here, "actual.json"), auto_unbox = TRUE, digits = 8, pretty = TRUE)
cat(sprintf("B12 runs/8 (Section 4.3): sigma2_hat %.3f (paper 0.52); psi by Eq. 6 = 0 in %d/%d seeds, by the code's rule in %d/%d (paper 0) -> %s\n",
            sigma2_hat, sum(r$psi_eq6_rule == 0), nrow(r), sum(r$psi_authors_rule == 0), nrow(r), if (ok) "PASS" else "FAIL"))
if (!ok) quit(status = 1)
