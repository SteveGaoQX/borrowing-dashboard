# B12 runs/6: Section 4.2, bioassay (Racine et al. 1986). The authors' own functions (code/authors_supplement/
# bioassay_function.R) over several seeds (the paper gives none), plus an exact prior predictive calculation.
#   Rscript codebase/methods/B12_pip/runs/6/run.R          # about 1 minute; needs rstanarm (stan_glm in prior_pred)
args <- commandArgs(FALSE); here <- dirname(normalizePath(sub("^--file=", "", args[grepl("^--file=", args)])))
auth <- file.path(here, "..", "..", "code", "authors_supplement")
suppressPackageStartupMessages(library(jsonlite)); pdf(NULL)   # the authors functions draw histograms
q <- function(expr) { capture.output(f <- suppressWarnings(suppressMessages(expr))); f }
stamp <- function() list(R = R.version.string, run_at = format(Sys.time(), tz = "UTC", usetz = TRUE))
suppressPackageStartupMessages(library(rstanarm))
inp <- fromJSON(file.path(here, "input.json")); par <- fromJSON(file.path(here, "params.json"))
n <- nrow(inp$data); y <- inp$data$deaths; n_i <- inp$data$animals; x <- inp$data$log_dose
z.x <- (x - mean(x)) / (2 * sd(x))
source(file.path(auth, "bioassay_function.R"))
T0 <- sum(z.x * y)
mix <- function(loc) prior_pred_mix(y = y, N = n, n_i = n_i, S = par$S, z.x = z.x, prior_inf_intercept_location = 0,
                                     prior_inf_intercept_sd = 10, prior_inf_location = loc, prior_noninf_location = 0,
                                     prior_inf_sd = 1, prior_noninf_sd = 2.5, threshold = par$threshold_in_code)
psi <- t(sapply(par$seeds_psi, function(s) { set.seed(s); a <- mix(0)$psi; set.seed(s); b <- mix(T0)$psi
  c(seed = s, psi_reference = if (length(a)) a else NA, psi_predictive = if (length(b)) b else NA) }))
pq <- t(sapply(par$seeds_P, function(s) { set.seed(s)
  a <- q(prior_pred(y = y, N = n, n_i = n_i, S = par$S, z.x = z.x, prior_inf_intercept_location = 0, prior_inf_intercept_sd = 10,
                    prior_inf_location = 0, prior_sd = 2.5, component = "beta")$p_value)
  b <- q(prior_pred(y = y, N = n, n_i = n_i, S = par$S, z.x = z.x, prior_inf_intercept_location = 0, prior_inf_intercept_sd = 10,
                    prior_inf_location = 0, prior_sd = 1, component = "beta")$p_value)
  c(seed = s, P_weak_sd2.5 = a, P_informative_sd1 = b) }))
## exact prior predictive of T (1296 outcomes), intercept plugged in from glm as the authors do; pointwise HPD p-value
a_hat <- unname(coef(suppressWarnings(glm(y / n_i ~ z.x, family = binomial, weights = n_i)))[1])
Y <- as.matrix(expand.grid(rep(list(0:5), 4))); Tv <- round(as.vector(Y %*% z.x), 10)
lc <- rowSums(matrix(lchoose(5, Y), ncol = 4))
marg <- function(m, s) { b <- seq(m - 10 * s, m + 10 * s, length.out = 4001); w <- dnorm(b, m, s); w <- w / sum(w); out <- 0
  for (k in seq_along(b)) { p <- plogis(a_hat + z.x * b[k]); out <- out + w[k] * exp(lc + Y %*% log(p) + (5 - Y) %*% log1p(-p)) }; as.vector(out) }
tm <- function(py) tapply(py, factor(Tv), sum)
pv <- function(pT) { u <- as.numeric(names(pT)); m0 <- pT[which.min(abs(u - T0))]; sum(pT[pT <= m0 * (1 + 1e-9)]) }
qd <- tm(marg(0, 2.5)); g <- seq(0, 1, by = 0.1)
exact <- list(P_weak_sd2.5 = pv(qd), P_informative_sd1 = pv(tm(marg(0, 1))),
              p_curve_reference = sapply(g, function(s) pv((1 - s) * tm(marg(0, 1)) + s * qd)),
              p_curve_predictive = sapply(g, function(s) pv((1 - s) * tm(marg(T0, 1)) + s * qd)), psi_grid = g)
exp <- fromJSON(file.path(here, "expected.json"))
ok_T <- round(T0, 2) == exp$values$T
ok_P <- exp$values$P_weak >= min(pq[, 2]) && exp$values$P_weak <= max(pq[, 2])
act <- c(list(T = T0, psi_by_seed = as.data.frame(psi), psi_reference_table = as.list(table(psi[, 2])),
              psi_predictive_table = as.list(table(psi[, 3])), P_by_seed = as.data.frame(pq),
              P_weak_range = range(pq[, 2]), P_informative_range = range(pq[, 3]), exact = exact,
              pass_T = ok_T, pass_P_weak_in_seed_range = ok_P,
              psi_reproducible = FALSE), stamp())
write_json(act, file.path(here, "actual.json"), auto_unbox = TRUE, digits = 8, pretty = TRUE)
cat(sprintf("B12 runs/6 (Section 4.2): T = %.2f (paper 3.24) %s; P_weak over seeds [%.3f, %.3f] (paper 0.021) %s; psi reference over %d seeds %s (paper 0.5), predictive %s (paper 0.3): not reproducible\n",
            T0, if (ok_T) "PASS" else "FAIL", min(pq[, 2]), max(pq[, 2]), if (ok_P) "PASS" else "FAIL", nrow(psi),
            paste(range(psi[, 2], na.rm = TRUE), collapse = "-"), paste(range(psi[, 3], na.rm = TRUE), collapse = "-")))
if (!(ok_T && ok_P)) quit(status = 1)
