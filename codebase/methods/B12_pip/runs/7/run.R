# B12 runs/7: Section 4.1, logistic regression with separation. The authors' pipeline (code/authors_supplement/
# 4.1 logistic regression.R.R) repeated over seeds, because their fake data are drawn without a seed.
#   Rscript codebase/methods/B12_pip/runs/7/run.R          # about 8 minutes; needs rstan + rstanarm (compiles one Stan model)
args <- commandArgs(FALSE); here <- dirname(normalizePath(sub("^--file=", "", args[grepl("^--file=", args)])))
auth <- file.path(here, "..", "..", "code", "authors_supplement")
suppressPackageStartupMessages(library(jsonlite)); pdf(NULL)   # the authors functions draw histograms
q <- function(expr) { capture.output(f <- suppressWarnings(suppressMessages(expr))); f }
stamp <- function() list(R = R.version.string, run_at = format(Sys.time(), tz = "UTC", usetz = TRUE))
suppressPackageStartupMessages({ library(rstanarm); library(rstan); library(arm) }); options(mc.cores = 4)
par <- fromJSON(file.path(here, "params.json")); exp <- fromJSON(file.path(here, "expected.json"))
source(file.path(auth, "separation_function.R"))
mix_model <- q(stan_model(file.path(auth, "separation_mix.stan"), auto_write = FALSE))
one <- function(seed) {
  set.seed(seed)                                   # data generation exactly as in the authors' script
  nyears <- 5; n <<- 100; x1 = x2 = matrix(NA, n, nyears); y <- matrix(NA, n, nyears)
  for (i in 1:nyears) { x1[,i] <- rnorm(n); x2[,i] <- rbinom(n, 1, .5); y[,i] <- rbinom(n, 1, invlogit(1 + 1.5*x1[,i] + 2*x2[,i])) }
  y[,5] <- ifelse(x2[,5] == 1, 0, y[,5])
  Y1_4 <- c(y[,1:4]); X11_4 <- c(x1[,1:4]); X21_4 <- c(x2[,1:4]); y5 <- y[,5]; x15 <- x1[,5]; x25 <- x2[,5]
  M1_4 <- q(stan_glm(Y1_4 ~ X11_4 + X21_4, family = binomial(link = "logit"), refresh = 0, seed = seed))
  inf <- q(stan_glm(y5 ~ x15 + x25, family = binomial(link = "logit"), refresh = 0, seed = seed,
                    prior = normal(c(0, as.double(M1_4$coefficients[3])), c(2.5, as.double(M1_4$ses[3])))))
  weak_default <- q(stan_glm(y5 ~ x15 + x25, family = binomial(link = "logit"), refresh = 0, seed = seed))
  weak_unscaled <- q(stan_glm(y5 ~ x15 + x25, family = binomial(link = "logit"), refresh = 0, seed = seed,
                              prior = normal(0, 2.5, autoscale = FALSE), prior_intercept = normal(0, 10, autoscale = FALSE)))
  xs1 <- (x15 - mean(x15)) / (2 * sd(x15))
  pp <- q(prior_pred_mix(y = y5, N = n, S = par$S, x1 = xs1, x2 = x25, prior_inf_location = 0, prior_noninf_location = 0,
                         prior_inf_sd = 1, prior_noninf_sd = 2.5, threshold = par$alpha))
  mix <- q(sampling(mix_model, data = list(y = y5, N = n, x = cbind(xs1, x25), prior_inf_location = 0, prior_noninf_location = 0,
                                          psi = par$psi_used, prior_inf_sd = 1, prior_noninf_sd = 2.5),
                    chains = 4, iter = 2000, seed = seed, refresh = 0))
  med <- function(m) unname(median(as.matrix(m)[, "x25"]))
  c(seed = seed, T0 = sum(y5 * x25), informative_prior_mean = unname(M1_4$coefficients[3]),
    informative_prior_sd = unname(M1_4$ses[3]), median_weak_rstanarm_default = med(weak_default),
    median_weak_unscaled = med(weak_unscaled), median_informative = med(inf), median_mixture = median(extract(mix)$beta[, 2]),
    psi_from_authors_function = if (length(pp$psi)) pp$psi else NA)
}
r <- as.data.frame(t(sapply(par$seeds, one)))
s <- function(v) list(median = median(v), min = min(v), max = max(v))
inr <- function(x, v) x >= min(v) && x <= max(v)
checks <- list(T0_all_zero = all(r$T0 == 0),
               informative_sd_close = abs(median(r$informative_prior_sd) - exp$values$informative_prior_sd) <= 0.02,
               mixture_median_in_range = inr(exp$values$median_mixture, r$median_mixture),
               weak_median_in_range_unscaled = inr(exp$values$median_weak, r$median_weak_unscaled),
               weak_median_in_range_rstanarm_default = inr(exp$values$median_weak, r$median_weak_rstanarm_default),
               informative_median_in_range = inr(exp$values$median_informative, r$median_informative))
act <- c(list(by_seed = r, summary = lapply(r[, -1], s), psi_from_authors_function_table = as.list(table(r$psi_from_authors_function)),
              checks = checks, rstanarm = as.character(packageVersion("rstanarm")), rstan = as.character(packageVersion("rstan"))), stamp())
ok <- checks$T0_all_zero && checks$informative_sd_close && checks$mixture_median_in_range && checks$weak_median_in_range_unscaled
act$pass <- ok
write_json(act, file.path(here, "actual.json"), auto_unbox = TRUE, digits = 6, pretty = TRUE)
cat(sprintf("B12 runs/7 (Section 4.1, %d seeds): mixture median %.2f [%.2f, %.2f] (paper -3.5); weak unscaled %.2f [%.2f, %.2f] (paper -5.5); informative %.2f [%.2f, %.2f] (paper 0.5) -> %s\n",
            nrow(r), median(r$median_mixture), min(r$median_mixture), max(r$median_mixture), median(r$median_weak_unscaled),
            min(r$median_weak_unscaled), max(r$median_weak_unscaled), median(r$median_informative), min(r$median_informative),
            max(r$median_informative), if (ok) "PASS" else "FAIL"))
if (!ok) quit(status = 1)
