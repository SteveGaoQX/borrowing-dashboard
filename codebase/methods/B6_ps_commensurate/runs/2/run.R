# B6 runs/2 (fences) and runs/3 (degenerate tau), psBayesborrow 1.1.0.
#   Rscript run.R 4 5000 .     (writes runs23_c4_i5000.json; copied to actual.json; about 10 min on one core)
# Data: the smoke-test design (seed 20261019): trial 100 treated + 50 concurrent controls, external pool 300 controls
# with shifted covariates; 50 external controls chosen by optimal PS matching (psmatch, conc.treat). Binary, continuous
# and survival outcomes on the same subjects.
# runs/2: the flat-prior noborrow / fullborrow fits must sit on the maximum-likelihood fit of the same model
#   (binary: glm logit; continuous: lm; survival: Weibull PH via survreg), current trial only / current + matched
#   external pooled. Tolerance: |posterior mean - MLE| <= 0.1 MLE-SE (flat prior, n about 100-200, so posterior mean
#   and MLE differ only by the skewness of the likelihood).
# runs/3: the commensurate prior with a half-normal scale 1e-3 on tau (tau -> 0) must equal fullborrow within 2 Monte
#   Carlo SE of the difference. With a half-Cauchy scale 1e3 (tau -> large) the two control intercepts are unlinked, but
#   the covariate coefficients stay shared across sources (psBayesborrow links only the intercept), so the limit is NOT
#   noborrow: it is the separate-intercept model fitted on current + matched external data (glm / lm / survreg with an
#   external-source indicator). Tolerance there as for the fences: |posterior mean - MLE| <= 0.1 MLE-SE.
args <- commandArgs(TRUE)
chains <- if (length(args) >= 1) as.integer(args[1]) else 4
iter   <- if (length(args) >= 2) as.integer(args[2]) else 5000
outdir <- if (length(args) >= 3) args[3] else "."
suppressPackageStartupMessages({ library(psBayesborrow); library(survival); library(rstan); library(jsonlite) })
set.seed(20261019)
gen <- function(n, study, treat, mu1, p2) data.frame(study = study, treat = treat, cov1 = rnorm(n, mu1), cov2 = rbinom(n, 1, p2), cov3 = rnorm(n))
d <- rbind(gen(100, 1, 1, 0, 0.40), gen(50, 1, 0, 0, 0.40), gen(300, 0, 0, 0.4, 0.55))
d$y <- rbinom(nrow(d), 1, plogis(-1 + 0.5 * d$cov1 + 0.5 * d$cov2 - 0.3 * d$cov3 + log(1.8) * d$treat))
t_ev <- rexp(nrow(d), exp(-3 + 0.3 * d$cov1 + 0.3 * d$cov2 - 0.2 * d$cov3 + log(0.7) * d$treat))
fu <- runif(nrow(d), 12, 36)
d$time <- pmin(t_ev, fu); d$status <- as.integer(t_ev <= fu)
d$yc <- 0.5 * d$cov1 + 0.5 * d$cov2 - 0.3 * d$cov3 + 0.4 * d$treat + rnorm(nrow(d))   # continuous outcome, added for runs/2
rownames(d) <- NULL
pm <- psmatch(study ~ cov1 + cov2 + cov3, data = d, n.EC = 50, method.whomatch = "conc.treat",
              method.matching = "optimal", method.psorder = NULL)
dm <- rbind(d[d$study == 1, ], d[pm$subjid.EC, ])
cur <- dm[dm$study == 1, ]

priors <- list(list(prior = "noborrow"), list(prior = "fullborrow"),
               list(prior = "normal", scale = 1e-3), list(prior = "cauchy", scale = 1e3))
names_m <- c("noborrow", "fullborrow", "normal0.001", "cauchy1000")

summ <- function(fit, m) {          # posterior of theta with its Monte Carlo SE and diagnostics
  so <- fit$stan.obj[[m]]
  s <- rstan::summary(so, pars = "theta")$summary
  sp <- rstan::get_sampler_params(so, inc_warmup = FALSE)
  list(mean = unname(s[1, "mean"]), sd = unname(s[1, "sd"]), mcse = unname(s[1, "se_mean"]),
       rhat = unname(s[1, "Rhat"]), n_eff = unname(s[1, "n_eff"]),
       divergent = sum(sapply(sp, function(x) sum(x[, "divergent__"]))),
       tau_median = if ("tau" %in% so@model_pars) unname(median(rstan::extract(so, "tau")$tau)) else NA)
}
fit_all <- function(kind) {
  f <- switch(kind,
    binary = commensurate.bin(y ~ cov1 + cov2 + cov3, data = dm, method.borrow = priors, chains = chains, iter = iter,
                              alternative = "greater", sig.level = 0.025, seed = 201),
    continuous = commensurate.cont(yc ~ cov1 + cov2 + cov3, data = dm, method.borrow = priors, chains = chains, iter = iter,
                                   alternative = "greater", sig.level = 0.025, seed = 202),
    survival = commensurate.t2e(Surv(time, status) ~ cov1 + cov2 + cov3, data = dm, method.borrow = priors, chains = chains,
                                iter = iter, alternative = "less", sig.level = 0.025, seed = 203))
  out <- lapply(seq_along(names_m), function(i) summ(f, names(f$stan.obj)[i])); names(out) <- names_m
  out
}
mle <- function(kind, dat, sep = FALSE) {   # sep = TRUE adds an external-source indicator (separate control intercepts)
  rhs <- if (sep) "treat + ext + cov1 + cov2 + cov3" else "treat + cov1 + cov2 + cov3"
  dat$ext <- as.integer(dat$study == 0)
  if (kind == "binary") { g <- glm(as.formula(paste("y ~", rhs)), family = binomial, data = dat); return(c(coef(g)["treat"], sqrt(vcov(g)["treat", "treat"]))) }
  if (kind == "continuous") { g <- lm(as.formula(paste("yc ~", rhs)), data = dat); return(c(coef(g)["treat"], sqrt(vcov(g)["treat", "treat"]))) }
  g <- survreg(as.formula(paste("Surv(time, status) ~", rhs)), data = dat, dist = "weibull")   # AFT; PH log-HR = -coef / scale
  b <- coef(g)["treat"]; sc <- g$scale; V <- vcov(g)
  # delta method for -b / sc with log(scale) parametrisation
  grad <- c(-1 / sc, b / sc)        # d/db, d/dlog(scale)
  idx <- c("treat", "Log(scale)")
  se <- sqrt(drop(t(grad) %*% V[idx, idx] %*% grad))
  c(-b / sc, se)
}
res <- list(); checks <- list()
for (kind in c("binary", "continuous", "survival")) {
  t0 <- Sys.time(); post <- fit_all(kind)
  nb <- mle(kind, cur); fb <- mle(kind, dm); sp <- mle(kind, dm, sep = TRUE)
  c2 <- list(noborrow = list(post = post$noborrow$mean, mle = unname(nb[1]), mle_se = unname(nb[2]),
                             diff_in_mle_se = abs(post$noborrow$mean - nb[1]) / nb[2]),
             fullborrow = list(post = post$fullborrow$mean, mle = unname(fb[1]), mle_se = unname(fb[2]),
                               diff_in_mle_se = abs(post$fullborrow$mean - fb[1]) / fb[2]))
  c2$pass <- unname(c2$noborrow$diff_in_mle_se <= 0.1 && c2$fullborrow$diff_in_mle_se <= 0.1)
  z <- function(a, b) unname(abs(a$mean - b$mean) / sqrt(a$mcse^2 + b$mcse^2))
  c3 <- list(normal0.001_vs_fullborrow = list(diff = post$normal0.001$mean - post$fullborrow$mean, z_mcse = z(post$normal0.001, post$fullborrow)),
             cauchy1000_vs_separate_intercepts = list(post = post$cauchy1000$mean, mle = unname(sp[1]), mle_se = unname(sp[2]),
                                                      diff_in_mle_se = unname(abs(post$cauchy1000$mean - sp[1]) / sp[2])),
             cauchy1000_vs_noborrow_for_reference = post$cauchy1000$mean - post$noborrow$mean)
  c3$pass_tau0 <- c3$normal0.001_vs_fullborrow$z_mcse <= 2
  c3$pass_tauInf <- c3$cauchy1000_vs_separate_intercepts$diff_in_mle_se <= 0.1
  res[[kind]] <- post; checks[[kind]] <- list(runs2 = c2, runs3 = c3, seconds = as.numeric(difftime(Sys.time(), t0, units = "secs")))
  cat(kind, ": runs/2", sprintf("nb %.3f vs %.3f (%.3f SE), fb %.3f vs %.3f (%.3f SE)", post$noborrow$mean, nb[1], c2$noborrow$diff_in_mle_se,
      post$fullborrow$mean, fb[1], c2$fullborrow$diff_in_mle_se),
      "| runs/3", sprintf("tau0 z %.2f; tauInf %.3f vs separate-intercept MLE %.3f (%.3f SE)", c3$normal0.001_vs_fullborrow$z_mcse,
      post$cauchy1000$mean, sp[1], c3$cauchy1000_vs_separate_intercepts$diff_in_mle_se), "| max Rhat", round(max(sapply(post, `[[`, "rhat")), 3),
      "div", sum(sapply(post, `[[`, "divergent")), "\n")
}
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)
write_json(list(package = paste("psBayesborrow", packageVersion("psBayesborrow")), rstan = as.character(packageVersion("rstan")),
                chains = chains, iter = iter, seeds = list(data = 20261019, binary = 201, continuous = 202, survival = 203),
                n = list(CT = 100, CC = 50, EC_pool = 300, EC_matched = 50), posterior = res, checks = checks,
                written = format(Sys.time(), tz = "UTC", usetz = TRUE)),
           file.path(outdir, sprintf("runs23_c%d_i%d.json", chains, iter)), auto_unbox = TRUE, digits = 8, pretty = TRUE)
