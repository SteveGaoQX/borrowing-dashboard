# B6 runs/7, item 4: default prior on the commensurability precision tau, on operating characteristics.
#   Rscript oc_prior.R <scenario 1..8> <reps> <first_rep> <outdir> [cores]     (Cannon: cannon.slurm)
# The runs/4 replicates, rebuilt with the same simulator, seeds and matching (psBayesborrow 1.1.0, R 4.5.1), fitted with
# the tau-integrated program (../../code/ps_commensurate_logit.stan) under
#   Gamma(0.001, 0.001)  A4's default; delta = alpha_c - alpha_ext is then t with 0.002 df, scale 1
#   Gamma(0.5, 0.125)    delta ~ Cauchy(0, 0.5)
#   Gamma(0.5, 2)        delta ~ Cauchy(0, 2)
# and the fences of the same program: tau_fixed 1e-8 (noborrow) and 1e4 (fullborrow: gap SD 0.01 on the logit scale;
# 1e8 gives the same answer, engine_checks.R, but needs a tiny step size, about 40 s a fit).
# Decision as runs/4: P(log-OR > 0) > 0.975. MCMC 4 chains x 2000 (1000 warmup), adapt_delta 0.9.
args <- commandArgs(TRUE)
sc <- as.integer(args[1]); reps <- as.integer(args[2]); first <- as.integer(args[3]); outdir <- args[4]
cores <- if (length(args) >= 5) as.integer(args[5]) else 1
suppressPackageStartupMessages({ library(psBayesborrow); library(rstan); library(parallel) })
here <- getwd()
mod <- rstan::stan_model(file.path(here, "..", "..", "code", "ps_commensurate_logit.stan"), model_name = "ps_commensurate_logit", auto_write = TRUE)
grid <- expand.grid(driftOR = c(1, 1.5, 2, 1 / 1.5), p_CT = c(0.20, 0.35)); s <- grid[sc, ]
cov.C <- list(list(dist = "norm", mean = 0, sd = 1, lab = "cov1"), list(dist = "binom", prob = 0.4, lab = "cov2"))
cov.EC <- list(list(dist = "norm", mean = 0.3, sd = 1, lab = "cov1"), list(dist = "binom", prob = 0.5, lab = "cov2"))
cor2 <- rbind(c(1, 0.1), c(0.1, 1))
priors <- list(noborrow = c(1, 1, 1e-8), fullborrow = c(1, 1, 1e4), gamma_0.001_0.001 = c(0.001, 0.001, 0),
               gamma_0.5_0.125 = c(0.5, 0.125, 0), gamma_0.5_2 = c(0.5, 2, 0))
one <- function(r) {
  seed <- 20261123L + 100000L * sc + r                      # as runs/4
  d <- trial.simulation.bin(n.CT = 100, n.CC = 50, n.ECp = 1000, out.prob.CT = s$p_CT, out.prob.CC = 0.2, driftOR = s$driftOR,
                            cov.C = cov.C, cov.cor.C = cor2, cov.EC = cov.EC, cov.cor.EC = cor2, cov.effect = c(0.8, 0.8), seed = seed)
  pm <- psmatch(study ~ cov1 + cov2, data = d, n.EC = 50, method.whomatch = "conc.treat", method.matching = "optimal", method.psorder = NULL)
  dm <- rbind(d[d$study == 1, ], d[pm$subjid.EC, ])
  X <- as.matrix(dm[c("cov1", "cov2")]); X <- sweep(X, 2, colMeans(X)); cur <- dm$study == 1
  base <- list(N = nrow(dm), y = as.integer(dm$y), trt = as.numeric(dm$treat), ext = as.numeric(dm$study == 0), P = 2, X = X,
               w = rep(1, nrow(dm)), N_cur = sum(cur), X_cur = X[cur, , drop = FALSE], mu0 = 0, sd0 = 1000, sd_trt = 1000, sd_cov = 1000)
  do.call(rbind, lapply(names(priors), function(m) {
    p <- priors[[m]]; t0 <- proc.time()[3]
    f <- suppressWarnings(rstan::sampling(mod, data = c(base, list(tau_a = p[1], tau_b = p[2], tau_fixed = p[3])), chains = 4,
                                          iter = 2000, warmup = 1000, seed = seed, refresh = 0, control = list(adapt_delta = 0.9)))
    th <- as.vector(as.array(f, pars = "beta_trt")); tau <- as.vector(as.array(f, pars = "tau"))
    data.frame(rep = r, seed = seed, method = m, mean = mean(th), sd = sd(th), p_gt0 = mean(th > 0), reject = as.integer(mean(th > 0) > 0.975),
               tau_median = median(tau), rhat = rstan::summary(f, pars = "beta_trt")$summary[1, "Rhat"],
               divergent = sum(sapply(rstan::get_sampler_params(f, inc_warmup = FALSE), function(x) sum(x[, "divergent__"]))),
               seconds = proc.time()[3] - t0, row.names = NULL)
  }))
}
res <- mclapply(first:(first + reps - 1), function(r) tryCatch(one(r), error = function(e) {
  message(sprintf("rep %d failed: %s", r, conditionMessage(e))); NULL }), mc.cores = cores, mc.preschedule = FALSE)
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)
write.csv(do.call(rbind, res), file.path(outdir, sprintf("oc_sc%d_rep%04d-%04d.csv", sc, first, first + reps - 1)), row.names = FALSE)
