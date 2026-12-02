# B6 runs/7, item 5: is the runs/3 continuous tau -> 0 miss (z 3.72) the sampler, not the model?
#   Rscript tau0_seeds.R [n_seeds=10] [cores=2]      writes tau0_seeds.csv
# Same data and call as ../2/run.R (psBayesborrow 1.1.0, commensurate.cont, 4 chains x 5000), only half-normal(1e-3) and
# fullborrow, for Stan seed 202 (the runs/2-3 seed) and further seeds. If the half-normal fit were right, its mean would
# sit on fullborrow (tau ~ 1e-3 ties the intercepts) and the spread over seeds would match the reported Monte Carlo SE.
args <- as.integer(commandArgs(TRUE)); n_seeds <- if (length(args) >= 1) args[1] else 10; cores <- if (length(args) >= 2) args[2] else 2
suppressPackageStartupMessages({ library(psBayesborrow); library(rstan); library(parallel) })
here <- getwd(); setwd(file.path(here, "..", "2")); source(file.path("..", "cohort.R"))
dm <- b6_cohort(file.path("..", "1", "matched_external_ids.json"))$cohort; setwd(here)
priors <- list(list(prior = "fullborrow"), list(prior = "normal", scale = 1e-3))
one <- function(seed) {
  f <- commensurate.cont(yc ~ cov1 + cov2 + cov3, data = dm, method.borrow = priors, chains = 4, iter = 5000,
                         alternative = "greater", sig.level = 0.025, seed = seed)
  do.call(rbind, lapply(seq_along(f$stan.obj), function(i) {
    so <- f$stan.obj[[i]]; s <- rstan::summary(so, pars = "theta")$summary
    sp <- rstan::get_sampler_params(so, inc_warmup = FALSE)
    th <- rstan::extract(so, "theta", permuted = FALSE)[, , 1]          # iterations x chains
    data.frame(seed = seed, prior = c("fullborrow", "normal0.001")[i], mean = s[1, "mean"], mcse = s[1, "se_mean"],
               n_eff = s[1, "n_eff"], rhat = s[1, "Rhat"], divergent = sum(sapply(sp, function(x) sum(x[, "divergent__"]))),
               chain_means = paste(sprintf("%.4f", colMeans(th)), collapse = " "))
  }))
}
seeds <- c(202, 2021:(2020 + n_seeds - 1))
out <- do.call(rbind, mclapply(seeds, one, mc.cores = cores))
write.csv(out, "tau0_seeds.csv", row.names = FALSE)
print(out[, 1:7], row.names = FALSE)
