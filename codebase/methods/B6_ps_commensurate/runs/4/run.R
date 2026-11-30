# B6 runs/4: operating characteristics of the PS-matched commensurate prior (psBayesborrow) against outcome drift.
#   Rscript run.R <scenario 1..8> <reps> <first_rep> <outdir> [chains iter cores]
#   (Cannon: cannon.slurm runs scenario = array index, 500 reps, 4 chains x 2000, 16 cores; summarise with summarise.R)
# Design (binary; package simulator trial.simulation.bin): current trial 100 treated + 50 concurrent controls; external
# pool 1000 controls whose covariates are shifted (cov1 mean 0.3 vs 0, cov2 prevalence 0.5 vs 0.4), so the PS step has
# work to do; 50 external controls chosen by optimal PS matching to the treated arm (conc.treat), as in the package
# examples. Outcome drift of the external controls: odds ratio driftOR in {1, 1.5, 2, 1/1.5} (1 = no drift). Two
# truths: null (control and treated response 0.2) for type I error, and alternative (treated 0.35) for power.
# Methods: noborrow and fullborrow (the fences) and the commensurate prior with half-normal(0.5) and half-Cauchy(2.0)
# on tau (the package examples). Decision: P(log-OR > 0) > 0.975 (alternative = "greater", sig.level = 0.025).
# Reference: no published table for psBayesborrow; the commensurate rejection rate and estimate are expected to lie
# between the two fences run on the same replicates (MC error).
args <- commandArgs(TRUE)
sc <- as.integer(args[1]); reps <- as.integer(args[2]); first <- as.integer(args[3]); outdir <- args[4]
chains <- if (length(args) >= 5) as.integer(args[5]) else 2
iter <- if (length(args) >= 6) as.integer(args[6]) else 2000
cores <- if (length(args) >= 7) as.integer(args[7]) else 1
suppressPackageStartupMessages({ library(psBayesborrow); library(rstan); library(jsonlite) })
grid <- expand.grid(driftOR = c(1, 1.5, 2, 1 / 1.5), p_CT = c(0.20, 0.35))
s <- grid[sc, ]
cov.C <- list(list(dist = "norm", mean = 0, sd = 1, lab = "cov1"), list(dist = "binom", prob = 0.4, lab = "cov2"))
cov.EC <- list(list(dist = "norm", mean = 0.3, sd = 1, lab = "cov1"), list(dist = "binom", prob = 0.5, lab = "cov2"))
cor2 <- rbind(c(1, 0.1), c(0.1, 1))
methods <- list(list(prior = "noborrow"), list(prior = "fullborrow"), list(prior = "normal", scale = 0.5), list(prior = "cauchy", scale = 2.0))
one <- function(r) {
  seed <- 20261123L + 100000L * sc + r
  d <- trial.simulation.bin(n.CT = 100, n.CC = 50, n.ECp = 1000, out.prob.CT = s$p_CT, out.prob.CC = 0.2, driftOR = s$driftOR,
                            cov.C = cov.C, cov.cor.C = cor2, cov.EC = cov.EC, cov.cor.EC = cor2, cov.effect = c(0.8, 0.8), seed = seed)
  pm <- psmatch(study ~ cov1 + cov2, data = d, n.EC = 50, method.whomatch = "conc.treat", method.matching = "optimal", method.psorder = NULL)
  dm <- rbind(d[d$study == 1, ], d[pm$subjid.EC, ])
  f <- suppressWarnings(commensurate.bin(y ~ cov1 + cov2, data = dm, method.borrow = methods, chains = chains, iter = iter,
                                         alternative = "greater", sig.level = 0.025, seed = seed))
  div <- sapply(f$stan.obj, function(so) sum(sapply(rstan::get_sampler_params(so, inc_warmup = FALSE), function(x) sum(x[, "divergent__"]))))
  data.frame(rep = r, seed = seed, method = names(f$stan.obj), mean = unlist(f$theta[1, -1]), sd = unlist(f$theta[3, -1]),
             reject = as.integer(unlist(f$reject[1, -1])), divergent = div, row.names = NULL)
}
# Each replicate is seeded on its own (seed above), so the result does not depend on the number of cores.
res <- parallel::mclapply(first:(first + reps - 1), function(r) tryCatch(one(r), error = function(e) {
  message(sprintf("rep %d failed: %s", r, conditionMessage(e))); NULL }), mc.cores = cores, mc.preschedule = FALSE)
out <- do.call(rbind, res)
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)
saveRDS(list(scenario = sc, driftOR = s$driftOR, p_CT = s$p_CT, chains = chains, iter = iter, results = out,
             package = as.character(packageVersion("psBayesborrow"))),
        file.path(outdir, sprintf("runs4_sc%d_rep%04d-%04d.rds", sc, first, first + reps - 1)))
