# B6 runs/3: divergent transitions of psBayesborrow's commensurate model against the half-normal scale on tau (binary),
# on the shared runs/1-3 cohort (../cohort.R), and the same fits repeated with a second Stan seed on the same data, to
# see whether the small-scale posterior depends on the seed.
#   Rscript divscan.R          (from runs/3; about 6 minutes; writes divscan_binary.json)
suppressPackageStartupMessages({ library(psBayesborrow); library(rstan); library(jsonlite) })
source(file.path("..", "cohort.R"))
dm <- b6_cohort(file.path("..", "1", "matched_external_ids.json"))$cohort
scales <- c(0.001, 0.01, 0.1, 0.5, 2)
scan <- function(seed) {
  f <- commensurate.bin(y ~ cov1 + cov2 + cov3, data = dm, method.borrow = lapply(scales, function(s) list(prior = "normal", scale = s)),
                        chains = 4, iter = 5000, alternative = "greater", sig.level = 0.025, seed = seed)
  lapply(seq_along(scales), function(i) { so <- f$stan.obj[[i]]; sm <- rstan::summary(so, pars = "theta")$summary
    list(scale = scales[i], seed = seed, divergent = sum(sapply(rstan::get_sampler_params(so, inc_warmup = FALSE), function(x) sum(x[, "divergent__"]))),
         draws = 4 * 2500, rhat = unname(sm[1, "Rhat"]), n_eff = unname(sm[1, "n_eff"]), mean = unname(sm[1, "mean"]), mcse = unname(sm[1, "se_mean"])) })
}
out <- list(data = "the runs/1-3 cohort (../cohort.R, ../1/matched_external_ids.json)", versions = b6_versions(),
            seed_301 = scan(301), seed_302 = scan(302))
for (k in c("seed_301", "seed_302")) { cat(k, "\n"); print(do.call(rbind, lapply(out[[k]], as.data.frame))) }
write_json(out, "divscan_binary.json", auto_unbox = TRUE, digits = 6, pretty = TRUE)
