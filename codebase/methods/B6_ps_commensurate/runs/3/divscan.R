# B6: divergent transitions of psBayesborrow's commensurate model against the half-normal scale on tau (binary, runs/2-3 data)
suppressPackageStartupMessages({ library(psBayesborrow); library(rstan); library(jsonlite) })
set.seed(20261019)
gen <- function(n, study, treat, mu1, p2) data.frame(study = study, treat = treat, cov1 = rnorm(n, mu1), cov2 = rbinom(n, 1, p2), cov3 = rnorm(n))
d <- rbind(gen(100, 1, 1, 0, 0.40), gen(50, 1, 0, 0, 0.40), gen(300, 0, 0, 0.4, 0.55))
d$y <- rbinom(nrow(d), 1, plogis(-1 + 0.5 * d$cov1 + 0.5 * d$cov2 - 0.3 * d$cov3 + log(1.8) * d$treat)); rownames(d) <- NULL
pm <- psmatch(study ~ cov1 + cov2 + cov3, data = d, n.EC = 50, method.whomatch = "conc.treat", method.matching = "optimal", method.psorder = NULL)
dm <- rbind(d[d$study == 1, ], d[pm$subjid.EC, ])
scales <- c(0.001, 0.01, 0.1, 0.5, 2)
f <- commensurate.bin(y ~ cov1 + cov2 + cov3, data = dm, method.borrow = lapply(scales, function(s) list(prior = "normal", scale = s)),
                      chains = 4, iter = 5000, alternative = "greater", sig.level = 0.025, seed = 301)
out <- lapply(seq_along(scales), function(i) { so <- f$stan.obj[[i]]; sm <- rstan::summary(so, pars = "theta")$summary
  list(scale = scales[i], divergent = sum(sapply(rstan::get_sampler_params(so, inc_warmup = FALSE), function(x) sum(x[, "divergent__"]))),
       draws = 4 * 2500, rhat = sm[1, "Rhat"], n_eff = sm[1, "n_eff"], mean = sm[1, "mean"]) })
print(do.call(rbind, lapply(out, as.data.frame)))
write_json(out, "divscan_binary.json", auto_unbox = TRUE, digits = 6, pretty = TRUE)
