# B8 runs/3: how much the BART MEM probabilities move between seeds, for nprior (the number of prior tree ensembles
# whose average estimates each marginal likelihood) = 50, 100 (the package default) and 400.
#   cd codebase/methods/B8_mem_bart/runs/3 && Rscript run.R      (about 10 min on 2 cores)
# Data: the smoke-test data-generating process, primary n = 120 (1:1) and two external-control sources of 150:
# "ec_ok" (no shift) and "ec_mid" (outcome shift +0.85, chosen in a pilot so that its probability of exchangeability is
# between 0 and 1). Package defaults otherwise (ntree 200, ndpost 1000, exch_prob 0.5). Seeds 1-10 for each nprior,
# the data fixed (seed 20261128).
# The marginal likelihoods are Monte Carlo averages over the nprior prior ensembles (borrowr R/bart.R), so they carry
# Monte Carlo error; the cut points come from the data, not from the MCMC. Reference: none outside the package (a
# stability run). Criterion of runs/README.md: at the default nprior = 100 the SD over seeds of P(exchangeable) is
# below 0.05 for each source. Also recorded: the SD of the log Bayes factor of each source against the no-borrowing
# MEM (logbf_ok = MEM 3 vs MEM 4, logbf_mid = MEM 2 vs MEM 4) and how it falls with nprior.
source(file.path("..", "common.R"))
set.seed(20261128)
d <- rbind(gen_source(120, "primary", rep(0:1, 60), 0, 0.4, 0), gen_source(150, "ec_ok", 0, 0.3, 0.5, 0),
           gen_source(150, "ec_mid", 0, 0.3, 0.5, 0.85))
grid <- expand.grid(seed = 1:10, nprior = c(50, 100, 400))
# each fit is kept in cache/ (not committed) so that an interrupted run resumes; delete cache/ to start afresh
dir.create("cache", showWarnings = FALSE)
res <- parallel::mclapply(seq_len(nrow(grid)), function(i) {
  f <- file.path("cache", sprintf("nprior%03d_seed%02d.rds", grid$nprior[i], grid$seed[i]))
  if (file.exists(f)) return(readRDS(f))
  set.seed(grid$seed[i])
  p <- suppressWarnings(suppressMessages(pate(y ~ trt + x1 + x2 + x3, estimator = "BART", data = d, src_var = "src",
         primary_source = "primary", trt_var = "trt", exch_prob = c(0.5, 0.5), nprior = grid$nprior[i])))
  pe <- drop((1 * p$MEMs[-1, ]) %*% p$post_probs); ll <- p$log_marg_like
  # MEM order: 1 = both exchangeable, 2 = ec_mid only, 3 = ec_ok only, 4 = none
  r <- data.frame(seed = grid$seed[i], nprior = grid$nprior[i], p_ok = pe[1], p_mid = pe[2],
                  logbf_ok = ll[3] - ll[4], logbf_mid = ll[2] - ll[4], pate = mean(p$pate_post))
  saveRDS(r, f); r
}, mc.cores = as.integer(Sys.getenv("B8_CORES", "2")), mc.preschedule = FALSE)
tab <- do.call(rbind, res)
sm <- do.call(rbind, lapply(split(tab, tab$nprior), function(g) data.frame(nprior = g$nprior[1],
  p_ok_mean = mean(g$p_ok), p_ok_sd = sd(g$p_ok), p_mid_mean = mean(g$p_mid), p_mid_sd = sd(g$p_mid),
  logbf_ok_sd = sd(g$logbf_ok), logbf_mid_mean = mean(g$logbf_mid), logbf_mid_sd = sd(g$logbf_mid), pate_sd = sd(g$pate))))
print(sm, digits = 3, row.names = FALSE)
s100 <- sm[sm$nprior == 100, ]
cmp("nprior 100: SD over 10 seeds of P(ec_ok exchangeable) below 0.05", s100$p_ok_sd, 0, 0.05)
cmp("nprior 100: SD over 10 seeds of P(ec_mid exchangeable) below 0.05", s100$p_mid_sd, 0, 0.05)
finish(list(per_seed = tab, summary = sm))
