# Reviewer's own refit of the bhmbasket half of the A7 paper example (Neuenschwander et al. 2016, sarcoma data,
# original and nugget; EX and EXNEX), 2026-11-13. Same model, priors, seeds and chain settings as Jiayue's run_binary.R
# (bhmbasket's generated JAGS model, unchanged), but without OncoBayes2, which does not load on this Mac.
.libPaths(c(Sys.getenv("A7_LIB"), .libPaths()))
suppressPackageStartupMessages({library(bhmbasket); library(rjags); library(posterior)})
out <- Sys.getenv("A7_OUT"); dir.create(out, recursive = TRUE, showWarnings = FALSE)
n <- c(15, 13, 12, 28, 29, 29, 26, 5, 2, 20)
rs <- list(original = c(2, 0, 1, 6, 7, 3, 5, 1, 0, 3), nugget = c(7, 0, 1, 6, 7, 3, 5, 1, 0, 3))
nex <- -1.734; nexsd <- .128^(-.5)
cat("bhmbasket", as.character(packageVersion("bhmbasket")), "rjags", as.character(packageVersion("rjags")), R.version.string, "\n")
for (case in names(rs)) for (method in c("EX", "EXNEX")) {
  t0 <- Sys.time()
  pp <- setPriorParametersExNex(c(-1.735, .847), c(.146, .266)^(-.5), 1, rep(nex, 10), rep(nexsd, 10),
                                if (method == "EX") c(1, 0, 0) else c(.5, 0, .5))
  prep <- getFromNamespace("prepareAnalysis", "bhmbasket")("exnex", pp$exnex)
  dt <- c(prep$j_data, list(r = rs[[case]], n = n)); set.seed(123)
  jm <- jags.model(prep$j_model_file, data = dt, n.chains = 4, n.adapt = 10000,
                   inits = lapply(1:4, function(k) list(.RNG.name = "base::Mersenne-Twister", .RNG.seed = 123 + k)), quiet = TRUE)
  update(jm, 10000, progress.bar = "none")
  sm <- coda.samples(jm, c("p", "tau", "mu", "exch"), n.iter = 50000, progress.bar = "none")
  raw <- as_draws_array(sm)
  a <- array(0, c(dim(raw)[1:2], 22))
  for (j in 1:10) { a[, , j] <- raw[, , paste0("p[", j, "]")]; a[, , 10 + j] <- raw[, , paste0("exch[", j, ",1]")] }
  a[, , 21] <- raw[, , "mu[1]"]; a[, , 22] <- raw[, , "tau[1]"]
  dimnames(a) <- list(NULL, NULL, c(paste0("p[", 1:10, "]"), paste0("exprob[", 1:10, "]"), "mu", "tau"))
  s <- as.data.frame(summarise_draws(as_draws_array(a), mean, sd, median, ~quantile(.x, c(.025, .975)), rhat))
  d <- file.path(out, "runs/binary_paper", case, method, "bhmbasket"); dir.create(d, recursive = TRUE, showWarnings = FALSE)
  write.csv(s, file.path(d, "summary.csv"), row.names = FALSE)
  cat("DONE", case, method, round(as.numeric(difftime(Sys.time(), t0, units = "secs"))), "s; max rhat", round(max(s$rhat, na.rm = TRUE), 4), "\n")
}
