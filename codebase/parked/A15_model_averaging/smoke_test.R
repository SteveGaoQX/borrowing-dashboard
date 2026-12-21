source(file.path(dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)[1]))), "..", "..", "smoke_env.R"))
# A15 model averaging / stacking over borrowing priors — smoke test of hdbayes::compute.ensemble.weights +
# hdbayes::sample.ensemble (CmdStan via instantiate: cannot run on this Mac; correct as written for Rockfish or any computer with CmdStan).
#
# Part 1 (runs everywhere, does NOT exercise hdbayes): a closed-form check of the loo layer hdbayes delegates to.
#   compute.ensemble.weights(type = "stacking" | "pseudobma" | "pseudobma+") calls loo::loo() on each fit's pointwise
#   log-likelihood of the CURRENT data and then loo::loo_model_weights(). Here three conjugate Beta-Bernoulli models of
#   the current control arm (13/30) — no borrowing Beta(1,1), power prior a0 = 0.5 on the pooled historical controls
#   (60/230), full pooling — have exact leave-one-out predictive densities, so the stacking weights from exact LOO
#   (loo::stacking_weights) are the reference for the PSIS-LOO route that hdbayes takes.
# Part 2 (Rockfish): the same three priors plus BHM and commensurate fitted with hdbayes (y ~ treat on the current
#   trial 13/30 vs 18/30, historical 20/80, 15/60, 25/90), ensemble weights by stacking and pseudo-BMA+, and the
#   ensemble posterior of the treatment log-OR via sample.ensemble.
row <- "A15"; chosen <- "hdbayes::compute.ensemble.weights + sample.ensemble"; pkg <- "hdbayes"
rc <- 13; nc <- 30; rt <- 18; nt <- 30; rh <- c(20, 15, 25); nh <- c(80, 60, 90)

loo_check <- tryCatch({
  suppressPackageStartupMessages(library(loo))
  y <- c(rep(1, rc), rep(0, nc - rc))
  priors <- list(noborrow = c(1, 1), pp_a0_0.5 = c(1 + 0.5 * sum(rh), 1 + 0.5 * sum(nh - rh)), pooled = c(1 + sum(rh), 1 + sum(nh - rh)))
  # exact LOO predictive: posterior without obs i is Beta(a + r - y_i, b + n - r - (1 - y_i))
  exact_lpd <- sapply(priors, function(ab) { a <- ab[1] + rc; b <- ab[2] + nc - rc
    ifelse(y == 1, log((a - 1) / (a + b - 1)), log((b - 1) / (a + b - 1))) })
  w_exact <- as.numeric(loo::stacking_weights(exact_lpd))
  set.seed(20261019)
  S <- 4000
  loos <- lapply(priors, function(ab) { p <- rbeta(S, ab[1] + rc, ab[2] + nc - rc)
    ll <- outer(log(p), y) + outer(log1p(-p), 1 - y)               # S x n pointwise log-likelihood
    suppressWarnings(loo::loo(ll)) })
  w_psis <- as.numeric(loo::loo_model_weights(loos, method = "stacking"))
  w_pbma <- as.numeric(loo::loo_model_weights(loos, method = "pseudobma", BB = FALSE))
  # stacking objective sum_i log sum_k w_k p_k(y_i | y_-i) evaluated with the EXACT LOO densities; with one binary arm
  # the objective depends on w only through two mixture probabilities, so different weight vectors can be (nearly)
  # equally optimal — compare objectives, not weights
  obj <- function(w) sum(log(exp(exact_lpd) %*% w))
  elpd_exact <- unname(colSums(exact_lpd))
  w_pbma_exact <- exp(elpd_exact - max(elpd_exact)); w_pbma_exact <- w_pbma_exact / sum(w_pbma_exact)
  list(ok = TRUE, models = names(priors), stacking_exact_loo = w_exact, stacking_psis_loo = w_psis,
       max_abs_diff_stacking = max(abs(w_exact - w_psis)),
       stacking_objective_exact_at_w_exact = obj(w_exact), stacking_objective_exact_at_w_psis = obj(w_psis),
       pseudobma_exact_loo = w_pbma_exact, pseudobma_psis_loo = w_pbma,
       max_abs_diff_pseudobma = max(abs(w_pbma_exact - w_pbma)),
       elpd_exact = elpd_exact, elpd_psis = unname(sapply(loos, function(l) l$estimates["elpd_loo", "Estimate"])),
       loo_version = as.character(packageVersion("loo")))
}, error = function(e) list(ok = FALSE, error = conditionMessage(e)))

if (!requireNamespace("hdbayes", quietly = TRUE)) {
  smoke_write(row, chosen, pkg, "not_run",
              "hdbayes is not installed on this machine (CmdStan); only the closed-form loo-layer check ran (numbers$local_loo_check)",
              numbers = list(local_loo_check = loo_check),
              error = "hdbayes not installed here (CmdStan); run on Rockfish")
  quit(save = "no")
}
res <- tryCatch({
  suppressPackageStartupMessages({ library(hdbayes); library(posterior) })
  ind <- function(r, n) c(rep(1L, r), rep(0L, n - r))
  curr <- data.frame(y = c(ind(rc, nc), ind(rt, nt)), treat = c(rep(0, nc), rep(1, nt)))
  hists <- lapply(seq_along(rh), function(k) data.frame(y = ind(rh[k], nh[k]), treat = 0))
  f <- y ~ treat; fam <- binomial("logit"); mc <- list(chains = 2, iter_warmup = 500, iter_sampling = 1000, seed = 20261019, refresh = 0)
  pooled_hist <- do.call(rbind, hists)
  call_fit <- function(fun, data.list, ...) do.call(fun, c(list(formula = f, family = fam, data.list = data.list, get.loglik = TRUE, ...), mc))
  fits <- list(
    post   = call_fit(glm.post, list(curr)),
    pp05   = call_fit(glm.pp, list(curr, pooled_hist), a0.vals = 0.5),
    pp1    = call_fit(glm.pp, list(curr, pooled_hist), a0.vals = 1),
    bhm    = call_fit(glm.bhm, c(list(curr), hists)),
    commen = call_fit(glm.commensurate, list(curr, pooled_hist)))
  w_st <- compute.ensemble.weights(fits, type = "stacking")
  w_pb <- compute.ensemble.weights(fits, type = "pseudobma+")
  trt <- sapply(fits, function(d) as.numeric(d[["treat"]]))
  ens <- sample.ensemble(w_st$weights, trt)
  list(status = "ok",
       summary = sprintf("compute.ensemble.weights ran on 5 hdbayes fits; stacking weights %s; ensemble treat log-OR mean %.3f",
                         paste(sprintf("%s=%.2f", names(fits), w_st$weights), collapse = ", "), mean(ens)),
       numbers = list(models = names(fits), stacking_weights = unname(w_st$weights), pseudobma_plus_weights = unname(w_pb$weights),
                      treat_logOR_mean_by_model = unname(colMeans(trt)), ensemble_treat_logOR_mean = mean(ens),
                      ensemble_treat_logOR_sd = sd(ens), local_loo_check = loo_check,
                      settings = "y ~ treat; glm.post / glm.pp(a0 0.5, 1; pooled historical) / glm.bhm (3 studies) / glm.commensurate (defaults: p.spike 0.1); 2 chains x 500 warmup + 1000 draws; seed 20261019; loo defaults"))
}, error = function(e) list(status = "failed", summary = "hdbayes ensemble smoke test errored", error = conditionMessage(e), numbers = list(local_loo_check = loo_check)))
smoke_write(row, chosen, pkg, res$status, res$summary, numbers = res$numbers, error = res$error)
