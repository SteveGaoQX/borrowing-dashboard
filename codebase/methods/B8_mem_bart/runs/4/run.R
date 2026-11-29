# B8 runs/4: the MEM step of pate(estimator = "BART") rebuilt from its parts, and its two limits.
#   cd codebase/methods/B8_mem_bart/runs/4 && Rscript run.R      (about 1 min)
# Data: the smoke-test data-generating process with both arms in every source: primary n = 120 (1:1), supplemental
# "s1" n = 150 (no shift) and "s2" n = 150 (outcome shift +0.3), 3 covariates; reduced BART settings.
# Reference: the same fits replayed from borrowr's single-source building block bart() in the order pate() uses the
# random-number stream (one fit per source, then one fit on the pooled data of each MEM that has an exchangeable source,
# then the MEM draw of each PATE draw), with the MEM bookkeeping written here: MEM log likelihood = pooled fit + the
# separate fits of the non-exchangeable sources; MEM probability = prior x likelihood, normalised; PATE draw t taken
# from the MEM drawn for t. Compared exactly (tolerance 0), for exch_prob 0.5, and in the two limits:
# exch_prob = 1e-20 (the no-borrowing MEM gets probability 1 and the PATE draws are those of the primary-only fit) and
# exch_prob = 1 - 1e-10 (the all-exchangeable MEM gets probability 1 and the PATE draws are those of the fully pooled fit).
source(file.path("..", "common.R"))
set.seed(20261128)
d <- rbind(gen_source(120, "primary", rep(0:1, 60), 0, 0.4, 0), gen_source(150, "s1", rep(0:1, 75), 0.3, 0.5, 0),
           gen_source(150, "s2", rep(0:1, 75), 0.3, 0.5, 0.3))
bart_args <- list(ndpost = 300, ntree = 50, nskip = 100, nprior = 30)
run_pate <- function(ep, seed) { set.seed(seed); suppressWarnings(suppressMessages(do.call(pate, c(list(y ~ trt + x1 + x2 + x3,
  estimator = "BART", data = d, src_var = "src", primary_source = "primary", trt_var = "trt", exch_prob = ep), bart_args)))) }
replay <- function(ep, seed) {
  bart1 <- get("bart", asNamespace("borrowr"))
  f <- function(Y, X, estimate) suppressWarnings(do.call(bart1, c(list(Y = Y, X = X, estimate = estimate, sparse = TRUE, cont = FALSE), bart_args)))
  srcs <- c("primary", "s1", "s2")
  X <- d[, c("trt", "x1", "x2", "x3", "src")]; X$src <- factor(X$src, levels = srcs)
  o <- order(X$src); X <- X[o, ]; Y <- d$y[o]
  attr(X, "src_var") <- "src"; attr(X, "trt_var") <- "trt"; attr(X, "primary_source") <- "primary"; attr(X, "com_var") <- NA
  Xs <- split(X, X$src); Ys <- split(Y, X$src)
  set.seed(seed)
  sep <- Map(f, Ys, Xs, c(TRUE, FALSE, FALSE))
  mems <- rbind(primary = TRUE, s1 = c(TRUE, FALSE, TRUE, FALSE), s2 = c(TRUE, TRUE, FALSE, FALSE))  # pate()'s MEM order
  ll <- prior <- numeric(4); draws <- matrix(NA, bart_args$ndpost, 4)
  for (k in 1:4) {
    ex <- mems[-1, k]
    fit <- if (any(ex)) f(do.call(c, Ys[mems[, k]]), do.call(rbind, Xs[mems[, k]]), TRUE) else sep[[1]]
    ll[k] <- fit$log_marg_like + sum(vapply(sep[-1][!ex], `[[`, 0, "log_marg_like"))
    prior[k] <- prod(ifelse(ex, ep, 1 - ep)); draws[, k] <- fit$pate_post
  }
  pp <- prior * exp(ll - max(ll)); pp <- pp / sum(pp)
  pick <- sample(1:4, bart_args$ndpost, replace = TRUE, prob = pp)
  list(ll = ll, pp = pp, mem_draws = draws, pate = draws[cbind(seq_along(pick), pick)], sep_primary = sep[[1]]$pate_post)
}
out <- list()
for (case in list(list(ep = c(0.5, 0.5), tag = "exch_prob 0.5"), list(ep = c(1e-20, 1e-20), tag = "exch_prob 1e-20"),
                  list(ep = c(1 - 1e-10, 1 - 1e-10), tag = "exch_prob 1 - 1e-10"))) {
  p <- run_pate(case$ep, 11); r <- replay(case$ep, 11)
  cmp(paste(case$tag, "MEM log likelihoods = replay"), p$log_marg_like, r$ll, 0)
  cmp(paste(case$tag, "MEM probabilities = prior x likelihood, normalised"), p$post_probs, r$pp, 1e-14)
  cmp(paste(case$tag, "PATE draws of every MEM = replayed fits"), p$mem_pate_post, r$mem_draws, 0)
  cmp(paste(case$tag, "PATE draws (MEM mixture) = replay"), p$pate_post, r$pate, 0)
  if (case$tag == "exch_prob 1e-20") {
    cmp("limit exch_prob -> 0: probability of the no-borrowing MEM", p$post_probs[4], 1, 1e-6)
    cmp("limit exch_prob -> 0: PATE draws = primary-only fit", p$pate_post, r$sep_primary, 0)
  }
  if (case$tag == "exch_prob 1 - 1e-10") {
    cmp("limit exch_prob -> 1: probability of the all-exchangeable MEM", p$post_probs[1], 1, 1e-6)
    cmp("limit exch_prob -> 1: PATE draws = fully pooled fit", p$pate_post, r$mem_draws[, 1], 0)
  }
  out[[case$tag]] <- list(log_marg_like = unname(p$log_marg_like), post_probs = unname(p$post_probs), pate_mean = mean(p$pate_post),
                          pate_sd = sd(p$pate_post), mem_pate_means = unname(colMeans(p$mem_pate_post)))
}
finish(list(mem_order = "MEM 1 = s1, s2 exchangeable; 2 = s2 only; 3 = s1 only; 4 = none", results = out))
