# B8 runs/5: where the warning "subscript out of bounds (index 0 >= vector size 0)" of every BART fit comes from, and
# whether it changes any result.   cd codebase/methods/B8_mem_bart/runs/5 && Rscript run.R      (about 30 s)
# Source: borrowr's compiled sampler cwbart (src/cwbart.cpp line 82, `double *ixp = &xpv[0];`) takes the address of
# element 0 of the test-set vector. borrowr calls wbart() without a test set, so that vector is empty and Rcpp's bounds
# check warns. The pointer is only used when there are test rows (line 373, predict on np rows; np = 0 here).
# Checks (smoke-test data-generating process, fixed seeds):
#  1. one wbart() fit without a test set gives exactly this one warning; the same fit with a one-row test set gives none;
#  2. both fits, same seed, give bit-identical training output (fitted values, sigma draws, variable counts, trees);
#  3. pate(estimator = "BART") gives one such warning per BART fit and nothing else; with borrowr's wbart() replaced by
#     a wrapper that adds a one-row test set and drops the test output, it gives no warning, and every output of
#     pate() (PATE draws, MEM log likelihoods and probabilities, EY0, EY1) is bit-identical.
source(file.path("..", "common.R"))
# The bit-identity checks below compare long vectors (yhat.train has 126,000 values). actual.json keeps, for each vector
# longer than 20 values, its length, first 5 values, mean and the md5 of its full-precision text, not every value.
shrink_vec <- function(v) {
  if (length(v) <= 20) return(v)
  f <- tempfile(); writeLines(formatC(v, digits = 17, format = "g"), f); h <- unname(tools::md5sum(f)); unlink(f)
  list(n = length(v), first = head(v, 5), mean = mean(v), md5 = h)
}
cmp_short <- function(name, ours, ref, tol) {
  d <- cmp(name, ours, ref, tol); k <- length(.cmps)
  .cmps[[k]]$ours <<- shrink_vec(.cmps[[k]]$ours); .cmps[[k]]$reference <<- shrink_vec(.cmps[[k]]$reference)
  invisible(d)
}
msg <- "subscript out of bounds (index 0 >= vector size 0)"
catch_warn <- function(expr) { w <- character(); v <- withCallingHandlers(expr, warning = function(x) { w <<- c(w, conditionMessage(x)); invokeRestart("muffleWarning") }); list(value = v, warnings = w) }
set.seed(20261128)
d <- rbind(gen_source(120, "primary", rep(0:1, 60), 0, 0.4, 0), gen_source(150, "ec_ok", 0, 0.3, 0.5, 0),
           gen_source(150, "ec_bad", 0, 0.3, 0.5, 1.5))
xtr <- d[, c("trt", "x1", "x2", "x3")]; ytr <- d$y
wb <- get("wbart", asNamespace("borrowr"))
set.seed(1); a <- catch_warn(wb(x.train = xtr, y.train = ytr, ndpost = 300, nskip = 100, ntree = 50, printevery = 1e6))
set.seed(1); b <- catch_warn(wb(x.train = xtr, y.train = ytr, x.test = xtr[1, , drop = FALSE], ndpost = 300, nskip = 100, ntree = 50, printevery = 1e6))
flag("wbart without a test set: exactly one warning, the bounds-check message", identical(a$warnings, msg), paste(a$warnings, collapse = " | "))
flag("wbart with a one-row test set: no warning", length(b$warnings) == 0, paste(b$warnings, collapse = " | "))
for (k in c("yhat.train", "sigma", "varcount", "yhat.train.mean"))
  cmp_short(paste("same seed, with / without a test set:", k), a$value[[k]], b$value[[k]], 0)
flag("same seed, with / without a test set: identical trees", identical(a$value$treedraws$trees, b$value$treedraws$trees))
args <- list(y ~ trt + x1 + x2 + x3, estimator = "BART", data = d, src_var = "src", primary_source = "primary", trt_var = "trt",
             exch_prob = c(0.5, 0.5), ndpost = 300, ntree = 50, nskip = 100, nprior = 30)
set.seed(7); p1 <- catch_warn(suppressMessages(do.call(pate, args)))
ns <- asNamespace("borrowr"); orig <- get("wbart", ns)
patched <- function(x.train, y.train, ...) {
  fit <- orig(x.train = x.train, y.train = y.train, x.test = x.train[1, , drop = FALSE], ...)
  fit$yhat.test <- NULL; fit$yhat.test.mean <- NULL; fit
}
unlockBinding("wbart", ns); assign("wbart", patched, envir = ns)
set.seed(7); p2 <- catch_warn(suppressMessages(do.call(pate, args)))
assign("wbart", orig, envir = ns); lockBinding("wbart", ns)
n_bart <- 3 + 3        # one fit per source, then one pooled fit for each of the 3 MEMs with an exchangeable source
flag(sprintf("pate(BART): %d warnings, one per BART fit, all the bounds-check message", n_bart),
     length(p1$warnings) == n_bart && all(p1$warnings == msg), paste(unique(p1$warnings), collapse = " | "))
flag("pate(BART) with a one-row test set inside wbart: no warning", length(p2$warnings) == 0, paste(p2$warnings, collapse = " | "))
for (k in c("pate_post", "log_marg_like", "post_probs", "mem_pate_post", "EY0", "EY1"))
  cmp_short(paste("pate(BART), same seed, with / without the test row:", k), p1$value[[k]], p2$value[[k]], 0)
finish(list(source = "borrowr src/cwbart.cpp line 82: double *ixp = &xpv[0]; (empty test-set vector); used only when np > 0 (line 373)",
            pate_mean = mean(p1$value$pate_post), post_probs = unname(p1$value$post_probs)))
