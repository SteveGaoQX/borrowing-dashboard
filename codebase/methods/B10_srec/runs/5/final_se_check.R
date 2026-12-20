# B10 runs/5: why ACW.final under-covers.
#   Rscript final_se_check.R [reps = 500] [cores = 2]       writes final_se_check.csv
# srEC builds Sigma2.group (covariance of AIPW and the K post-selection ACW estimates) with
# matrix(covar.acw.lasso.list, K+1, K+1). covar.acw.lasso.list is K x K and never includes the AIPW score, so for
# K = 1 the AIPW-ACW covariance is filled with the variance of the RT part of the ACW score. Fix: put
# cov(tau_0_i, RT part of the ACW score) there. Same data and seeds as selection_sim.R; reports the package's
# ACW.final and SE, and the weights, estimate and SE after the fix.
args <- as.integer(commandArgs(TRUE)); reps <- if (length(args) >= 1) args[1] else 500; cores <- if (length(args) >= 2) args[2] else 2
suppressPackageStartupMessages({ library(SelectiveIntegrative); library(caret); library(parallel) })

txt <- deparse(srEC)
at <- grep("diag(Sigma2.group)[1] <- sd_AIPW_hat^2", txt, fixed = TRUE)
stopifnot(length(at) == 1)
fix <- c("cov0 <- sapply(EST.ACW.res.lasso$tau_ec_score, function(x) sum((tau_0_i - tau_hat_AIPW) *",
         "  (x[1:n_c] - sum(x[1:n_c], na.rm = TRUE)/n_c), na.rm = TRUE)/n_c)",
         "Sigma2.group[1, -1] <- cov0; Sigma2.group[-1, 1] <- cov0")
srEC_fix <- eval(parse(text = c(txt[1:at], fix, txt[(at + 1):length(txt)])))
environment(srEC_fix) <- environment(srEC)

scen <- data.frame(name = c("none", "bias2", "bias05"), share = c(0, 0.3, 0.3), size = c(0, 2, 0.5))
one <- function(k, r) {
  s <- scen[k, ]; seed <- 20261202 + 10000 * k + r; set.seed(seed)
  mkX <- function(n, mu1) cbind(X1 = rnorm(n, mu1), X2 = rbinom(n, 1, 0.5), X3 = rnorm(n))
  Xr <- mkX(300, 0); Xe <- mkX(300, 0.3); A <- rbinom(300, 1, 2 / 3); bad <- rbinom(300, 1, s$share)
  mu <- function(X) 1 + X[, "X1"] + 0.5 * X[, "X2"] - 0.5 * X[, "X3"]
  Yr <- mu(Xr) + A + rnorm(300); Ye <- mu(Xe) + s$size * bad + rnorm(300)
  rt <- list(X = cbind(1, Xr), A = A, Y = Yr); ec <- list(list(X = cbind(1, Xe), A = 0, Y = Ye))
  a <- srEC(data_rt = rt, data_ec = ec, method = "glm"); b <- srEC_fix(data_rt = rt, data_ec = ec, method = "glm")
  pick <- function(p, w) if (is.null(p[[w]]$ACW.final)) p[[w]]$ACW.lasso else p[[w]]$ACW.final
  data.frame(scenario = s$name, rep = r, seed = seed, kept = length(a$subset.idx), aipw = a$est$AIPW,
             final = c(pick(a, "est")), sd_final = c(pick(a, "sd")),
             final_fix = c(pick(b, "est")), sd_final_fix = c(pick(b, "sd")))
}
jobs <- expand.grid(r = seq_len(reps), k = seq_len(nrow(scen)))
res <- mclapply(seq_len(nrow(jobs)), function(j) tryCatch(one(jobs$k[j], jobs$r[j]), error = function(e) NULL),
                mc.cores = cores, mc.preschedule = TRUE)
out <- do.call(rbind, res); write.csv(out, "final_se_check.csv", row.names = FALSE)
cat("fits:", nrow(out), "of", nrow(jobs), "\n")
