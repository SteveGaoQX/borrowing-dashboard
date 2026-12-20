# B10 runs/5: r and the weight on the trial-control residuals after selection.
#   Rscript r_post.R [reps = 100]       writes r_post.csv
# srEC calls estimate_hc twice: once with all ECs, once after the lasso with bias_b (0 = kept). The second call
# still calibrates q on all ECs but takes r from the kept ECs only. Here estimate_hc is copied with two lines added
# that record r_X and w = mean over trial controls of (1 - pi) q / {r + (1 - pi) q}, the share of the AIPW weight
# 1 / (1 - pi) that the trial-control residuals keep (w = 1 is AIPW). Same data and seeds as selection_sim.R.
args <- as.integer(commandArgs(TRUE)); reps <- if (length(args) >= 1) args[1] else 100
suppressPackageStartupMessages({ library(SelectiveIntegrative); library(caret) })
ns <- asNamespace("SelectiveIntegrative")
txt <- deparse(ns$estimate_hc)
at <- grep("b_c.idx <- 0", txt, fixed = TRUE); stopifnot(length(at) == 1)
add <- c(".cap$r <- c(.cap$r, r_X)",
         ".cap$w <- c(.cap$w, mean(((1 - prob_A) * q_hat.c/(r_X + (1 - prob_A) * q_hat.c))[A_c == 0]))")
f <- eval(parse(text = c(txt[1:at], add, txt[(at + 1):length(txt)])))
.cap <- new.env(); environment(f) <- list2env(list(.cap = .cap), parent = ns)
unlockBinding("estimate_hc", ns); assign("estimate_hc", f, envir = ns); lockBinding("estimate_hc", ns)

scen <- data.frame(name = c("none", "bias2", "bias05"), share = c(0, 0.3, 0.3), size = c(0, 2, 0.5))
rows <- list()
for (k in 1:3) for (r in seq_len(reps)) {
  s <- scen[k, ]; seed <- 20261202 + 10000 * k + r; set.seed(seed)
  mkX <- function(n, mu1) cbind(X1 = rnorm(n, mu1), X2 = rbinom(n, 1, 0.5), X3 = rnorm(n))
  Xr <- mkX(300, 0); Xe <- mkX(300, 0.3); A <- rbinom(300, 1, 2 / 3); bad <- rbinom(300, 1, s$share)
  mu <- function(X) 1 + X[, "X1"] + 0.5 * X[, "X2"] - 0.5 * X[, "X3"]
  Yr <- mu(Xr) + A + rnorm(300); Ye <- mu(Xe) + s$size * bad + rnorm(300)
  .cap$r <- NULL; .cap$w <- NULL
  p <- srEC(data_rt = list(X = cbind(1, Xr), A = A, Y = Yr), data_ec = list(list(X = cbind(1, Xe), A = 0, Y = Ye)),
            method = "glm")
  rows[[length(rows) + 1]] <- data.frame(scenario = s$name, rep = r, seed = seed, kept = length(p$subset.idx),
    r_all = .cap$r[1], w_all = .cap$w[1], r_kept = .cap$r[2], w_kept = .cap$w[2],
    se_aipw = p$sd$AIPW, se_lasso = c(p$sd$ACW.lasso)[1])
}
out <- do.call(rbind, rows); write.csv(out, "r_post.csv", row.names = FALSE)
print(aggregate(cbind(kept, r_all, w_all, r_kept, w_kept, se_aipw, se_lasso) ~ scenario, out, median))
