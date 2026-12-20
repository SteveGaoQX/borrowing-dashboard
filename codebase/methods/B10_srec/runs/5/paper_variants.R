# B10 runs/5: srEC with the two places where the code differs from Eq. (3)-(4) of the paper put back to the paper.
#   Rscript paper_variants.R [reps = 500] [cores = 2]       writes paper_variants.csv
# denom: Eq. (4) divides by q(1 - pi) + r_b pr(b = 0 | X, R = 0) for trial and external rows alike. estimate_hc uses 1
#        for trial rows (b_c.idx <- 0) and 1(b = 0) for external rows. Here pr(b = 0) is the share of ECs kept,
#        the estimate left commented out in estimate_hc (prob_b_zero_c <- prob_b_zero_h <- sum(bias_b==0)/n_h).
#        With no EC dropped it is 1, so the first (full-borrowing) call is unchanged.
# resp:  Eq. (3) penalises b-hat = mu0_E(X) - mu0(X) (gamma.hat in the code); srEC uses the residual Y - mu0(X).
# both:  the two together. pkg: the package as is. Same data and seeds as selection_sim.R (first `reps` replicates).
# Records ACW.final (srEC combines AIPW and ACW.lasso by inverse variance) and ACW.lasso (Eq. 4 itself).
args <- as.integer(commandArgs(TRUE)); reps <- if (length(args) >= 1) args[1] else 500; cores <- if (length(args) >= 2) args[2] else 2
suppressPackageStartupMessages({ library(SelectiveIntegrative); library(caret); library(parallel) })
src <- file.path(getwd(), "..", "..", "..", "..", "packages", "SelectiveIntegrative_Gaochenyin", "R")
ns <- asNamespace("SelectiveIntegrative")
sub1 <- function(txt, old, new, n) { k <- lengths(regmatches(txt, gregexpr(old, txt, fixed = TRUE)))
  stopifnot(sum(k) == n); gsub(old, new, txt, fixed = TRUE) }
load_fun <- function(file, name, edits) {
  txt <- readLines(file.path(src, file)); for (e in edits) txt <- sub1(txt, e[1], e[2], as.integer(e[3]))
  env <- new.env(parent = ns); eval(parse(text = txt), envir = env); f <- get(name, env); environment(f) <- ns; f }
hc_paper <- load_fun("utils_ACW.R", "estimate_hc", list(
  c("b_c.idx <- 0", "b_c.idx <- 0; pb <- mean(bias_b == 0)", 1),
  c("(b_c.idx == 0)", "pb", 3),
  c("(q_hat * (b_h.idx == 0) * r_X**2)", "(q_hat * pb * r_X**2)", 1),
  c("(r_X * (b_h.idx == 0) + (1-prob_A.h)*q_hat)", "(r_X * pb + (1-prob_A.h)*q_hat)", 1),
  c("((b_h.idx == 0) * r_X + (1-prob_A.h)*q_hat)", "(pb * r_X + (1-prob_A.h)*q_hat)", 1)))
srEC_resp <- load_fun("srEC.R", "srEC", list(c("function(x)as.vector(x$bias_i))", "function(x)as.vector(x$gamma.hat))", 1)))
hc_pkg <- ns$estimate_hc
set_hc <- function(f) { unlockBinding("estimate_hc", ns); assign("estimate_hc", f, envir = ns); lockBinding("estimate_hc", ns) }

scen <- data.frame(name = c("none", "bias2", "bias05"), share = c(0, 0.3, 0.3), size = c(0, 2, 0.5))
one <- function(k, r) {
  s <- scen[k, ]; seed <- 20261202 + 10000 * k + r; set.seed(seed)
  mkX <- function(n, mu1) cbind(X1 = rnorm(n, mu1), X2 = rbinom(n, 1, 0.5), X3 = rnorm(n))
  Xr <- mkX(300, 0); Xe <- mkX(300, 0.3); A <- rbinom(300, 1, 2 / 3); bad <- rbinom(300, 1, s$share)
  mu <- function(X) 1 + X[, "X1"] + 0.5 * X[, "X2"] - 0.5 * X[, "X3"]
  Yr <- mu(Xr) + A + rnorm(300); Ye <- mu(Xe) + s$size * bad + rnorm(300)
  rt <- list(X = cbind(1, Xr), A = A, Y = Yr); ec <- list(list(X = cbind(1, Xe), A = 0, Y = Ye))
  do.call(rbind, lapply(c("pkg", "denom", "resp", "both"), function(v) {
    set_hc(if (v %in% c("pkg", "resp")) hc_pkg else hc_paper); fit <- if (v %in% c("pkg", "denom")) srEC else srEC_resp
    p <- tryCatch(fit(data_rt = rt, data_ec = ec, method = "glm"), error = function(e) NULL); set_hc(hc_pkg)
    if (is.null(p)) return(NULL)
    kept <- p$subset.idx; fin <- if (is.null(p$est$ACW.final)) p$est$ACW.lasso else p$est$ACW.final
    sdf <- if (is.null(p$sd$ACW.final)) p$sd$ACW.lasso else p$sd$ACW.final
    data.frame(scenario = s$name, rep = r, seed = seed, variant = v, n_bad = sum(bad), kept = length(kept),
               kept_bad = sum(bad[kept]), aipw = p$est$AIPW, final = c(fin)[1], sd_final = c(sdf)[1],
               lasso = c(p$est$ACW.lasso)[1], sd_lasso = c(p$sd$ACW.lasso)[1])
  }))
}
jobs <- expand.grid(r = seq_len(reps), k = seq_len(nrow(scen)))
res <- mclapply(seq_len(nrow(jobs)), function(j) tryCatch(one(jobs$k[j], jobs$r[j]), error = function(e) NULL),
                mc.cores = cores, mc.preschedule = TRUE)
out <- do.call(rbind, res); write.csv(out, "paper_variants.csv", row.names = FALSE)
cat("fits:", nrow(out), "of", 4 * nrow(jobs), "\n")
z <- qnorm(0.975)
print(do.call(rbind, lapply(split(out, list(out$scenario, out$variant), drop = TRUE), function(d) data.frame(
  scenario = d$scenario[1], variant = d$variant[1], reps = nrow(d), kept = mean(d$kept),
  bias = mean(d$final - 1), emp_sd = sd(d$final), mean_se = mean(d$sd_final), coverage = mean(abs(d$final - 1) <= z * d$sd_final),
  coverage_lasso = mean(abs(d$lasso - 1) <= z * d$sd_lasso)))))
