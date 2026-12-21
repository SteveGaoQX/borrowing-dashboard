# B10 runs/5: srEC (continuous) against the paper's formulas, written independently here.
#   Rscript check_formulas.R [n_seeds = 20]        writes formulas.csv
# Gao et al. (2025, Biometrika; arXiv 2306.16642v2) Sec. 2.2: trial-only AIPW and the ACW estimator (Eq. 2)
#   tau = 1/N_R sum_R {mu1 - mu0 + A eps1 / pi}
#         - 1/N_R sum_{R u E} [{R (1 - A) + (1 - R) r} q / {q (1 - pi) + r}] eps0,      eps_a = Y - mu_a(X),
# with calibration weights q = exp(eta' g(X)), sum_E q g(X) = sum_R g(X), and r = var(Y | X, R = 1, A = 0) /
# var(Y | X, R = 0). Remark 1 estimates r by the ratio of residual variances. srEC 2.0 (utils_ACW.R, estimate_hc)
# uses the ratio of the variances of the fitted values instead. Both are computed here.
# Linear outcome models (srEC method = "glm"); the data are those of smoke_test.R, without and with 30 % biased ECs.
args <- commandArgs(TRUE); n_seeds <- if (length(args)) as.integer(args[1]) else 20
suppressPackageStartupMessages({ library(SelectiveIntegrative); library(caret) })

sim <- function(seed, bias_share) {
  set.seed(seed)
  mkX <- function(n, mu1) cbind(X1 = rnorm(n, mu1), X2 = rbinom(n, 1, 0.5), X3 = rnorm(n))
  Xr <- mkX(300, 0); Xe <- mkX(300, 0.3); A <- rbinom(300, 1, 2 / 3); bad <- rbinom(300, 1, bias_share)
  mu <- function(X) 1 + X[, "X1"] + 0.5 * X[, "X2"] - 0.5 * X[, "X3"]
  list(Xr = Xr, Xe = Xe, A = A, Yr = mu(Xr) + A + rnorm(300), Ye = mu(Xe) + 2 * bad + rnorm(300))
}

ours <- function(d) {
  Xr <- d$Xr; Xe <- d$Xe; A <- d$A; Yr <- d$Yr; Ye <- d$Ye
  dr <- data.frame(Y = Yr, A = A, Xr); de <- data.frame(Xe)
  fit <- lm(Y ~ A * (X1 + X2 + X3), data = dr)
  mu1r <- predict(fit, cbind(dr, A = 1)[, -2]); mu0r <- predict(fit, transform(dr, A = 0))
  mu0e <- predict(fit, cbind(de, A = 0))
  ps <- glm(A ~ X1 + X2 + X3, family = binomial, data = dr)
  pir <- fitted(ps); pie <- predict(ps, de, type = "response")
  aipw <- mean(mu1r - mu0r + A * (Yr - mu1r) / pir - (1 - A) * (Yr - mu0r) / (1 - pir))
  # calibration: Newton on the dual, g(X) = (1, X)
  G_r <- cbind(1, Xr); G_e <- cbind(1, Xe); eta <- rep(0, 4)
  for (it in 1:100) { q <- drop(exp(G_e %*% eta)); U <- colSums(q * G_e) - colSums(G_r)
    if (max(abs(U)) < 1e-12) break; eta <- eta - solve(crossprod(G_e * sqrt(q)), U) }
  qe <- drop(exp(G_e %*% eta)); qr <- drop(exp(G_r %*% eta))
  e0r <- Yr - mu0r; e0e <- Ye - mu0e; c0 <- A == 0
  r_paper <- mean(e0r[c0]^2) / mean(e0e^2)                         # Remark 1: ratio of residual variances
  fe <- fitted(lm(Ye ~ X1 + X2 + X3, data = cbind(de, Ye = Ye)))
  r_code <- mean((mu0r[c0] - mean(Yr[c0]))^2) / mean((fe - mean(Ye))^2)   # srEC: ratio of fitted-value variances
  acw <- function(r) mean(mu1r - mu0r + A * (Yr - mu1r) / pir) -
    (sum((1 - A) * qr / (qr * (1 - pir) + r) * e0r) + sum(r * qe / (qe * (1 - pie) + r) * e0e)) / length(Yr)
  c(aipw = aipw, acw_code_r = acw(r_code), acw_paper_r = acw(r_paper), r_code = r_code, r_paper = r_paper,
    calib = max(abs(colSums(qe * G_e) - colSums(G_r))))
}

rows <- list()
for (bias_share in c(0, 0.3)) for (s in seq_len(n_seeds)) {
  d <- sim(20261202 + s, bias_share); o <- ours(d)
  set.seed(1)
  pk <- srEC(data_rt = list(X = cbind(1, d$Xr), A = d$A, Y = d$Yr), data_ec = list(list(X = cbind(1, d$Xe), A = 0, Y = d$Ye)),
             method = "glm", selective = FALSE)
  rows[[length(rows) + 1]] <- data.frame(bias_share = bias_share, seed = 20261202 + s, t(o),
    srEC_aipw = pk$est$AIPW, srEC_acw = unname(pk$est$ACW), srEC_sd_acw = unname(pk$sd$ACW))
}
out <- do.call(rbind, rows)
out$d_aipw <- out$aipw - out$srEC_aipw; out$d_acw_code_r <- out$acw_code_r - out$srEC_acw
out$d_acw_paper_r <- out$acw_paper_r - out$srEC_acw
write.csv(out, "formulas.csv", row.names = FALSE)
print(aggregate(cbind(abs(d_aipw), abs(d_acw_code_r), abs(d_acw_paper_r), r_code, r_paper,
                      abs(d_acw_paper_r) / srEC_sd_acw) ~ bias_share, out, function(x) signif(c(max = max(x), med = median(x)), 3)))
