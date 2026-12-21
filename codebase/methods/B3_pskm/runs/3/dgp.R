# Chen et al. (2024, Pharm Stat 23(5), Section 3) data. X: 5 covariates, W: 3 censoring covariates, MVN with SD sigma and
# correlation 0.1; X1, X2 and W1 made binary (1 above the 0.3 quantile of their own normal, so about 70 % are 1).
# Death: Exp(exp(b0 + 0.2 sum X + h 1{treated})); censoring: Exp(exp(bc0 + 0.1 sum W)); time in days, rounded.
# Scenarios (Table 1): S1 external like the RCT; S2 external means 0.5; S3 external a 50/50 mixture of means 0 and 0.5
# with SD 1.2. RCT: 400 treated, 200 controls; external: 3000 controls. S0: RCT 400 + 400, no external.
# b0, bc0 and h are calibrated (truth.R) to Table 3: RCT control S(1 year) = 0.587, treated 0.686 under the alternative,
# P(censored by 1 year) = 0.1.
mvn <- function(n, p, mu, sd, rho = 0.1) { S <- matrix(rho * sd^2, p, p); diag(S) <- sd^2; matrix(rnorm(n * p), n) %*% chol(S) + mu }
gen_src <- function(n, scen, ext) {
  if (scen == "S3" && ext) { h <- n %/% 2; X <- rbind(mvn(h, 5, 0, 1.2), mvn(n - h, 5, .5, 1.2)); W <- rbind(mvn(h, 3, 0, 1.2), mvn(n - h, 3, .5, 1.2))
    mu <- rep(c(0, .5), c(h, n - h)); sd <- 1.2
  } else { mu0 <- if (scen == "S2" && ext) .5 else 0; X <- mvn(n, 5, mu0, 1); W <- mvn(n, 3, mu0, 1); mu <- rep(mu0, n); sd <- 1 }
  X[, 1:2] <- (X[, 1:2] > qnorm(.3, mu, sd)) * 1; W[, 1] <- (W[, 1] > qnorm(.3, mu, sd)) * 1     # 70 % ones in each component
  list(X = X, W = W)
}
gen <- function(scen, alt, b0, bc0, h_alt, n_t = 400, n_c = 200, n_e = 3000) {
  one <- function(n, trt, ext) { g <- gen_src(n, scen, ext)
    td <- rexp(n, exp(b0 + 0.2 * rowSums(g$X) + if (trt && alt) h_alt else 0)); tc <- rexp(n, exp(bc0 + 0.1 * rowSums(g$W)))
    time <- round(365 * pmin(td, tc))
    data.frame(g$X, g$W, time = time, event = as.integer(td <= tc), grp = as.integer(!ext), arm = if (trt) "treatment" else "control") }
  d <- rbind(one(n_t, TRUE, FALSE), one(n_c, FALSE, FALSE), if (n_e > 0) one(n_e, FALSE, TRUE)); names(d)[1:8] <- c(paste0("X", 1:5), paste0("W", 1:3)); d
}
