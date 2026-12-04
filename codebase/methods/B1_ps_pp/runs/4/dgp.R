# Wang et al. (2019) Section 3.1: one simulated single-arm study with external data.
# X (p covariates) | Z = z ~ mixture of MVN(mu_zk 1_p, Sigma_z), Sigma_z: diagonal sigma_z^2, off-diagonal rho sigma_z^2, rho 0.1;
# X1-X4 then cut at 0 (1 if > 0). Current study (z = 1): mu 1, sigma^2 1. External (z = 0), 3000 patients:
# Scenario I mu 1.2, sigma^2 1.5; Scenario II 50/50 mixture of mu 1 and mu 1.5, sigma^2 1.
# Continuous Y = 1_p' X + N(0, 1); binary logit P(Y = 1) = b0 + 1_p' X with b0 such that E(Y | Z = 1) = 0.4 (truth.R).
mvn <- function(n, p, mu, s2, rho = 0.1) { S <- matrix(rho * s2, p, p); diag(S) <- s2; matrix(rnorm(n * p), n) %*% chol(S) + mu }
gen_x <- function(n, p, z, scen) {
  X <- if (z == 1) mvn(n, p, 1, 1) else if (scen == "I") mvn(n, p, 1.2, 1.5) else {
    k <- rbinom(n, 1, 0.5); X <- mvn(n, p, 1, 1); X[k == 1, ] <- X[k == 1, ] + 0.5; X }
  X[, 1:4] <- (X[, 1:4] > 0) * 1; X
}
gen_wang <- function(scen, p, n1, outcome, b0 = 0, n0 = 3000) {
  X <- rbind(gen_x(n1, p, 1, scen), gen_x(n0, p, 0, scen)); eta <- rowSums(X)
  y <- if (outcome == "continuous") eta + rnorm(nrow(X)) else rbinom(nrow(X), 1, plogis(b0 + eta))
  d <- data.frame(X, y = y, grp = rep(1:0, c(n1, n0))); names(d)[1:p] <- paste0("X", 1:p); d
}
