# B3 runs/3: calibrate b0, bc0 and h to Table 3 of Chen et al. (2024) and compute the true 1-year survival difference.
#   Rscript truth.R      (about 1 min; writes truth.json)
# b0: RCT control S(1) = 0.587; h: RCT treated S(1) = 0.686 (alternative); bc0: P(censored by 1 year) = 0.1 (Table 2).
# Then the external-control S(1) of S2 and S3 (Table 3: 0.494 and 0.537) checks the covariate design.
suppressPackageStartupMessages(library(jsonlite)); source("dgp.R"); set.seed(20261203); N <- 2e6
rct <- gen_src(N, "S1", FALSE); sx <- rowSums(rct$X); sw <- rowSums(rct$W)
S <- function(b0, s, h = 0) mean(exp(-exp(b0 + 0.2 * s + h)))
b0 <- uniroot(function(b) S(b, sx) - 0.587, c(-3, 1), tol = 1e-10)$root
h <- uniroot(function(x) S(b0, sx, x) - 0.686, c(-2, 1), tol = 1e-10)$root
bc0 <- uniroot(function(b) mean(1 - exp(-exp(b + 0.1 * sw))) - 0.1, c(-6, 0), tol = 1e-10)$root
ext <- sapply(c("S1", "S2", "S3"), function(sc) S(b0, rowSums(gen_src(N, sc, TRUE)$X)))
set.seed(20261204); fresh <- rowSums(gen_src(N, "S1", FALSE)$X)              # truth on a fresh sample
theta <- c(null = S(b0, fresh) - S(b0, fresh), alt = S(b0, fresh, h) - S(b0, fresh))
out <- list(b0 = b0, h = h, bc0 = bc0, S_rct_control = S(b0, fresh), S_rct_treated_alt = S(b0, fresh, h), S_external = as.list(ext),
            theta_true = as.list(theta), mc_n = N, paper_table3 = list(S_rct_control = 0.587, S_rct_treated_alt = 0.686,
            S_external = list(S1 = 0.587, S2 = 0.494, S3 = 0.537), theta = list(null = -1.79e-4, alt = 0.0987), b0 = -0.280, h = -0.359, bc0 = -0.072))
write_json(out, "truth.json", auto_unbox = TRUE, digits = 8, pretty = TRUE); str(out[1:7])
