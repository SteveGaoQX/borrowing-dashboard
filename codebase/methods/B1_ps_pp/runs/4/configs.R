# the 16 data configurations of Tables 1 (continuous) and 2 (binary): outcome x scenario x p x N1; each runs both A values
CONFIGS <- expand.grid(N1 = c(200, 400), p = c(10, 15), scen = c("I", "II"), outcome = c("continuous", "binary"), stringsAsFactors = FALSE)[, 4:1]
CONFIGS$A1 <- ifelse(CONFIGS$N1 == 200, 20, 40); CONFIGS$A2 <- 2 * CONFIGS$A1
CONFIGS$name <- sprintf("%s_%s_p%d_N%d", substr(CONFIGS$outcome, 1, 3), CONFIGS$scen, CONFIGS$p, CONFIGS$N1)
