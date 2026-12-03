# the 14 rows of Tables 4-7: scenario, null or alternative, number of strata (0 = S0, RCT 400 + 400, no external)
CONFIGS <- data.frame(scen = c("S0", "S1", "S1", "S2", "S2", "S3", "S3"), K = c(0, 5, 1, 5, 1, 5, 1))
CONFIGS <- rbind(cbind(CONFIGS, alt = FALSE), cbind(CONFIGS, alt = TRUE))
CONFIGS$name <- paste0(CONFIGS$scen, ifelse(CONFIGS$alt, "A", "N"), ifelse(CONFIGS$K > 0, paste0("_K", CONFIGS$K), ""))
PAR <- list(b0 = -0.9489, bc0 = -2.3313, h = -0.3602, A = 200, tau = 365)       # truth.R, rounded
