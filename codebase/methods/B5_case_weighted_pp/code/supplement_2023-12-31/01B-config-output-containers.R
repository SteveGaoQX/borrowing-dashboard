################################################################################
### Part 1) Load data & generate/analyze args ##################################
################################################################################

# loads all model information including prior parameters AND SETS SEED
load(file = 'args_model-2022.RData') 
set.seed(43)

## generate data
cut.time <- c(0, 220)
for (i in 1:length(cut.time)){
  # mu2[paste0("interval", i)] <- mu2["interval1"] * (1 + 0.25 * (i - 1))
  mu2[paste0("interval", i)] <- mu2["interval1"]
  theta2[paste0("interval",i)] <- theta2["interval1"]
}

### analyze data
cut.time.mod   <- c(0, 220)
n.seg          <- length(cut.time.mod) + 1
interval.names <- paste0("interval", 1:length(cut.time.mod))
cov.names      <- c("age", "sex2")
# inner.t        <- cut.time.mod[-1] # asssuming n.seg >= 3
# diff           <- cut.time.mod[-1] - cut.time.mod[-length(cut.time.mod)] # asssuming n.seg >= 3

################################################################################
### Part 4: Output args ########################################################
################################################################################

a <- c("HR", "MSE", "lower", "upper", "CI_width", "CI", "power"#, "se", "BIC", cov.names
)
b <- c("a0", "0", "0.25", "0.5", "0.75", "1", "cox")
c <- c("com_cauchy", "com_a0")
d <- c("a0_v1")

# pqList <- c("p1_q0", "p3_q0", "p5_q0", "p7_q0")
# pqList <- paste0("p", format(seq(1, 5, by = 0.1), nsmall = 1))
pqList <- paste0("p", format(3, nsmall = 1))
# tList <- paste("t", format(c(0), nsmall = 3), sep = "_")
# tList <- paste("t", format(c(0.950, 0.955, 0.960, 0.965, 0.970, 0.975,
#                              0.990, 0.991, 0.993, 0.995, 0.997, 0.999, 0), nsmall = 3), sep = "_")
tList <- paste("t", format(c(0.990, 0), nsmall = 3), sep = "_")
pqList <- paste(expand.grid(pqList, tList)$Var1, expand.grid(pqList, tList)$Var2, sep = "_")
nList  <- c(b, pqList)
ppList <- c(nList[1:6], pqList)

names <- c(paste(expand.grid(a,b)$Var1, expand.grid(a,b)$Var2, sep = "_"),
           paste(expand.grid(a,c)$Var1, expand.grid(a,c)$Var2, sep = "_"),
           paste(expand.grid(a,d)$Var1, expand.grid(a,d)$Var2, sep = "_"),
           "SE_a0", "a0_logHR", "bias_a0", "mean_a0", 
           c(paste0("a0_wt_int", 1:(n.seg - 1))),
           c(paste(expand.grid(c("a0_mean", paste0("a0_wt_int", 1:(n.seg - 1))), c("q0.1", "q0.25", "q0.5", "q0.75", "q0.9"))$Var1,
                   expand.grid(c("a0_mean", paste0("a0_wt_int", 1:(n.seg - 1))), c("q0.1", "q0.25", "q0.5", "q0.75", "q0.9"))$Var2, sep = "_")),
           "mean_a0_r", "a0_mean_r_q0.1", "a0_mean_r_q0.25", "a0_mean_r_q0.5", "a0_mean_r_q0.75", "a0_mean_r_q0.9",
           "nu_trt", "nu_ctrl", "nu_h", 
           "a0_wt_obs", "a0_wt_cen",
           paste(expand.grid(a,pqList)$Var1, expand.grid(a,pqList)$Var2, sep = "_"),
           "scale", "T1E", "X3", "cen", "x_t", "h_n")

################################################################################
### Part 5) Set containers #####################################################
################################################################################

outer_table <- matrix(NA, nrow = length(scale_list), ncol = length(names))
colnames(outer_table) <- names
outermost <- matrix(NA, nrow = idx_samp, ncol = length(names))
colnames(outermost) <- names
outer_a0 <- matrix(NA, nrow = (n.seg - 1) * max(h_n_vec), ncol = idx_samp)

################################################################################
### Part 6: Transformation functions ###########################################
################################################################################

# rotate3 <- function(x, p){
#    ((2 * (x - 0.5)) ^ p + 1) / 2
# }

rotate3 <- function(x, p){
  2 ^ (p - 1) * sign(x - 0.5) * abs(x - 0.5) ^ p + 0.5
}

g <- function(x, q){
  1 / (1 + exp(-(200*(x - q))))
}