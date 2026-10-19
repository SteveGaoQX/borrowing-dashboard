# number of simulations (i.e. RCT and external data generated)
# idx_samp   <- 625
# idx_samp <- 313
idx_samp <- 500
# repetitions per design (i.e. number of imputations per exposure time interval in external controls)
# only relevant if n.seg > 2 
idx_n      <- 1 # 20 # default 20
# repetitions per a0 (i.e. number of compatibility scores computed per exposure time interval)
idx_a0_n   <- 1 # 5 # default 5
# number of treated subjects to use
trt_n      <- 200 
# number of control subjects to use
ctrl_n     <- 100 
# run commensurate prior (takes time)
run_com    <- TRUE 
# save weights a0
save_a0    <- FALSE 

### CREATE BIG 3
scale_source <- c(-log(3), -log(2), -log(1.5), 0, log(1.5), log(2), log(3))
len.1 <- length(scale_source)
scale_list <- rep(scale_source, times = 6)
T1E_vec <- rep(rep(c(0, 1), each = len.1, times = 3))
X3_vec <- rep(rep(c(0, 1, 2), each = len.1*2))

### CREATE 6 SCENARIOS (WARNING! RECURSIVE CODE)
len.2 <- len.1 * 6

scale_list <- rep(scale_list, times = 6)
T1E_vec <- rep(T1E_vec, times = 6)
X3_vec <- rep(X3_vec, times = 6)
cen_vec <- c(rep(0, len.2),
             rep(1, len.2),
             rep(0, len.2 * 4))
x_t_vec <- c(rep(0, len.2*2),
               rep(50, len.2),
               rep(100, len.2),
               rep(0, len.2*2))
h_n_vec <- c(rep(100, len.2*4),
             rep(200, len.2),
             rep(50, len.2))

## FILL UP TO 2400 TIMES (WARNING! RECURSIVE CODE)
scale_list <- rep(scale_list, 9)
T1E_vec <- rep(T1E_vec, 9)
X3_vec <- rep(X3_vec, 9)
cen_vec <- rep(cen_vec, 9)
x_t_vec <- rep(x_t_vec, 9)
h_n_vec <- rep(h_n_vec, 9)

table(scale_list, T1E_vec, X3_vec, cen_vec, x_t_vec, h_n_vec)
table(T1E_vec, X3_vec, cen_vec)