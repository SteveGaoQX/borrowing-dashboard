compute_pslik_estimate <- function(data, total_borrow, seed){
  
  data$group <- ifelse(data$E == 0, "current", "rwd")
  data$arm <- ifelse(data$Z == 0, "control", "treatment")
  data$group <- as.factor(data$group)
  data$arm <- as.factor(data$arm)
  
  dta_ps_rct <- psrwe::psrwe_est(data,
                                 ps_method = "logistic",
                                 v_covs = c("X", "X_cat"),
                                 v_grp = "group", cur_grp_level = "current",
                                 v_arm = "arm", ctl_arm_level = "control")
  ps_bor_rct <- suppressWarnings({
    psrwe::psrwe_borrow(dta_ps_rct, total_borrow = total_borrow,
                        method = "distance")
  })
  rst_cl_rct <- psrwe::psrwe_compl(ps_bor_rct, v_outcome = "Y",
                                   outcome_type = "continuous")
  
  return(rst_cl_rct$Effect$Overall_Estimate)
}