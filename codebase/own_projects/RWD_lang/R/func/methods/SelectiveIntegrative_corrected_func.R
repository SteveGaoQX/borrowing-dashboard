compute_SelectiveIntegrative_estimate <- function(data, bootstrap = TRUE, B = 100){
  
  result <- run_SelectiveIntegrative(data)
  result <- result[c("aipw", "acw", "acw.lasso", "acw.final")]
  
  if(bootstrap){
    idx_Z <- which(data$Z == 1)
    idx_C <- which(data$C == 1)
    idx_E <- which(data$E == 1) 
    
    nt <- length(idx_Z)
    nc <- length(idx_C)
    ne <- length(idx_E)
    
    boot_result_lst <- list()
    
    for(b in 1:B){
      boot_idx  <- c(sample(idx_Z, nt, replace = TRUE),
                     sample(idx_C, nc, replace = TRUE),
                     sample(idx_E, ne, replace = TRUE))
      boot_data  <- data[boot_idx, , drop = FALSE]
      boot_result <- run_SelectiveIntegrative(boot_data)
      boot_result <- boot_result[c("aipw", "acw", "acw.lasso", "acw.final")]
      boot_result_lst[[b]] <- boot_result
    }
    
    boot_mat <- t(vapply(boot_result_lst, FUN = get_vals,
                         FUN.VALUE = numeric(length(get_vals(boot_result_lst[[1]])))))
    result$aipw$sd.hat <- sd(boot_mat[, "aipw.tau"])
    result$acw$sd.hat <- sd(boot_mat[, "acw.tau"])
    result$acw.lasso$sd.hat <- sd(boot_mat[, "acw.lasso.tau"])
    result$acw.final$sd.hat <- sd(boot_mat[, "acw.final.tau"])
  }
  
  return(result)
}



run_SelectiveIntegrative <- function(data){
  
  data_rct <- SelectiveIntegrative::dataInput(data %>% filter(Group!="External"),
                                              Y ~ Z*X + Z*X_cat,
                                              Z ~ X + X_cat)
  data_ext <- data %>% filter(Group=="External")
  data_ec <- list("X" = data.matrix(data_ext[, c("X","X_cat")]),
                  "Y" = data_ext$Y,
                  "Z" = data_ext$Z)
  
  result <- SelectiveIntegrative::srEC(data.rct = data_rct,
                                       data.ec = data_ec,
                                       method = "glm")
  
  if(length(result$subset.idx) == 0){
    result$acw.lasso <- result$aipw
    result$acw.final <- result$aipw
  }
  
  return(result)
}



get_vals <- function(res) {
  unlist(lapply(res, function(m) c(tau = m$tau.hat)))
}
