# 3. 兼容性 Box p-value 函数
one_box_p <- function(row, lambda_draw, theta_draw,nrep = 1e4,cov.names) {
  k  <- as.numeric(row[["interval"]])
  x  <- as.numeric(row[cov.names])
  rate_evt <- exp(sum(x * lambda_draw[cov.names]) +
                    lambda_draw[paste0("interval", k)])
  rate_cen <- exp(theta_draw[paste0("interval", k)])
  t_rep <- rexp(nrep, rate = rate_evt)
  c_rep <- rexp(nrep, rate = rate_cen)
  y_rep <- pmin(t_rep, c_rep)
  w_rep <- log(y_rep)
  w_obs <- log(as.numeric(row[["expo"]]))
  kde_fit   <- kde(w_rep)
  p_rep     <- predict(kde_fit, x = w_rep)
  p_obs_val <- predict(kde_fit, x = w_obs)
  mean(p_rep <= p_obs_val)
}

# 5. Shrink & Discount（Eq9, Eq11, Eq12）
f_p <- function(a, p) {
  0.5 + sign(a - 0.5)*(abs(2*(a - 0.5))^p)/2
}
g_c <- function(Abar, c, q) {
  1/(1 + exp(-q*(Abar - c)))
}


library(cmdstanr)
library(pracma)


fit_comm_ppp <- function(data,
                            cutpts,
                            cov.names,
                            treat.flag   = TRUE,
                            nsamp_param  = 30,
                            nrep         = 1e4,
                            p_star       = 2,
                            q            = 20,
                            stan_file    = NULL,
                            run_stan     = TRUE,
                            seed         = 123,
                            chains       = 2,
                            iter_warmup  = 500,
                            iter_sampling = 2500) {
  # 0. 加载依赖
  require(MASS)    # mvrnorm
  require(ks)      # kde
  require(survival)
  
  # 1. 拆分成长格式
  df <- data
  df$id <- seq_len(nrow(df))
  splitdat <- survSplit(df,
                        cut   = cutpts,
                        end   = "time",
                        start = "t0",
                        event = "event",
                        episode = "interval")
  splitdat$censor   <- 1 - splitdat$event
  splitdat$interval <- factor(splitdat$interval - 1)  # 0,1,...
  splitdat$expo     <- splitdat$time - splitdat$t0    # 暴露时长
  
  # 2. 拟合 Poisson GLM —— 历史事件 & 历史删失 & RCT事件
  form_evt_hist <- as.formula(
    paste("event ~", paste(cov.names, collapse = "+"),
          "+ interval + offset(log(expo)) - 1"))
  po_ext_evt <- glm(form_evt_hist,
                    family = poisson(link="log"),
                    data   = splitdat[splitdat$E == 1, ])
  
  po_ext_cen <- glm(censor ~ interval + offset(log(expo)) - 1,
                    family = poisson(link="log"),
                    data   = splitdat[splitdat$E == 1, ])
  
  form_evt_rct <- update(form_evt_hist, . ~ . + Z)
  po_rct_evt  <- glm(form_evt_rct,
                     family = poisson(link="log"),
                     data   = splitdat[splitdat$E == 0, ])
  
  
  
  # 4. 计算 a0 向量
  split_ext <- splitdat[splitdat$E == 1, ]
  a0_vec <- numeric(nrow(split_ext))
  for (s in seq_len(nsamp_param)) {
    lambda_draw <- mvrnorm(1, coef(po_rct_evt), vcov(po_rct_evt))
    theta_draw  <- mvrnorm(1, coef(po_ext_cen), vcov(po_ext_cen))
    # 防止 log censor hazard > 0
    theta_draw[theta_draw > 0] <- min(theta_draw)
    a0_vec <- a0_vec +
      apply(split_ext, 1, one_box_p,
            lambda_draw = lambda_draw,
            theta_draw  = theta_draw,
            cov.names = cov.names)
  }
  a0_raw <- a0_vec / nsamp_param
  
  
  # c_star: 用 median(a0_raw)
  c_star <- median(a0_raw)
  a_shr <- f_p(a0_raw, p_star)
  g_val <- g_c(mean(a0_raw), c_star, q)
  h_vec <- a_shr 
  
  # 6. 最终加权拟合 Poisson & 提取 HR/CI
  splitdat$w_final <- ifelse(splitdat$E==1, h_vec, 1)
  fit_final <- glm(form_evt_rct,
                   family = poisson(link="log"),
                   data = splitdat,
                   weights = w_final)
  
  # 提取频率派结果
  HR_freq <- exp(coef(fit_final)["Z"])
  vc <- vcov(fit_final)
  var_logHR2 <- vc["Z","Z"]
  z_hat <- coef(fit_final)["Z"]
  se_z <- sqrt(var_logHR2)
  lower_freq <- exp(z_hat - 1.96*se_z)
  upper_freq <- exp(z_hat + 1.96*se_z)
  ub_log <- z_hat + qnorm(0.975)*se_z
  decision <- (ub_log < 0)  
  # 构建Stan数据
  survival.dat <- list(
    N       = nrow(splitdat),
    nu      = splitdat$event,
    trt     = splitdat$Z,
    X1      = splitdat[[ cov.names[1] ]],
    X2      = if(length(cov.names)>=2) splitdat[[ cov.names[2] ]] else rep(0,nrow(splitdat)),
    a0      = c(rep(1, sum(splitdat$E==0)), a_shr), # 注意: 用a_shr而非h_vec
    offset  = log(splitdat$expo),
    int_d_1 = as.numeric(splitdat$interval==1),
    int_d_2 = as.numeric(splitdat$interval==2),
    E       = as.numeric(splitdat$E==0)
  )
  
  # Stan模型拟合部分
  HR_stan <- NA
  lower_stan <- NA
  upper_stan <- NA
  power_stan <- NA
  fit_stan <- NULL
  
  if(run_stan && !is.null(stan_file)) {
    if(!file.exists(stan_file)) {
      warning("Stan模型文件不存在: ", stan_file)
    } else {
      # 检查CmdStan路径是否已设置
      cmdstan_path_set <- tryCatch({
        path <- cmdstanr::cmdstan_path()
        TRUE
      }, error = function(e) {
        FALSE
      })
      
      if(!cmdstan_path_set) {
        warning("CmdStan路径未设置，尝试在当前目录寻找CmdStan安装")
        # 尝试自动寻找CmdStan路径
        potential_paths <- c(
          file.path(getwd(), "cmdstan"),
          file.path(getwd(), "..", "cmdstan"),
          file.path(Sys.getenv("HOME"), "cmdstan")
        )
        
        for(path in potential_paths) {
          if(dir.exists(path) && file.exists(file.path(path, "make", "standalone"))) {
            tryCatch({
              cmdstanr::set_cmdstan_path(path)
              cmdstan_path_set <- TRUE
              message("已自动设置CmdStan路径: ", path)
              break
            }, error = function(e) {
              # 继续尝试下一个路径
            })
          }
        }
      }
      
      if(cmdstan_path_set) {
        tryCatch({
          mod <- cmdstanr::cmdstan_model(stan_file, pedantic = TRUE)
          fit_stan <- mod$sample(
            data = survival.dat,
            seed = seed,
            chains = chains,
            parallel_chains = chains,
            refresh = 0,
            iter_warmup = iter_warmup,
            iter_sampling = iter_sampling
          )
          
          # 提取结果
          res_stan <- fit_stan$summary("gamma", "mean", "sd", 
                                      sig = ~ mean(. <= 0),
                                      q5 = ~ quantile(., 0.05),
                                      q95 = ~ quantile(., 0.95))
          
          HR_stan <- exp(res_stan$mean)
          lower_stan <- exp(res_stan$q5)
          upper_stan <- exp(res_stan$q95)
          power_stan <- res_stan$sig > 0.975  # 显著性判断
          
        }, error = function(e) {
          warning("Stan模型拟合失败: ", e$message)
        })
      } else {
        warning("无法设置CmdStan路径。请使用cmdstanr::set_cmdstan_path()手动设置")
      }
    }
  } else if(run_stan && is.null(stan_file)) {
    warning("未提供Stan模型文件路径，跳过Stan拟合")
  }
  
  # 7. 返回结果
  list(
    # Frequentist结果
    HR_freq  = HR_freq,
    CI_freq  = c(lower_freq, upper_freq),
    se       = se_z,
    decision = decision,
    
    # Stan模型结果
    HR_stan  = HR_stan,
    CI_stan  = c(lower_stan, upper_stan),
    power_stan = power_stan,
    
    # 计算过程
    a0_raw   = a0_raw,
    h_vec    = h_vec,
    fit      = fit_final,
    fit_stan = fit_stan
  )
}