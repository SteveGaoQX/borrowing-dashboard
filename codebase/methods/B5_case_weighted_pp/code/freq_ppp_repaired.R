# B5 case-weighted power prior, survival: the platform's copy of fit_adaptive_ph and its helpers.
# Based on codebase/own_projects/RWD_survival/R/func/ppp_method/freq_ppp.R (Steve's RWD_survival commit 3740870, which
# already has the RMST fixes). Two changes, both marked "B5": censoring counted once per person (Zhenyu Tan, PR 16), and a
# stop when an interval has no external censoring. Everything else is as in that copy; how it differs from the authors'
# supplement code is in ../README.md.
# 3. 兼容性 Box p-value 函数
# one_box_p <- function(row, lambda_draw, theta_draw, nrep = 1e4, cov.names) {
#   tryCatch({
#     k <- as.numeric(row[["interval"]])
#     x <- as.numeric(row[cov.names])
#     
#     
#     # 检查协变量和区间值
#     if (any(is.na(x)) || is.na(k)) {
#       warning("协变量或区间包含NA值")
#       return(0.5)
#     }
#     
#     # 计算事件率和删失率，并限制在合理范围内
#     log_rate_evt <- sum(x * lambda_draw[cov.names]) + lambda_draw[paste0("interval", k)]
#     log_rate_cen <- theta_draw[paste0("interval", k)]
#     
#     # 限制极端值
#     log_rate_evt <- pmin(pmax(log_rate_evt, -20), 20)
#     log_rate_cen <- pmin(pmax(log_rate_cen, -20), 20)
#     
#     rate_evt <- exp(log_rate_evt)
#     rate_cen <- exp(log_rate_cen)
#     
#     # 检查速率是否有效
#     if (!is.finite(rate_evt) || rate_evt <= 0) {
#       warning("事件率无效:", rate_evt)
#       rate_evt <- 0.1  # 使用安全默认值
#     }
#     if (!is.finite(rate_cen) || rate_cen <= 0) {
#       warning("删失率无效:", rate_cen)
#       rate_cen <- 0.1  # 使用安全默认值
#     }
#     
#     # 生成事件和删失时间
#     t_rep <- rexp(nrep, rate = rate_evt)
#     c_rep <- rexp(nrep, rate = rate_cen)
#     
#     # 检查生成的值
#     if (any(is.na(t_rep)) || any(is.na(c_rep))) {
#       na_count <- sum(is.na(t_rep)) + sum(is.na(c_rep))
#       warning("生成的随机数中有", na_count, "个NA值，已替换为均值")
#       t_rep[is.na(t_rep)] <- mean(t_rep, na.rm = TRUE)
#       c_rep[is.na(c_rep)] <- mean(c_rep, na.rm = TRUE)
#     }
#     
#     # 替换任何可能的0值（防止log(0)）
#     y_rep <- pmin(t_rep, c_rep)
#     y_rep[y_rep <= 0] <- min(y_rep[y_rep > 0]) / 10
#     
#     # 获取观察值，确保非零
#     expo_val <- as.numeric(row[["expo"]])
#     if (expo_val <= 0) expo_val <- 1e-6
#     
#     # 取对数并检查结果
#     w_rep <- log(y_rep)
#     w_obs <- log(expo_val)
#     
#     # 检查w_rep是否包含有效值
#     if (any(is.na(w_rep)) || any(is.infinite(w_rep))) {
#       warning("log变换后有无效值")
#       valid_idx <- is.finite(w_rep)
#       if (sum(valid_idx) < 10) return(0.5)  # 如果有效值太少，返回中性值
#       w_rep <- w_rep[valid_idx]
#     }
#     
#     # 使用核密度估计前的最终检查
#     if (length(unique(w_rep)) < 5) {
#       warning("不同的w_rep值太少，无法进行可靠的KDE")
#       return(0.5)
#     }
#     
#     # 执行核密度估计
#     kde_fit <- tryCatch({
#       kde(w_rep)
#     }, error = function(e) {
#       warning("KDE失败: ", e$message)
#       return(NULL)
#     })
#     
#     if (is.null(kde_fit)) return(0.5)
#     
#     # 预测值
#     p_rep <- tryCatch({
#       predict(kde_fit, x = w_rep)
#     }, error = function(e) {
#       warning("KDE预测w_rep失败: ", e$message)
#       return(NULL)
#     })
#     
#     p_obs_val <- tryCatch({
#       predict(kde_fit, x = w_obs)
#     }, error = function(e) {
#       warning("KDE预测w_obs失败: ", e$message)
#       return(NULL)
#     })
#     
#     if (is.null(p_rep) || is.null(p_obs_val)) return(0.5)
#     
#     # 最终计算并返回
#     result <- mean(p_rep <= p_obs_val, na.rm = TRUE)
#     if (!is.finite(result)) return(0.5)
#     return(result)
#     
#   }, error = function(e) {
#     warning("one_box_p函数出错: ", e$message)
#     return(0.5)  # 出错时返回中性值
#   })
# }




one_box_p <- function(row, lambda_draw, theta_draw, nrep = 1e4, cov.names) {
  
  # --- 1. 数据提取与类型转换 ---
  # 注意：由于使用了 apply，row 变成了字符向量，必须显式转回 numeric
  # 如果这里转换产生 NA (例如 row 里有非数字字符)，后续计算会自动报错，符合你的要求
  
  # 提取区间索引 k
  # 假设 interval 是 "0", "1" 这样的字符，转为数字
  k_val <- as.numeric(row[["interval"]]) 
  
  # 提取协变量 X
  x_vals <- as.numeric(row[cov.names])
  
  # 提取观测到的暴露时间 (用于计算 observed density)
  expo_val <- as.numeric(row[["expo"]])
  
  # --- 2. 参数匹配与 Hazard 计算 ---
  
  # 构造系数名称 (这里是常见的报错点，如果名称不对，lambda_k 会变成 NA)
  interval_coef_name <- paste0("interval", k_val)
  
  # 检查系数是否存在 (可选：如果你想让它报 "下标越界" 或 "NA" 也可以去掉这一步，
  # 但为了 debug 方便，这里保留一个显式的 stop)
  if (!interval_coef_name %in% names(lambda_draw)) {
    stop(paste("参数名不匹配: 找不到", interval_coef_name, 
               "在 lambda_draw 中。现有的名字:", paste(names(lambda_draw)[1:3], collapse=",")))
  }
  
  # 计算 Log Hazard (不再限制范围，如果溢出产生 Inf，让他报错)
  # Event Hazard (RCT)
  lambda_k <- lambda_draw[interval_coef_name]
  log_rate_evt <- sum(x_vals * lambda_draw[cov.names]) + lambda_k
  
  # Censoring Hazard (External)
  # 注意：这里假设 theta 也有同样的命名规则
  log_rate_cen <- theta_draw[interval_coef_name]
  
  # 转为 Rate
  rate_evt <- exp(log_rate_evt)
  rate_cen <- exp(log_rate_cen)
  
  # --- 3. 蒙特卡洛模拟 (Simulate Predictive Distribution) ---
  
  # 生成虚拟生存时间
  # 如果 rate 是 NA 或 Inf 或 <=0，rexp 会直接报错或产生 NaN，这正是我们想要的
  t_rep <- rexp(nrep, rate = rate_evt)
  c_rep <- rexp(nrep, rate = rate_cen)
  
  # 物理碰撞：观测时间 = min(Event, Censor)
  y_rep <- pmin(t_rep, c_rep)
  
  # --- 4. 对数变换与 KDE ---
  
  # 这里的数学硬伤必须处理：不能对 0 取 log
  # 如果 y_rep 或 expo_val 是 0，log 会变成 -Inf，kde 会报错。
  # 为了不掩盖“数据里有 0”这个问题，我们不加 1e-6，直接让它算，如果报错说明有 0
  w_rep <- log(y_rep)
  w_obs <- log(expo_val)
  
  # 核密度估计 (如果 w_rep 方差为 0，kde 会报错 "bandwidth is zero")
  kde_fit <- ks::kde(w_rep)
  
  # --- 5. 计算 Box's p-value ---
  
  # 计算虚拟点的高度
  p_rep <- predict(kde_fit, x = w_rep)
  
  # 计算观测点的高度
  p_obs_val <- predict(kde_fit, x = w_obs)
  
  # 计算概率 (Mean)
  # 如果 p_obs_val 是 NA (比如观测值极其离谱)，这里结果就是 NA
  p_value <- mean(p_rep <= p_obs_val)
  
  return(p_value)
}


# 5. Shrink & Discount（Eq9, Eq11, Eq12）
f_p <- function(a, p) {
  0.5 + sign(a - 0.5)*(abs(2*(a - 0.5))^p)/2
}
g_c <- function(Abar, c, q) {
  1/(1 + exp(-q*(Abar - c)))
}

# 计算单个（或一组）线性预测值下的 RMST
# eta_vec: 每个人的线性预测值 (X * beta)，不包含 interval 部分
# interval_coefs: 模型的 interval 系数 (基线风险)
calc_marginal_rmst <- function(eta_vec, interval_coefs, cutpts, tau) {
  # 2026-11-29 fix (found in the borrowing-dashboard review of the case-weighted power prior): survSplit names the
  # intervals from 0 or from 1 depending on whether cut includes 0, so take the hazards in physical interval order and
  # always include time zero; the old lookup swapped the first two hazards when cut included 0 (e.g. exp 25,
  # c(0, 3, 200)). Exact check: hazards 0.1 / 0.4, cut 5, RMST(10) = 5.24580755559550 for cut 5 and for c(0, 5).
  if (tau == 0) return(0)
  cutpts <- sort(unique(c(0, cutpts)))
  interval_coefs <- interval_coefs[order(as.integer(sub("^interval", "", names(interval_coefs))))]
  
  # 确保 cutpts 和 interval_coefs 对齐
  # interval_coefs 应该是 named vector: "interval0", "interval1"...
  
  # 构建时间网格 (0, t1, t2, ..., tau)
  breaks <- sort(unique(c(cutpts, tau)))
  breaks <- breaks[breaks <= tau]
  
  # 初始化：所有人的 RMST 贡献总和
  n <- length(eta_vec)
  rmst_individual <- rep(0, n)
  S_t_start <- rep(1, n) # t=0 时所有人生存率为 1
  
  for (i in 1:(length(breaks)-1)) {
    t_start <- breaks[i]
    t_end   <- breaks[i+1]
    dur     <- t_end - t_start
    if (dur <= 0) next
    
    # 找到当前时间段对应的 interval 系数
    # findInterval 返回 1, 2, ... 对应 interval0, interval1...
    curr_int_idx <- findInterval(t_start, cutpts, rightmost.closed = FALSE)
    # 超出模型范围时延用最后一个 hazard
    base_log_haz <- interval_coefs[min(curr_int_idx, length(interval_coefs))]
    
    # --- 关键步骤 ---
    # 当前段 Hazard = exp(Base_Hazard + Individual_Effect)
    # lambda 是一个向量，每个人都不一样！
    lambda_vec <- exp(base_log_haz + eta_vec)
    
    # 解析积分: Area = S_start * (1 - exp(-lambda * d)) / lambda
    # 向量化计算
    # lambda = 0: area = S * dur; otherwise S (1 - exp(-lambda d)) / lambda, with expm1 so small lambda stays accurate
    area_vec <- S_t_start * dur
    positive <- lambda_vec > 0
    area_vec[positive] <- S_t_start[positive] *
      (-expm1(-lambda_vec[positive] * dur)) / lambda_vec[positive]
    
    # 累加面积
    rmst_individual <- rmst_individual + area_vec
    
    # 更新下一段的起点生存率 S(t_end) = S(t_start) * exp(-lambda * d)
    S_t_start <- S_t_start * exp(-lambda_vec * dur)
  }
  
  # 返回所有人的平均 RMST (Marginal RMST)
  return(mean(rmst_individual))
}



fit_adaptive_ph <- function(data,
                            cutpts,
                            cov.names,
                            treat.flag   = TRUE,
                            nsamp_param  = 5,
                            nrep         = 1e4,
                            c_star       = 0.5,
                            p_star       = 1.5,
                            q            = 20,
                            rmst_tau    = 12,
                            power_eta) {
  # 0. 加载依赖
  require(MASS)    # mvrnorm
  require(ks)      # kde
  require(survival)
  
  
  ext_data_check <- data[data$E == 1, ]
  
  # 2. 计算删失人数
  n_censored_ext <- sum(ext_data_check$event == 0)
  
  # 3. 设定阈值 (通常 2 或 3 是底线，3 更安全)
  min_censor_req <- 5
  
  if (n_censored_ext < min_censor_req) {
    # 打印警告，方便你知道为什么这次模拟被跳过了
    stop(sprintf(" [SKIP] External data implies unstable censoring model. (Observed Censors: %d < %d)", 
                    n_censored_ext, min_censor_req))
    
    # 返回 NULL，让外层的 tryCatch 捕获并处理
    return(NULL)
  }
  
  # 1. 拆分成长格式
  df <- data
  df$id <- seq_len(nrow(df))
  splitdat <- survSplit(df,
                        cut   = cutpts,
                        end   = "time",
                        start = "t0",
                        event = "event",
                        episode = "interval")
  # B5 change (Zhenyu Tan, PR 16): crossing a cut point is not a censoring event; count censoring once, on each
  # person's last row. The authors' supplement and the copy in own_projects use 1 - event on every split row.
  splitdat$censor <- as.integer(splitdat$event == 0 &
                                 splitdat$time == df$time[splitdat$id])
  splitdat$interval <- factor(splitdat$interval - 1)  # 0,1,...
  splitdat$expo     <- splitdat$time - splitdat$t0    # 暴露时长
  
  # 2. 拟合 Poisson GLM —— 历史事件 & 历史删失 & RCT事件
  form_evt_hist <- as.formula(
    paste("event ~", paste(cov.names, collapse = "+"),
          "+ interval + offset(log(expo)) - 1"))
  # B5: this external event fit is not used below. When external follow-up stays in the first interval, glm cannot
  # code the one-level interval factor, so that case fits a single baseline rate.
  one_ext_interval <- nlevels(droplevels(splitdat$interval[splitdat$E == 1])) == 1
  po_ext_evt <- glm(if (one_ext_interval) update(form_evt_hist, . ~ . - interval + 1) else form_evt_hist,
                    family = poisson(link="log"),
                    data   = splitdat[splitdat$E == 1, ])
  
  # B5 guard: an interval with no external censoring makes the censoring rate's MLE minus infinity (coefficient about
  # -22, SE about 3,000); the draws then overflow and ks::kde stops with "'from' must be a finite number".
  # Only intervals that external follow-up reaches enter the censoring model: when external follow-up ends before
  # the trial's, the later intervals have no external rows and need no censoring rate (one_box_p is evaluated on
  # external rows only).
  ext_rows <- droplevels(splitdat[splitdat$E == 1, ])
  cen_by_int <- tapply(ext_rows$censor, ext_rows$interval, sum)
  if (any(cen_by_int == 0)) {
    empty <- names(cen_by_int)[cen_by_int == 0]
    spans <- vapply(empty, function(k) {
      r <- ext_rows[ext_rows$interval == k, ]
      sprintf("%g to %g", min(r$t0), max(r$time))
    }, "")
    stop(sprintf("External data have no censoring from time %s, an interval of the censoring model (cut points %s); the censoring rate cannot be estimated there. Use fewer cut points.",
                 paste(spans, collapse = ", "), paste(cutpts, collapse = ", ")), call. = FALSE)
  }
  # One interval reached: glm cannot code a one-level factor, so fit the single rate and give it that interval's name.
  cen_form <- if (nlevels(ext_rows$interval) > 1) censor ~ interval + offset(log(expo)) - 1 else
    censor ~ offset(log(expo))
  po_ext_cen <- glm(cen_form,
                    family = poisson(link="log"),
                    data   = ext_rows)
  theta_mu <- coef(po_ext_cen); theta_V <- vcov(po_ext_cen)
  if (nlevels(ext_rows$interval) == 1) {
    names(theta_mu) <- paste0("interval", levels(ext_rows$interval))
    dimnames(theta_V) <- list(names(theta_mu), names(theta_mu))
  }
  
  form_evt_rct <- update(form_evt_hist, . ~ . + Z)
  po_rct_evt  <- glm(form_evt_rct,
                     family = poisson(link="log"),
                     data   = splitdat[splitdat$E == 0, ])
  

  
  # 4. 计算 a0 向量
  split_ext <- splitdat[splitdat$E == 1, ]
  
  # 初始化矩阵：行=病人，列=抽样次数
  # 直接存矩阵方便后续检查 variance，最后再 rowMeans
  p_matrix <- matrix(NA, nrow = nrow(split_ext), ncol = nsamp_param)
  
  message(sprintf("开始进行 %d 次参数重抽样 (Parameter Resampling)...", nsamp_param))
  
  for (s in seq_len(nsamp_param)) {
    
    # 1. 参数抽样 (如果这里报错，说明模型协方差矩阵有问题，直接 Stop 是对的)
    lambda_draw <- MASS::mvrnorm(1, coef(po_rct_evt), vcov(po_rct_evt))
    theta_draw  <- MASS::mvrnorm(1, theta_mu, theta_V)
    
    # 2. 检查参数有效性 (Inf/NA 必须报错，不能跳过)
    if (any(!is.finite(lambda_draw)) || any(!is.finite(theta_draw))) {
      stop(sprintf("第 %d 次参数抽样包含 Inf 或 NA，请检查初始模型拟合情况。", s))
    }
    
    # 3. 计算 Box's p-value (向量化/apply)
    # 调用之前的 one_box_p (它内部已经有了基础的 log 保护)
    current_p <- apply(split_ext, 1, one_box_p,
                       lambda_draw = lambda_draw,
                       theta_draw  = theta_draw,
                       cov.names   = cov.names,
                       nrep        = nrep) # 注意把 nrep 传进去
    
    p_matrix[, s] <- current_p
  }
  
  # 4. 汇总
  # 对每一行求平均 (Marginalize out parameter uncertainty)
  a0_raw <- rowMeans(p_matrix, na.rm = FALSE) # 如果有 NA，说明代码有 bug，不要 rm
  
  message("参数重抽样完成。")
  
  if (any(is.na(a0_raw)) || any(!is.finite(a0_raw))) {
    stop("错误: a0_raw 计算包含 NA 或 Infinite 值，请检查数据质量或初始模型参数。")
  }
  
  # --- 修正 2: Shrinkage (个人微调) ---
  # 将权重向 0.5 收缩，控制个体方差
  a_shr <- f_p(a0_raw, p_star)
  
  # --- 修正 3: Discounting (整体打分) ---
  # 计算整体平均兼容性
  mean_a0 <- mean(a0_raw)
  
  # 使用固定的 c_star (0.5) 进行比较
  # 如果 mean_a0 远小于 0.5，g_val 会趋向于 0
  
  g_val <- g_c(mean_a0, c_star, q)
  
  message(sprintf("Global Discounting Factor (g_val): %.4f (Mean a0: %.4f vs Target: %.4f)", 
                  g_val, mean_a0, c_star))
  
  # --- 修正 4: 恢复由公式定义的组合逻辑 ---
  # 最终权重 = 收缩后的个体权重 * 整体折现系数
  h_vec <- a_shr * g_val
  
  # 最后的边界检查
  
  # 定义容差 (Floating-point tolerance)
  tol <- 1e-4
  
  # --- 检查点 1: 个体收缩权重 (a_shr) ---
  # a_shr 来源于 f_p(a0)，理论上 f_p 将 [0,1] 映射为 [0,1]
  if (any(a_shr < -tol) || any(a_shr > 1 + tol)) {
    invalid_idx <- which(a_shr < -tol | a_shr > 1 + tol)
    
    stop(sprintf(
      "严重错误: 收缩权重 'a_shr' 超出理论范围 [0, 1]。\n可能原因: 原始p值(a0_raw)异常 或 收缩函数(f_p)逻辑错误。\n检测到 %d 个异常值。\n示例: Index %d 处的值为 %.10f", 
      length(invalid_idx), invalid_idx[1], a_shr[invalid_idx[1]]
    ))
  }
  
  # --- 检查点 2: 整体折现系数 (g_val) ---
  # g_val 来源于 logistic 函数 g_c，理论上严格在 (0, 1) 之间
  if (length(g_val) != 1) {
    stop(paste("严重错误: g_val 应该是标量，但检测到长度为", length(g_val)))
  }
  
  if (g_val < -tol || g_val > 1 + tol) {
    stop(sprintf(
      "严重错误: 整体折现系数 'g_val' 超出理论范围 [0, 1]。\n可能原因: mean_a0 计算溢出 或 g_c 函数参数(c_star, q)设置错误。\n当前 g_val = %.10f", 
      g_val
    ))
  }
  
  # --- 安全计算最终权重 ---
  # 既然两个因子都合法，乘积必然合法。
  # 这里只做微小的数值清洗，去除浮点数噪音 (比如 1.000000001 -> 1)
  h_vec <- a_shr * g_val
  h_vec <- pmin(pmax(h_vec, 0), 1)

  
  # 诊断信息
  message(sprintf("c_star = %.4f, mean_a0 = %.4f, g_val = %.4f", 
                  c_star, mean_a0, g_val))
  message(sprintf("min/mean/max of a0_raw: %.4f/%.4f/%.4f", 
                  min(a0_raw), mean(a0_raw), max(a0_raw)))
  message(sprintf("min/mean/max of h_vec: %.4f/%.4f/%.4f", 
                  min(h_vec), mean(h_vec), max(h_vec)))
  
  
  # 6. 最终加权拟合 Poisson & 提取 HR/CI
  
  # --- 步骤 A: 组装权重 ---
  # 初始化所有权重为 1 (RCT 组保持 1)
  splitdat$w_final <- 1
  
  # 将计算出的 h_vec 赋值给 External 组
  # (依赖于 splitdat 的行顺序未被打乱)
  splitdat$w_final[splitdat$E == 1] <- h_vec
  
  # --- 步骤 B: 拟合最终模型 (无保护版) ---
  # 如果这里报错 (例如不收敛)，直接 Stop，方便你 Debug
  fit_final <- glm(form_evt_rct,
                   family  = poisson(link="log"),
                   data    = splitdat,
                   weights = w_final) # 这里的 w_final 对应列名
  
  # --- 步骤 C: 提取统计量 ---
  # 必须确保模型里有 "Z" 这个变量 (Treatment)
  # 如果 formula 写错了导致没有 Z，这里会报 subscript out of bounds，正好提醒你
  
  coef_vals <- coef(fit_final)
  vc_mat    <- vcov(fit_final)
  
  
  z_hat      <- coef_vals[["Z"]]
  var_logHR  <- vc_mat["Z", "Z"]
  se_z       <- sqrt(var_logHR)
  
  HR <- exp(z_hat)
  
  # 使用输入的 power_eta (如 0.975)
  log_ci_upper = z_hat + qnorm(power_eta) * se_z
  ci_lower <- exp(z_hat - qnorm(power_eta) * se_z)
  ci_upper <- exp(z_hat + qnorm(power_eta) * se_z)
  
  z_score = z_hat/se_z
  # 决策 (假设是优效性检验，HR < 1 为有效)
  # 如果是单侧 0.025，power_eta 应该是 0.975，CI上限小于1即拒绝H0
  decision <- (log_ci_upper < 0) 
  
  # --- RMST 计算 (新增模块) ---
  rmst_res <- list(treat = NA, control = NA, diff = NA)
  

  # 1. 提取模型系数
  beta_all <- coef(fit_final)
  # 分离 Interval 系数 (基线) 和 其他系数 (协变量 + Z)
  int_idx <- grep("^interval", names(beta_all))
  interval_coefs <- beta_all[int_idx]
  other_coefs    <- beta_all[-int_idx]
  
  # 2. 准备目标人群数据 (Target Population)
  # 通常我们关心的是 RCT 人群的平均效应 (ATE on RCT population)
  # 所以我们只取 RCT 部分的数据来做标准化，避免外部数据的协变量分布干扰
  # 注意：用原始宽格式数据 df (包含 covariates)，不要用 splitdat
  target_data <- data[data$E == 0, ] 
  
  # 3. 构造 Design Matrix (不含 Intercept 和 Interval)
  # 我们需要手动计算 X * beta，因为我们要强制改 Z
  # 这一步稍微有点繁琐，因为要处理 formula
  
  # 简便方法：构造两个假想数据集
  z_val_treat <- data$Z[data$E == 0 & data$Z == 1][1] 
  z_val_ctrl  <- data$Z[data$E == 0 & data$Z == 0][1]
  
  # --- [修复开始] ---
  # 必须先基于 target_data 创建这两个对象
  dat_treat <- target_data
  dat_ctrl  <- target_data
  # --- [修复结束] ---
  
  # 赋值 (保持原始类型，无论是 Factor 还是 Numeric)
  dat_treat$Z <- z_val_treat
  dat_ctrl$Z  <- z_val_ctrl
  
  
  # 4. 计算线性预测子 eta (不包含 interval 部分)
  # 公式: ~ age + sex + Z
  # 我们使用 model.matrix 来处理因子、交互项等复杂情况
  
  # 构建一个不含 interval 和 offset 的公式
  # 你的公式是: event ~ age + sex + interval + ...
  # 我们只需要: ~ age + sex + Z
  rhs_formula <- as.formula(paste("~", paste(cov.names, collapse="+"), "+ Z"))
  
  # 生成设计矩阵 X
  X_treat <- model.matrix(rhs_formula, data = dat_treat)
  X_ctrl  <- model.matrix(rhs_formula, data = dat_ctrl)
  
  # 对齐系数 (确保 X 的列名和 coef 的名字对得上)
  # model.matrix 通常会产生 "(Intercept)"，但我们的模型是 -1 去掉了截距
  # 或者系数里没有 Intercept。需要取交集。
  valid_cols <- intersect(colnames(X_treat), names(other_coefs))
  
  # 计算 X * beta (这就是每个人的个性化风险因子，不含基线)
  eta_treat <- X_treat[, valid_cols, drop=FALSE] %*% other_coefs[valid_cols]
  eta_ctrl  <- X_ctrl[, valid_cols, drop=FALSE]  %*% other_coefs[valid_cols]
  
  # 5. 调用辅助函数计算 Marginal RMST
  rmst_treat_val <- calc_marginal_rmst(as.vector(eta_treat), interval_coefs, cutpts, rmst_tau)
  rmst_ctrl_val  <- calc_marginal_rmst(as.vector(eta_ctrl),  interval_coefs, cutpts, rmst_tau)
  
  rmst_res <- list(
    treat   = rmst_treat_val,
    control = rmst_ctrl_val,
    diff    = rmst_treat_val - rmst_ctrl_val
  )
  
  return(list(
    HR       = HR,
    log_HR   = z_hat,
    se       = se_z,
    z_score  = z_score,
    ci_lower = ci_lower,
    ci_upper = ci_upper,
    decision = decision,
    rmst     = rmst_res, # 返回 RMST 结果
    a0_raw   = a0_raw,
    h_vec    = h_vec,
    fit      = fit_final
  ))
  

}