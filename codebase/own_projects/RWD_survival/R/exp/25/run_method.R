#!/usr/bin/env Rscript
# ==============================================================================
# Script: run_sim_worker.R
# ==============================================================================

# --- 1. 参数解析与调试 ---
args <- commandArgs(trailingOnly = TRUE)

# [DEBUG] 打印参数以便检查是否错位
message("----------------------------------------------------------------")
message("[DEBUG] Received Args (Total: ", length(args), "):")
print(args)
message("----------------------------------------------------------------")

if (length(args) < 9L) {
  stop("Expected at least 9 args: seed nc nt ne x_shift y_shift treat PH exp_id")
}

seed    <- as.integer(args[1])
nc      <- as.integer(args[2])
nt      <- as.integer(args[3])
ne      <- as.integer(args[4])
x_shift <- as.logical(args[5])
y_shift <- as.logical(args[6])
treat   <- as.logical(args[7])
PH      <- as.logical(args[8])
exp_id  <-          args[9]

# 方法开关 (Arg 10-17)
run_bayes_bal  <- if (length(args) >= 10) as.logical(args[10]) else TRUE
run_bayes_ov   <- if (length(args) >= 11) as.logical(args[11]) else TRUE
run_tan        <- if (length(args) >= 12) as.logical(args[12]) else TRUE
run_bayes_full <- if (length(args) >= 13) as.logical(args[13]) else TRUE
run_bayes_no   <- if (length(args) >= 14) as.logical(args[14]) else TRUE
run_casew_ppp  <- if (length(args) >= 15) as.logical(args[15]) else TRUE
run_pskm       <- if (length(args) >= 16) as.logical(args[16]) else TRUE
run_SrEC       <- if (length(args) >= 17) as.logical(args[17]) else TRUE

# 额外参数 (Arg 18-19)
rmst_tau       <- if (length(args) >= 18) as.numeric(args[18]) else 12
power_eta      <- if (length(args) >= 19) as.numeric(args[19]) else 0.95


# --- YAML config support (exp >= 23) -----------------------------------------
cfg_get <- function(cfg, path, default = NULL) {
  parts <- strsplit(path, ".", fixed = TRUE)[[1]]
  cur <- cfg
  for (p in parts) {
    if (!is.list(cur) || is.null(cur[[p]])) return(default)
    cur <- cur[[p]]
  }
  if (is.null(cur)) default else cur
}

resolve_cfg_path <- function(eid) {
  env_cfg <- Sys.getenv("EXP_CONFIG", unset = "")
  if (nzchar(env_cfg) && file.exists(env_cfg)) {
    return(normalizePath(env_cfg, winslash = "/", mustWork = TRUE))
  }

  local_cfg <- file.path("R", "exp", eid, paste0(eid, ".yml"))
  if (file.exists(local_cfg)) {
    return(normalizePath(local_cfg, winslash = "/", mustWork = TRUE))
  }

  ""
}

read_cfg <- function(eid) {
  cfg_path <- resolve_cfg_path(eid)
  if (!nzchar(cfg_path)) {
    cfg <- list()
    attr(cfg, "cfg_path") <- ""
    return(cfg)
  }

  cfg <- tryCatch(yaml::read_yaml(cfg_path), error = function(e) {
    warning(sprintf("Failed to read config file '%s': %s", cfg_path, e$message))
    list()
  })
  if (is.null(cfg)) cfg <- list()
  attr(cfg, "cfg_path") <- cfg_path
  cfg
}

cfg <- read_cfg(exp_id)
cfg_path <- attr(cfg, "cfg_path")
if (nzchar(cfg_path)) {
  message(sprintf("[CONF] Loaded YAML config: %s", cfg_path))
} else {
  message(sprintf("[CONF] No YAML config found for exp_id=%s; using defaults", exp_id))
}

# --- 全局配置名 ---
config_name <- sprintf("nc%d_nt%d_ne%d_X%s_Y%s_Treat%s_PH%s", 
                       nc, nt, ne, 
                       ifelse(x_shift, "T", "F"), 
                       ifelse(y_shift, "T", "F"), 
                       ifelse(treat, "T", "F"), 
                       ifelse(PH, "T", "F"))

## 2. 依赖加载 -----------------------------------------------------------------
suppressPackageStartupMessages({
  library(here)
  library(dplyr)
  library(survival)
  library(data.table)
  library(filelock)
  library(yaml)
})

# --- 路径自动定位 ---
## 4. 路径与输出定位 -----------------------------------------------------------

# 获取当前脚本路径
get_current_file <- function() {
  ca <- commandArgs(trailingOnly = FALSE)
  fa <- grep("^--file=", ca, value = TRUE)
  if (length(fa)) return(normalizePath(sub("^--file=", "", fa)))
  if (interactive() && requireNamespace("rstudioapi", quietly = TRUE) && rstudioapi::isAvailable()) {
    p <- rstudioapi::getSourceEditorContext()$path
    if (nzchar(p)) return(normalizePath(p))
  }
  if (!is.null(sys.frame(1)$ofile)) return(normalizePath(sys.frame(1)$ofile))
  return(getwd())
}

# [CORE FIX] 获取 res 根目录: .../R/res/{exp_id}
get_res_path <- function(current_file, eid) {
  # 1. 获取脚本所在目录 (例如 .../R/exp/18)
  script_dir <- if (is.null(current_file)) getwd() else dirname(current_file)
  
  # 2. 尝试定位到 "R" 根目录
  # 逻辑: 寻找路径中最后的 "/R/" 或 "/R"
  # 这样无论你是 .../R/exp/18 还是 .../project/R/exp/18 都能对
  r_index <- regexpr("/R(/|$)", script_dir)
  
  if (r_index != -1) {
    # 截取到 .../R
    r_root <- substr(script_dir, 1, r_index + 1)
    # 拼接目标: .../R/res/18
    target_dir <- file.path(r_root, "res", eid)
  } else {
    # 如果路径里没有 /R/ (极少见)，回退方案：
    # 假设当前在 exp/18，往上两级找到 R，再进 res/18
    # ../../res/18
    target_dir <- file.path(dirname(dirname(script_dir)), "res", eid)
    warning(sprintf("Could not find '/R/' in path '%s'. Trying fallback: '%s'", script_dir, target_dir))
  }
  
  if (!dir.exists(target_dir)) {
    message(sprintf("[INIT] Creating output directory: %s", target_dir))
    dir.create(target_dir, recursive = TRUE)
  }
  
  return(target_dir)
}

current_file <- get_current_file()
# 注意：这里传入了 exp_id (你的第9个参数)
res_root     <- get_res_path(current_file, exp_id)

# --- Optional override: RES_ROOT_OVERRIDE -------------------------------------
# 用于 power_test 这种"同 EXP_ID + 同 scenario, 多组 alpha 候选"的子实验：
# 让每个候选写到独立目录 (e.g. R/res/25/power_test/pilot_PH_alpha0.30/),
# 避免共用 R/res/<eid>/<config_name>/ 而互相覆盖。
# 默认空 (env 未设/空字符串) 时回到原 res_root，行为完全等价。
res_root_override <- Sys.getenv("RES_ROOT_OVERRIDE", unset = "")
if (nzchar(res_root_override)) {
  if (!dir.exists(res_root_override)) {
    message(sprintf("[INIT] Creating override output dir: %s", res_root_override))
    dir.create(res_root_override, recursive = TRUE)
  }
  res_root <- normalizePath(res_root_override, winslash = "/", mustWork = TRUE)
  message(sprintf("[PATH] RES_ROOT_OVERRIDE active -> %s", res_root))
}

message(sprintf("[PATH] Script: %s", current_file))
message(sprintf("[PATH] Output Root: %s", res_root))
message(sprintf("[CONF] Config Name: %s", config_name))

# --- 加载自定义函数 ---
# 这里的 exp_id 必须正确，否则路径会错
sim_data_path <- here("R", "func", "exp_sim_data", exp_id, "sim_data.R")
if (!file.exists(sim_data_path)) {
  stop(sprintf("Cannot find sim_data.R at: %s. Check exp_id argument!", sim_data_path))
}
source(sim_data_path)

source(here("R", "func", "TAN_method.R"))
source(here("R", "func", "location.R"))
source(here("R", "func", "bayesian_two_steps", "bayesian_two_steps.R"))
source(here("R", "func", "PSKM.R"))
source(here("R", "func", "ppp_method", "freq_ppp.R"))
source(here("R", "func", "ppp_method", "commensurate_ppp.R"))
source(here("R", "func", "Selective_integrate.R")) 

modelFile <- here("R", "func", "bayesian_two_steps", "PE_obslogL_RW1.txt")

## 3. 参数网格 (支持环境变量注入) ----------------------------------------------
get_env_or <- function(var, default) {
  v <- Sys.getenv(var, unset = NA_character_)
  if (is.na(v) || v == "") default else v
}
parse_params <- function(param_str) {
  if (is.null(param_str) || param_str == "") return(NULL)
  param_str <- gsub("^['\"]|['\"]$", "", param_str)
  sep <- if (grepl(";", param_str)) ";" else ","
  as.numeric(unlist(strsplit(param_str, sep)))
}
mk_seq_from_range <- function(start, end, step, digits=6) {
  if (is.null(start) || is.null(end) || is.null(step)) return(NULL)
  round(seq(as.numeric(start), as.numeric(end), by=as.numeric(step)), digits)
}


parse_num_vec <- function(x, default = NULL) {
  if (is.null(x)) return(default)

  if (is.numeric(x)) {
    x <- as.numeric(x)
    if (all(!is.na(x))) return(x)
    return(default)
  }

  if (is.character(x) && length(x) == 1) {
    s <- trimws(gsub("^['\"]|['\"]$", "", x))
    if (!nzchar(s)) return(default)
    sep <- if (grepl(";", s, fixed = TRUE)) ";" else ","
    vals <- suppressWarnings(as.numeric(unlist(strsplit(s, sep, fixed = TRUE))))
    if (length(vals) > 0 && all(!is.na(vals))) return(vals)
    return(default)
  }

  vals <- suppressWarnings(as.numeric(unlist(x)))
  if (length(vals) > 0 && all(!is.na(vals))) return(vals)
  default
}

parse_bool <- function(x, default = FALSE) {
  if (is.logical(x) && length(x) == 1 && !is.na(x)) return(x)
  if (is.numeric(x) && length(x) == 1 && !is.na(x)) return(x != 0)
  if (is.character(x) && length(x) == 1) {
    v <- toupper(trimws(x))
    if (v %in% c("TRUE", "T", "1", "YES", "Y")) return(TRUE)
    if (v %in% c("FALSE", "F", "0", "NO", "N")) return(FALSE)
  }
  default
}

env_or_cfg <- function(env_name, cfg_path, default = NULL) {
  env_val <- Sys.getenv(env_name, unset = "")
  if (nzchar(env_val)) return(env_val)
  cfg_get(cfg, cfg_path, default)
}

param_grid <- list()
if (run_bayes_bal) param_grid[["bayes_two_step_balance_w"]] <- mk_seq_from_range(get_env_or("BAL_START", 0.10), get_env_or("BAL_END", 0.50), get_env_or("BAL_STEP", 0.05))
if (run_bayes_ov) {
  ov_vals <- parse_params(get_env_or("OV_PARAMS", ""))
  param_grid[["bayes_two_step_overlap"]] <- if(!is.null(ov_vals)) ov_vals else mk_seq_from_range(get_env_or("OV_START", "0.10"), get_env_or("OV_END", "0.50"), get_env_or("OV_STEP", "0.05"))
}
if (run_tan) {
  tan_vals <- parse_params(get_env_or("TAN_PARAMS", ""))
  param_grid[["TAN_method"]] <- if(!is.null(tan_vals)) tan_vals else mk_seq_from_range(get_env_or("TAN_START", "1"), get_env_or("TAN_END", "7"), get_env_or("TAN_STEP", "0.5"))
}
if (run_bayes_full) param_grid[["bayes_two_step_full"]] <- 1
if (run_bayes_no)   param_grid[["bayes_two_step_no"]]   <- 0
if (run_casew_ppp) {
  ppp_vals <- parse_params(get_env_or("PPP_PARAMS", ""))
  param_grid[["casew_ppp"]] <- if(!is.null(ppp_vals)) ppp_vals else mk_seq_from_range(get_env_or("PPP_START", "1"), get_env_or("PPP_END", "5"), get_env_or("PPP_STEP", "1"))
}
if (run_pskm) {
  pskm_vals <- parse_params(get_env_or("PSKM_PARAMS", ""))
  param_grid[["PSKM"]] <- if(!is.null(pskm_vals)) pskm_vals else mk_seq_from_range(get_env_or("PSKM_START", "0.1"), get_env_or("PSKM_END", "1.0"), get_env_or("PSKM_STEP", "0.1"))
}
if (run_SrEC) {
  srec_b <- get_env_or("SrEC_B", 50)
  param_grid[["SrEC"]] <- as.numeric(srec_b) 
}

## 4. 保存 Truth 函数 (独立文件夹) ---------------------------------------------
save_truth <- function(current_seed, truth_val) {
  # 路径: res/Config/TRUTH/0/results.csv
  save_dir <- file.path(res_root, config_name, "TRUTH", "0")
  if(!dir.exists(save_dir)) dir.create(save_dir, recursive = TRUE)
  
  csv_path <- file.path(save_dir, "results.csv")
  lock_path <- paste0(csv_path, ".lock")
  
  row_df <- data.frame(
    seed = as.integer(current_seed),
    rmst_diff = as.numeric(truth_val),
    stringsAsFactors = FALSE
  )
  
  safe_write_truth <- function() {
    if (file.exists(csv_path)) {
      existing_data <- tryCatch(
        read.csv(csv_path, header = TRUE, stringsAsFactors = FALSE),
        error = function(e) NULL
      )
      if (!is.null(existing_data) && (current_seed %in% existing_data$seed)) {
        message(sprintf("[TRUTH] Seed %d already exists. Skipping.", current_seed))
        return(NULL)
      }
      write.table(row_df, file = csv_path, sep = ",", 
                  row.names = FALSE, col.names = FALSE, append = TRUE, quote = FALSE)
    } else {
      write.table(row_df, file = csv_path, sep = ",", 
                  row.names = FALSE, col.names = TRUE, append = FALSE, quote = FALSE)
    }
    message(sprintf("[TRUTH] Saved Seed %d | Truth: %.4f", current_seed, truth_val))
  }
  
  if (requireNamespace("filelock", quietly = TRUE)) {
    lk <- filelock::lock(lock_path, timeout = 300)
    on.exit(filelock::unlock(lk))
    safe_write_truth()
  } else {
    Sys.sleep(runif(1, 0, 0.5))
    safe_write_truth()
  }
}


cutpts <- parse_num_vec(env_or_cfg("CUTPTS", "simulation.cutpts", c(0, 3, 200)), c(0, 3, 200))
if (is.null(cutpts) || length(cutpts) < 2) cutpts <- c(0, 3, 200)

sim_censor <- parse_bool(env_or_cfg("CENSOR", "simulation.censor", TRUE), TRUE)
p_cens <- suppressWarnings(as.numeric(env_or_cfg("P_CENS", "simulation.p_cens", 0.05)))
if (!is.finite(p_cens) || p_cens <= 0 || p_cens >= 1) p_cens <- 0.05

sim_calc_truth <- parse_bool(env_or_cfg("CALC_TRUTH", "simulation.calc_truth", TRUE), TRUE)
n_mc_truth <- suppressWarnings(as.integer(as.numeric(env_or_cfg("N_MC_TRUTH", "simulation.n_mc_truth", 1e4))))
if (is.na(n_mc_truth) || n_mc_truth <= 0) n_mc_truth <- 10000L

# --- Shift magnitudes -------------------------------------------------------
# Per-scenario design:
#   only X active   -> use (x_shift_mag[ph|nph], 0)
#   only Y active   -> use (0, y_shift_mag)
#   both X and Y    -> use (x_shift_mag_combined[ph|nph], y_shift_mag_combined)
# YAML accepts either scalar or {ph, nph} dict for x_shift_mag (and _combined).
# Combined falls back to single-shift values if not set.
resolve_mag <- function(env_name, path_base, mode, fallback) {
  env_val <- Sys.getenv(env_name, unset = "")
  if (nzchar(env_val)) {
    v <- suppressWarnings(as.numeric(env_val))
    if (is.finite(v)) return(v)
  }
  v_mode <- cfg_get(cfg, paste0(path_base, ".", mode), NULL)
  if (!is.null(v_mode) && !is.list(v_mode)) {
    v <- suppressWarnings(as.numeric(v_mode))
    if (is.finite(v)) return(v)
  }
  v_scalar <- cfg_get(cfg, path_base, NULL)
  if (!is.null(v_scalar) && !is.list(v_scalar)) {
    v <- suppressWarnings(as.numeric(v_scalar))
    if (is.finite(v)) return(v)
  }
  fallback
}

x_mag_single_ph    <- resolve_mag("X_SHIFT_MAG_PH",           "simulation.x_shift_mag",          "ph",  1.0)
x_mag_single_nph   <- resolve_mag("X_SHIFT_MAG_NPH",          "simulation.x_shift_mag",          "nph", 1.0)
y_mag_single       <- suppressWarnings(as.numeric(env_or_cfg("Y_SHIFT_MAG",              "simulation.y_shift_mag",              0.1)))
x_mag_combined_ph  <- resolve_mag("X_SHIFT_MAG_COMBINED_PH",  "simulation.x_shift_mag_combined", "ph",  NA_real_)
x_mag_combined_nph <- resolve_mag("X_SHIFT_MAG_COMBINED_NPH", "simulation.x_shift_mag_combined", "nph", NA_real_)
y_mag_combined     <- suppressWarnings(as.numeric(env_or_cfg("Y_SHIFT_MAG_COMBINED",     "simulation.y_shift_mag_combined",     NA_real_)))

# Sanitize (finite + reasonable range) and fall back combined -> single
if (!is.finite(x_mag_single_ph))    x_mag_single_ph    <- 1.0
if (!is.finite(x_mag_single_nph))   x_mag_single_nph   <- 1.0
if (!is.finite(y_mag_single))       y_mag_single       <- 0.1
if (!is.finite(x_mag_combined_ph))  x_mag_combined_ph  <- x_mag_single_ph
if (!is.finite(x_mag_combined_nph)) x_mag_combined_nph <- x_mag_single_nph
if (!is.finite(y_mag_combined))     y_mag_combined     <- y_mag_single

# Pick effective magnitudes for THIS scenario (based on x_shift, y_shift, PH flags)
if (x_shift && y_shift) {
  x_shift_mag <- if (PH) x_mag_combined_ph else x_mag_combined_nph
  y_shift_mag <- y_mag_combined
} else {
  x_shift_mag <- if (PH) x_mag_single_ph else x_mag_single_nph
  y_shift_mag <- y_mag_single
}

x_shift_prop <- suppressWarnings(as.numeric(env_or_cfg("X_SHIFT_PROP", "simulation.x_shift_prop", 1.0)))
if (!is.finite(x_shift_prop) || x_shift_prop < 0 || x_shift_prop > 1) x_shift_prop <- 1.0
y_shift_prop <- suppressWarnings(as.numeric(env_or_cfg("Y_SHIFT_PROP", "simulation.y_shift_prop", 1.0)))
if (!is.finite(y_shift_prop) || y_shift_prop < 0 || y_shift_prop > 1) y_shift_prop <- 1.0

cov_mu_x <- suppressWarnings(as.numeric(env_or_cfg("COV_MU_X", "simulation.cov_params.mu_x", 0)))
if (!is.finite(cov_mu_x)) cov_mu_x <- 0
cov_sigma_x <- suppressWarnings(as.numeric(env_or_cfg("COV_SIGMA_X", "simulation.cov_params.sigma_x", 0.5)))
if (!is.finite(cov_sigma_x) || cov_sigma_x <= 0) cov_sigma_x <- 0.5

# Scenario-conditional sigma_x override (sweep_v3): only triggers when
# (PH=FALSE AND x_shift=TRUE). Leaves PH path and NPH no-shift / Y-only path
# unchanged (sigma_x = baseline). Does NOT alter sim_data.R API: we just pick
# the sigma value before constructing cov_params below.
cov_sigma_x_nph_xshift <- suppressWarnings(as.numeric(env_or_cfg(
  "COV_SIGMA_X_NPH_XSHIFT", "simulation.cov_params.sigma_x_nph_xshift", NA_real_)))
sigma_x_used <- cov_sigma_x
if (!PH && x_shift && is.finite(cov_sigma_x_nph_xshift) && cov_sigma_x_nph_xshift > 0) {
  sigma_x_used <- cov_sigma_x_nph_xshift
  message(sprintf("[SIM] sigma_x override (NPH+x_shift): %.6f (var=%.4f) [baseline %.4f var=%.4f]",
                  sigma_x_used, sigma_x_used^2, cov_sigma_x, cov_sigma_x^2))
}

ph_beta0 <- suppressWarnings(as.numeric(env_or_cfg("PH_BETA0", "simulation.model_params.ph_beta0", -1.6)))
if (!is.finite(ph_beta0)) ph_beta0 <- -1.6
ph_beta1 <- suppressWarnings(as.numeric(env_or_cfg("PH_BETA1", "simulation.model_params.ph_beta1", 0.1)))
if (!is.finite(ph_beta1)) ph_beta1 <- 0.1
ph_alpha <- suppressWarnings(as.numeric(env_or_cfg("PH_ALPHA", "simulation.model_params.ph_alpha", 0.2)))
if (!is.finite(ph_alpha)) ph_alpha <- 0.2

nph_beta0 <- parse_num_vec(env_or_cfg("NPH_BETA0", "simulation.model_params.nph_beta0", c(-1.6, -2)), c(-1.6, -2))
nph_beta1 <- suppressWarnings(as.numeric(env_or_cfg("NPH_BETA1", "simulation.model_params.nph_beta1", 0.3)))
if (!is.finite(nph_beta1)) nph_beta1 <- 0.3
nph_alpha <- parse_num_vec(env_or_cfg("NPH_ALPHA", "simulation.model_params.nph_alpha", c(0.4, -0.4)), c(0.4, -0.4))

message(sprintf("[SIM] censor=%s p_cens=%.4f  scenario (X=%s Y=%s PH=%s)  ->  effective x_shift_mag=%.3f y_shift_mag=%.3f",
                sim_censor, p_cens, x_shift, y_shift, PH, x_shift_mag, y_shift_mag))
message(sprintf("[SIM]   (single x_ph=%.3f / nph=%.3f, y=%.3f ; combined x_ph=%.3f / nph=%.3f, y=%.3f)",
                x_mag_single_ph, x_mag_single_nph, y_mag_single,
                x_mag_combined_ph, x_mag_combined_nph, y_mag_combined))

## 5. 生成数据并保存 Truth -----------------------------------------------------
sim_lst <- sim_data(
  seed = seed,
  nt = nt, nc = nc, ne = ne,
  cutpts = cutpts,
  truth_tau = rmst_tau,

  # --- 场景开关 ---
  treat = treat,
  PH = PH,
  censor = sim_censor, p_cens = p_cens,
  calc_truth = sim_calc_truth, n_mc_truth = n_mc_truth,

  # --- 协变量参数 ---
  cov_params = list(
    mu_x = cov_mu_x, sigma_x = sigma_x_used
  ),

  # --- 模型系数参数 ---
  model_params = list(
    ph_beta0 = ph_beta0, ph_beta1 = ph_beta1, ph_alpha = ph_alpha,
    nph_beta0 = nph_beta0, nph_beta1 = nph_beta1, nph_alpha = nph_alpha
  ),

  # --- Shift & Confounding ---
  x_shift = x_shift, x_shift_mag = x_shift_mag, x_shift_prop = x_shift_prop,
  y_shift = y_shift, y_shift_mag = y_shift_mag, y_shift_prop = y_shift_prop
)

data <- sim_lst$data
true_diff <- sim_lst$truth$true_diff

message(sprintf("[INIT] Seed: %d | Truth: %.4f", seed, true_diff))
save_truth(seed, true_diff)

## 6. 辅助函数 -----------------------------------------------------------------
flatten_bayes_stats <- function(fit_obj, prefix) {
  if(is.null(fit_obj)) return(NULL)
  cols_needed <- c("Mean", "CI_2.5", "CI_97.5") 
  rows_needed <- c("alpha[1]", "alpha[2]", "sigma")
  res_vec <- c()
  stats <- as.data.frame(fit_obj)
  for (r in rows_needed) {
    if (r %in% rownames(stats)) {
      for (c in cols_needed) {
        val <- stats[r, c]
        r_clean <- gsub("\\[|\\]", "", r) 
        col_name <- paste0(prefix, "_", r_clean, "_", gsub("\\.|%", "", c))
        res_vec[[col_name]] <- val
      }
    }
  }
  return(res_vec)
}

## 7. 执行逻辑 run_one ---------------------------------------------------------
run_one <- function(method, param) {
  # --- A. Bayesian Methods ---
  if (method %in% c("bayes_two_step_overlap", "bayes_two_step_balance_w",
                    "bayes_two_step_full", "bayes_two_step_no")) {
    xshift <- "overlap"; full_or_non <- NULL
    if (method == "bayes_two_step_balance_w") xshift <- "balance"
    if (method == "bayes_two_step_full") full_or_non <- 1
    if (method == "bayes_two_step_no")   full_or_non <- 0
    
    if (!is.null(full_or_non)) {
      fit <- bayesian_two_steps_full_non_borrow(
        seed = seed, input_data = sim_lst, formula_ps = E ~ X,
        cutpts = cutpts, full_or_non = full_or_non,
        ctr_hzd_truth = NULL, rmst_tau = rmst_tau, power_eta = power_eta,
        modelFile = modelFile
      )
    } else {
      fit <- bayesian_two_steps(
        seed = seed, input_data = sim_lst, formula_ps = E ~ X,
        cutpts = cutpts, c_adj = param, x_shift = xshift,
        ctr_hzd_truth = NULL, rmst_tau = rmst_tau, power_eta = power_eta,
        modelFile = modelFile
      )
    }
    w_avg <- mean(fit$data_hyb$w[fit$data_hyb$E == 1], na.rm = TRUE)
    info_hyb <- flatten_bayes_stats(fit$fit_result_hyb$summary_stats, "hyb")
    info_T   <- flatten_bayes_stats(fit$fit_result_T$summary_stats, "T")
    return(list(decision = fit$decision, w_avg = w_avg, est_diff = fit$est_diff, 
                prob_sup = fit$prob_sup, extra_info = c(info_hyb, info_T)))
  }
  # --- B. TAN Method ---
  if (method == "TAN_method") {
    fit <- TAN_method(data = sim_lst$data, c_adj_TAN = param, rmst_tau = rmst_tau, power_eta = power_eta)
    w_avg <- mean(fit$w_TAN, na.rm = TRUE)
    est_Z_orig <- if(!is.null(fit$estimate_mean)) fit$estimate_mean["Z"] else NA
    est_se_orig <- fit$estimate_se
    extra <- list(tan_est_Z = as.numeric(est_Z_orig), tan_se = as.numeric(est_se_orig))
    return(list(decision = fit$decision, w_avg = w_avg, est_diff = fit$est_diff, z_score = fit$z_score, extra_info = extra))
  }
  # --- C. CWPP (PPP) ---
  if (method == "casew_ppp") {
    fit <- fit_adaptive_ph(data = data, cutpts = cutpts, cov.names = c("X"), treat.flag = TRUE,
                           nsamp_param = 5, p_star = param, c_star = 0.5, q = 20, rmst_tau = rmst_tau, power_eta = power_eta)
    if(is.null(fit)) stop("CWPP returned NULL")
    w_avg <- mean(fit$h_vec, na.rm = TRUE)
    est_diff <- if(!is.null(fit$rmst$diff)) fit$rmst$diff else NA
    extra <- list(cwpp_logHR = fit$log_HR, cwpp_se = fit$se)
    return(list(decision = fit$decision, w_avg = w_avg, est_diff = est_diff, z_score = fit$z_score, extra_info = extra))
  }
  # --- D. PSKM ---
  if (method == "PSKM") {
    fit <- pskm_rmst(data = data, prop_borrow = param, K = 5, tau = rmst_tau, n_boot = 1000, covariates = "X")
    w_avg <- fit$details$ext_weight_avg
    theta_hat <- fit$phi_hat
    boot_var  <- var(fit$phi_boot, na.rm = TRUE)
    boot_se   <- sqrt(boot_var)
    z_score   <- theta_hat / boot_se
    decision  <- as.numeric(z_score > qnorm(power_eta))
    return(list(decision = decision, w_avg = w_avg, est_diff = theta_hat, z_score = z_score, extra_info = list(boot_var = boot_var)))
  }
  # --- E. SrEC ---
  if (method == "SrEC") {
    dense_grid <- seq(0, rmst_tau, by = 1) 
    final_grid <- dense_grid[dense_grid > 0 & dense_grid <= rmst_tau]
    res_boot <- compute_SI_boot(data = data, cutpts_acw = final_grid, covs = c("X"), rmst_tau = rmst_tau, B = param)
    w_avg <- res_boot$borrow_num / sum(data$E == 1)
    sub_methods <- c("aipcw_lasso" = "LASSO.RMST", "aipcw_RCT" = "RCT.RMST", "aipcw" = "ACW.RMST")
    results_list <- list()
    for (nm in names(sub_methods)) {
      col_name  <- sub_methods[[nm]]
      theta_hat <- res_boot$point_est[[col_name]]
      boot_var  <- var(res_boot$boot_samples[, col_name], na.rm = TRUE)
      boot_se   <- sqrt(boot_var)
      z_score   <- theta_hat / boot_se
      decision  <- as.numeric(z_score > qnorm(power_eta))
      results_list[[nm]] <- list(
        decision = decision, w_avg = w_avg, est_diff = theta_hat, z_score = z_score, extra_info = list(boot_var = boot_var)
      )
    }
    return(list(is_multi = TRUE, results = results_list))
  }
  stop(sprintf("Unknown method: %s", method))
}

## 8. 结果保存函数 -------------------------------------------------------------
save_res <- function(result, method, param) {
  # config_name 是全局变量
  param_str <- if(is.numeric(param)) sub("\\.?0+$", "", formatC(param, format="f", digits=2)) else as.character(param)
  save_dir <- file.path(res_root, config_name, method, param_str)
  if(!dir.exists(save_dir)) dir.create(save_dir, recursive = TRUE)
  
  csv_path <- file.path(save_dir, "results.csv")
  lock_path <- paste0(csv_path, ".lock")
  
  if(is.null(result$w_avg)) stop("w_avg is NULL - calculation failed")
  
  row_df <- data.frame(
    seed     = seed,
    decision = as.numeric(result$decision),
    w_avg    = as.numeric(result$w_avg),
    est_diff = as.numeric(result$est_diff),
    stringsAsFactors = FALSE
  )
  if (!is.null(result$prob_sup)) row_df$prob_sup <- as.numeric(result$prob_sup)
  if (!is.null(result$z_score))  row_df$z_score  <- as.numeric(result$z_score)
  if (!is.null(result$extra_info) && length(result$extra_info) > 0) {
    extra_df <- as.data.frame(result$extra_info)
    row_df <- cbind(row_df, extra_df)
  }
  
  safe_write <- function() {
    exists <- file.exists(csv_path)
    suppressWarnings(
      write.table(row_df, file = csv_path, sep = ",", 
                  row.names = FALSE, col.names = !exists, 
                  append = exists, quote = FALSE)
    )
  }
  if (requireNamespace("filelock", quietly = TRUE)) {
    lk <- filelock::lock(lock_path, timeout = 300)
    on.exit(filelock::unlock(lk))
    safe_write()
  } else {
    Sys.sleep(runif(1, 0, 0.5))
    safe_write()
  }
  message(sprintf("Saved: %s/%s | Dec: %s | Est: %.3f", method, param_str, result$decision, result$est_diff))
}

## 9. 主循环 -------------------------------------------------------------------
message("Starting Simulation Loop...")
for (method in names(param_grid)) {
  params <- param_grid[[method]]
  for (p in params) {
    message(sprintf(">>> Running %s | Param: %s", method, p))
    res <- run_one(method, p)
    if (isTRUE(res$is_multi)) {
      for (sub_m in names(res$results)) {
        save_res(res$results[[sub_m]], paste0(method, "_", sub_m), p)
      }
    } else {
      save_res(res, method, p)
    }
  }
}
message("✅ All tasks completed for seed ", seed)