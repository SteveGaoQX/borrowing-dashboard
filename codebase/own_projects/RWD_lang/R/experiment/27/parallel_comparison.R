# === 0. Parse command line arguments ===
args <- commandArgs(trailingOnly = TRUE)

seed     <- as.numeric(args[1])
nc       <- as.numeric(args[2])
x_shift  <- as.logical(args[3])
y_shift  <- as.logical(args[4])
treat    <- as.logical(args[5])

# Constants
experiment_index <- 27
alpha <- 0.05
nt <- 200
ne <- 400

# === 1. Load libraries and source functions ===
.libPaths(c("/home/qgao13/R/4.2.1", .libPaths()))
library(here)
library(dplyr)
library(SAMprior)
library(RBesT)

source(here("R", "func", "experiment_sim_data", experiment_index, "sim_data_func.R"))
source(here("R", "func", "methods", "Bayesian_two_step_final", "prior.R"))
source(here("R", "func", "methods", "PS_SAM.R"))
source(here("R", "func", "methods", "SelectiveIntegrative_corrected_func.R"))
source(here("R", "func", "methods", "lm_truth_func.R"))
source(here("R", "func", "methods", "Bayesian_two_step_final", "bayes_two_step.R"))
source(here("R", "func", "methods", "pslik_func.R"))
source(here("R", "func", "methods", "bayes_ppp_func.R"))

wlm_stan <- rstan::stan_model(file = here("R", "func", "methods", "weighted_lm.stan"))

# === 2. Define methods and result containers ===
# methods <- c("lm_max", "lm_trial", "lm_fh", "bayes_two_step", "acw.final", "pslik", "bayes_ppp")
methods <- c("lm_max",
             "lm_trial", 
             "lm_fh",
             "bayes_two_step",
             "acw.final", "pslik", "bayes_ppp","PS_SAM")
bias <- numeric(length(methods))
names(bias) <- methods
vars <- numeric(length(methods))
names(vars) <- methods
n_correct <- numeric(length(methods))
names(n_correct) <- methods

# === 3. Simulate data ===
sim_lst <- sim_data(seed, nt = nt, nc = nc, ne = ne,
                    treat = treat, x_shift = x_shift, y_shift = y_shift)
data <- sim_lst$data
true_treatment_effect <- sim_lst$theta

# === 4. Method: lm_max ===
method <- "lm_max"
fit <- compute_optimal_estimator(data)
bias[method] <- coef(fit)["Z"] - true_treatment_effect
vars[method] <- summary(fit)$coefficients["Z", 2]^2
lower <- coef(fit)["Z"] - qnorm(1 - alpha/2) * sqrt(vars[method])
upper <- coef(fit)["Z"] + qnorm(1 - alpha/2) * sqrt(vars[method])
if (lower < 0 && upper > 0) {
  n_correct[method] <- 1
}

# === 5. Method: lm_trial ===
method <- "lm_trial"
fit <- lm(Y ~ 1 + X + X_cat + Z, data = data %>% filter(Group != "External"))
bias[method] <- coef(fit)["Z"] - true_treatment_effect
vars[method] <- summary(fit)$coefficients["Z", 2]^2
lower <- coef(fit)["Z"] - qnorm(1 - alpha/2) * sqrt(vars[method])
upper <- coef(fit)["Z"] + qnorm(1 - alpha/2) * sqrt(vars[method])
if (lower < 0 && upper > 0) {
  n_correct[method] <- 1
}

# === 6. Method: lm_fh ===
method <- "lm_fh"
fit <- lm(Y ~ 1 + X + X_cat + Z, data = data)
bias[method] <- coef(fit)["Z"] - true_treatment_effect
vars[method] <- summary(fit)$coefficients["Z", 2]^2
lower <- coef(fit)["Z"] - qnorm(1 - alpha/2) * sqrt(vars[method])
upper <- coef(fit)["Z"] + qnorm(1 - alpha/2) * sqrt(vars[method])
if (lower < 0 && upper > 0) {
  n_correct[method] <- 1
}

# === 7. Method: bayes_two_step ===
method <- "bayes_two_step"
res <- bayes_two_step(data = data, formula_ps = E ~ X + X_cat, y_shift = "prob", x_shift = "overlap", trim = 0.1)
bias[method] <- res$treatment_effect - true_treatment_effect
vars[method] <- res$treatment_effect_sd^2
lower <- res$treatment_effect - qnorm(1 - alpha/2) * res$treatment_effect_sd
upper <- res$treatment_effect + qnorm(1 - alpha/2) * res$treatment_effect_sd
if (lower < 0 && upper > 0) {
  n_correct[method] <- 1
}

# === 8. Method: acw.final ===
method <- "acw.final"
res_acw <- compute_SelectiveIntegrative_estimate(data)[[method]]
bias[method] <- res_acw$tau.hat - true_treatment_effect
vars[method] <- res_acw$sd.hat^2
lower <- res_acw$tau.hat - qnorm(1 - alpha/2) * res_acw$sd.hat
upper <- res_acw$tau.hat + qnorm(1 - alpha/2) * res_acw$sd.hat
if (lower < 0 && upper > 0) {
  n_correct[method] <- 1
}

# === 9. Method: pslik ===
method <- "pslik"
n_borrow <- sum(data$C == 1)
res_pslik <- compute_pslik_estimate(data, n_borrow, 0)
bias[method] <- res_pslik[[1]] - true_treatment_effect
vars[method] <- res_pslik$StdErr^2
lower <- res_pslik[[1]] - qnorm(1 - alpha/2) * res_pslik$StdErr
upper <- res_pslik[[1]] + qnorm(1 - alpha/2) * res_pslik$StdErr
if (lower < 0 && upper > 0) {
  n_correct[method] <- 1
}

# === 10. Method: bayes_ppp ===
method <- "bayes_ppp"
res_ppp <- compute_bayes_ppp_estimator(data, 0, wlm_stan)
bias[method] <- mean(res_ppp) - true_treatment_effect
vars[method] <- var(res_ppp)
lower <- quantile(res_ppp, alpha / 2)
upper <- quantile(res_ppp, 1 - alpha / 2)
if (lower < 0 && upper > 0) {
  n_correct[method] <- 1
}

# PS_SAM
method <- "PS_SAM"
data_hybrid = data %>%                           # 原始数据
  filter(C == 1 | E == 1) %>%                # 保留 C==1 或 E==1
  mutate(
    A = 0,                                   # 所有行 A 设为 1
    G = if_else(E == 1, 0L, 1L)              # 反转 E：0→1, 1→0
  )

hist_prior <- PS_prior.norm(formula = 'G ~ X + X_cat',
                            data = data_hybrid, distance = "glm",
                            ps.method = 'Weighting',
                            outcome = 'Y', study = 'G', treat = 'A',
                            trim = c(0.1,0.9))
data.control = data %>% 
  filter(C == 1) %>% 
  pull(Y)
data.trt = data %>% 
  filter(Z == 1) %>% 
  pull(Y)
sigma = 0.5
wSAM <- SAM_weight(if.prior = hist_prior,
                   delta = 0.2 * sigma, ## Clinically significant difference
                   data = data.control ## Control arm data
)
nf.prior = mixnorm(c(1,0,5));
SAM.prior <- SAM_prior(if.prior = hist_prior,
                       nf.prior = nf.prior,
                       weight = wSAM, sigma = sigma)

## Poerior inference
post_SAM <- postmix(SAM.prior, data = data.control)
post_theta_t <- postmix(nf.prior, data = data.trt)

decision <- ifelse(pmixdiff(post_theta_t, post_SAM, 0, lower.tail = FALSE) > 0.95, 1, 0)
n_correct[method] <- n_correct[method] + (1-decision)
PS_SAM_result = estimate_diff_bias_var(post_SAM,post_theta_t,true_treatment_effect)
bias[method] <- PS_SAM_result$bias
vars[method] <- PS_SAM_result$variance


# === 11. Save results ===
res_dir <- here::here(
  "R", "res", as.character(experiment_index),
  paste0(
    "nc", nc, "_nt", nt, "_ne", ne,
    "_X_shift_", ifelse(x_shift, "T", "F"),
    "_Y_shift_", ifelse(y_shift, "T", "F"),
    "_treat_", ifelse(treat, "T", "F")
  ),
  "raw"
)
dir.create(res_dir, recursive = TRUE, showWarnings = FALSE)

saveRDS(
  list(
    bias = bias,
    vars = vars,
    n_correct = n_correct
  ),
  file = file.path(res_dir, paste0("result_seed_", seed, ".RDS"))
)
