#' @importFrom stats lm glm coef predict sd var binomial gaussian
NULL

#' Estimate ATE using RCT Data Only
#'
#' @description
#' This function estimates the ATE using only the provided RCT data.
#' It calculates two estimators: the direct estimator and the AIPW estimator.
#'
#' @param X Covariate matrix.
#' @param A Treatment assignment vector (binary: 0 or 1).
#' @param Y Outcome vector.
#' @param trim Numeric value for trimming propensity scores (default 0.01).
#' @param outcome_family GLM family for outcome models (default gaussian()).
#' @param ps_hat Optional pre-calculated propensity scores.
#' @param mu0_hat Optional pre-calculated outcome predictions E[Y|X,A=0].
#' @param mu1_hat Optional pre-calculated outcome predictions E[Y|X,A=1].
#'
#' @return A list containing:
#'   \itemize{
#'     \item \code{estimate}: A named vector containing point estimates for Direct and AIPW methods.
#'     \item \code{se}: A named vector containing standard errors for both estimators.
#'     \item \code{psi}: Vector of influence function values for the AIPW estimator.
#'     \item \code{mu0_hat}: Fitted values for the control outcome model.
#'     \item \code{mu1_hat}: Fitted values for the treated outcome model.
#'     \item \code{ps_hat}: Fitted propensity scores.
#'   }
#'
#' @examples
#' n <- 200
#' X <- runif(n, 0, 2)
#' A <- rbinom(n, size = 1, prob = 1/2)
#' Y1 <- 3 - 2*X + rnorm(n, sd = 0.2)
#' Y0 <- 2*X + rnorm(n, sd = 0.2)
#' Y <- (1 - A)*Y0 + A*Y1
#' result <- estimate_rct(X, A, Y)
#' print(result$estimate)
#' print(result$se)
#'
#' @export
estimate_rct <- function(X, A, Y,
                         trim = 0.01,
                         outcome_family = gaussian(),
                         ps_hat = NULL,
                         mu0_hat = NULL,
                         mu1_hat = NULL) {

  if (!is.matrix(X)) X <- as.matrix(X)

  estimate <- rep(NA, 2)
  se <- rep(NA, 2)

  # ------------- Direct estimator ----------------
  n_rct <- length(A)
  phi <- n_rct * A * Y / sum(A) - n_rct * (1 - A) * Y / sum(1 - A)
  estimate[1] <- mean(phi)
  se[1] <- sd(phi) / sqrt(length(phi))

  # ------------- AIPW estimator ----------------
  X_df <- as.data.frame(X)
  if (is.null(colnames(X_df))) colnames(X_df) <- paste0("V", 1:ncol(X_df))

  # 1. Outcome models (using GLM)
  if (is.null(mu0_hat)) {
    data_mu0 <- cbind(Y = Y[A == 0], X_df[A == 0, , drop = FALSE])
    model_mu0 <- glm(Y ~ ., data = data_mu0, family = outcome_family)
    mu0_hat <- predict(model_mu0, newdata = X_df, type = "response")
  } else {
    model_mu0 <- NULL
  }

  if (is.null(mu1_hat)) {
    data_mu1 <- cbind(Y = Y[A == 1], X_df[A == 1, , drop = FALSE])
    model_mu1 <- glm(Y ~ ., data = data_mu1, family = outcome_family)
    mu1_hat <- predict(model_mu1, newdata = X_df, type = "response")
  } else {
    model_mu1 <- NULL
  }

  # 2. Propensity score (still logistic regression)
  if (is.null(ps_hat)) {
    data_ps <- cbind(A = A, X_df)
    model_ps <- glm(A ~ ., data = data_ps, family = binomial())
    ps_hat <- predict(model_ps, type = "response")
  } else {
    model_ps <- NULL
  }
  ps_hat <- pmin(pmax(ps_hat, trim), 1 - trim)

  # 3. AIPW influence function
  term1 <- A * (Y - mu1_hat) / ps_hat
  term2 <- (1 - A) * (Y - mu0_hat) / (1 - ps_hat)
  term3 <- mu1_hat - mu0_hat
  psi <- term1 - term2 + term3

  estimate[2] <- mean(psi)
  se[2] <- sqrt(var(psi) / length(psi))

  names(estimate) <- c('direct', 'aipw')
  names(se) <- c('direct', 'aipw')

  return(list(
    estimate = estimate,
    se = se,
    psi = psi,
    mu0_hat = mu0_hat,
    mu1_hat = mu1_hat,
    ps_hat = ps_hat
  ))
}

#' Estimate ATE for a Selected Data Subset (with GLM support)
#'
#' @param X Covariate matrix.
#' @param A Treatment assignment vector (binary: 0 or 1).
#' @param Y Outcome vector.
#' @param reference_value A value representing the "true" treatment effect or a reference estimate used to calculate bias and MSE. If NULL, MSE is returned as NULL.
#' @param trim Value for trimming propensity scores (default 0.01).
#' @param outcome_family GLM family for outcome models (default gaussian()).
#' @param ps_hat Optional vector of estimated propensity scores P(A=1|X).
#' @param mu0_hat Optional vector of estimated conditional means E[Y|X,A=0].
#' @param mu1_hat Optional vector of estimated conditional means E[Y|X,A=1].
#'
#' @return A list containing:
#'   \itemize{
#'     \item \code{estimate}: The AIPW point estimate.
#'     \item \code{se}: The standard error of the estimated treatment effect.
#'     \item \code{psi}: Vector of influence function values.
#'     \item \code{mse}: The estimated Mean Squared Error (Variance + Bias^2), if \code{reference_value} is provided.
#'     \item \code{mu0_hat}, \code{mu1_hat}, \code{ps_hat}: Fitted nuisance parameters.
#'   }
#'
#' @examples
#' # Generate RCT data
#' n <- 100
#' X_rct <- runif(n, 0, 2)
#' A_rct <- rbinom(n, size = 1, prob = 1/2)
#' Y1_rct <- 3 - 2*X_rct + rnorm(n, sd = 0.2)
#' Y0_rct <- 2*X_rct + rnorm(n, sd = 0.2)
#' Y_rct <- (1 - A_rct)*Y0_rct + A_rct*Y1_rct
#'
#' # Generate EC data
#' n <- 500
#' X_ec <- runif(n, 0, 2)
#' A_ec <- rep(0, n)
#' Y_ec <- rep(NA, n)
#' Y_ec[1:200] <- 2*X_ec[1:200] + rnorm(200, sd = 0.2)
#' Y_ec[201:n] <- 3*X_ec[201:n] + rnorm(n-200, sd = 0.2)
#'
#' # Selected EC data
#' X_selected <- X_ec[1:200]
#' A_selected <- A_ec[1:200]
#' Y_selected <- Y_ec[1:200]
#'
#' result <- estimate_selected(X = c(X_rct, X_ec),
#'                             A = c(A_rct, A_ec),
#'                             Y = c(Y_rct, Y_ec))
#' print(result$estimate)
#' print(result$se)
#'
#' result <- estimate_selected(X = c(X_rct, X_selected),
#'                             A = c(A_rct, A_selected),
#'                             Y = c(Y_rct, Y_selected))
#' print(result$estimate)
#' print(result$se)
#'
#' @export
estimate_selected <- function(X, A, Y,
                              reference_value = NULL,
                              trim = 0.01,
                              outcome_family = gaussian(),
                              ps_hat = NULL,
                              mu0_hat = NULL,
                              mu1_hat = NULL) {

  if (!is.matrix(X)) X <- as.matrix(X)

  X_df <- as.data.frame(X)
  if (is.null(colnames(X_df))) colnames(X_df) <- paste0("V", 1:ncol(X_df))

  # 1. Outcome models (using GLM)
  if (is.null(mu0_hat)) {
    data_mu0 <- cbind(Y = Y[A == 0], X_df[A == 0, , drop = FALSE])
    model_mu0 <- glm(Y ~ ., data = data_mu0, family = outcome_family)
    mu0_hat <- predict(model_mu0, newdata = X_df, type = "response")
  } else {
    model_mu0 <- NULL
  }

  if (is.null(mu1_hat)) {
    data_mu1 <- cbind(Y = Y[A == 1], X_df[A == 1, , drop = FALSE])
    model_mu1 <- glm(Y ~ ., data = data_mu1, family = outcome_family)
    mu1_hat <- predict(model_mu1, newdata = X_df, type = "response")
  } else {
    model_mu1 <- NULL
  }

  # 2. Propensity score (still logistic regression)
  if (is.null(ps_hat)) {
    data_ps <- cbind(A = A, X_df)
    model_ps <- glm(A ~ ., data = data_ps, family = binomial())
    ps_hat <- predict(model_ps, type = "response")
  } else {
    model_ps <- NULL
  }
  ps_hat <- pmin(pmax(ps_hat, trim), 1 - trim)

  # 3. AIPW influence function
  term1 <- A * (Y - mu1_hat) / ps_hat
  term2 <- (1 - A) * (Y - mu0_hat) / (1 - ps_hat)
  term3 <- mu1_hat - mu0_hat
  psi <- term1 - term2 + term3

  # 4. Estimator and its variance
  estimate <- mean(psi)
  se <- sqrt(var(psi) / length(psi))

  # 5. MSE if reference_value is provided
  if (is.null(reference_value)) {
    mse <- NULL
  } else {
    mse <- se^2 + (estimate - reference_value)^2
  }

  return(list(
    estimate = estimate,
    se = se,
    psi = psi,
    mse = mse,
    mu0_hat = mu0_hat,
    mu1_hat = mu1_hat,
    ps_hat = ps_hat
  ))
}
