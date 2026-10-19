#' @importFrom stats coef model.matrix model.response model.frame fitted terms delete.response formula predict family
NULL

#' Calculate Gradient Per Observation for GLM
#'
#' @description
#' Internal function to calculate the gradient of the log-likelihood
#' for each observation.
#'
#' @param model A fitted \code{glm} object.
#' @param newdata Optional \code{data.frame} for new observations.
#'
#' @return A list containing the gradient matrix and other model details.
#' @keywords internal
glm_gradient <- function(model, newdata = NULL) {
  # Extract model information
  family <- model$family
  coef_vec <- coef(model)

  # Process input data
  if (is.null(newdata)) {
    # Use training data
    X <- model.matrix(model)
    y <- model.response(model.frame(model))
    mu <- fitted(model)
    data_source <- "training"
  } else {
    # Compute for new samples
    # Check if new data contains response variable
    response_var <- all.vars(formula(model))[1]
    if (!response_var %in% names(newdata)) {
      stop(sprintf("New data must contain response variable '%s'", response_var))
    }

    # Create model matrix
    tt <- terms(model)
    Terms <- delete.response(tt)
    X <- model.matrix(Terms, data = newdata)

    # Extract response variable
    y <- newdata[[response_var]]

    # Calculate linear predictor and fitted values
    eta <- X %*% coef_vec
    mu <- family$linkinv(eta)
    data_source <- "new"
  }

  # Calculate residuals
  residuals <- y - mu

  # Get variance function
  variance <- family$variance(mu)

  # Calculate gradient per sample (n x p matrix)

  n <- nrow(X)
  p <- ncol(X)

  # Create gradient matrix (one row per sample)
  gradient_per_obs <- matrix(0, nrow = n, ncol = p)

  for (i in 1:n) {
    # Gradient for i-th sample = X[i,] * (residuals[i] / variance[i])
    grad_i <- X[i, ] * (residuals[i] / variance[i])
    gradient_per_obs[i, ] <- grad_i
  }

  # Calculate sum of gradients (optional, for backward compatibility)
  gradient_sum <- colSums(gradient_per_obs)

  # Add column names
  colnames(gradient_per_obs) <- names(coef_vec)
  names(gradient_sum) <- names(coef_vec)

  # Return results
  result <- list(
    # Return gradient matrix per sample
    gradient_per_observation = gradient_per_obs,  # n x p matrix, gradient per sample
    gradient_sum = gradient_sum,                  # p vector, sum of all sample gradients
    data_used = data_source,
    n_observations = n,
    p_coefficients = p,
    residuals = residuals,
    fitted_values = mu,
    linear_predictor = if(exists("eta")) as.vector(eta) else NULL,
    design_matrix = X,
    response = y,
    coefficients = coef_vec
  )

  return(result)
}



#' Calculate Hessian Matrix for GLM
#'
#' @description
#' Internal function to calculate the Hessian (Information Matrix)
#' for a fitted GLM using training data.
#'
#' @param model A fitted \code{glm} object.
#' @param type Character string, either "observed" or "expected".
#'
#' @return A list containing the Hessian matrix.
#' @keywords internal
glm_hessian <- function(model, type = "observed") {
  # Parameter validation
  if (!type %in% c("observed", "expected")) {
    stop("type must be either 'observed' or 'expected'")
  }

  # Extract model information
  X <- model.matrix(model)
  n <- nrow(X)
  p <- ncol(X)
  family <- model$family
  mu <- fitted(model)
  weights <- model$weights

  if (type == "observed") {
    # Observed information matrix (Negative Hessian)
    # Hessian = -X^T * W * X
    W <- diag(as.vector(weights), nrow = n, ncol = n)
    hessian <- -crossprod(X, W %*% X)
  } else {
    # Expected information matrix (for canonical link)
    # For canonical links, expected and observed information matrices are the same
    variance <- family$variance(mu)
    # Calculate derivative of link function dmu/deta
    eta <- X %*% coef(model)

    if (family$link == "identity") {
      dmu_deta <- 1
    } else if (family$link == "log") {
      dmu_deta <- mu
    } else if (family$link == "logit") {
      dmu_deta <- mu * (1 - mu)
    } else {
      # Generic method
      dmu_deta <- 1 / family$mu.eta(eta)
    }

    # Calculate weights
    W_weights <- (dmu_deta^2) / variance
    W <- diag(as.vector(W_weights), nrow = n, ncol = n)

    hessian <- -crossprod(X, W %*% X)
  }
  hessian <- -hessian

  # Return results
  result <- list(
    hessian = hessian,  # information matrix
    type = type,
    # eigenvalues = eigen(hessian, symmetric = TRUE, only.values = TRUE)$values,
    is_positive_definite = all(eigen(hessian, symmetric = TRUE, only.values = TRUE)$values > 0),
    dimensions = dim(hessian)
  )

  return(result)
}



# Influence selector - Pure function version
# compute_influences <- function(model, testdata = NULL, type = 'observed') {
#
#   # Calculate inverse Hessian
#   H <- glm_hessian(model, type = "observed")
#   H <- H$hessian
#   H_inv <- solve(H)
#
#   # Calculate gradient for testdata
#   grad_test <- glm_gradient(model, newdata = testdata)
#   grad_test <- grad_test$gradient_per_observation
#
#   # Calculate influences
#   influences <- H_inv %*% t(grad_test)
#   influences <- apply(influences, 2, function(x) mean(x*x))
#
#   return(influences)
# }



#' Calculate Influence Scores for External Controls
#'
#' @description
#' This function quantifies the comparability of external control samples by
#' assessing how much each individual external sample perturbs the outcome model
#' fitted on the RCT control data. A smaller influence score indicates that
#' the external sample is more compatible with the RCT controls.
#'
#' @param model A fitted \code{glm} object representing the outcome model on RCT controls.
#' @param testdata A \code{data.frame} containing the external control samples.
#' Must include the outcome variable Y and covariates X matching the model.
#' @param type Character string specifying the type of Hessian matrix:
#' \code{"observed"} (default) or \code{"expected"}.
#'
#' @return Vector of influence scores corresponding to each row in \code{testdata}.
#'
#' @details
#' The influence score is approximated using the influence function of the M-estimator.
#' It measures the standardized change in model parameters if a specific external
#' sample were added to the training set, without the computational cost of refitting.
#'
#' @export
compute_influences <- function(model, testdata = NULL, type = 'observed') {

  # Calculate inverse Hessian
  H <- glm_hessian(model, type = "observed")
  H <- H$hessian
  H_inv <- solve(H)

  # Calculate gradient for testdata
  grad_test <- glm_gradient(model, newdata = testdata)
  grad_test <- grad_test$gradient_per_observation

  grad_train <- glm_gradient(model)
  grad_train <- grad_train$gradient_per_observation

  # Calculate influences
  #n_test <- nrow(testdata)
  n_train <- length(model$residuals)
  n_test <- nrow(testdata)
  # Fully vectorized efficient version
  # Calculate grad_train %*% H_inv result
  train_H <- grad_train %*% H_inv  # n_train * p
  # Use tcrossprod to compute all inner products at once
  # tcrossprod(A, B) = A %*% t(B)
  tmp <- tcrossprod(train_H, grad_test)  # n_train * n_test
  influences <- colSums(abs(tmp))

  # tmp <- matrix(nrow = n_train, ncol = n_test)
  # for(i in 1:n_train){
  #   for(j in 1:n_test){
  #     tmp[i,j] <- grad_train[i,] %*% H_inv %*% grad_test[j,]
  #   }
  # }
  # influences <- apply(abs(tmp), 2, sum)

  return(influences)
}
