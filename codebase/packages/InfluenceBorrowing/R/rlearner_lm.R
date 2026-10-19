#' @importFrom stats lm glm coef predict binomial
NULL

#' R-learner implemented via Ordinary Least Squares (Linear Model)
#'
#' @description
#' R-learner, as proposed by Nie and Wager (2017), implemented via standard linear
#' regression (lm). It uses linear models (or logistic regression for propensity
#' scores) to estimate nuisance parameters and the final treatment effect model.
#'
#' @param x Covariate matrix.
#' @param r Treatment assignment vector (binary: 0 or 1).
#' @param y Outcome vector.
#' @param pi_hat Optional vector of estimated propensity scores E[R|X]. If NULL, estimated using logistic regression.
#' @param m_hat Optional vector of estimated conditional means E[Y|X]. If NULL, estimated using linear regression.
#'
#' @return An object of class \code{rlearner_lm} containing the fitted models and estimates.
#'
#' @examples
#' n = 200; p = 5
#' set.seed(123)
#' x = matrix(rnorm(n*p), n, p)
#' r = rbinom(n, 1, 0.5)
#' y = 0.5*x[,1] + 0.8*x[,2] + 1.2*r*x[,1] + rnorm(n, sd=0.5)
#' rl_fit = rlearner_lm(x, r, y)
#' rl_est = predict(rl_fit, x)
#'
#' @export
rlearner_lm = function(x, r, y,
                       pi_hat = NULL,
                       m_hat = NULL) {

  # Input processing
  if (!is.matrix(x)){ x <- as.matrix(x) }

  # Use sanitize_input to clean data
  input = sanitize_input(x, r, y)
  x = input$x
  r = input$r
  y = input$y

  if(!is.matrix(x)){
    x <- as.matrix(x)
  }
  nobs = nrow(x)
  pobs = ncol(x)

  # Stage 1: Estimate propensity score pi_hat = E[R|X] and conditional mean m_hat = E[Y|X]

  if (is.null(m_hat)) {
    # Estimate E[Y|X] using linear regression
    data_y = data.frame(y = y, x)
    fit_m = lm(y ~ ., data = data_y)
    m_hat = predict(fit_m)
    m_model = fit_m
  } else {
    m_model = NULL
  }

  if (is.null(pi_hat)) {
    # Estimate E[R|X] using logistic regression (standard for binary treatment)
    data_r = data.frame(r = r, x)
    fit_pi_logit = glm(r ~ ., data = data_r, family = binomial())
    pi_hat = predict(fit_pi_logit, type = "response")
    r_model = fit_pi_logit
  } else {
    r_model = NULL
  }

  # Construct variables for Stage 2 regression
  y_tilde = y - m_hat                # Outcome residuals
  r_tilde = pi_hat - r               # Treatment residuals


  # Standard R-learner: tau(x) is modeled as a linear function of r_tilde * (1, x)
  # Design matrix: r_tilde * (1, x)
  x_tau = cbind(r_tilde, r_tilde * x)
  # Prediction matrix: (1, x)
  x_pred = cbind(1, x)

  # Stage 2: Estimate treatment effect function tau(x)
  # Use linear regression without intercept, as r_tilde is already a residual
  data_tau = data.frame(y_tilde = y_tilde, x_tau)
  # Note: "+ 0" indicates no intercept
  fit_tau = lm(y_tilde ~ . + 0, data = data_tau)

  tau_beta = coef(fit_tau)
  # Handle potential NA coefficients (e.g., due to collinearity)
  tau_beta[is.na(tau_beta)] = 0

  # Calculate in-sample predicted treatment effects
  tau_hat = as.vector(as.matrix(x_pred) %*% tau_beta)

  # Return result object
  ret = list(tau_fit = fit_tau,      # Stage 2 linear model object
             tau_beta = tau_beta,    # Treatment effect model coefficients
             r_model = r_model,      # Propensity score model (glm object)
             y_model = m_model,      # Conditional mean model (lm object)
             pi_hat = pi_hat,        # Fitted propensity scores
             m_hat = m_hat,          # Fitted conditional means
             tau_hat = tau_hat       # Fitted treatment effects
  )
  class(ret) = "rlearner_lm"
  return(ret)
}



#' Predictions for rlearner_lm
#'
#' @description
#' Get estimated tau(x) using the trained rlearner_lm model.
#'
#' @param object An object of class \code{rlearner_lm}.
#' @param newx Covariate matrix to make predictions on. If NULL, returns predictions on the training data.
#' @param ... Additional arguments (currently ignored).
#'
#' @return Vector of predicted treatment effects.
#'
#' @examples
#' n = 200; p = 5
#' set.seed(123)
#' x = matrix(rnorm(n*p), n, p)
#' r = rbinom(n, 1, 0.5)
#' y = 0.5*x[,1] + 0.8*x[,2] + 1.2*r*x[,1] + rnorm(n, sd=0.5)
#' rl_fit = rlearner_lm(x, r, y)
#' new_data = matrix(rnorm(10*5), 10, 5)
#' predictions = predict(rl_fit, new_data)
#'
#' @export
#' @method predict rlearner_lm
predict.rlearner_lm = function(object,
                               newx = NULL,
                               ...) {
  if (is.null(newx)) {
    # If no new data provided, return predictions on training data
    return(object$tau_hat)
  }

  # Ensure X is a matrix
  if (!is.matrix(newx)){ newx <- as.matrix(newx) }

  # Ensure number of columns matches training data
  if (ncol(newx) != (length(object$tau_beta)-1)) {
    stop("Number of columns in 'newx' does not match training data.")
  }

  # Construct prediction matrix (add intercept column)
  newx_pred = cbind(1, newx)

  # Calculate predictions
  tau_hat_new = as.vector(as.matrix(newx_pred) %*% object$tau_beta)
  return(tau_hat_new)
}
