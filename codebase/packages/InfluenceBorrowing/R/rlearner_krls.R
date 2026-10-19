#' @importFrom KRLS krls
#' @importFrom stats predict
NULL

#' R-learner implemented via kernel ridge regression with a Gaussian kernel
#'
#' @description
#' Implements the R-learner (Nie and Wager, 2017) using kernel ridge regression
#' (via the KRLS package) for nuisance parameter estimation and the final
#' treatment effect model.
#'
#' @param x Covariate matrix.
#' @param r Treatment assignment vector (binary: 0 or 1).
#' @param y Outcome vector.
#' @param whichkernel Character string specifying the kernel type (default "gaussian"). Passed to \code{KRLS::krls}.
#' @param pi_hat Optional vector of estimated propensity scores E[R|X]. If NULL, estimated using KRLS.
#' @param m_hat Optional vector of estimated conditional means E[Y|X]. If NULL, estimated using KRLS.
#'
#' @return An object of class \code{rlearner_krls} containing the fitted models and estimates.
#'
#' @export
rlearner_krls = function(x, r, y, whichkernel = "gaussian",
                  pi_hat = NULL,
                  m_hat = NULL){
  if (!is.matrix(x)){ x <- as.matrix(x) }
  input = sanitize_input(x,r,y)
  x = input$x
  r = input$r
  y = input$y

  r = as.numeric(r)

  # Estimate Propensity Score pi_hat
  if (is.null(pi_hat)) {
  # pi_hat_model = suppressMessages(KRLS::krls(x, r, whichkernel = whichkernel))
    suppressWarnings({
      pi_hat_model = KRLS::krls(x, r, whichkernel = whichkernel)
    })
    pi_hat = pi_hat_model$fitted
  } else {
    pi_hat_model = NULL
  }

  # Estimate Conditional Mean m_hat
  if (is.null(m_hat)) {
    suppressWarnings({
      m_hat_model = KRLS::krls(x, y, whichkernel = whichkernel)
    })
    m_hat = m_hat_model$fitted
  } else {
    m_hat_model = NULL
  }

  # Construct pseudo-outcome
  v_hat = pi_hat - r
  # Avoid division by zero by clipping
  v_hat[abs(v_hat) < 1e-6] <- 1e-6 * sign(v_hat[abs(v_hat) < 1e-6])

  # Fit the final R-learner model
  suppressWarnings({
    model_tau = KRLS::krls(x, (y-m_hat)/v_hat,whichkernel = whichkernel)
  })

  ret = list(tau_fit = model_tau,
             pi_fit = pi_hat_model,
             m_fit = m_hat_model,
             pi_hat = pi_hat,
             m_hat = m_hat)
  class(ret) <- "rlearner_krls"
  return(ret)
}



#' Predictions for rlearner_krls objects
#'
#' @description
#' Predict estimated treatment effects (tau) for new data using a trained
#' rlearner_krls model.
#'
#' @param object An object of class \code{rlearner_krls}.
#' @param newx Covariate matrix to make predictions on. If NULL, returns predictions on the training data.
#' @param ... Additional arguments (currently ignored).
#'
#' @return A vector of predicted treatment effects.
#'
#' @export
#' @method predict rlearner_krls
predict.rlearner_krls <- function(object,
                    newx = NULL,
                    ...) {
  if (!is.null(newx)) {
    if (!is.matrix(newx)){ newx <- as.matrix(newx) }
    tau_hat = predict(object$tau_fit,newx)$fit
  }
  else {
    tau_hat = object$tau_fit$fitted
  }
  return(tau_hat)
}
