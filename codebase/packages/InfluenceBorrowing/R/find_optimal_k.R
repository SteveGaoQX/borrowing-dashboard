#' Select Optimal Subset of External Controls based on MSE

#' @description
#' This function iterates through a sequence of candidate subset sizes (k), selecting
#' the top-k external controls with the smallest influence scores. For each k, it estimates
#' the treatment effect and calculates the MSE relative to a provided reference value.
#' It returns the results for all k and identifies the optimal k that minimizes MSE.
#'
#' @details
#' Data Structure Requirements:
#' The input data frames (\code{dat_rct} and \code{dat_ec}) must follow this column order:
#' \itemize{
#'   \item Covariates (X): The first \code{ncol-2} columns are covariates.
#'   \item Treatment (A): Must contain a column named \code{A} (binary 0/1).
#'   \item Outcome (Y): Must contain a column named \code{Y}.
#' }
#' The code automatically identifies covariates as the first \code{ncol-2} columns.
#' Therefore, please ensure \code{A} and \code{Y} are placed at the very end of the data frame (e.g., columns order: \code{X1, X2, ..., Xp, A, Y}).
#'
#' @param dat_rct A \code{data.frame} containing the RCT data.
#' @param dat_ec A \code{data.frame} containing the External Control data.
#' @param influences Vector of influence scores for the external controls. The length must match the number of rows in \code{dat_ec}.
#' @param reference_value A value representing the "true" treatment effect or a high-quality reference estimate used to calculate bias and MSE.
#' @param trim Value for trimming propensity scores (default 0.01).
#' @param k_vector Optional integer vector specifying the candidate numbers of external controls to borrow. If NULL, a default sequence is generated (from 0 to N_ec, step 50).
#' @param outcome_family GLM family for outcome models (default gaussian()).
#'
#' @return A list containing:
#'   \itemize{
#'     \item \code{mse_k}: A \code{data.frame} summarizing the estimate, bias, variance, and MSE for each candidate k.
#'     \item \code{mse_optimal}: The single row from \code{mse_k} corresponding to the minimum MSE.
#'   }
#'
#' @export
find_optimal_k <- function(dat_rct, dat_ec, influences,
                           reference_value,
                           trim = 0.01, k_vector = NULL,
                           outcome_family = gaussian()){

  if(nrow(dat_ec) != length(influences)){
    stop("Sample size of dat_ec must match length of influences")
  }

  n_rct <- nrow(dat_rct)
  p <- ncol(dat_rct) - 2
  sorted_indices <- order(influences, decreasing = FALSE)

  if(is.null(k_vector)){
    k_vector <- seq(0, nrow(dat_ec), by = 50)
  }

  lambda_mse <- data.frame(top_k = k_vector,
                           estimate = rep(NA, length(k_vector)),
                           bias = rep(NA, length(k_vector)),
                           variance = rep(NA, length(k_vector)),
                           mse = rep(NA, length(k_vector)))
  for(i in 1:length(k_vector)){
    top_k <- k_vector[i]
    selected_indices <- sorted_indices[1:top_k]

    dat_selected <- rbind(dat_rct, dat_ec[selected_indices, ])

    X <- dat_selected[, 1:p]
    A <- dat_selected$A
    Y <- dat_selected$Y

    mod <- estimate_selected(X, A, Y, reference_value = reference_value,
                             trim = trim,
                             outcome_family = outcome_family)

    lambda_mse$estimate[i] <- mod$estimate
    lambda_mse$mse[i] <- mod$mse
    lambda_mse$bias[i] <- (mod$estimate - reference_value)
    lambda_mse$variance[i] <- mod$se^2
  }

  # The optimal one (minimum MSE)
  # k_optimal <- k_vector[which.min(lambda_mse$mse)]
  mse_optimal <- lambda_mse[which.min(lambda_mse$mse), ]

  return(list(mse_k = lambda_mse, mse_optimal  = mse_optimal))
}
