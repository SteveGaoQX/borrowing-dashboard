#' @importFrom stats runif rbinom rnorm
NULL

#' Generate Simulation Data for RCT and External Controls
#'
#' @description
#' This function generates synthetic data for a RCT and an EC arm. It is
#' designed to demonstrate the adaptive borrowing framework, creating a scenario
#' where the external controls have a different outcome mechanism (bias) compared
#' to the RCT controls, along with some outliers.
#'
#' @details
#' Output Format:
#' The returned data frames are formatted to be directly compatible with \code{\link{find_optimal_k}}:
#' \itemize{
#'   \item Column Order: Covariates (X) are in the first columns, followed by Treatment (A) and Outcome (Y).
#'   \item Bias Mechanism: External controls are generated with a shifted intercept and slope to simulate systematic bias.
#'   \item True ATE: The true Average Treatment Effect is fixed at -1.
#' }
#'
#' @param n_rct Integer. Sample size of the randomized controlled trial (default 100).
#' @param n_ec Integer. Sample size of the external controls (default 200).
#' @param seed Integer. Random seed for reproducibility (default 123).
#'
#' @return A list containing:
#' \itemize{
#'   \item \code{data_rct}: A \code{data.frame} with columns X (covariate), A (treatment 0/1), and Y (outcome).
#'   \item \code{data_ec}: A \code{data.frame} with columns X, A (always 0), and Y (outcome).
#'   \item \code{ATE_true}: The true Average Treatment Effect (numeric, fixed at -1).
#' }
#'
#' @examples
#' sim_data <- gen_demo_data(n_rct = 100, n_ec = 200)
#' head(sim_data$data_rct)
#' head(sim_data$data_ec)
#'
#' @export
gen_demo_data <- function(n_rct = 100, n_ec = 200, seed = 123) {
  set.seed(seed)

  n <- n_rct + n_ec

  # Generate the covariates
  x <- c(runif(n - 5, 0, 2),   c(1.6, 1.7, 1.8, 1.9, 2.0))
  # r <- rbinom(n, size = 1, prob = 1/3)

  # Generate the RCT data
  x_rct <- x[1:n_rct]
  a_rct <- rbinom(n_rct, size = 1, prob = 1/2)
  y1_rct <- 3 - 2*x_rct + rnorm(n_rct, sd = 0.2)
  y0_rct <- 2*x_rct + rnorm(n_rct, sd = 0.2)
  y_rct <- (1 - a_rct) * y0_rct + a_rct * y1_rct
  data_rct <- data.frame(X = x_rct, A = a_rct, Y = y_rct)

  # Generate the EC data
  x_ec <- x[(n_rct+1):n]
  a_ec <- rep(0, n_ec)
  # y_ec <- -1.0 + 2.5 * x_ec + rnorm(n_ec, sd = 0.5)

  y_ec <- -2.0 + 4 * x_ec + rnorm(n_ec, sd = 0.5)

  y_ec[(n_ec-4):n_ec] <- rep(0.5, 5)
  data_ec <- data.frame(X = x_ec, A = a_ec, Y = y_ec)

  return(list(
    data_rct = data_rct,
    data_ec = data_ec,
    ATE_true = -1
  ))
}
