#' Input Sanitization Helper
#'
#' @description
#' Internal function to check input data types and dimensions for consistency.
#' It ensures that treatment indicators and outcomes are numeric and match
#' the dimensions of the covariate matrix.
#'
#' @param x Input covariate matrix or \code{data.frame}.
#' @param r Treatment assignment vector (binary: 0 or 1).
#' @param y Outcome vector.
#'
#' @return A list containing the cleaned x, r, and y.
#' @keywords internal
sanitize_input = function(x,r,y) {

  # Check if r is numeric
  if (!is.numeric(r)) {
    stop("Input 'r' must be a numeric vector.")
  }

  # Check if r is binary and convert to logical if strictly 0/1
  if (is.numeric(r) & all(r %in% c(0,1))) {
    r = r==1
  }

  # Check if y is numeric
  if (!is.numeric(y)) {
    stop("Input 'y' must be a numeric vector.")
  }

  # Check dimension alignment
  if (length(y)!=nrow(x) | length(r)!=nrow(x)) {
    stop("Dimensions mismatch: nrow(x), length(r), and length(y) must be equal.")
  }

  return(list(x=x,
              r=r,
              y=y))
}
