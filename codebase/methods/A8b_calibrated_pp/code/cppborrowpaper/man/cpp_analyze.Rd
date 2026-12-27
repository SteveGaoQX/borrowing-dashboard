\name{cpp_analyze}
\alias{cpp_analyze}
\title{Analyze two current arms and one historical dataset using CPP.}
\usage{
cpp_analyze (historical, reference, test, endpoint = c("normal", "binary"), method = "CPP", calibration = NULL, limits = NULL, nodes = 96,
    engine = c("adaptive", "quadrature"), posterior_form = c("derived", "printed")) 
}
\description{Analyze two current arms and one historical dataset using CPP.}
\arguments{
\item{posterior_form}{Model-derived posterior by default; printed selects literal Appendix A.3.}
\item{historical}{Finite historical observations.}
\item{reference}{Reference-arm observations, or posterior parameter list for a BBI function.}
\item{test}{Test-arm observations, or posterior parameter list for a BBI function.}
\item{endpoint}{Normal continuous or Bernoulli binary outcome. Survival is unsupported.}
\item{method}{Must be CPP.}
\item{calibration}{Prespecified list with finite a and positive b; mandatory for CPP.}
\item{limits}{Increasing similarity limits; ratios for binary, mean differences for normal.}
\item{engine}{Adaptive integration (default), or fixed-node quadrature for comparison.}
\item{nodes}{Number of deterministic Gauss-Legendre quadrature nodes, between 8 and 1024.}
}
\value{A named list of calibration or posterior parameters, or an analysis result.}
\details{Project-written research code. The default normal posterior follows the stated likelihood and prior. Printed mode retains literal Appendix A.3 for audit; see POSTERIOR.md. A successful computation does not establish statistical validity or agreement with published tables. Calibration targets and stopping thresholds require scientific justification.}
\references{Pan, H., Yuan, Y. and Xia, J. (2017). A calibrated power prior approach to borrow information from historical data with application to biosimilar clinical trials. JRSS C 66, 979--996. doi:10.1111/rssc.12204.}
