\name{cpp_bbi_binary}
\alias{cpp_bbi_binary}
\title{Compute a posterior response-rate-ratio biosimilarity probability by deterministic integration.}
\usage{
cpp_bbi_binary (test, reference, limits = c(0.8, 1.25), nodes = 96, engine = c("adaptive", "quadrature")) 
}
\description{Compute a posterior response-rate-ratio biosimilarity probability by deterministic integration.}
\arguments{
\item{test}{Test-arm observations, or posterior parameter list for a BBI function.}
\item{reference}{Reference-arm observations, or posterior parameter list for a BBI function.}
\item{limits}{Increasing similarity limits; ratios for binary, mean differences for normal.}
\item{nodes}{Number of deterministic Gauss-Legendre quadrature nodes, between 8 and 1024.}
\item{engine}{Adaptive integration (default), or fixed quadrature for controlled comparisons.}
}
\value{A numeric weight, discrepancy or posterior probability.}
\details{Project-written research code. The default normal posterior follows the stated likelihood and prior. Printed mode retains literal Appendix A.3 for audit; see POSTERIOR.md. A successful computation does not establish statistical validity or agreement with published tables. Calibration targets and stopping thresholds require scientific justification.}
\references{Pan, H., Yuan, Y. and Xia, J. (2017). A calibrated power prior approach to borrow information from historical data with application to biosimilar clinical trials. JRSS C 66, 979--996. doi:10.1111/rssc.12204.}
