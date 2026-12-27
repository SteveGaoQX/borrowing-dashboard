\name{cpp_weight}
\alias{cpp_weight}
\title{Compute the stable, decreasing CPP calibration function, including S=0.}
\usage{
cpp_weight (S, a, b) 
}
\description{Compute the stable, decreasing CPP calibration function, including S=0.}
\arguments{
\item{S}{Nonnegative discrepancy statistic, possibly a vector.}
\item{a}{Finite calibration intercept.}
\item{b}{Positive calibration slope.}
}
\value{A numeric weight, discrepancy or posterior probability.}
\details{Project-written research code. The default normal posterior follows the stated likelihood and prior. Printed mode retains literal Appendix A.3 for audit; see POSTERIOR.md. A successful computation does not establish statistical validity or agreement with published tables. Calibration targets and stopping thresholds require scientific justification.}
\references{Pan, H., Yuan, Y. and Xia, J. (2017). A calibrated power prior approach to borrow information from historical data with application to biosimilar clinical trials. JRSS C 66, 979--996. doi:10.1111/rssc.12204.}
