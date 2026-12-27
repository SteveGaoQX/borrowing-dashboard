\name{cpp_ks}
\alias{cpp_ks}
\title{Compute the empirical two-sample KS distance, optionally scaled as in the paper.}
\usage{
cpp_ks (historical, current, scaled = TRUE) 
}
\description{Compute the empirical two-sample KS distance, optionally scaled as in the paper.}
\arguments{
\item{historical}{Finite historical observations; not edited by these functions.}
\item{current}{Finite current-arm observations.}
\item{scaled}{Whether to multiply KS by max(m,n) to the power one quarter.}
}
\value{A numeric weight, discrepancy or posterior probability.}
\details{Project-written research code. The default normal posterior follows the stated likelihood and prior. Printed mode retains literal Appendix A.3 for audit; see POSTERIOR.md. A successful computation does not establish statistical validity or agreement with published tables. Calibration targets and stopping thresholds require scientific justification.}
\references{Pan, H., Yuan, Y. and Xia, J. (2017). A calibrated power prior approach to borrow information from historical data with application to biosimilar clinical trials. JRSS C 66, 979--996. doi:10.1111/rssc.12204.}
