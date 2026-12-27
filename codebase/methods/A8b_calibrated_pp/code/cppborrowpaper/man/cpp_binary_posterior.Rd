\name{cpp_binary_posterior}
\alias{cpp_binary_posterior}
\title{Return the conjugate Beta posterior after power discounting historical successes and failures.}
\usage{
cpp_binary_posterior (x, n, x0 = 0, m = 0, delta = 0, prior = c(1, 1)) 
}
\description{Return the conjugate Beta posterior after power discounting historical successes and failures.}
\arguments{
\item{x}{Current success count.}
\item{n}{Current sample size.}
\item{x0}{Historical success count.}
\item{m}{Historical sample size.}
\item{delta}{Fixed historical likelihood weight in [0,1].}
\item{prior}{Two positive baseline Beta shape parameters.}
}
\value{A named list of calibration or posterior parameters, or an analysis result.}
\details{Project-written research code. The default normal posterior follows the stated likelihood and prior. Printed mode retains literal Appendix A.3 for audit; see POSTERIOR.md. A successful computation does not establish statistical validity or agreement with published tables. Calibration targets and stopping thresholds require scientific justification.}
\references{Pan, H., Yuan, Y. and Xia, J. (2017). A calibrated power prior approach to borrow information from historical data with application to biosimilar clinical trials. JRSS C 66, 979--996. doi:10.1111/rssc.12204.}
