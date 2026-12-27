\name{cpp_anchors}
\alias{cpp_anchors}
\title{Solve a and b from two discrepancy/weight anchor points.}
\usage{
cpp_anchors (s_congruent, s_conflict, delta_congruent = 0.99, delta_conflict = 0.001) 
}
\description{Solve a and b from two discrepancy/weight anchor points.}
\arguments{
\item{s_congruent}{Positive median discrepancy under the congruent calibration scenario.}
\item{s_conflict}{Median discrepancy under conflict, strictly greater than s_congruent.}
\item{delta_congruent}{Desired high borrowing weight, strictly between zero and one.}
\item{delta_conflict}{Desired low borrowing weight, below delta_congruent and above zero.}
}
\value{A named list of calibration or posterior parameters, or an analysis result.}
\details{Project-written research code. The default normal posterior follows the stated likelihood and prior. Printed mode retains literal Appendix A.3 for audit; see POSTERIOR.md. A successful computation does not establish statistical validity or agreement with published tables. Calibration targets and stopping thresholds require scientific justification.}
\references{Pan, H., Yuan, Y. and Xia, J. (2017). A calibrated power prior approach to borrow information from historical data with application to biosimilar clinical trials. JRSS C 66, 979--996. doi:10.1111/rssc.12204.}
