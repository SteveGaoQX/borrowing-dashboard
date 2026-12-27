\name{cpp_compare}
\alias{cpp_compare}
\title{Compare simulation estimates with paper targets, reporting descriptive Monte Carlo differences.}
\usage{
cpp_compare (simulation, targets, paper_trials = 10000) 
}
\description{Compare simulation estimates with paper targets, reporting descriptive Monte Carlo differences.}
\arguments{
\item{simulation}{Simulation object or summary data frame.}
\item{targets}{Target rows from one paper table with unique endpoint/method/mu0/mu_test/m keys.}
\item{paper_trials}{Assumed paper replication count for descriptive combined MC standard errors; defaults to 10000. This assumption is explicit for binary tables.}
}
\value{A data frame. Comparisons are descriptive, not paper-reproduction certification.}
\details{Project-written research code. The default normal posterior follows the stated likelihood and prior. Printed mode retains literal Appendix A.3 for audit; see POSTERIOR.md. A successful computation does not establish statistical validity or agreement with published tables. Calibration targets and stopping thresholds require scientific justification.}
\references{Pan, H., Yuan, Y. and Xia, J. (2017). A calibrated power prior approach to borrow information from historical data with application to biosimilar clinical trials. JRSS C 66, 979--996. doi:10.1111/rssc.12204.}
