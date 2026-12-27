\name{cpp_calibrate_binary}
\alias{cpp_calibrate_binary}
\title{Calibrate binary CPP with explicit probability anchors, avoiding ambiguous paper gamma notation.}
\usage{
cpp_calibrate_binary (x0, m, n_current, p_congruent, p_conflict, replicates = 5000, delta_congruent = 0.99, 
    delta_conflict = 0.001, seed = 1202) 
}
\description{Calibrate binary CPP with explicit probability anchors, avoiding ambiguous paper gamma notation.}
\arguments{
\item{x0}{Historical success count.}
\item{m}{Historical sample size.}
\item{n_current}{Planned current reference sample size used during calibration.}
\item{p_congruent}{Actual response probability for congruent simulations.}
\item{p_conflict}{Actual response probability for conflict simulations; must be in [0,1].}
\item{replicates}{Number of calibration simulations.}
\item{delta_congruent}{Desired high borrowing weight, strictly between zero and one.}
\item{delta_conflict}{Desired low borrowing weight, below delta_congruent and above zero.}
\item{seed}{Integer reproducible random seed; calibration and simulation restore the caller's RNG state.}
}
\value{A named list of calibration or posterior parameters, or an analysis result.}
\details{Project-written research code. The default normal posterior follows the stated likelihood and prior. Printed mode retains literal Appendix A.3 for audit; see POSTERIOR.md. A successful computation does not establish statistical validity or agreement with published tables. Calibration targets and stopping thresholds require scientific justification.}
\references{Pan, H., Yuan, Y. and Xia, J. (2017). A calibrated power prior approach to borrow information from historical data with application to biosimilar clinical trials. JRSS C 66, 979--996. doi:10.1111/rssc.12204.}
