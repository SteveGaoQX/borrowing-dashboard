\name{cpp_calibrate_normal}
\alias{cpp_calibrate_normal}
\title{Simulate normal current data against fixed historical observations to calibrate a and b.}
\usage{
cpp_calibrate_normal (historical, n_current, gamma_congruent = 0, gamma_conflict = 0.223, replicates = 5000, 
    delta_congruent = 0.99, delta_conflict = 0.001, seed = 1201) 
}
\description{Simulate normal current data against fixed historical observations to calibrate a and b.}
\arguments{
\item{historical}{Finite historical observations; not edited by these functions.}
\item{n_current}{Planned current reference sample size used during calibration.}
\item{gamma_congruent}{Normal mean shift for the congruent scenario.}
\item{gamma_conflict}{Normal mean shift for the conflict scenario.}
\item{replicates}{Number of calibration simulations.}
\item{delta_congruent}{Desired high borrowing weight, strictly between zero and one.}
\item{delta_conflict}{Desired low borrowing weight, below delta_congruent and above zero.}
\item{seed}{Integer reproducible random seed; calibration and simulation restore the caller's RNG state.}
}
\value{A named list of calibration or posterior parameters, or an analysis result.}
\details{Project-written research code. The default normal posterior follows the stated likelihood and prior. Printed mode retains literal Appendix A.3 for audit; see POSTERIOR.md. A successful computation does not establish statistical validity or agreement with published tables. Calibration targets and stopping thresholds require scientific justification.}
\references{Pan, H., Yuan, Y. and Xia, J. (2017). A calibrated power prior approach to borrow information from historical data with application to biosimilar clinical trials. JRSS C 66, 979--996. doi:10.1111/rssc.12204.}
