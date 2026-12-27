\name{cpp_calibrate_binary_exact}
\alias{cpp_calibrate_binary_exact}
\title{Calibrate binary CPP using a finite binomial distribution}
\description{Enumerate the binomial count distribution conditional on fixed historical data, without calibration simulation error.}
\usage{
cpp_calibrate_binary_exact(x0, m, n_current, p_congruent, p_conflict,
                          delta_congruent = 0.99, delta_conflict = 0.001)
}
\arguments{
\item{x0}{Historical success count.}
\item{m}{Historical sample size.}
\item{n_current}{Planned current reference sample size, from 1 to 1000000.}
\item{p_congruent}{Explicit congruent data-generating probability.}
\item{p_conflict}{Explicit conflicting data-generating probability.}
\item{delta_congruent}{Target borrowing weight at the congruent anchor.}
\item{delta_conflict}{Target borrowing weight at the conflict anchor.}
}
\value{A calibration list containing a, b, the two median discrepancies, and all calibration inputs.}
\details{Uses the lower population median of the scaled absolute proportion difference. This finite-sum calculation is subject to floating point rounding. A finite simulated sample median can differ, particularly when a population median is nonunique. Zero congruent medians or incorrectly ordered anchors are rejected, since the specified positive-b logistic curve cannot satisfy them. This does not resolve the binary gamma interpretation in Pan et al. (2017). The enumeration is linear in the number of possible counts apart from sorting.}
