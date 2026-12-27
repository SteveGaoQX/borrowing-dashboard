\name{cpp_calibrate_binary_rr}
\alias{cpp_calibrate_binary_rr}
\title{Calibrate binary CPP using explicit risk-ratio anchors}
\usage{cpp_calibrate_binary_rr(x0, m, n_current, r_congruent,
  r_conflict, delta_congruent = 0.99, delta_conflict = 0.001)}
\arguments{
\item{x0}{Historical successes.}
\item{m}{Historical sample size.}
\item{n_current}{Planned reference sample size for calibration.}
\item{r_congruent}{Risk ratio for the congruent anchor.}
\item{r_conflict}{Risk ratio for the conflict anchor.}
\item{delta_congruent}{Target borrowing weight at the congruent median.}
\item{delta_conflict}{Target borrowing weight at the conflict median.}}
\description{Uses probability anchors r times x0/m and exact binomial enumeration with scaled KS. This explicit risk-ratio convention is not a confirmed interpretation of the paper's ambiguous gamma.}
\details{Invalid probabilities are rejected, never clipped. Conflict must be farther from the historical probability. A zero historical rate is rejected. Discrete median anchors must permit calibration. Both ratios must be supplied explicitly; no interpretation of gamma is assumed.}
\value{A calibration list containing a, b, probability and ratio anchors and provenance.}
\examples{cpp_calibrate_binary_rr(300, 600, 300, r_congruent = 1, r_conflict = exp(0.223))}
