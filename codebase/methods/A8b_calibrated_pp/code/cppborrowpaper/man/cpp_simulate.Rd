\name{cpp_simulate}
\alias{cpp_simulate}
\title{Simulate group sequential trials under explicitly supplied truth and borrowing settings.}
\usage{
cpp_simulate (endpoint = c("normal", "binary"), method = "CPP", mu0, mu_reference, 
    mu_test, m, calibration = NULL, looks = NULL, sd0 = 0.5, sd_reference = 0.5, 
    sd_test = 0.5, limits = NULL, futility = NULL, success = NULL, trials = 1000, 
    seed = 20261102, nodes = 96, historical_mode = c("regenerate", "fixed"), historical = NULL, 
    chunk_size = 500, progress = FALSE, posterior_form = c("derived", "printed")) 
}
\description{Simulate group sequential trials under explicitly supplied truth and borrowing settings.}
\arguments{
\item{posterior_form}{Model-derived posterior by default; printed selects literal Appendix A.3.}
\item{endpoint}{Normal continuous or Bernoulli binary outcome. Survival is unsupported.}
\item{method}{Must be CPP.}
\item{mu0}{True historical mean or response probability used to generate data.}
\item{mu_reference}{True current reference mean or response probability.}
\item{mu_test}{True current test mean or response probability.}
\item{m}{Historical sample size.}
\item{calibration}{Prespecified list with finite a and positive b; mandatory for CPP.}
\item{looks}{Strictly increasing cumulative PER-ARM sample sizes, including the final analysis.}
\item{sd0}{Historical normal standard deviation, not variance.}
\item{sd_reference}{Current reference normal standard deviation.}
\item{sd_test}{Current test normal standard deviation.}
\item{limits}{Increasing similarity limits; ratios for binary, mean differences for normal.}
\item{futility}{Interim futility threshold Cf.}
\item{success}{Similarity threshold Cs, also used at final analysis.}
\item{trials}{Number of simulated trials, at least two.}
\item{seed}{Integer reproducible random seed; calibration and simulation restore the caller's RNG state.}
\item{nodes}{Number of deterministic Gauss-Legendre quadrature nodes, between 8 and 1024.}
\item{historical_mode}{Regenerate history in every trial, or condition on one supplied fixed dataset.}
\item{historical}{Finite historical observations; not edited by these functions.}
\item{chunk_size}{Batch size for simulation; record this because it affects the random stream.}
\item{progress}{Whether to report completed simulation batches.}
}
\value{A list containing a summary, trial-level outcomes, and complete settings. Sample sizes are reported both per arm and in total.}
\details{Project-written research code. The default normal posterior follows the stated likelihood and prior. Printed mode retains literal Appendix A.3 for audit; see POSTERIOR.md. A successful computation does not establish statistical validity or agreement with published tables. Calibration targets and stopping thresholds require scientific justification.}
\references{Pan, H., Yuan, Y. and Xia, J. (2017). A calibrated power prior approach to borrow information from historical data with application to biosimilar clinical trials. JRSS C 66, 979--996. doi:10.1111/rssc.12204.}
