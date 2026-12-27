\name{cpp_normal_posterior}
\alias{cpp_normal_posterior}
\title{Return printed or optional model-derived normal posterior parameters.}
\usage{
cpp_normal_posterior (current, historical = numeric(), delta = 0, form = c("derived", "printed")) 
}
\description{Return printed or optional model-derived normal posterior parameters.}
\arguments{
\item{current}{Finite current-arm observations.}
\item{historical}{Finite historical observations; not edited by these functions.}
\item{form}{Model-derived posterior by default; printed selects literal Appendix A.3.}
\item{delta}{Fixed historical likelihood weight in [0,1].}
}
\value{A named list of calibration or posterior parameters, or an analysis result.}
\details{The printed reference degrees of freedom are delta*m-2; invalid values are returned with valid=FALSE. The treatment scale is sample variance/n. No repair is applied in printed mode.}
\references{Pan, H., Yuan, Y. and Xia, J. (2017). A calibrated power prior approach to borrow information from historical data with application to biosimilar clinical trials. JRSS C 66, 979--996. doi:10.1111/rssc.12204.}
