\name{survival_prior}
\alias{survival_prior}
\title{Explicit hyperprior settings}
\description{Construct explicit hyperprior settings for the piecewise survival model.}
\usage{
survival_prior(initial_mean, initial_sd, rho_mean, rho_sd,
  heterogeneity_sd, time_log_mean, time_log_sd, discount = c(0, 1))
}
\arguments{
\item{initial_mean}{Scalar hyperprior setting on the declared time scale. Normal pairs use mean and standard deviation, not precision.}
\item{initial_sd}{Scalar hyperprior setting on the declared time scale. Normal pairs use mean and standard deviation, not precision.}
\item{rho_mean}{Scalar hyperprior setting on the declared time scale. Normal pairs use mean and standard deviation, not precision.}
\item{rho_sd}{Scalar hyperprior setting on the declared time scale. Normal pairs use mean and standard deviation, not precision.}
\item{heterogeneity_sd}{Scalar hyperprior setting on the declared time scale. Normal pairs use mean and standard deviation, not precision.}
\item{time_log_mean}{Scalar hyperprior setting on the declared time scale. Normal pairs use mean and standard deviation, not precision.}
\item{time_log_sd}{Scalar hyperprior setting on the declared time scale. Normal pairs use mean and standard deviation, not precision.}
\item{discount}{Lower and upper time-discount bounds between zero and one.}
}
\value{A checked named list.}
\details{No historical data are fitted by this constructor. Settings must be justified for each analysis.}
