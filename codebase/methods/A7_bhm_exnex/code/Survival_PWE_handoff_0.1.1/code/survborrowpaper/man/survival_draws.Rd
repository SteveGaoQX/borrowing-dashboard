\name{survival_draws}
\alias{survival_draws}
\title{Extract target survival probability draws}
\description{Transform ordered log-hazard draws into target survival probabilities.}
\usage{
survival_draws(object, times = object$times)
}
\arguments{
\item{object}{A survborrow_fit.}
\item{times}{Evaluation times within the modeled horizon.}
}
\value{A draws-by-times numeric matrix.}
