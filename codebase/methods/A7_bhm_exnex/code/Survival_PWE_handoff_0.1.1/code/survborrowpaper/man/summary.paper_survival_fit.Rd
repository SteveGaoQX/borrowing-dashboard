\name{summary.paper_survival_fit}
\alias{summary.paper_survival_fit}
\title{Core posterior survival summary}
\description{Original core summary used for reproduction.}
\usage{
\method{summary}{paper_survival_fit}(object, times = object$input$time_breaks, ...)
}
\arguments{
\item{object}{Internal core fit.}
\item{times}{Evaluation times.}
\item{...}{Reserved arguments.}
}
\value{A data frame of medians and 95 percent equal-tail intervals.}
