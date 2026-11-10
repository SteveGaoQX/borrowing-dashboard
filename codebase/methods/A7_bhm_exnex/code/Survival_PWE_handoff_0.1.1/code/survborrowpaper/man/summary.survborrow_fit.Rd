\name{summary.survborrow_fit}
\alias{summary.survborrow_fit}
\title{Summary a survival borrowing fit}
\description{Summarize or display target control survival.}
\usage{
\method{summary}{survborrow_fit}(object, times = object$times,
  credible_level = object$credible_level, ...)
}
\arguments{
\item{object}{A survborrow_fit.}
\item{times}{Evaluation times.}
\item{credible_level}{Equal-tail posterior credible interval level.}
\item{...}{Additional display or plot arguments.}
}
\value{A summary table, or the fitted object invisibly for printing.}
