\name{engine_survival_rmap}
\alias{engine_survival_rmap}
\title{Standalone survival engine: RMAP (paper EXNEX)}
\description{Adapter with the teacher-style function signature and a survival-specific data/result contract.}
\usage{
engine_survival_rmap(dataset, params, estimand, execution, rules = list())
}
\arguments{
\item{dataset}{Standalone survival dataset descriptor; CSV path is absolute or relative to its base_dir attribute.}
\item{params}{Time boundaries, explicit prior and optional NEX settings.}
\item{estimand}{quantity=control_survival and evaluation_times.}
\item{execution}{seed, credible_level and mcmc settings.}
\item{rules}{Must be empty: treatment and other decision rules are not implemented.}
}
\value{A list of estimates, borrowing metadata, diagnostics and provenance inputs; its analysis attribute contains the fitted R object.}
\details{This is not accepted by the existing binary-only dashboard schema without a separately reviewed schema extension.}
