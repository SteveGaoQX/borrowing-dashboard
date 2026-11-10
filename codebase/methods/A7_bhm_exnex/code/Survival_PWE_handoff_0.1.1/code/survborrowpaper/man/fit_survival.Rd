\name{fit_survival}
\alias{fit_survival}
\title{Fit MAP, paper EXNEX, or target-only survival}
\description{Fit the existing paper-family models without changing their JAGS definitions.}
\usage{
fit_survival(data, method = c("MAP", "RMAP", "STRAT"), prior,
  times = data$time_breaks[-1], nex = NULL, historical_prior = NULL,
  control = list(), seed = 501, credible_level = .95)
}
\arguments{
\item{data}{Prepared data from prepare_survival.}
\item{method}{MAP uses the exchangeable MAC joint computation. RMAP denotes the paper interval-specific EXNEX formulation, not a global prior mixture. STRAT is target-only.}
\item{prior}{Output of survival_prior, or a named list of its constructor arguments.}
\item{times}{Distinct evaluation times within the modeled horizon.}
\item{nex}{RMAP-only list: strategy (explicit or historical_mean), mean (explicit only), sd, ex_probability. Scalars may be expanded to the interval count.}
\item{historical_prior}{Explicit settings for the historical prediction used by historical_mean strategy; not used otherwise.}
\item{control}{MCMC list: n_chains, n_adapt, n_burnin, n_iter, thin.}
\item{seed}{Positive integer random seed.}
\item{credible_level}{Posterior equal-tail credible interval level.}
}
\value{A survborrow_fit with target fit, optional historical fit, diagnostics, settings and metadata.}
\details{The historical_mean NEX strategy is an explicit generic configuration, not the fixed Fiocco configuration. There is no global MAP/weak mixture or thermodynamic integration. Passing diagnostics does not certify statistical validity.}
