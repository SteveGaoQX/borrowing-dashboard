\name{run_fiocco_package}
\alias{run_fiocco_package}
\title{Run Fiocco annual survival comparison through the public API}
\description{Fit MAP, paper EXNEX and STRAT using the same public interface as new data. Save direct intervals and legacy Combined reporting endpoints separately.}
\usage{run_fiocco_package(output_dir = "Fiocco_package_results",
  control = list(n_chains = 3L, n_adapt = 1000L, n_burnin = 8000L,
    n_iter = 8000L, thin = 1L))}
\arguments{
\item{output_dir}{A new empty directory for results.}
\item{control}{MCMC settings. Defaults match the earlier JAGS reproduction iteration counts.}}
\value{Invisibly, a list of fits, comparison, detailed audit, input, settings, diagnostic_status and notes. CSV and RDS files are also saved.}
\details{Combined reporting endpoints are not established equal-tail posterior intervals and the author's reporting algorithm remains unresolved. Only the annual survival rows are compared, not median survival or ENE.}
