\name{run_survival_envelope}
\alias{run_survival_envelope}
\title{Read a standalone survival envelope and write JSON}
\description{Execute a configuration and write a survival-specific JSON result, including failed runs.}
\usage{
run_survival_envelope(envelope, dataset, out_path, save_fit = TRUE)
}
\arguments{
\item{envelope}{Envelope JSON path or parsed list.}
\item{dataset}{Dataset JSON path or parsed list. Relative CSV paths are resolved against the dataset file directory.}
\item{out_path}{Result JSON output path.}
\item{save_fit}{Also save the full fitted object as an RDS sidecar when fitting completes.}
}
\value{The result list, invisibly. Also writes the result JSON and completed-fit sidecars.}
\details{Execution status and MCMC diagnostic status are separate. The JSON contract and hashing are standalone development conventions, not the binary dashboard protocol.}
