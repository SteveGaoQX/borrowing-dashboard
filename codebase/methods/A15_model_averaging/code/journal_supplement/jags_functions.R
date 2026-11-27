# load all libraries needed (including for other scripts)
library(stringr)
library(rjags)
library(pkgcond)
library(data.table)
library(readxl)
library(ggplot2)
library(RBesT)


compute_posterior <- function(model_path, params, data, n.chains = 2, n.iter = 10000,
                              return_samples = F, return_all = F, default_params = NULL,
			      inits = NULL) {
  # Given a JAGS model script and data, do MCMC for the posterior and return requested output.
  # 
  # ARGUMETNS:
  #     model_path: filepath of the JAGS code for the model to get the posterior of, character vector of length 1
  #     params: character vector of parameter names to track MCMC samples for
  #     data: list of data values to pass to the jags model
  #     n.chains: number of chains to run, integer
  #     n.iter: number of iterations per chain (after JAGS warmup)
  #     return_samples: whether or not MCMC draws should be returned (T/F)
  #     return_all: whether or not MCMC for all parameters should be returned (T?F)
  #     default_params: character vector of parameter names to return (in addition to response rates) if return_all == F
  #     inits: optional initial parameter values to pass to jags.model
  #
  # Returns:
  #     List containing the summarized posterior distribution, and optionally MCMC draws of some or all parameters.
  
  # specify model
  model <- suppress_warnings(jags.model(file = model_path, data = data, n.chains = n.chains, 
					inits = inits),
                             "Unused variable")
  
  # do MCMC
  samples <- coda.samples(model, params, n.iter = n.iter, n.adapt = 2000)
  
  # summarize MCMC output as desired
  output <- list()
  output$summary <- summary(samples)
      # compute summary here so this function is where all the slow stuff happens
  
  parameter_names <- colnames(samples[[1]])
  output$psi_ids <-  grep("psi\\[", parameter_names)
      # vector of which variables in $summary and $samples are for the psi's
  
  if (return_samples) {
    output$samples <- do.call(rbind, samples)  # combine chains

    new_psi_id <- tail(output$psi_ids, 1)
    default_ids <- match(default_params, parameter_names)
    output$psi_samples <- output$samples[, c(new_psi_id)]  # for easier acccessing

    if(!return_all) {
      # if returning some but not all parameters, take the default ones and the new psi
      default_ids <- match(default_params, parameter_names)
      output$samples <- output$samples[, c(new_psi_id, default_ids)]
    }
  }

  # return output
  output
}
