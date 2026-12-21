# Usage: Rscript check.R REPOSITORY_ROOT EMPTY_OUTPUT_DIRECTORY
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 2)
repo <- normalizePath(args[1]); out <- args[2]
if (dir.exists(out) && length(list.files(out))) stop('Output must be empty')
dir.create(out, recursive = TRUE, showWarnings = FALSE)
Sys.setenv(BORROWENGINES_ROOT = file.path(repo, 'engines'))
for (f in sort(list.files(file.path(repo, 'engines/R'), full.names = TRUE, pattern = '\\.R$'))) source(f)
grid <- read.csv(file.path(repo, 'codebase/methods/A3a_eb_pp/code/jiayue_continuous_validation/conflict_grid.csv'))
stopifnot(nrow(grid) == 81, all(is.finite(grid$reference)))
make_data <- function(row) list(schema_version='0.1', dataset_id='a3a_grid', design=list(arms=2L), endpoint = list(type = 'continuous'),
 current = list(control = list(n = 50L, mean = row$current_mean, sd = row$current_se * sqrt(50)),
                treatment = list(n = 50L, mean = 1, sd = 1)),
 historical = list(list(study_id = 'H1', arm = 'control', n = 10L, mean = row$historical_mean, sd = row$historical_se * sqrt(10))))
env <- list(config = list(config_id = 'eb_normal', method_id = 'EB_PP', params = list(engine = 'analytic', initial_prior = 'flat')),
 estimand = list(treatment_prior = list(dist = 'normal', mean = 0, sd = 10), control_vague_prior = list(dist = 'normal', mean = 0, sd = 1000)),
 execution = list(seed = 20261019L, n_draws = 0L, credible_level = .95), decision_rules = list())
rows <- lapply(seq_len(nrow(grid)), function(i) {
 d <- make_data(grid[i,]); start <- proc.time()[3]
 result <- run_configuration(env, d)
 if (!identical(result$status, 'ok')) stop(result$error)
 fit <- result$borrowing$weight$value
 # Frozen, previously reviewed reference column, not a call back to the implementation.
 error <- abs(fit - grid$reference[i])
 stopifnot(is.finite(fit), fit > 0, fit <= 1, error <= 1e-12,
           result$engine[['function']] == 'engine_eb_pp_normal')
 h <- grid$historical_mean[i]; c <- grid$current_mean[i]; vh <- grid$historical_se[i]^2; vc <- grid$current_se[i]^2
 ref_delta <- grid$reference[i]
 log_kernel <- function(x) -.5*((x-c)^2/vc + ref_delta*(x-h)^2/vh)
 center <- result$estimates$mean_control$mean
 kernel <- function(z) exp(log_kernel(center+z)-log_kernel(center))
 den <- integrate(kernel,-Inf,Inf,rel.tol=1e-10)$value
 mz <- integrate(function(z)z*kernel(z),-Inf,Inf,rel.tol=1e-10)$value/den
 variance <- integrate(function(z)(z-mz)^2*kernel(z),-Inf,Inf,rel.tol=1e-10)$value/den
 mean_error <- abs(center-(center+mz)); variance_error <- abs(result$estimates$mean_control$sd^2-variance)
 stopifnot(mean_error < 1e-9, variance_error < 1e-9,
           abs(result$borrowing$comparison$borrowed_fraction-fit)<1e-12)
 data.frame(current_mean=c,reference_delta=grid$reference[i],platform_delta=fit,absolute_error=error,
  tolerance=1e-12,pass=error<=1e-12,posterior_mean=center,posterior_sd=result$estimates$mean_control$sd,
  integrated_mean_error=mean_error,integrated_variance_error=variance_error,
  previous_package_class=grid$classification[i],elapsed_seconds=proc.time()[3]-start)
})
results <- do.call(rbind, rows)
# Save the final table after all assertions pass.

reject <- function(expr) stopifnot(inherits(tryCatch(force(expr),error=function(e)e),'error'))
for (se in c(0,-1,NA,Inf)) reject(eb_pp_normal_closed_form(.4,0,se,sqrt(.02)))
reject(eb_pp_normal_closed_form(c(.4,.5),0,sqrt(.1),sqrt(.02)))
reject(eb_pp_normal_closed_form(.4,NA,sqrt(.1),sqrt(.02)))
d <- make_data(grid[1,]); d$historical <- c(d$historical,d$historical)
d$historical[[2]]$study_id <- 'H2'
stopifnot(validate_dataset(d)$ok)
# two identical studies: Gravestock & Held (2019) Pooled, the same as one study with the SE divided by sqrt(2)
pooled <- run_configuration(env,d); one <- run_configuration(env,make_data(grid[1,]))
stopifnot(pooled$status=='ok', grepl('Pooled', pooled$borrowing$prior_description, fixed=TRUE),
          isTRUE(all.equal(pooled$borrowing$conflict_diagnostics$historical_se, one$borrowing$conflict_diagnostics$historical_se/sqrt(2), tolerance=1e-12)))
d$historical <- list();stopifnot(run_configuration(env,d)$status=='failed')
bad <- env;bad$config$params$initial_prior <- 'normal';stopifnot(run_configuration(bad,make_data(grid[1,]))$status=='failed')
stopifnot(eb_pp_normal_closed_form(.4,.4,sqrt(.1),sqrt(.02))$delta==1)
a <- eb_pp_normal_closed_form(.4,2.4,sqrt(.1),sqrt(.02))
b <- eb_pp_normal_closed_form(4,24,sqrt(.1)*10,sqrt(.02)*10)
stopifnot(abs(a$delta-b$delta)<1e-12,abs(a$mean*10-b$mean)<1e-12)
d <- make_data(grid[81,]);before <- run_configuration(env,d);d$current$treatment$mean <- 100
after <- run_configuration(env,d)
stopifnot(identical(before$borrowing$weight,after$borrowing$weight),identical(before$estimates$mean_control,after$estimates$mean_control))
write.csv(results,file.path(out,'grid_results.csv'),row.names=FALSE)
jsonlite::write_json(list(R=R.version.string,platform=R.version$platform,grid_calls=nrow(results),
 maximum_delta_error=max(results$absolute_error),maximum_integrated_mean_error=max(results$integrated_mean_error),
 maximum_integrated_variance_error=max(results$integrated_variance_error),guard_checks='passed'),file.path(out,'results_summary.json'),pretty=TRUE,auto_unbox=TRUE,digits=16)
cat('PASS: 81 dispatcher grid checks; 81 posterior integration checks; input/scope guards and invariance checks.\n')
print(max(results$absolute_error))
