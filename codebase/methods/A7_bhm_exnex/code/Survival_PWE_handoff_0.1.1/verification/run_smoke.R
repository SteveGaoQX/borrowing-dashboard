# From the handoff root: Rscript --vanilla verification/run_smoke.R
suppressPackageStartupMessages(library(survborrowpaper))
stopifnot(as.character(packageVersion('survborrowpaper'))=='0.1.1')
d <- file.path('verification','smoke')
for(m in c('map','rmap','strat')) {
 cat('Running',m,'\n')
 z <- run_survival_envelope(file.path(d,paste0('envelope_',m,'.json')),
 file.path(d,'dataset.json'),file.path(d,if(m=='map') 'smoke_result.json' else paste0('smoke_',m,'.result.json')))
 stopifnot(z$status=='ok')
}
bad <- jsonlite::fromJSON(file.path(d,'envelope_map.json'))
bad$config$method_id <- 'UNSUPPORTED'
failure <- run_survival_envelope(bad,file.path(d,'dataset.json'),file.path(d,'expected_failed_result.json'))
stopifnot(failure$status=='failed')
capture.output(sessionInfo(),file=file.path(d,'sessionInfo.txt'))
cat('Three successful computations and expected error handling completed.\n')
