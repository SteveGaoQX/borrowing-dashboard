#!/usr/bin/env Rscript
# Standalone CLI; does not invoke or change the teacher's dashboard.
suppressPackageStartupMessages(library(survborrowpaper))
a<-commandArgs(trailingOnly=TRUE)
arg<-function(flag){i<-match(flag,a);if(is.na(i)||i==length(a))stop('Required: ',flag);a[i+1]}
z<-run_survival_envelope(arg('--envelope'),arg('--data'),arg('--out'))
cat(z$config_id,z$status,'\n')
quit(status=if(z$status=='ok')0L else 3L)
