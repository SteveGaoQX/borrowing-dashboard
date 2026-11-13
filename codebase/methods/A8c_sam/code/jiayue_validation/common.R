a<-commandArgs(FALSE);f<-sub('^--file=','',a[grepl('^--file=',a)]);code_root<-normalizePath(dirname(f));root<-normalizePath(file.path(code_root,'../..'));summary_root<-file.path(root,'runs/9');dir.create(summary_root,recursive=TRUE,showWarnings=FALSE)
lib<-Sys.getenv('SAM_VALIDATION_LIB',unset='');if(nzchar(lib)).libPaths(c(lib,.libPaths()))
suppressPackageStartupMessages({library(SAMprior);library(RBesT);library(jsonlite)})
if(as.character(packageVersion('SAMprior'))!='3.0.0')stop('This validation pins SAMprior 3.0.0')
if(as.character(packageVersion('RBesT'))!='1.12.0')warning('Reference used RBesT 1.12.0; inspect version differences')
put<-function(x,p)write_json(x,p,auto_unbox=TRUE,pretty=TRUE,digits=16)
run_map<-c('1_binary_weight'='1','2_binary_posterior'='2','3_MDS1_NOT_RUN'='3','4_binary_Table1'='4','5_continuous_Table2_case1'='5','5_continuous_Table2_case2'='6','5_continuous_Table2_case3'='7','6_continuous_engine'='8')
run_path<-function(k){n<-if(k%in%names(run_map))unname(run_map[k])else k;file.path(root,'runs',n)}
run_dir<-function(k){d<-run_path(k);dir.create(d,recursive=TRUE,showWarnings=FALSE);d}
