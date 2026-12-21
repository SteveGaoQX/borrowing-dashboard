aa<-commandArgs(FALSE);ff<-sub('^--file=','',grep('^--file=',aa,value=TRUE)[1]);script_dir<-dirname(normalizePath(ff))
args<-commandArgs(trailingOnly=TRUE);if(length(args)!=1L)stop('Supply an empty output directory outside the checkout.')
out<-path.expand(args[1]);dir.create(out,recursive=TRUE,showWarnings=FALSE);out<-normalizePath(out)
suppressPackageStartupMessages({library(hdbayes);library(posterior);library(cmdstanr);library(jsonlite);library(survival)})
stopifnot(as.character(packageVersion('hdbayes'))=='0.2.0',as.character(cmdstanr::cmdstan_version())=='2.40.0')
write_rows<-function(rows,path){keys<-unique(unlist(lapply(rows,names)));tab<-do.call(rbind,lapply(rows,function(r){v<-setNames(as.list(rep(NA,length(keys))),keys);v[names(r)]<-r;as.data.frame(v,check.names=FALSE)}));write.csv(tab,path,row.names=FALSE,na='');tab}
