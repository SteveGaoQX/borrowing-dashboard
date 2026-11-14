args<-commandArgs(FALSE);f<-normalizePath(sub('^--file=','',args[grepl('^--file=',args)]));method<-normalizePath(file.path(dirname(f),'../..'));m<-file.path(method,'code/survival_validation')
py<-Sys.which('python3');if(!nzchar(py))stop('Python3 is required for the evidence audit')
unzip(file.path(m,'runtime_evidence.zip'),exdir=m)
run<-function(exe,script,extra=character()){status<-system2(exe,c(shQuote(script),extra));if(status!=0)stop('Failed: ',basename(script))}
run(py,file.path(m,'paper_comparison/compare_table4.py'));run(py,file.path(m,'paper_comparison/assess_table4.py'))
run(py,file.path(m,'verify.py'))
if('--replay'%in%commandArgs(TRUE)){
 rs<-file.path(R.home('bin'),'Rscript');run(rs,file.path(m,'check_gamma.R'));run(rs,file.path(m,'check_vignette.R'));run(rs,file.path(m,'check_simulation.R'),'--final')
}
cat('A6 survival/Table4 audit complete. Table6 and Rockfish are not certified by this run.\n')
