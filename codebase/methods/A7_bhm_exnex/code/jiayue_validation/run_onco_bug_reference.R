source(file.path(dirname(normalizePath(sub('^--file=','',grep('^--file=',commandArgs(),value=TRUE)[1]))),'common.R'))
onco_fit(c(20,15,25,13),c(80,60,90,30),.2,0,2,.5,qlogis(.3),2,file.path(root,'runs/exnexstan/OncoBayes2_p0.2'),seed=20261113,iter=30000)
