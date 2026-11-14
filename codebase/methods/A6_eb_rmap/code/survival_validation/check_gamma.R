aa<-commandArgs(FALSE);task<-dirname(normalizePath(sub('^--file=','',aa[grepl('^--file=',aa)])))
.libPaths(c(file.path(dirname(task),'A4_T3_1/library'),.libPaths()));library(RBesT);library(dplyr);library(tibble);library(jsonlite)
source(file.path(task,'gamma_reference.R'));auth<-new.env();sys.source(file.path(task,'reference/EBrmap/R/EB_rMAP.R'),envir=auth)
map<-readRDS(file.path(task,'runs/example/map_hat.rds'));m<-as.matrix(map)
fixtures<-list()
for(g in c(.75,.85,.9,.95))fixtures[[paste0('vignette_',g)]]<-list(E=117.6,a=.38,b=1,g=g,y=0:51)
for(b in c(.5,2,12))for(E in c(1,30))fixtures[[paste0('rate',b,'_E',E)]]<-list(E=E,a=1,b=b,g=.75,y=0:50)
rows<-list();fixedrows<-list();defects<-list()
for(id in names(fixtures)){
 z<-fixtures[[id]];ob<-auth$EB_rMAP(map,mixgamma(c(1,z$a,z$b)),z$g,z$E,range(z$y))$wdt
 rr<-gamma_weight_reference(z$y,m,z$a,z$b,z$E,z$g)
 # The original rate!=1 implementation uses shape=a*b, rate=b.
 wrong<-gamma_weight_reference(z$y,m,z$a*z$b,z$b,z$E,z$g)
 out<-data.frame(case=id,y=z$y,shape=z$a,rate=z$b,E=z$E,authors_weight=ob$w_eb,intended_weight=rr$w,implementation_reference_weight=wrong$w,authors_ppp=ob$ppp_eb,implementation_reference_ppp=wrong$ppp)
 out$implementation_weight_pass<-abs(ob$w_eb-wrong$w)<1e-12;out$implementation_ppp_pass<-ifelse(is.na(wrong$ppp),is.na(ob$ppp_eb),abs(ob$ppp_eb-wrong$ppp)<1e-10)
 rows[[id]]<-out
 fixed<-correct_gamma_weights(map,mixgamma(c(1,z$a,z$b)),z$g,z$E,z$y)
 fixedrows[[id]]<-data.frame(case=id,y=z$y,corrected_weight=fixed$w,intended_weight=rr$w,weight_pass=abs(fixed$w-rr$w)<1e-12,ppp_pass=ifelse(is.na(rr$ppp),is.na(fixed$ppp),abs(fixed$ppp-rr$ppp)<1e-10))
 defects[[id]]<-data.frame(case=id,rate=z$b,max_weight_error=max(abs(ob$w_eb-rr$w)),different_rows=sum(abs(ob$w_eb-rr$w)>1e-12))
}
rows<-do.call(rbind,rows);fixedrows<-do.call(rbind,fixedrows);defects<-do.call(rbind,defects)
write.csv(rows,file.path(task,'results/original_gamma_grid_checks.csv'),row.names=FALSE);write.csv(fixedrows,file.path(task,'results/corrected_gamma_grid_checks.csv'),row.names=FALSE);write.csv(defects,file.path(task,'results/gamma_rate_defect.csv'),row.names=FALSE)
stopifnot(all(rows$implementation_weight_pass),all(rows$implementation_ppp_pass),all(fixedrows$weight_pass),all(fixedrows$ppp_pass),all(defects$max_weight_error[defects$rate==1]==0),any(defects$max_weight_error[defects$rate!=1]>0))
# Verify Gamma shape1/rate2 example explicitly.
v<-mixgamma(c(1,1,2));bad<-robustify(map,weight=1,mean=1,n=2);good<-correct_gamma_prior(map,1,v)
write_json(list(intended=list(shape=1,rate=2,mean=.5),original_last_component=as.matrix(bad)[,ncol(bad)],corrected_last_component=as.matrix(good)[,ncol(good)]),file.path(task,'results/shape_rate_counterexample.json'),auto_unbox=TRUE,pretty=TRUE)
# Posterior means, SDs, tight CDF quantiles and success probabilities.
pr<-list();defaultq<-list()
for(b in c(1,2))for(w in c(0,.49,1))for(r in c(0,32,60)){
 prior<-correct_gamma_prior(map,w,mixgamma(c(1,.38,b)));po<-postmix(prior,n=117.6,m=r/117.6)
 ref<-gamma_posterior_reference(gamma_robust_reference(m,w,.38,b),r,117.6)
 mu<-sum(ref[1,]*ref[2,]/ref[3,]);sd<-sqrt(sum(ref[1,]*(ref[2,]/ref[3,]^2+(ref[2,]/ref[3,])^2))-mu^2)
 qr<-vapply(c(.025,.5,.975),function(p)gamma_mixture_quantile(ref,p),0.)
 hi<-max(qgamma(1-1e-10,ref[2,],rate=ref[3,]));qfine<-vapply(c(.025,.5,.975),function(p)uniroot(function(x)pmix(po,x)-p,c(0,hi),tol=1e-11)$root,0.)
 actual<-c(summary(po)['mean'],summary(po)['sd'],qfine,pmix(po,.5));reference<-c(mu,sd,qr,sum(ref[1,]*pgamma(.5,ref[2,],rate=ref[3,])))
 pr[[length(pr)+1]]<-data.frame(rate=b,weight=w,events=r,metric=c('mean','sd','q025','median','q975','P_hazard_lt_0.5'),actual=as.numeric(actual),reference=reference,pass=abs(actual-reference)<1e-9)
 qdef<-qmix(po,c(.025,.5,.975));defaultq[[length(defaultq)+1]]<-data.frame(rate=b,weight=w,events=r,p=c(.025,.5,.975),default_qmix=qdef,reference=qr,tolerance=.Machine$double.eps^.25,pass=abs(qdef-qr)<.Machine$double.eps^.25)
}
pr<-do.call(rbind,pr);defaultq<-do.call(rbind,defaultq);write.csv(pr,file.path(task,'results/posterior_checks.csv'),row.names=FALSE);write.csv(defaultq,file.path(task,'results/default_quantile_checks.csv'),row.names=FALSE);stopifnot(all(pr$pass),all(defaultq$pass))
# Corrected wrapper preserves time units. Year -> month: E*=12, Gamma rate*=12, hazard/=12.
u<-list()
for(r in c(0,32,60))for(w in c(0,.49,1)){
 year<-gamma_posterior_reference(gamma_robust_reference(m,w,.38,1),r,117.6)
 mm<-m;mm[3,]<-mm[3,]*12
 month<-gamma_posterior_reference(gamma_robust_reference(mm,w,.38,12),r,117.6*12)
 vy<-c(mean=sum(year[1,]*year[2,]/year[3,]),median=gamma_mixture_quantile(year,.5),survival=sum(year[1,]*(year[3,]/(year[3,]+1.5))^year[2,]))
 vm<-c(mean=12*sum(month[1,]*month[2,]/month[3,]),median=12*gamma_mixture_quantile(month,.5),survival=sum(month[1,]*(month[3,]/(month[3,]+18))^month[2,]))
 u[[length(u)+1]]<-data.frame(events=r,weight=w,metric=names(vy),year_value=vy,converted_month_value=vm,pass=abs(vy-vm)<1e-9)
}
u<-do.call(rbind,u);write.csv(u,file.path(task,'results/unit_checks.csv'),row.names=FALSE);stopifnot(all(u$pass))
cat(nrow(rows),'original implementation grid rows;',nrow(fixedrows),'corrected wrapper grid rows;',nrow(pr),'posterior checks PASS\n')
