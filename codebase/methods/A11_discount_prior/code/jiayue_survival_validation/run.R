# Installed bayesDP survival validation; model/priors are not modified.
args<-commandArgs(trailingOnly=TRUE)
if(length(args)!=1)stop('Usage: Rscript run.R <empty-output-directory>')
out<-args[1];dir.create(out,recursive=TRUE,showWarnings=FALSE)
if(length(list.files(out,all.files=TRUE,no..=TRUE)))stop('Output must be empty')
library(bayesDP)
stopifnot(as.character(packageVersion('bayesDP'))=='1.3.8')
d<-data.frame(time=c(.4,.8,1.2,1.8,2.4,2.8,3.5,4.2,4.8,5.5,6.2,7),status=c(1,0,1,1,0,1,0,1,1,0,1,0))
h<-data.frame(time=c(.3,.9,1.1,1.7,2.2,2.9,3.2,3.8,4.5,5.2,6.4,7.5),status=c(0,1,1,0,1,0,1,1,0,1,0,1))
input<-rbind(data.frame(cohort='current',id=seq_len(nrow(d)),d),data.frame(cohort='historical',id=seq_len(nrow(h)),h));write.csv(input,file.path(out,'input.csv'),row.names=FALSE)
# Independent subject-level sufficient statistics: intervals (0,2], (2,4], (4,Inf).
lower<-c(0,2,4);upper<-c(2,4,Inf)
stats<-do.call(rbind,lapply(seq_len(3),function(j)data.frame(interval=j,start=lower[j],end=upper[j],current_events=sum(d$status*(d$time>lower[j]&d$time<=upper[j])),current_exposure=sum(pmax(0,pmin(d$time,upper[j])-lower[j])),historical_events=sum(h$status*(h$time>lower[j]&h$time<=upper[j])),historical_exposure=sum(pmax(0,pmin(h$time,upper[j])-lower[j])))))
write.csv(stats,file.path(out,'sufficient_statistics.csv'),row.names=FALSE)
seed<-20261116L;n<-2000000L;alpha<-.4;a0<-.1;b0<-.1
set.seed(seed);started<-proc.time()[3]
f<-bayesDP::bdpsurvival(Surv(time,status)~1,data=d,data0=h,breaks=c(2,4),surv_time=5,method='fixed',discount_function='weibull',fix_alpha=TRUE,alpha_max=alpha,a0=a0,b0=b0,number_mcmc=n)
elapsed<-proc.time()[3]-started
# Ensure native data splitting agrees with independent arithmetic.
for(co in c('S_t','S0_t')){
 z<-f$args1[[co]];for(j in 1:3){q<-z[z$interval==levels(z$interval)[j],];prefix<-if(co=='S_t')'current' else 'historical';stopifnot(sum(q$status)==stats[[paste0(prefix,'_events')]][j],abs(sum(q$exposure)-stats[[paste0(prefix,'_exposure')]][j])<1e-12)}
}
stopifnot(identical(as.numeric(f$posterior_treatment$alpha_discount),alpha))
x<-f$posterior_treatment$posterior_hazard
rows<-list();k<-0
for(j in 1:3){
 # Native code powers the historical posterior, including its initial prior.
 for(ref in 'native_historical_posterior'){
 extra<-alpha
 shape<-(1+extra)*a0+stats$current_events[j]+alpha*stats$historical_events[j]
 rate<-(1+extra)*b0+stats$current_exposure[j]+alpha*stats$historical_exposure[j]
 expected<-c(mean=shape/rate+1e-12,sd=sqrt(shape)/rate)
 v<-x[,j];s<-sd(v);actual<-c(mean=mean(v),sd=s)
 # IID Gamma draws: exact fourth central moment for SD delta-method MCSE.
 mcse<-c(mean=sqrt(shape)/rate/sqrt(n),sd=sqrt((3+6/shape-1)*(shape/rate^2)/(4*n)))
 for(q in c('mean','sd')){k<-k+1;rows[[k]]<-data.frame(fit_id='survival_fixed_alpha',reference=ref,interval=j,quantity=q,shape=shape,rate=rate,expected=expected[q],actual=actual[q],mcse=mcse[q],difference=actual[q]-expected[q],tolerance=3*mcse[q],pass=abs(actual[q]-expected[q])<=3*mcse[q])}
 }
}
checks<-do.call(rbind,rows);rownames(checks)<-NULL;write.csv(checks,file.path(out,'comparisons.csv'),row.names=FALSE)
# Exact survival mean from independent Gamma Laplace transforms.
t<-c(2,2,1);sh<-(1+alpha)*a0+stats$current_events+alpha*stats$historical_events;ra<-(1+alpha)*b0+stats$current_exposure+alpha*stats$historical_exposure
es<-prod((ra/(ra+t))^sh)*exp(-1e-12*sum(t));s2<-prod((ra/(ra+2*t))^sh)*exp(-2e-12*sum(t));sv<-as.numeric(f$posterior_treatment$posterior_survival)
stopifnot(max(abs(sv-exp(-as.vector(x%*%t))))<1e-12)
write.csv(data.frame(fit_id='survival_fixed_alpha',time=5,expected_mean=es,actual_mean=mean(sv),mcse=sqrt((s2-es^2)/n),tolerance=3*sqrt((s2-es^2)/n),pass=abs(mean(sv)-es)<=3*sqrt((s2-es^2)/n)),file.path(out,'survival_comparison.csv'),row.names=FALSE)
write.csv(data.frame(fit_id='survival_fixed_alpha',seed=seed,draws=n,method='fixed',discount_function='weibull',fix_alpha=TRUE,alpha=alpha,a0=a0,b0=b0,breaks='2;4',surv_time=5,elapsed_seconds=elapsed,execution='installed bayesDP 1.3.8; native namespace call'),file.path(out,'fits.csv'),row.names=FALSE)
# No logs or raw posterior draws are written by the compact runner.
print(checks[,c('reference','interval','quantity','difference','tolerance','pass')])
stopifnot(all(checks$pass[checks$reference=='native_historical_posterior']))
