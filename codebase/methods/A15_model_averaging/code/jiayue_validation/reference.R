source(file.path(dirname(normalizePath(sub('^--file=','',grep('^--file=',commandArgs(FALSE),value=TRUE)[1]))),'helpers.R'))
data<-readRDS(file.path(out,'data_LOCAL.rds'))
component_mcse<-function(x)mcse_mean(matrix(x,ncol=4))
# New endpoint extensions use preregistered numerical thresholds below, not tuned to results.
# Binary thresholds are exactly those in runs/README.md; continuous/PWE use the same thresholds.
log_integral<-function(fun,bounds,rel=1e-10){peak<-optimize(function(x)-fun(x),bounds)$minimum;mx<-fun(peak);z<-integrate(Vectorize(function(x)exp(fun(x)-mx)),lower=bounds[1],upper=bounds[2],rel.tol=rel,subdivisions=3000)$value;log(z)+mx}
blogZ<-function(r,n,rel=1e-10){log_integral(function(b)r*b-n*log1p(exp(b))+dnorm(b,0,10,log=TRUE),c(-40,40),rel)}
cparts<-function(y,a,h,drop=NULL,rel=1e-10,moment=0){if(!is.null(drop))y<-y[-drop];N<-length(y)+a*length(h);S<-sum(y)+a*sum(h);SS<-sum(y^2)+a*sum(h^2)
 calc<-function(t){phi<-exp(t);A<-N/phi+.01;b<-S/phi;V<-1/A;mu<-b/A;logw<--N/2*log(2*pi*phi)-log(10)-.5*log(A)-.5*(SS/phi-b*b/A)+dnorm(phi,0,10,log=TRUE)+log(2)+t;list(lw=logw,mu=mu,V=V)}
 peak<-optimize(function(t)-calc(t)$lw,c(-8,6))$minimum;mx<-calc(peak)$lw
 ints<-function(m){integrate(Vectorize(function(t){z<-calc(t);exp(z$lw-mx)*switch(as.character(m),'0'=1,'1'=z$mu,'2'=z$mu^2+z$V)}),-12,8,rel.tol=rel,subdivisions=3000)$value}
 den<-ints(0);if(moment==0)log(den)+mx else ints(moment)/den}
pstats<-function(d){lo<-c(0,2,4);hi<-c(2,4,8);D<-vapply(1:3,function(j)sum(d$event*(d$time>lo[j]&d$time<=hi[j])),numeric(1));E<-vapply(1:3,function(j)sum(pmax(0,pmin(d$time,hi[j])-lo[j])),numeric(1));list(D=D,E=E)}
plogZ<-function(D,T,rel=1e-10){log_integral(function(t){l<-exp(t);D*t-T*l+dnorm(l,0,10,log=TRUE)+log(2)+t},c(-30,8),rel)}
exact<-list();moments<-list();checks<-list();weightrows<-list();ensemblerows<-list();llrows<-list();pointrows<-list();cdfrows<-list();o<-function(w,lpd)sum(log(as.vector(exp(lpd)%*%w)))
for(ep in names(data)){
 dl<-data[[ep]];n<-nrow(dl$current);lpd<-matrix(0,n,3);lpd2<-lpd;mu<-vv<-numeric(3);fits<-list();targets<-list()
 for(k in 1:3){a<-c(0,.5,1)[k];id<-paste0(ep,'_',if(a==0)'post'else paste0('pp',a));z<-readRDS(file.path(out,paste0(id,'_LOCAL.rds')));f<-z$fit;fits[[k]]<-f;ll<-as.matrix(f[,grep('^log_lik',names(f)),drop=FALSE]);stopifnot(ncol(ll)==n)
 if(ep=='binary'){
 y<-dl$current$y;h<-dl$historical$y;r<-sum(y)+a*sum(h);N<-length(y)+a*length(h)
 for(rel in c(1e-10,1e-8)){ref<-vapply(seq_len(n),function(i)blogZ(r,N,rel)-blogZ(r-y[i],N-1,rel),numeric(1));if(rel==1e-10)lpd[,k]<-ref else lpd2[,k]<-ref}
 # Independent posterior moments of the common response probability.
 Z<-blogZ(r,N);integ<-function(power)integrate(Vectorize(function(b)exp(r*b-N*log1p(exp(b))+dnorm(b,0,10,log=TRUE)-Z)*plogis(b)^power),-40,40,rel.tol=1e-10,subdivisions=3000)$value
 mu[k]<-integ(1);vv[k]<-integ(2)-mu[k]^2;targets[[k]]<-plogis(as.numeric(f[['(Intercept)']]))
 b<-as.numeric(f[['(Intercept)']]);reconstruct<-outer(b,y)-log1p(exp(b))
 }else if(ep=='continuous'){
 y<-dl$current$y;h<-dl$historical$y
 for(rel in c(1e-10,1e-8)){full<-cparts(y,a,h,rel=rel);ref<-vapply(seq_len(n),function(i)full-cparts(y,a,h,drop=i,rel=rel),numeric(1));if(rel==1e-10)lpd[,k]<-ref else lpd2[,k]<-ref}
 mu[k]<-cparts(y,a,h,moment=1);vv[k]<-cparts(y,a,h,moment=2)-mu[k]^2;targets[[k]]<-as.numeric(f[['(Intercept)']]);b<-targets[[k]];phi<-as.numeric(f[['dispersion']]);if(!length(phi))phi<-as.numeric(f[['dispersion[1]']]);reconstruct<-sapply(y,function(v)dnorm(v,b,sqrt(phi),log=TRUE))
 }else{
 ss<-pstats(dl$current);hs<-pstats(dl$historical);D<-ss$D+a*hs$D;T<-ss$E+a*hs$E
 for(rel in c(1e-10,1e-8)){full<-sum(mapply(function(d,t)plogZ(d,t,rel),D,T));ref<-vapply(seq_len(n),function(i){one<-pstats(dl$current[i,,drop=FALSE]);full-sum(mapply(function(d,t)plogZ(d,t,rel),D-one$D,T-one$E))},numeric(1));if(rel==1e-10)lpd[,k]<-ref else lpd2[,k]<-ref}
 dur<-c(2,2,1);mu[k]<-exp(sum(mapply(plogZ,D,T+dur))-sum(mapply(plogZ,D,T)));vv[k]<-exp(sum(mapply(plogZ,D,T+2*dur))-sum(mapply(plogZ,D,T)))-mu[k]^2
 haz<-sapply(1:3,function(j)as.numeric(f[[paste0('basehaz[',j,']')]]));targets[[k]]<-exp(-as.vector(haz%*%dur));reconstruct<-sapply(seq_len(n),function(i){one<-pstats(dl$current[i,,drop=FALSE]);as.vector(log(haz)%*%one$D-haz%*%one$E)})
 }
 llerr<-max(abs(ll-reconstruct));lltol<-5e-4;llrows[[length(llrows)+1]]<-list(fit_id=id,endpoint=ep,current_subjects=n,loglik_columns=ncol(ll),max_abs_reconstruction_error=llerr,tolerance=lltol,pass=llerr<lltol)
 moments[[length(moments)+1]]<-list(fit_id=id,endpoint=ep,quantity=switch(ep,binary='response_probability',continuous='response_mean',pwe='survival_at_5'),reference_mean=mu[k],reference_sd=sqrt(vv[k]),draw_mean=mean(targets[[k]]),draw_sd=sd(targets[[k]]),draw_mcse=component_mcse(targets[[k]]))
 }
 names(fits)<-c('post','pp05','pp1');colnames(lpd)<-names(fits);colnames(lpd2)<-names(fits)
 for(i in 1:n)for(k in 1:3)pointrows[[length(pointrows)+1]]<-list(endpoint=ep,subject=i,model=names(fits)[k],exact_logpredict=lpd[i,k],second_tolerance_logpredict=lpd2[i,k],stability=abs(lpd[i,k]-lpd2[i,k]))
 set.seed(20261019);st<-hdbayes::compute.ensemble.weights(fits,type='stacking');pb<-hdbayes::compute.ensemble.weights(fits,type='pseudobma');set.seed(20261019);plus<-hdbayes::compute.ensemble.weights(fits,type='pseudobma+')
 est<-vapply(pb$loo.list,function(l)l$estimates['elpd_loo','Estimate'],numeric(1));ex<-colSums(lpd);we<-exp(ex-max(ex));we<-we/sum(we);wse<-as.numeric(loo::stacking_weights(lpd));stackdiff<-abs(o(st$weights,lpd)-o(wse,lpd))
 for(k in 1:3){checks[[length(checks)+1]]<-list(endpoint=ep,check='elpd',model=names(fits)[k],reference=ex[k],actual=est[k],difference=est[k]-ex[k],tolerance=.05,pass=abs(est[k]-ex[k])<=.05);checks[[length(checks)+1]]<-list(endpoint=ep,check='pseudobma_weight',model=names(fits)[k],reference=we[k],actual=pb$weights[k],difference=pb$weights[k]-we[k],tolerance=.01,pass=abs(pb$weights[k]-we[k])<=.01)}
 checks[[length(checks)+1]]<-list(endpoint=ep,check='stacking_objective',model='ensemble',reference=o(wse,lpd),actual=o(st$weights,lpd),difference=o(st$weights,lpd)-o(wse,lpd),tolerance=.001,pass=stackdiff<=.001)
 for(method in c('stacking','pseudobma','pseudobma+')){
 w<-switch(method,stacking=st$weights,pseudobma=pb$weights,'pseudobma+'=plus$weights)
 for(k in 1:3)weightrows[[length(weightrows)+1]]<-list(endpoint=ep,method=method,model=names(fits)[k],weight=w[k],exact_pseudobma=if(method=='pseudobma')we[k]else NA,exact_stacking=if(method=='stacking')wse[k]else NA)
 mtx<-do.call(cbind,targets);set.seed(20261019);ens<-hdbayes::sample.ensemble(w,mtx);mixtmean<-sum(w*colMeans(mtx));mixvar<-sum(w*(colMeans(mtx^2)))-mixtmean^2
 # Conservative conditional-sampler MCSE bound allows shared-permutation dependence.
 # Conditional component sample means are without replacement; Cauchy-Schwarz bounds
 # their covariance. Count variance adds Var_w(component means)/N.
 se<-sqrt((sum(apply(mtx,2,var))+sum(w*(colMeans(mtx)-mixtmean)^2))/nrow(mtx));diff<-mean(ens)-mixtmean;indmean<-sum(w*mu);mcfit<-sum(w*vapply(targets,component_mcse,numeric(1)));tolerance<-3*mcfit+1e-7
 ensemblerows[[length(ensemblerows)+1]]<-list(endpoint=ep,method=method,quantity=switch(ep,binary='response_probability',continuous='response_mean',pwe='survival_at_5'),draws=length(ens),weighted_draw_mean=mixtmean,ensemble_mean=mean(ens),ensemble_sd=sd(ens),sampling_mcse_bound=se,sampling_difference=diff,sampling_tolerance=3*se,sampling_pass=abs(diff)<=3*se,independent_weighted_mean=indmean,weighted_fit_mcse=mcfit,reference_difference=mixtmean-indmean,reference_tolerance=tolerance,reference_pass=abs(mixtmean-indmean)<=tolerance)
 # Distributional check at the 10th, 50th and 90th percentiles of the empirical mixture.
 for(prob in c(.1,.5,.9)){
  Fmix<-function(q)sum(w*colMeans(mtx<=q));q<-uniroot(function(q)Fmix(q)-prob,range(mtx)+c(-1e-8,1e-8),tol=1e-10)$root
  ind<-mtx<=q;pm<-colMeans(ind);pred<-sum(w*pm);act<-mean(ens<=q)
  secdf<-sqrt((sum(apply(ind,2,var))+sum(w*(pm-pred)^2))/nrow(mtx))
  cdfrows[[length(cdfrows)+1]]<-list(endpoint=ep,method=method,probability=prob,threshold=q,expected_cdf=pred,ensemble_cdf=act,difference=act-pred,mcse_bound=secdf,tolerance=3*secdf,pass=abs(act-pred)<=3*secdf)
 }
 saveRDS(list(ensemble=ens,weights=w,component_targets=mtx),file.path(out,paste0(ep,'_',method,'_ensemble_LOCAL.rds')))
 }
 cat('ENDPOINT ',ep,' max elpd diff=',max(abs(est-ex)),' max pbma diff=',max(abs(pb$weights-we)),' stack obj diff=',stackdiff,'\n');flush.console()
 # Native predictive diagnostics are retained per model, independently of numerical checks.
 for(k in 1:3){pk<-loo::pareto_k_values(pb$loo.list[[k]]);checks[[length(checks)+1]]<-list(endpoint=ep,check='pareto_k',model=names(fits)[k],reference=NA,actual=max(pk),difference=NA,tolerance=.7,pass=all(pk<.7))}
}
write_rows(cdfrows,file.path(out,'ensemble_cdf_checks.csv'));write_rows(pointrows,file.path(out,'exact_loo.csv'));write_rows(moments,file.path(out,'reference_moments.csv'));write_rows(checks,file.path(out,'comparisons.csv'));write_rows(weightrows,file.path(out,'weights.csv'));write_rows(ensemblerows,file.path(out,'ensembles.csv'));write_rows(llrows,file.path(out,'loglik_checks.csv'))
cat('Reference checks complete\n')
