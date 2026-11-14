# Independent base-R Gamma-Poisson formulas. Gamma parameters are shape and rate.
gamma_predictive_cdf<-function(y,mix,E){
 sapply(y,function(z)sum(mix[1,]*pnbinom(z,size=mix[2,],prob=mix[3,]/(mix[3,]+E))))
}
gamma_weight_reference<-function(y,mix,vague_shape,vague_rate,E,gamma){
 w<-seq(0,1,.01);Fm<-gamma_predictive_cdf(y,mix,E);Fv<-pnbinom(y,size=vague_shape,prob=vague_rate/(vague_rate+E))
 F<-outer(Fm,1-w)+outer(Fv,w);pp<-2*pmin(F,1-F)
 ix<-apply(pp>=gamma,1,function(x){i<-which(x);if(length(i))min(i)else NA_integer_})
 data.frame(y=y,w=ifelse(is.na(ix),1,w[ix]),ppp=ifelse(is.na(ix),NA_real_,pp[cbind(seq_along(y),ix)]))
}
gamma_robust_reference<-function(mix,w,a,b){cbind(rbind(w=(1-w)*mix[1,],a=mix[2,],b=mix[3,]),c(w,a,b))}
gamma_posterior_reference<-function(mix,r,E){
 lw<-log(mix[1,])+mix[2,]*log(mix[3,])-lgamma(mix[2,])+lgamma(mix[2,]+r)-(mix[2,]+r)*log(mix[3,]+E)
 ww<-exp(lw-max(lw));ww<-ww/sum(ww);rbind(w=ww,a=mix[2,]+r,b=mix[3,]+E)
}
gamma_mixture_quantile<-function(mix,p){
 hi<-max(qgamma(1-1e-10,mix[2,],rate=mix[3,]));uniroot(function(x)sum(mix[1,]*pgamma(x,mix[2,],rate=mix[3,]))-p,c(0,hi),tol=1e-11)$root
}
# Local corrected wrapper. Upstream package snapshots are never modified.
correct_gamma_prior<-function(map,w,vague){
 a<-as.matrix(vague)[2,1];b<-as.matrix(vague)[3,1]
 RBesT::robustify(map,weight=w,mean=a/b,n=b)
}
correct_gamma_weights<-function(map,vague,gamma,E,y){
 grid<-seq(0,1,.01)
 do.call(rbind,lapply(y,function(r){pp<-vapply(grid,function(w){p<-correct_gamma_prior(map,w,vague);F<-RBesT::pmix(RBesT::preddist(p,n=E),r);2*min(F,1-F)},0.);i<-which(pp>=gamma);data.frame(y=r,w=if(length(i))grid[min(i)]else 1,ppp=if(length(i))pp[min(i)]else NA_real_)}))
}
