source(file.path(dirname(normalizePath(sub('^--file=','',grep('^--file=',commandArgs(),value=TRUE)[1]))),'common.R'))
calc<-function(r,n,m,s,tol){
 lp<-function(z)dbinom(r,n,plogis(z),log=TRUE)+dnorm(z,m,s,log=TRUE)
 mode<-optimize(function(z)-lp(z),c(-30,30))$minimum;c0<-lp(mode);f<-function(z)exp(lp(z)-c0)
 integ<-function(fn,lo=-45,hi=45){cuts<-sort(unique(c(lo,hi,if(mode>lo&&mode<hi)mode)));sum(vapply(seq_len(length(cuts)-1),function(i)integrate(fn,cuts[i],cuts[i+1],rel.tol=tol,abs.tol=tol,subdivisions=1000)$value,0.))}
 Z<-integ(f);mn<-integ(function(z)plogis(z)*f(z))/Z;v<-integ(function(z)plogis(z)^2*f(z))/Z-mn^2
 q<-vapply(c(.025,.5,.975),function(pr)plogis(uniroot(function(z)integ(f,hi=z)/Z-pr,c(-35,35),tol=tol)$root),0.)
 c(mean=mn,sd=sqrt(v),q025=q[1],median=q[2],q975=q[3])
}
ref<-fromJSON(file.path(root,'reference/paper_reference.json'));rows<-list()
for(case in c('original','nugget'))for(j in 1:10){r<-ref$cases[[case]]$r[j];n<-ref$n[j];a<-calc(r,n,-1.734,.128^(-.5),1e-12);b<-calc(r,n,-1.734,.128^(-.5),1e-10);rows[[length(rows)+1]]<-data.frame(case=case,stratum=j,r=r,n=n,t(a),numerical_change=max(abs(a-b)))}
for(j in 1:4){r<-c(20,15,25,13)[j];n<-c(80,60,90,30)[j];a<-calc(r,n,qlogis(.3),2,1e-12);b<-calc(r,n,qlogis(.3),2,1e-10);rows[[length(rows)+1]]<-data.frame(case='limit_NEX',stratum=j,r=r,n=n,t(a),numerical_change=max(abs(a-b)))}
r<-do.call(rbind,rows);write.csv(r,file.path(root,'results/independent_logit_normal_reference.csv'),row.names=FALSE);stopifnot(max(r$numerical_change)<1e-8);cat('24 independent logit-normal posterior references converged within 1e-8\n')
