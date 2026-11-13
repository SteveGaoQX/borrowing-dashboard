source(file.path(dirname(normalizePath(sub('^--file=','',grep('^--file=',commandArgs(),value=TRUE)[1]))),'common.R'))
rows<-list();add<-function(endpoint,scenario,quantity,actual,expected,tol){rows[[length(rows)+1]]<<-data.frame(endpoint=endpoint,scenario=scenario,quantity=quantity,actual=actual,expected=expected,difference=actual-expected,tolerance=tol,pass=abs(actual-expected)<=tol)}
# Independent finite sum for P(Beta(at,bt)>Beta(ac,bc)); all shape parameters are positive integers.
betaprob<-function(at,bt,ac,bc){i<-0:(at-1);sum(exp(lbeta(ac+i,bt+bc)-log(bt+i)-lbeta(1+i,bt)-lbeta(ac,bc)))}
binpars<-function(x){lr<-max(dbinom(x,150,121/302+.1,log=TRUE),dbinom(x,150,121/302-.1,log=TRUE))-dbinom(x,150,121/302,log=TRUE);w<-plogis(-lr);a<-c(121,1);b<-c(181,1);lw<-log(c(w,1-w))+lbeta(a+x,b+150-x)-lbeta(a,b);pw<-exp(lw-max(lw));list(w=pw/sum(pw),a=a+x,b=b+150-x)}
binpost<-function(xt,pc)sum(pc$w*vapply(1:2,function(j)betaprob(xt+1,301-xt,pc$a[j],pc$b[j]),numeric(1)))
d<-run_path('4_binary_Table1');cut<-readRDS(file.path(d,'calibration_SAM.rds'))$cutoff;threshold<-integer(151)
for(x in 0:150){pc<-binpars(x);lo<- -1;hi<-301;while(hi-lo>1){mid<-floor((hi+lo)/2);if(binpost(mid,pc)>cut)hi<-mid else lo<-mid};threshold[x+1]<-hi}
write.csv(data.frame(x=0:150,min_success_x_t=threshold),file.path(d,'independent_decision_boundaries.csv'),row.names=FALSE)
pr<-read.csv(file.path(code_root,'reference/paper_table1_case1.csv'));act<-read.csv(file.path(d,'OC_SAM.csv'))
for(i in 1:8){oc<-sum(dbinom(0:150,150,pr$theta[i])*pbinom(threshold-1,300,pr$theta_t[i],lower.tail=FALSE));add('binary',pr$scenario[i],'analytic_OC',act$reject_prob[i],oc,1e-8)}
if(file.exists(file.path(d,'seeded_simulation.csv'))){a<-read.csv(file.path(d,'seeded_simulation.csv'));unique_pairs<-unique(a[,c('x','x_t')]);b<-vapply(seq_len(nrow(unique_pairs)),function(i)binpost(unique_pairs$x_t[i],binpars(unique_pairs$x[i])),numeric(1));matchid<-match(paste(a$x,a$x_t),paste(unique_pairs$x,unique_pairs$x_t));add('binary','all2000x8','maximum_per_trial_probability_error',max(abs(a$post_prob-b[matchid])),0,1e-8)}
# Independent conjugate normal mixture. Return components for current control only.
normpars<-function(y,n,nh,delta){pv<-c(9/nh,9);likv<-9/n;w<-plogis(n*(delta^2-2*delta*abs(y))/18);lw<-log(c(w,1-w))+dnorm(y,0,sqrt(pv+likv),log=TRUE);pw<-exp(lw-max(lw));v<-1/(1/pv+1/likv);list(w=pw/sum(pw),m=v*y/likv,v=v)}
normpost<-function(yt,pc,nt){vt<-1/(1/9+nt/9);mt<-vt*nt*yt/9;sum(pc$w*pnorm((mt-pc$m)/sqrt(vt+pc$v)))}
pr<-read.csv(file.path(code_root,'reference/paper_table2.csv'))
for(k in 1:3){cat('INDEPENDENT continuous case',k,'\n');flush.console();d<-run_path(paste0('5_continuous_Table2_case',k));cut<-readRDS(file.path(d,'calibration_SAM.rds'))$cutoff;n<-c(175,30,12)[k];nt<-2*n;nh<-c(350,60,30)[k];delta<-c(.6,1.5,2.4)[k];p<-pr[pr$case==k,];act<-read.csv(file.path(d,'OC_SAM.csv'))
for(i in 1:8){ff<-Vectorize(function(z){y<-p$theta[i]+3/sqrt(n)*z;pc<-normpars(y,n,nh,delta);bound<-uniroot(function(yt)normpost(yt,pc,nt)-cut,c(-100,100),tol=1e-10)$root;dnorm(z)*pnorm(bound,p$theta_t[i],3/sqrt(nt),lower.tail=FALSE)});split<-sort(unique(c(-9,9,max(-9,min(9,-p$theta[i]/(3/sqrt(n)))))));oc<-sum(vapply(seq_len(length(split)-1),function(j)integrate(ff,split[j],split[j+1],rel.tol=1e-8,abs.tol=1e-10,subdivisions=500)$value,numeric(1)));add('continuous',p$scenario[i],'analytic_OC',act$reject_prob[i],oc,2e-6)}
if(file.exists(file.path(d,'seeded_simulation.csv'))){a<-read.csv(file.path(d,'seeded_simulation.csv'));bb<-vapply(seq_len(nrow(a)),function(i)normpost(a$ybar_t[i],normpars(a$ybar[i],n,nh,delta),nt),numeric(1));add('continuous',paste0('case',k,'all2000x8'),'maximum_per_trial_probability_error',max(abs(a$post_prob-bb)),0,1e-10)}
}
r<-do.call(rbind,rows);write.csv(r,file.path(summary_root,'independent_checks.csv'),row.names=FALSE);print(r);stopifnot(all(r$pass))
