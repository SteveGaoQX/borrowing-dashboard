aa<-commandArgs(FALSE);task<-dirname(normalizePath(sub('^--file=','',aa[grepl('^--file=',aa)])))
.libPaths(c(file.path(dirname(task),'A4_T3_1/library'),.libPaths()));library(jsonlite);source(file.path(task,'gamma_reference.R'))
final<-'--final'%in%commandArgs(TRUE);prefix<-if(final)'final_'else''
x<-read.csv(file.path(task,if(final)'results/TTE_replicate_results_final.csv'else'results/TTE_replicate_results.csv'));stopifnot(nrow(x)==20000)
rows<-list();weights<-list();diagnostics<-list();M<-nrow(x);alpha<-.05
for(s in 1:1000){
 d<-if(final&&s==691)file.path(task,'refinements/adapt099/runs/replicate_0691')else file.path(task,'runs',sprintf('replicate_%04d',s));ca<-readRDS(file.path(d,'map_cache.rds'));mix<-as.matrix(ca$map);z<-x[x$replicate==s,]
 dg<-ca$diagnostics;model<-ca$map
 diagnostics[[s]]<-data.frame(replicate=s,max_rhat=dg$max_rhat,min_bulk_ess=dg$min_bulk_ess,saved_draw_divergences=dg$saved_draw_divergences,max_saved_treedepth=dg$max_saved_treedepth,warnings=if(file.exists(file.path(d,'warnings.txt')))paste(readLines(file.path(d,'warnings.txt')),collapse=' | ')else'',selected_EM_iterations=length(attr(model,'traceLli')),selected_components=ncol(model))
 eb<-z[z$method=='EB',];ref<-gamma_weight_reference(eb$events,mix,ca$vague_mean,1,30,.75)
 weights[[s]]<-data.frame(replicate=s,hazard=eb$hazard,events=eb$events,actual=eb$weight,reference=ref$w,pass=abs(eb$weight-ref$w)<1e-12)
 for(j in 1:nrow(z)){
  rr<-gamma_posterior_reference(gamma_robust_reference(mix,z$weight[j],ca$vague_mean,1),z$events[j],30)
  p<-sum(rr[1,]*pgamma(.5,rr[2,],rate=rr[3,]));N<-20000
  count<-round(z$posterior_success_sample[j]*N);lo<-qbinom(alpha/(2*M),N,p);hi<-qbinom(1-alpha/(2*M),N,p)
  rows[[length(rows)+1]]<-data.frame(replicate=s,hazard=z$hazard[j],method=z$method[j],exact_posterior_P_hazard_lt_0.5=p,observed_posterior_count=count,lower_count=lo,upper_count=hi,decision=z$decision[j],decision_consistent=z$decision[j]==as.integer(count>18000),expected_decision_probability=pbinom(18000,N,p,lower.tail=FALSE),pass=count>=lo&&count<=hi)
 }
}
r<-do.call(rbind,rows);ww<-do.call(rbind,weights);dg<-do.call(rbind,diagnostics)
write.csv(r,file.path(task,'results',paste0(prefix,'posterior_sampling_checks.csv')),row.names=FALSE);write.csv(ww,file.path(task,'results',paste0(prefix,'simulation_weight_checks.csv')),row.names=FALSE);write.csv(dg,file.path(task,'results',paste0(prefix,'simulation_MAP_diagnostics.csv')),row.names=FALSE)
# At setting/method level, sum of conditional decision probabilities, Bernstein+union bound over 20 cells.
cells<-split(r,list(r$hazard,r$method),drop=TRUE);t<-log(2*length(cells)/.05)
cc<-do.call(rbind,lapply(cells,function(a){q<-a$expected_decision_probability;V<-sum(q*(1-q));b<-sqrt(2*V*t)+(2/3)*t;dif<-abs(sum(a$decision)-sum(q));data.frame(hazard=a$hazard[1],method=a$method[1],N=nrow(a),observed_successes=sum(a$decision),conditional_expected_successes=sum(q),count_difference=dif,tolerance=b,pass=dif<=b)}))
write.csv(cc,file.path(task,'results',paste0(prefix,'conditional_decision_checks.csv')),row.names=FALSE)
cat('Weights:',sum(ww$pass),'/',nrow(ww),'posterior sampling:',sum(r$pass),'/',nrow(r),'aggregate:',sum(cc$pass),'/',nrow(cc),'\n')
stopifnot(all(ww$pass),all(r$pass),all(r$decision_consistent),all(cc$pass))
