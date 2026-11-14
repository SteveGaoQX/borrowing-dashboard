aa<-commandArgs(FALSE);task<-dirname(normalizePath(sub('^--file=','',aa[grepl('^--file=',aa)])))
.libPaths(c(file.path(dirname(task),'A4_T3_1/library'),.libPaths()));library(RBesT);library(jsonlite)
text<-readLines(file.path(task,'reference/EBrmap/vignettes/TTE.Rmd'));in_code<-FALSE;code<-character()
for(line in text){if(grepl('^```\\{r',line)){in_code<-TRUE;next};if(grepl('^```',line)){in_code<-FALSE;next};if(in_code)code<-c(code,line)}
en<-new.env()
for(e in parse(text=code))if(is.call(e)&&identical(e[[1]],as.name('<-'))&&is.name(e[[2]])&&as.character(e[[2]])%in%c('FIOCCO.n.events','FIOCCO.exp.time'))eval(e,en)
saved<-read.csv(file.path(task,'runs/example/Fiocco_intervals.csv'));stopifnot(identical(as.numeric(saved$events),as.numeric(en$FIOCCO.n.events)),identical(as.numeric(saved$exposure_years),as.numeric(en$FIOCCO.exp.time)))
a<-read.csv(file.path(task,'runs/example/observed_analysis.csv'));map<-readRDS(file.path(task,'runs/example/map_hat.rds'))
p<-postmix(robustify(map,weight=.5,mean=.38,n=1),n=117.6,m=32/117.6)
write.csv(data.frame(weight=.5,hazard_mean=summary(p)['mean'],hazard_median=qmix(p,.5),hazard_q025=qmix(p,.025),hazard_q975=qmix(p,.975)),file.path(task,'runs/example/vignette_literal_weight_0.5.csv'),row.names=FALSE)
w<-a$weight[abs(a$gamma-.9)<1e-12]
write_json(list(source_vectors_identical=TRUE,current_events=32,current_exposure=117.6,vignette_text_weight=.5,refitted_weight=w,absolute_difference=abs(w-.5),comparison='difference of one 0.01 grid step; no same-frozen-prior reference supplied',literal_vignette_posterior_saved=TRUE,journal_Table4_checked=FALSE),file.path(task,'results/vignette_comparison.json'),auto_unbox=TRUE,pretty=TRUE)
cat('Vignette data confirmed; actual recomputed weight',w,'versus text 0.5\n')
