library(cppborrowpaper)
set.seed(123);h<-rnorm(300,0,.5);y<-rnorm(40,0,.5);d<-.02
r<-cpp_normal_posterior(y,h,d,form="printed");N<-40+d*300
Q<-d*300*40/N*(mean(h)-mean(y))^2+d*300*var(h)+40*var(y)
stopifnot(r$df==d*300-2,abs(r$scale-sqrt(Q/((N-2)*N)))<1e-14,r$valid)
t<-cpp_normal_posterior(y,form="printed");stopifnot(t$df==39,t$scale==var(y)/40)
bad<-cpp_normal_posterior(y,h,0,form="printed");stopifnot(bad$df== -2,!bad$valid)
stopifnot(inherits(try(cpp_bbi_normal(t,bad),silent=TRUE),'try-error'))
batch<-getFromNamespace('.normal_parameters','cppborrowpaper')
ys<-list(n=40,mean=mean(y),ss=sum((y-mean(y))^2));hs<-list(n=300,mean=mean(h),ss=sum((h-mean(h))^2))
b<-batch(ys,hs,d,'printed');stopifnot(max(abs(b-c(r$location,r$scale,r$df)))<1e-12)
# Printed mode never silently switches to the derived posterior.
stopifnot(inherits(try(cpp_simulate('normal','CPP',0,0,0,300,list(a=15.78,b=6.18),trials=10,seed=123,posterior_form="printed"),silent=TRUE),'try-error'))
cat('Printed formula transcription and invalid-df checks passed.\n')

# The main default is the explicitly documented model-derived posterior.
main<-cpp_normal_posterior(y,h,d)
stopifnot(main$form=="derived",main$df==length(y)+d*length(h)-1)
