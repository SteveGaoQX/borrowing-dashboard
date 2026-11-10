# Survival historical borrowing: Roychoudhury & Neuenschwander (2020), Fiocco model family.
# One self-contained source file: R functions + embedded JAGS models + Fiocco example.
# NO global MAP/Weak mixture, NO thermodynamic integration, NO new borrowing model.
# Requires installed JAGS and R packages rjags/coda. source() only defines functions.
# Source paper: https://arxiv.org/pdf/1908.07265 (Sections 2.2,2.4,2.5,3.1; Appendix B).
# Scope: no-covariate, single target survival group, common K>=2 piecewise intervals.
# Paper STRAT interpretation, Table2 interval reporting, and median-survival discrepancies
# remain documented limitations; execution is not certification of full paper reproduction.

.paper_models <- list()
.paper_models$EX <- "model {

  # 1. Between-study heterogeneity
  prior_tau_study_prec <- pow(Prior.tau.study[2], -2)

  for (k in 1:K) {
    tau.study[k] ~ dnorm(
      Prior.tau.study[1],
      prior_tau_study_prec
    ) T(0,)

    tau.study.prec[k] <- pow(tau.study[k], -2)
  }

  # 2. Time-structure priors
  prior_tau_time_prec <- pow(Prior.tau.time[2], -2)

  tau.time ~ dlnorm(
    Prior.tau.time[1],
    prior_tau_time_prec
  )

  tau.time.prec <- pow(tau.time, -2)

  prior_mu_prec <- pow(Prior.mu.mean.ex[2], -2)

  mu.mean.ex ~ dnorm(
    Prior.mu.mean.ex[1],
    prior_mu_prec
  )

  mu.ex[1] ~ dnorm(mu.mean.ex, tau.time.prec)

  prior_rho_prec <- pow(Prior.rho.ex[2], -2)

  w.ex ~ dunif(w1, w2)

  # 3. Dynamic linear model
  for (k in 2:K) {

    rho.ex[k-1] ~ dnorm(
      Prior.rho.ex[1],
      prior_rho_prec
    )

    mu.dlm.ex[k] <- mu.ex[k-1] + rho.ex[k-1]

    mu.time.prec.ex[k] <- tau.time.prec / w.ex

    mu.ex[k] ~ dnorm(
      mu.dlm.ex[k],
      mu.time.prec.ex[k]
    )
  }

  # 4. Study-specific log-hazards
  for (j in 1:N_total) {

    for (k in 1:K) {

      RE[j,k] ~ dnorm(0, tau.study.prec[k])

      theta[j,k] <- mu.ex[k] + RE[j,k]

      hazard[j,k] <- exp(theta[j,k])
    }
  }

  # 5. Poisson likelihood: all 10 studies
  for (j in 1:N_total) {

    for (k in 1:K) {

      expected.events[j,k] <-
        exposure[j,k] * hazard[j,k]

      events[j,k] ~ dpois(expected.events[j,k])
    }
  }


  
  
  # 6. Target study posterior
for (k in 1:K) {

  theta.target[k] <- theta[target_index,k]

  hazard.target[k] <- hazard[target_index,k]
}
}
"

.paper_models$EXNEX <- "model {

  # ==================================================
  # 1. BETWEEN-STUDY HETEROGENEITY
  # ==================================================

  prior_tau_study_prec <- pow(Prior.tau.study[2], -2)

  for (k in 1:K) {

    tau.study[k] ~ dnorm(
      Prior.tau.study[1],
      prior_tau_study_prec
    ) T(0,)

    tau.study.prec[k] <- pow(tau.study[k], -2)
  }


  # ==================================================
  # 2. TIME STRUCTURE HYPERPRIORS
  # ==================================================

  prior_tau_time_prec <- pow(Prior.tau.time[2], -2)

  tau.time ~ dlnorm(
    Prior.tau.time[1],
    prior_tau_time_prec
  )

  tau.time.prec <- pow(tau.time, -2)

  prior_mu_prec <- pow(Prior.mu.mean.ex[2], -2)

  mu.mean.ex ~ dnorm(
    Prior.mu.mean.ex[1],
    prior_mu_prec
  )

  mu.ex[1] ~ dnorm(mu.mean.ex, tau.time.prec)

  prior_rho_prec <- pow(Prior.rho.ex[2], -2)

  w.ex ~ dunif(w1, w2)


  # ==================================================
  # 3. DYNAMIC LINEAR MODEL FOR EX COMPONENT
  # ==================================================

  for (k in 2:K) {

    rho.ex[k-1] ~ dnorm(
      Prior.rho.ex[1],
      prior_rho_prec
    )

    mu.dlm.ex[k] <- mu.ex[k-1] + rho.ex[k-1]

    mu.time.prec.ex[k] <- tau.time.prec / w.ex

    mu.ex[k] ~ dnorm(
      mu.dlm.ex[k],
      mu.time.prec.ex[k]
    )
  }


  # ==================================================
  # 4. EXNEX MIXTURE MODEL
  # ==================================================

  for (j in 1:N_total) {

    for (k in 1:K) {

      # Exchangeability indicator
      Z[j,k] ~ dbern(p.exch[j,k])

      # EX component
      RE[j,k] ~ dnorm(
        0,
        tau.study.prec[k]
      )

      theta.ex[j,k] <- mu.ex[k] + RE[j,k]

      # NEX component
      prior_mu_nex_prec[j,k] <-
        pow(prior.mu.sd.nex[j,k], -2)

      mu.nex[j,k] ~ dnorm(
        prior.mu.mean.nex[j,k],
        prior_mu_nex_prec[j,k]
      )

      theta.nex[j,k] <- mu.nex[j,k]

      # Mixture: select EX or NEX
      theta[j,k] <-
        Z[j,k] * theta.ex[j,k] +
        (1 - Z[j,k]) * theta.nex[j,k]

      hazard[j,k] <- exp(theta[j,k])
    }
  }


  # ==================================================
  # 5. POISSON LIKELIHOOD
  # ==================================================

  for (j in 1:N_total) {

    for (k in 1:K) {

      expected.events[j,k] <-
        exposure[j,k] * hazard[j,k]

      events[j,k] ~ dpois(expected.events[j,k])
    }
  }


  # ==================================================
  # 6. TARGET STUDY POSTERIOR
  # ==================================================

  for (k in 1:K) {

    theta.target[k] <- theta[target_index,k]

    hazard.target[k] <- hazard[target_index,k]

    # Posterior EX probability
    Z.target[k] <- Z[target_index,k]
  }

}
"

.paper_models$MAP_PRIOR <- "model {

  # ==================================================
  # 1. BETWEEN-STUDY HETEROGENEITY
  # ==================================================

  prior_tau_study_prec <- pow(Prior.tau.study[2], -2)

  for (k in 1:K) {

    tau.study[k] ~ dnorm(
      Prior.tau.study[1],
      prior_tau_study_prec
    ) T(0,)

    tau.study.prec[k] <- pow(tau.study[k], -2)
  }


  # ==================================================
  # 2. TIME-STRUCTURE HYPERPRIORS
  # ==================================================

  prior_tau_time_prec <- pow(Prior.tau.time[2], -2)

  tau.time ~ dlnorm(
    Prior.tau.time[1],
    prior_tau_time_prec
  )

  tau.time.prec <- pow(tau.time, -2)

  prior_mu_prec <- pow(Prior.mu.mean.ex[2], -2)

  mu.mean.ex ~ dnorm(
    Prior.mu.mean.ex[1],
    prior_mu_prec
  )

  mu.ex[1] ~ dnorm(mu.mean.ex, tau.time.prec)

  prior_rho_prec <- pow(Prior.rho.ex[2], -2)

  w.ex ~ dunif(w1, w2)


  # ==================================================
  # 3. DYNAMIC LINEAR MODEL ACROSS TIME
  # ==================================================

  for (k in 2:K) {

    rho.ex[k-1] ~ dnorm(
      Prior.rho.ex[1],
      prior_rho_prec
    )

    mu.dlm.ex[k] <- mu.ex[k-1] + rho.ex[k-1]

    mu.time.prec.ex[k] <- tau.time.prec / w.ex

    mu.ex[k] ~ dnorm(
      mu.dlm.ex[k],
      mu.time.prec.ex[k]
    )
  }


  # ==================================================
  # 4. HIERARCHICAL MODEL ACROSS STUDIES
  # ==================================================

  for (j in 1:N_total) {

    for (k in 1:K) {

      RE[j,k] ~ dnorm(
        0,
        tau.study.prec[k]
      )

      theta[j,k] <- mu.ex[k] + RE[j,k]

      hazard[j,k] <- exp(theta[j,k])
    }
  }


  # ==================================================
  # 5. HISTORICAL POISSON LIKELIHOOD
  # ==================================================

  for (j in 1:N_hist) {

    for (k in 1:K) {

      expected.events[j,k] <-
        exposure[j,k] * hazard[j,k]

      events[j,k] ~ dpois(expected.events[j,k])
    }
  }


  # ==================================================
  # 6. POSTERIOR PREDICTIVE MAP PRIOR
  # ==================================================

  for (k in 1:K) {

    theta.pred[k] <- theta[N_total,k]

    hazard.pred[k] <- hazard[N_total,k]
  }

}
"

.paper_models$STRAT <- "model {

  # 1. Hyperpriors
  mu.mean.ex ~ dnorm(Prior.mu.mean.ex[1], pow(Prior.mu.mean.ex[2], -2))

  tau.time ~ dlnorm(
    Prior.tau.time[1],
    pow(Prior.tau.time[2], -2)
  )

  tau.time.prec <- pow(tau.time, -2)

  w.ex ~ dunif(w1, w2)


  # 2. Initial log-hazard
  theta[1] ~ dnorm(
    mu.mean.ex,
    tau.time.prec
  )


  # 3. Dynamic linear model
  for (k in 2:K) {

    rho.ex[k-1] ~ dnorm(Prior.rho.ex[1], pow(Prior.rho.ex[2], -2))

    mu.dlm.ex[k] <- theta[k-1] + rho.ex[k-1]

    mu.time.prec.ex[k] <- tau.time.prec / w.ex

    theta[k] ~ dnorm(
      mu.dlm.ex[k],
      mu.time.prec.ex[k]
    )
  }


  # 4. Piecewise exponential likelihood
  for (k in 1:K) {

    hazard[k] <- exp(theta[k])

    expected.events[k] <-
      exposure[k] * hazard[k]

    events[k] ~ dpois(expected.events[k])
  }


  # 5. Survival probabilities
  surv[1] <- 1

  for (k in 1:K) {

    surv[k+1] <-
      surv[k] * exp(
        -hazard[k] * int.length[k]
      )
  }

}
"

# ----- A. Input validation and data adapters (no statistical model change) -----
.paper_assert <- function(ok,msg) if(!isTRUE(ok)) stop(msg,call.=FALSE)
.paper_vector <- function(x,K,name,positive=FALSE) {
  if(length(x)==1L) x<-rep(x,K)
  .paper_assert(is.numeric(x)&&length(x)==K&&all(is.finite(x))&&
    (!positive||all(x>0)),paste('Invalid',name))
  as.numeric(x)
}
.paper_breaks <- function(x) {
  .paper_assert(is.numeric(x)&&length(x)>=3L&&all(is.finite(x))&&
    x[1]==0&&all(diff(x)>0),'time_breaks must increase from 0 with K>=2 intervals')
  as.numeric(x)
}
# Aggregate input: one row per study and interval; exposure is TOTAL person-time.
prepare_survival_aggregate <- function(data,time_breaks,target_study=NULL,time_unit) {
  b<-.paper_breaks(time_breaks);K<-length(b)-1L
  cols<-c('study','interval','events','exposure')
  .paper_assert(is.data.frame(data)&&nrow(data)>0&&all(cols%in%names(data)),'Expected study/interval/events/exposure columns')
  .paper_assert(!anyNA(data[cols]),'Missing required observations')
  .paper_assert(is.numeric(data$events)&&all(is.finite(data$events))&&
    all(data$events>=0&data$events==floor(data$events)),'Events must be finite nonnegative integers')
  .paper_assert(is.numeric(data$exposure)&&all(is.finite(data$exposure))&&all(data$exposure>=0)&&
    !any(data$events>0&data$exposure==0),'Invalid total person-time exposure')
  .paper_assert(is.numeric(data$interval)&&all(data$interval%in%seq_len(K)), 'Invalid interval indices')
  studies<-unique(as.character(data$study));data$study<-as.character(data$study)
  .paper_assert(all(nzchar(studies))&&!anyDuplicated(data[c('study','interval')])&&
    nrow(data)==length(studies)*K,'Each study needs exactly one record for every interval')
  .paper_assert(is.character(time_unit)&&length(time_unit)==1&&!is.na(time_unit)&&nzchar(time_unit),
    'Specify time_unit; data and prior scale must use that unit')
  ti<-NULL
  if(!is.null(target_study)) {
    target_study<-as.character(target_study)
    .paper_assert(length(target_study)==1&&!is.na(target_study)&&target_study%in%studies,'Invalid target_study')
    ti<-match(target_study,studies)
  }
  idx<-cbind(match(data$study,studies),data$interval)
  D<-E<-matrix(0,length(studies),K,dimnames=list(studies,paste0('interval_',seq_len(K))))
  D[idx]<-data$events;E[idx]<-data$exposure
  structure(list(events=D,exposure=E,time_breaks=b,K=K,studies=studies,
    target_index=ti,time_unit=time_unit,source_format='aggregate'),class='paper_survival_data')
}
# Individual input: one independent observation per person; study,time,status (1=event,0=censor).
# Optional entry is the delayed-entry time on the SAME time axis (default 0).
# No competing risks, interval censoring, recurrent events or time-varying covariates.
prepare_survival_individual <- function(data,time_breaks,target_study=NULL,time_unit) {
  b<-.paper_breaks(time_breaks);K<-length(b)-1L
  cols<-c('study','time','status')
  .paper_assert(is.data.frame(data)&&nrow(data)>0&&all(cols%in%names(data))&&!anyNA(data[cols]),
    'Individual input requires study/time/status, one row per subject')
  .paper_assert(is.numeric(data$time)&&all(is.finite(data$time))&&all(data$time>=0),'Invalid follow-up time')
  .paper_assert((is.numeric(data$status)||is.logical(data$status))&&all(data$status%in%c(0,1)),
    'status must be 0=censored or 1=event; recode other event coding explicitly')
  entry<-if('entry'%in%names(data)) data$entry else rep(0,nrow(data))
  .paper_assert(is.numeric(entry)&&all(is.finite(entry))&&all(entry>=0)&&all(entry<=data$time)&&
    !any(data$status==1 & entry==data$time),'Invalid entry/exit; positive event needs positive at-risk time')
  study<-as.character(data$study)
  .paper_assert(all(nzchar(study)),'Empty study labels')
  if('id'%in%names(data)) .paper_assert(!anyNA(data$id)&&!anyDuplicated(data[c('study','id')]),
    'Repeated subject ids: this adapter needs one independent record per subject')
  studies<-unique(study)
  out<-expand.grid(interval=seq_len(K),study=studies,stringsAsFactors=FALSE)
  out$events<-0;out$exposure<-0
  for(j in seq_along(studies)) {
    ix<-which(study==studies[j]);tt<-data$time[ix];en<-entry[ix];ss<-data$status[ix]
    for(k in seq_len(K)) {
      r<-(j-1L)*K+k
      # Risk-time overlap: max(0,min(exit,I_k)-max(entry,I_(k-1))).
      out$exposure[r]<-sum(pmax(0,pmin(tt,b[k+1])-pmax(en,b[k])))
      # Intervals are (I_(k-1),I_k]; beyond horizon events become censoring.
      out$events[r]<-sum(ss==1 & tt>b[k] & tt<=b[k+1])
    }
  }
  ans<-prepare_survival_aggregate(out,b,target_study,time_unit)
  ans$source_format<-'individual'
  ans$adapter_notes<-list(subjects=nrow(data),administratively_censored=sum(data$time>tail(b,1)),
    delayed_entry=any(entry>0),interval_convention='(left,right]')
  ans
}
# Priors must be explicit for new data. Normal/log-normal pairs are c(mean,SD), not precision.
survival_prior <- function(initial_mean,initial_sd,rho_mean,rho_sd,
    heterogeneity_sd,time_log_mean,time_log_sd,discount=c(0,1)) {
  ans<-list(Prior.mu.mean.ex=c(initial_mean,initial_sd),Prior.rho.ex=c(rho_mean,rho_sd),
    Prior.tau.study=c(0,heterogeneity_sd),Prior.tau.time=c(time_log_mean,time_log_sd),
    w1=discount[1],w2=discount[2])
  .paper_check_prior(ans);ans
}
.paper_check_prior <- function(prior) {
  keys<-c('Prior.mu.mean.ex','Prior.rho.ex','Prior.tau.study','Prior.tau.time','w1','w2')
  .paper_assert(is.list(prior)&&all(keys%in%names(prior)),'Explicit survival_prior() configuration required')
  for(n in keys[1:4]) .paper_assert(is.numeric(prior[[n]])&&length(prior[[n]])==2&&
    all(is.finite(prior[[n]]))&&prior[[n]][2]>0,paste('Invalid',n))
  .paper_assert(prior$Prior.tau.study[1]==0,'Paper heterogeneity prior must be zero-centered half-normal')
  .paper_assert(is.numeric(prior$w1)&&is.numeric(prior$w2)&&length(prior$w1)==1&&length(prior$w2)==1&&
    is.finite(prior$w1)&&is.finite(prior$w2)&&prior$w1>=0&&prior$w1<prior$w2&&prior$w2<=1,'Invalid discount bounds')
  prior[keys]
}
# ----- B. Core fit: same paper model, different input dimensions -----
fit_survival_borrowing <- function(data,method=c('MAP','EXNEX','STRAT','MAP_PRIOR','EX'),
    prior,time_breaks=NULL,target_study=NULL,data_type=c('aggregate','individual'),time_unit=NULL,
    nex_mean=NULL,nex_sd=NULL,ex_probability=.5,control=list(),seed=201) {
  method<-match.arg(method);data_type<-match.arg(data_type)
  if(inherits(data,'paper_survival_data')) {
    .paper_assert(is.null(time_breaks)&&is.null(target_study)&&is.null(time_unit),
      'Prepared data already contain breaks/target/unit; pass only the prepared object')
    input<-data
  } else {
    input<-if(data_type=='aggregate') prepare_survival_aggregate(data,time_breaks,target_study,time_unit) else
      prepare_survival_individual(data,time_breaks,target_study,time_unit)
  }
  # Recheck public prepared objects in case they were manually edited.
  .paper_assert(is.matrix(input$events)&&is.matrix(input$exposure)&&
    identical(dim(input$events),dim(input$exposure))&&ncol(input$events)==input$K&&
    nrow(input$events)==length(input$studies),'Invalid prepared dimensions')
  b<-.paper_breaks(input$time_breaks)
  .paper_assert(input$K==length(b)-1L&&all(is.finite(input$events))&&all(input$events>=0)&&
    all(input$events==floor(input$events))&&all(is.finite(input$exposure))&&all(input$exposure>=0)&&
    !any(input$events>0&input$exposure==0),'Invalid prepared observations')
  prior<-.paper_check_prior(prior);K<-input$K;N<-nrow(input$events);ti<-input$target_index
  if(method!='MAP_PRIOR') .paper_assert(is.numeric(ti)&&length(ti)==1&&is.finite(ti)&&
    ti==floor(ti)&&ti>=1&&ti<=N,'A target study is required')
  if(method%in%c('MAP','EX','EXNEX')) .paper_assert(N>=2,'Historical study required')
  defaults<-list(n_chains=3L,n_adapt=1000L,n_burnin=8000L,n_iter=8000L,thin=1L)
  .paper_assert(is.list(control)&&all(names(control)%in%names(defaults)),'Unknown MCMC control')
  ctl<-utils::modifyList(defaults,control)
  for(x in ctl) .paper_assert(is.numeric(x)&&length(x)==1&&is.finite(x)&&x==floor(x)&&x>=1,'Invalid MCMC control')
  .paper_assert(ctl$thin<=ctl$n_iter,'thin exceeds retained iterations')
  .paper_assert(is.numeric(seed)&&length(seed)==1&&is.finite(seed)&&seed>=1&&seed==floor(seed)&&
    seed<.Machine$integer.max-ctl$n_chains,'Invalid seed')
  .paper_assert(requireNamespace('rjags',quietly=TRUE)&&requireNamespace('coda',quietly=TRUE),
    'Install system JAGS and R packages rjags/coda')
  actual<-if(method=='MAP') 'EX' else method
  jd<-c(list(K=K),prior);node<-'theta.target'
  pars<-c(node,'mu.ex','mu.mean.ex','rho.ex','tau.study','tau.time','w.ex')
  if(actual%in%c('EX','EXNEX')) jd<-c(jd,list(N_total=N,target_index=ti,
    events=unname(input$events),exposure=unname(input$exposure)))
  nex<-NULL
  if(actual=='EXNEX') {
    nm<-.paper_vector(nex_mean,K,'nex_mean');ns<-.paper_vector(nex_sd,K,'nex_sd',TRUE)
    pe<-.paper_vector(ex_probability,K,'ex_probability')
    .paper_assert(all(pe>=0&pe<=1),'EX probabilities outside [0,1]')
    p<-matrix(1,N,K);p[ti,]<-pe
    jd<-c(jd,list(p.exch=p,prior.mu.mean.nex=matrix(rep(nm,N),N,byrow=TRUE),
      prior.mu.sd.nex=matrix(rep(ns,N),N,byrow=TRUE)))
    pars<-c(pars,'Z.target');nex<-list(mean=nm,sd=ns,prior_ex_probability=pe)
  }
  if(actual=='MAP_PRIOR') {
    if(length(ti)>0) .paper_assert(length(ti)==1&&is.finite(ti)&&ti==floor(ti)&&ti>=1&&ti<=N,'Invalid target index')
    hist<-if(length(ti)>0) setdiff(seq_len(N),ti) else seq_len(N)
    .paper_assert(length(hist)>0,'At least one historical study required')
    jd<-c(jd,list(N_hist=length(hist),N_total=length(hist)+1L,
      events=unname(input$events[hist,,drop=FALSE]),exposure=unname(input$exposure[hist,,drop=FALSE])))
    node<-'theta.pred';pars[1]<-node
  }
  if(actual=='STRAT') {
    jd$Prior.tau.study<-NULL
    jd<-c(jd,list(events=as.numeric(input$events[ti,]),exposure=as.numeric(input$exposure[ti,]),
      int.length=diff(b)))
    node<-'theta';pars<-c(node,'mu.mean.ex','rho.ex','tau.time','w.ex')
  }
  model_text<-.paper_models[[actual]]
  con<-textConnection(model_text);on.exit(close(con))
  init<-lapply(seq_len(ctl$n_chains),function(i)
    list(.RNG.name='base::Mersenne-Twister',.RNG.seed=as.integer(seed+i)))
  model<-rjags::jags.model(con,data=jd,inits=init,n.chains=ctl$n_chains,n.adapt=ctl$n_adapt,quiet=TRUE)
  stats::update(model,ctl$n_burnin,progress.bar='none')
  samples<-rjags::coda.samples(model,pars,n.iter=ctl$n_iter,thin=ctl$thin,progress.bar='none')
  x<-as.matrix(samples);theta<-x[,paste0(node,'[',seq_len(K),']'),drop=FALSE]
  out<-structure(list(method=method,computation=if(method%in%c('MAP','EX','EXNEX')) 'MAC joint analysis' else actual,
    inference=if(actual=='MAP_PRIOR') 'historical posterior predictive prior' else 'target posterior',
    input=input,prior=prior,nex=nex,control=ctl,seed=seed,model_source=model_text,jags_data=jd,
    samples=samples,theta_draws=theta,hazard_draws=exp(theta),validation_status='not_fully_validated',
    limitations=c('Fiocco no-covariate survival model family only; not every analysis in the paper.',
      'MAC/MAP equivalence requires identical hierarchy and hyperpriors.',
      'STRAT uses the single-study special case of Appendix B initial hierarchy.',
      'Table2 Combined reporting and median-survival definitions remain unresolved.')),class='paper_survival_fit')
  if(actual=='EXNEX') {
    z<-x[,paste0('Z.target[',seq_len(K),']'),drop=FALSE]
    out$posterior_ex_probability<-colMeans(z)
    out$indicator_switches<-do.call(rbind,lapply(seq_along(samples),function(i){
      zz<-as.matrix(samples[[i]])[,paste0('Z.target[',seq_len(K),']'),drop=FALSE]
      data.frame(chain=i,interval=seq_len(K),switches=if(nrow(zz)>1) colSums(abs(zz[-1,,drop=FALSE]-zz[-nrow(zz),,drop=FALSE])) else rep(0,K))
    }))
  }
  out
}
# ----- C. Derived survival and numerical diagnostics -----
survival_probability <- function(fit,times=fit$input$time_breaks) {
  .paper_assert(inherits(fit,'paper_survival_fit'),'Invalid fit')
  b<-fit$input$time_breaks;K<-fit$input$K
  .paper_assert(is.numeric(times)&&length(times)>0&&all(is.finite(times))&&
    all(times>=0&times<=tail(b,1)),'Times outside modeled follow-up; no automatic extrapolation')
  duration<-outer(times,seq_len(K),function(t,k)pmax(0,pmin(t,b[k+1])-b[k]))
  exp(-exp(fit$theta_draws)%*%t(duration))
}
summary.paper_survival_fit <- function(object,times=object$input$time_breaks,...) {
  S<-survival_probability(object,times)
  q<-t(apply(S,2,stats::quantile,c(.5,.025,.975)))
  data.frame(method=object$method,inference=object$inference,time=times,
    median=q[,1],lower_95=q[,2],upper_95=q[,3],row.names=NULL)
}
print.paper_survival_fit <- function(x,...) {
  cat(x$method,'\u2014',x$inference,';',ncol(x$theta_draws),'intervals;',nrow(x$theta_draws),'draws\n')
  invisible(x)
}
diagnose_survival_fit <- function(fit,rhat_limit=1.01,ess_min=400) {
  .paper_assert(inherits(fit,'paper_survival_fit'),'Invalid fit')
  s<-fit$samples;x<-as.matrix(s)
  ess<-tryCatch(coda::effectiveSize(s),error=function(e) rep(NA_real_,ncol(x)))
  rh<-vapply(seq_len(ncol(x)),function(j) {
    if(length(s)<2) return(NA_real_)
    tryCatch(coda::gelman.diag(coda::mcmc.list(lapply(s,function(ch)
      coda::mcmc(as.matrix(ch)[,j]))),autoburnin=FALSE,multivariate=FALSE)$psrf[1,1],
      error=function(e) NA_real_)
  },numeric(1))
  fixed<-rep(FALSE,ncol(x))
  if(fit$method=='EXNEX') {
    fixed[match(paste0('Z.target[',which(fit$nex$prior_ex_probability%in%c(0,1)),']'),colnames(x))]<-TRUE
  }
  d<-data.frame(parameter=colnames(x),rhat=rh,ess=as.numeric(ess),
    mcse_mean=apply(x,2,stats::sd)/sqrt(as.numeric(ess)),fixed_by_design=fixed)
  d$flag<-!fixed&(!is.finite(d$rhat)|!is.finite(d$ess)|d$rhat>rhat_limit|d$ess<ess_min)
  list(status=if(any(d$flag)) 'needs_attention' else 'screen_passed_not_validation',parameters=d,
    indicator_switches=fit$indicator_switches,
    note='Classical coda Rhat / spectral mean ESS / approximate MCSE; not rank-normalized split Rhat or tail ESS.')
}
# Combined endpoints are retained ONLY for auditing the previous Table2 reconstruction.
# They are not labelled as posterior S(t) equal-tail 95% intervals.
combined_survival_endpoints <- function(fit,times) {
  tq<-apply(fit$theta_draws,2,stats::quantile,c(.025,.975))
  lo<-hi<-fit;lo$theta_draws<-matrix(tq[2,],1);hi$theta_draws<-matrix(tq[1,],1)
  data.frame(time=times,combined_lower=as.numeric(survival_probability(lo,times)),
    combined_upper=as.numeric(survival_probability(hi,times)),
    interpretation='Marginal log-hazard endpoint combination; author algorithm unconfirmed')
}
save_survival_fit <- function(fit,output_dir,times=fit$input$time_breaks) {
  dir.create(output_dir,recursive=TRUE,showWarnings=FALSE)
  write.csv(summary(fit,times=times),file.path(output_dir,'survival_summary.csv'),row.names=FALSE)
  dg<-diagnose_survival_fit(fit)
  write.csv(dg$parameters,file.path(output_dir,'diagnostics.csv'),row.names=FALSE)
  if(!is.null(fit$posterior_ex_probability)) {
    write.csv(data.frame(interval=seq_len(fit$input$K),prior_EX=fit$nex$prior_ex_probability,
      posterior_EX=fit$posterior_ex_probability),file.path(output_dir,'exchangeability.csv'),row.names=FALSE)
    write.csv(fit$indicator_switches,file.path(output_dir,'indicator_switches.csv'),row.names=FALSE)
  }
  saveRDS(fit,file.path(output_dir,'fit.rds'))
  writeLines(c(paste('Diagnostic status:',dg$status),'Validation status: not_fully_validated',
    fit$limitations,capture.output(sessionInfo())),file.path(output_dir,'run_notes.txt'))
  invisible(fit)
}

# ----- D. Built-in Fiocco example (paper data, no local-project dependencies) -----
fiocco_example_data <- function() {
FIOCCO.n.events <- c(
  # Study 1
  1,3,3,4,3,0,0,2,0,6,0,0,
  
  # Study 2
  9,1,0,10,6,6,5,9,9,3,0,0,
  
  # Study 3
  1,3,5,7,9,4,5,10,0,0,3,7,
  
  # Study 4
  1,2,2,4,3,1,3,0,0,0,0,0,
  
  # Study 5
  5,3,6,2,3,3,0,2,1,1,1,0,
  
  # Study 6
  0,6,3,12,8,2,3,2,11,1,0,10,
  
  # Study 7
  2,2,5,3,3,3,2,3,3,0,0,0,
  
  # Study 8
  0,1,3,4,1,1,4,1,6,0,0,0,
  
  # Study 9
  2,0,3,1,4,0,1,1,0,0,0,0,
  
  # Study 10 (Target Study)
  1,5,17,0,2,7,8,4,0,6,2,0
)


# Total exposure time (person-years)
# Same study and interval ordering

FIOCCO.exp.time <- c(
  # Study 1
  9.4,8.8,7.9,7.0,6.1,5.8,5.8,7.3,8.8,7.6,6.2,10.0,
  
  # Study 2
  21.1,19.9,19.8,18.5,16.5,15.0,13.6,15.7,16.2,13.6,12.5,20.1,
  
  # Study 3
  21.9,21.4,20.4,18.9,16.9,15.2,14.1,16.2,18.5,18.3,17.0,24.5,
  
  # Study 4
  5.6,5.2,4.8,4.0,3.1,2.6,2.1,2.3,2.9,2.9,2.9,4.7,
  
  # Study 5
  6.4,5.4,4.2,3.2,2.6,1.9,1.5,1.7,1.5,1.0,0.6,0.7,
  
  # Study 6
  17.8,17.0,15.9,14.0,11.5,10.2,9.6,11.9,12.4,9.9,9.4,12.1,
  
  # Study 7
  8.0,7.5,6.6,5.6,4.9,4.1,3.5,3.8,3.6,2.9,2.9,4.7,
  
  # Study 8
  9.2,9.1,8.6,7.8,7.1,6.9,6.2,7.4,8.0,6.7,6.6,10.7,
  
  # Study 9
  5.2,5.0,4.6,4.1,3.5,3.0,2.9,3.5,4.2,4.2,4.1,6.7,
  
  # Study 10 (Target Study)
  23.4,22.6,19.9,17.8,17.5,16.4,14.5,17.2,21.0,19.7,17.4,27.5
)


# ==========================================
# Step 2: Construct Analysis Dataset
# ==========================================

J <- 10
K <- 12

# Interval boundaries (years)
time_points <- c(
  0, 0.25, 0.50, 0.75, 1.00,
  1.25, 1.50, 1.75, 2.08,
  2.50, 2.92, 3.33, 4.00
)

fiocco_data <- data.frame(
  study = rep(1:J, each = K),
  interval = rep(1:K, times = J),
  start = rep(head(time_points, -1), times = J),
  end = rep(tail(time_points, -1), times = J),
  events = FIOCCO.n.events,
  exposure = FIOCCO.exp.time
)

# Historical studies (Studies 1-9)
historical_data <- subset(fiocco_data, study <= 9)

# Target study (Study 10)
new_trial_data <- subset(fiocco_data, study == 10)




  ex<-survival_prior(-1.1711,1,0,1,.5,-1.386294,.707293)
  hist<-survival_prior(0,10,0,10,.5,-1.386294,.707293)
  strat<-survival_prior(0,10,0,1,.5,-1.386294,.707293)
  list(data=fiocco_data,time_breaks=time_points,target_study='10',time_unit='years',
    priors=list(MAP=ex,EXNEX=ex,STRAT=strat,MAP_PRIOR=hist),
    nex_mean=c(-1.8625303,-1.6057708,-1.1242566,-.5940037,-.5921193,-1.2484085,
      -1.0011891,-.9291769,-1.3337843,-2.1254918,-2.9740698,-2.7570149),nex_sd=1)
}
# Only this function runs the example. source() itself never launches sampling.
run_fiocco_example <- function(output_dir='Fiocco_paper_results',control=list(),seed_offset=0) {
  .paper_assert(is.numeric(seed_offset)&&length(seed_offset)==1&&is.finite(seed_offset)&&
    seed_offset>=0&&seed_offset==floor(seed_offset)&&seed_offset<.Machine$integer.max-1000,'Invalid seed offset')
  cfg<-fiocco_example_data()
  input<-prepare_survival_aggregate(cfg$data,cfg$time_breaks,cfg$target_study,cfg$time_unit)
  fits<-list();offset<-c(MAP_PRIOR=101,MAP=201,EXNEX=301,STRAT=401)
  for(m in names(offset)) {
    message('Paper model: ',m)
    extra<-if(m=='EXNEX') list(nex_mean=cfg$nex_mean,nex_sd=cfg$nex_sd,ex_probability=.5) else list()
    fit<-do.call(fit_survival_borrowing,c(list(data=input,method=m,prior=cfg$priors[[m]],
      control=control,seed=seed_offset+offset[[m]]),extra))
    fits[[m]]<-fit
    save_survival_fit(fit,file.path(output_dir,m),times=1:4)
  }
  summaries<-do.call(rbind,lapply(fits,summary,times=1:4))
  rownames(summaries)<-NULL
  paper<-data.frame(Model=rep(c('EX','EXNEX','STRAT'),each=4),Year=rep(1:4,3),
    Paper_Median=c(.72,.50,.43,.41,.74,.53,.45,.44,.75,.54,.47,.44),
    Paper_Lower=c(.57,.31,.22,.19,.59,.31,.22,.20,.60,.32,.23,.20),
    Paper_Upper=c(.86,.71,.67,.67,.86,.75,.71,.71,.87,.77,.73,.71))
  cmp<-do.call(rbind,lapply(c('MAP','EXNEX','STRAT'),function(m){
    sm<-summary(fits[[m]],times=1:4);co<-combined_survival_endpoints(fits[[m]],1:4)
    data.frame(Model=if(m=='MAP') 'EX' else m,Year=sm$time,Median=sm$median,
      Direct_Lower=sm$lower_95,Direct_Upper=sm$upper_95,
      Combined_Lower=co$combined_lower,Combined_Upper=co$combined_upper)
  }))
  cmp<-merge(cmp,paper,by=c('Model','Year'),sort=FALSE)
  cmp<-cmp[order(match(cmp$Model,c('EX','EXNEX','STRAT')),cmp$Year),]
  write.csv(cmp,file.path(output_dir,'Table2_yearly_comparison.csv'),row.names=FALSE)
  write.csv(summaries,file.path(output_dir,'all_survival_summaries.csv'),row.names=FALSE)
  ans<-list(fits=fits,survival_summary=summaries,table2_comparison=cmp,
    diagnostic_status=vapply(fits,function(f)diagnose_survival_fit(f)$status,character(1)),
    notes=c('MAP uses MAC joint analysis; EXNEX is the paper robust model.',
      'Historical MAP and EX use separate hyperpriors as specified in Appendix B.3.',
      'Combined endpoints and median-survival reporting remain unresolved; full Table2 not certified.'))
  saveRDS(ans,file.path(output_dir,'example_results.rds'))
  print(cmp,digits=3);print(ans$diagnostic_status)
  invisible(ans)
}
# For NEW datasets, paper-style NEX centers may be calibrated from historical MAP
# predictive log-hazard means. Never feed a target-updated posterior to this helper.
nex_from_historical_map <- function(map_prior_fit,sd=1) {
  .paper_assert(inherits(map_prior_fit,'paper_survival_fit')&&map_prior_fit$method=='MAP_PRIOR',
    'NEX calibration requires historical-only MAP_PRIOR draws, not target-updated draws')
  list(mean=colMeans(map_prior_fit$theta_draws),
    sd=.paper_vector(sd,map_prior_fit$input$K,'NEX SD',TRUE),
    source='Historical MAP predictive log-hazard means; paper Section 3.1 calibration principle',
    diagnostic_status=diagnose_survival_fit(map_prior_fit)$status)
}

# ----- E. One-call individual-data workflow (paper models only) -----
# Column mapping and event coding are explicit. time_unit is shared by data,
# time_breaks, evaluation times and the log-hazard prior; no units are guessed.
run_individual_borrowing <- function(data,target_study,time_breaks,time_unit,prior,
    method=c('EXNEX','MAP','STRAT'),times=time_breaks[-1],
    study_col='study',time_col='time',status_col='status',entry_col=NULL,id_col=NULL,
    event_value=1,censored_value=0,historical_prior=prior,nex_sd=1,ex_probability=.5,
    control=list(),seed=501,output_dir=NULL) {
  method<-match.arg(method)
  .paper_assert(is.numeric(seed)&&length(seed)==1&&is.finite(seed)&&seed>=1&&
    seed==floor(seed)&&seed<.Machine$integer.max-1000,'Invalid workflow seed')
  if(is.character(data)&&length(data)==1) data<-utils::read.csv(data,stringsAsFactors=FALSE,check.names=FALSE)
  .paper_assert(is.data.frame(data),'data must be a data.frame or CSV file path')
  for(col in c(study_col,time_col,status_col,entry_col,id_col))
    .paper_assert(is.character(col)&&length(col)==1&&col%in%names(data),paste('Missing column:',col))
  .paper_assert(length(event_value)==1&&length(censored_value)==1&&!is.na(event_value)&&
    !is.na(censored_value)&&as.character(event_value)!=as.character(censored_value),'Distinct event/censor codes required')
  raw_status<-as.character(data[[status_col]])
  .paper_assert(!anyNA(raw_status)&&all(raw_status%in%c(as.character(event_value),as.character(censored_value))),
    'Unrecognized status code; explicitly specify event_value and censored_value')
  d<-data.frame(study=as.character(data[[study_col]]),time=data[[time_col]],
    status=as.integer(raw_status==as.character(event_value)),stringsAsFactors=FALSE)
  if(!is.null(entry_col)) d$entry<-data[[entry_col]]
  if(!is.null(id_col)) d$id<-data[[id_col]]
  input<-prepare_survival_individual(d,time_breaks,target_study,time_unit)
  .paper_assert(is.numeric(times)&&length(times)>0&&all(is.finite(times))&&
    all(times>=0&times<=tail(input$time_breaks,1)),'Evaluation times outside modeled follow-up')
  .paper_check_prior(prior)
  historical<-NULL;nex<-NULL
  if(method=='EXNEX') {
    .paper_vector(nex_sd,input$K,'NEX SD',TRUE)
    ep<-.paper_vector(ex_probability,input$K,'EX probability')
    .paper_assert(all(ep>=0&ep<=1),'EX probabilities outside [0,1]')
    .paper_check_prior(historical_prior)
    message('1/3 Fit historical-only MAP prior for NEX calibration')
    historical<-fit_survival_borrowing(input,'MAP_PRIOR',historical_prior,control=control,seed=seed)
    nex<-nex_from_historical_map(historical,nex_sd)
    message('2/3 Fit paper EXNEX target model')
    fit<-fit_survival_borrowing(input,'EXNEX',prior,nex_mean=nex$mean,nex_sd=nex$sd,
      ex_probability=ex_probability,control=control,seed=seed+1)
  } else {
    message('Fit paper ',method,' target model')
    fit<-fit_survival_borrowing(input,method,prior,control=control,seed=seed)
  }
  # Export exactly the D/E supplied to JAGS, including zero-count/zero-exposure cells.
  aggregate<-expand.grid(interval=seq_len(input$K),study=input$studies,stringsAsFactors=FALSE)
  aggregate$events<-as.vector(t(input$events));aggregate$exposure<-as.vector(t(input$exposure))
  aggregate$start<-input$time_breaks[aggregate$interval]
  aggregate$end<-input$time_breaks[aggregate$interval+1L]
  dg<-diagnose_survival_fit(fit)
  ans<-list(input=input,aggregated_data=aggregate,prior=prior,
    historical_prior=if(method=='EXNEX')historical_prior else NULL,
    historical_map=historical,nex_calibration=nex,fit=fit,
    survival_summary=summary(fit,times=times),diagnostics=dg,
    historical_diagnostics=if(!is.null(historical))diagnose_survival_fit(historical) else NULL,
    data_configuration=list(study_col=study_col,time_col=time_col,status_col=status_col,
      entry_col=entry_col,id_col=id_col,event_value=event_value,censored_value=censored_value),
    validation_status='not_fully_validated')
  if(!is.null(output_dir)) {
    output_dir<-path.expand(output_dir);dir.create(output_dir,recursive=TRUE,showWarnings=FALSE)
    utils::write.csv(aggregate,file.path(output_dir,'aggregated_input.csv'),row.names=FALSE)
    save_survival_fit(fit,file.path(output_dir,method),times=times)
    if(!is.null(historical)) save_survival_fit(historical,file.path(output_dir,'historical_MAP'),times=times)
    saveRDS(ans,file.path(output_dir,'analysis.rds'))
  }
  message('Finished. Target diagnostic status: ',dg$status)
  if(!is.null(historical)) message('Historical calibration diagnostic status: ',ans$historical_diagnostics$status)
  print(ans$survival_summary)
  ans
}
