# Vendored core of Jiayue's survborrowpaper 0.1.1 (survival PWE MAP / EXNEX after Roychoudhury & Neuenschwander 2020,
# Stat Med 39:984-995, "RN2020"), used by the SURV_EXNEX engine (27_engine_surv_exnex.R; docs/design/SURVIVAL_ENDPOINT.md).
# Source: ~/Downloads/Survival_PWE_MAP-rMAP_0.1.1 2.zip (SHA-256 2761dd07...d09c), file code/survborrowpaper/R/00_paper_core.R
# (SHA-256 ec036077...21c1), lines 10-425 (the four JAGS models) and 427-611 (input checks, aggregate adapter, prior,
# fit_survival_borrowing), copied unchanged except where marked "dashboard:". Reviewed 2026-10-27 against RN2020 and the
# authors' code (stat_ai/borrowing_review/survival_pwe_map_review_2026-10-27/): statistical core correct; Table 2 and the
# ENE reproduced. Internal development snapshot of the group: no public licence has been chosen (her LICENSE file).
# The one change: fit_survival_borrowing() takes an optional current treatment arm for the proportional-hazards working
# model behind the dashboard's log hazard ratio (treatment hazard = target hazard x exp(beta.trt) in every interval,
# beta.trt ~ N(m, s^2), as in the authors' MAPSURV code: log(hazard) = log.hazard.base + X beta). Without it, every fit is
# exactly hers. Her "MAP" method is the EX model (MAC joint fit); her "EXNEX" is what the dashboard calls SURV_EXNEX.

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
# dashboard: one historical study (not in her package or the paper). Each interval's EX part is that study's own estimate,
# theta_ck ~ N(ex.mean[k], ex.sd[k]^2) with ex.mean = log(r_hk / E_hk) and ex.sd = 1 / sqrt(r_hk), instead of a MAP prior
# whose between-study heterogeneity one study cannot inform; NEX part, indicators and likelihood as in EXNEX. Only the
# target study is in the data (N_total = 1, target_index = 1), so the PH treatment block below is unchanged.
.paper_models$EXNEX_ONE <- "model {
  for (j in 1:N_total) {
    for (k in 1:K) {
      Z[j,k] ~ dbern(p.exch[j,k])
      theta.ex[j,k] ~ dnorm(ex.mean[k], pow(ex.sd[k], -2))
      mu.nex[j,k] ~ dnorm(prior.mu.mean.nex[j,k], pow(prior.mu.sd.nex[j,k], -2))
      theta[j,k] <- Z[j,k] * theta.ex[j,k] + (1 - Z[j,k]) * mu.nex[j,k]
      hazard[j,k] <- exp(theta[j,k])
      events[j,k] ~ dpois(exposure[j,k] * hazard[j,k])
    }
  }
  for (k in 1:K) {
    theta.target[k] <- theta[target_index,k]
    hazard.target[k] <- hazard[target_index,k]
    Z.target[k] <- Z[target_index,k]
  }
}
"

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
fit_survival_borrowing <- function(data,method=c('MAP','EXNEX','STRAT','MAP_PRIOR','EX','EXNEX_ONE'),
    prior,time_breaks=NULL,target_study=NULL,data_type=c('aggregate','individual'),time_unit=NULL,
    nex_mean=NULL,nex_sd=NULL,ex_probability=.5,control=list(),seed=201,
    treatment=NULL,    # dashboard: optional list(events, exposure, beta_prior = c(mean, sd)) for the target study's treatment arm
    ex_prior=NULL) {   # dashboard: EXNEX_ONE's per-interval EX part, list(mean, sd)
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
  if(actual=='EXNEX_ONE') {
    .paper_assert(is.list(ex_prior),'EXNEX_ONE needs ex_prior = list(mean, sd)')
    em<-.paper_vector(ex_prior$mean,K,'ex_prior mean');es<-.paper_vector(ex_prior$sd,K,'ex_prior sd',TRUE)
    nm<-.paper_vector(nex_mean,K,'nex_mean');ns<-.paper_vector(nex_sd,K,'nex_sd',TRUE)
    pe<-.paper_vector(ex_probability,K,'ex_probability')
    .paper_assert(all(pe>=0&pe<=1),'EX probabilities outside [0,1]')
    jd<-list(K=K,N_total=1L,target_index=1L,events=unname(input$events[ti,,drop=FALSE]),exposure=unname(input$exposure[ti,,drop=FALSE]),
      ex.mean=em,ex.sd=es,p.exch=matrix(pe,1),prior.mu.mean.nex=matrix(nm,1),prior.mu.sd.nex=matrix(ns,1))
    pars<-c(node,'Z.target');nex<-list(mean=nm,sd=ns,prior_ex_probability=pe)
  }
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
  # dashboard: proportional-hazards treatment arm of the target study (EX / EXNEX only); absent = her model unchanged
  if(!is.null(treatment)) {
    .paper_assert(actual%in%c('EX','EXNEX','EXNEX_ONE'),'A treatment arm is only modelled with EX, EXNEX or EXNEX_ONE')
    te<-.paper_vector(treatment$events,K,'treatment events');tx<-.paper_vector(treatment$exposure,K,'treatment exposure')
    .paper_assert(all(te>=0&te==floor(te))&&all(tx>=0)&&!any(te>0&tx==0),'Invalid treatment observations')
    bp<-as.numeric(treatment$beta_prior);.paper_assert(length(bp)==2&&all(is.finite(bp))&&bp[2]>0,'Invalid beta prior')
    jd<-c(jd,list(events.trt=te,exposure.trt=tx,Prior.beta=bp));pars<-c(pars,'beta.trt')
    model_text<-sub('\\}\\s*$',paste0('\n  # dashboard: treatment arm, proportional hazards\n',
      '  beta.trt ~ dnorm(Prior.beta[1], pow(Prior.beta[2], -2))\n',
      '  for (k in 1:K) {\n    events.trt[k] ~ dpois(exposure.trt[k] * hazard[target_index,k] * exp(beta.trt))\n  }\n}\n'),model_text)
  }
  con<-textConnection(model_text);on.exit(close(con))
  init<-lapply(seq_len(ctl$n_chains),function(i)
    list(.RNG.name='base::Mersenne-Twister',.RNG.seed=as.integer(seed+i)))
  model<-rjags::jags.model(con,data=jd,inits=init,n.chains=ctl$n_chains,n.adapt=ctl$n_adapt,quiet=TRUE)
  stats::update(model,ctl$n_burnin,progress.bar='none')
  samples<-rjags::coda.samples(model,pars,n.iter=ctl$n_iter,thin=ctl$thin,progress.bar='none')
  x<-as.matrix(samples);theta<-x[,paste0(node,'[',seq_len(K),']'),drop=FALSE]
  out<-structure(list(method=method,computation=if(method%in%c('MAP','EX','EXNEX')) 'MAC joint analysis' else if(actual=='EXNEX_ONE') 'one historical study, EX part fixed' else actual,
    inference=if(actual=='MAP_PRIOR') 'historical posterior predictive prior' else 'target posterior',
    input=input,prior=prior,nex=nex,control=ctl,seed=seed,model_source=model_text,jags_data=jd,
    samples=samples,theta_draws=theta,hazard_draws=exp(theta),validation_status='not_fully_validated',
    limitations=c('Fiocco no-covariate survival model family only; not every analysis in the paper.',
      'MAC/MAP equivalence requires identical hierarchy and hyperpriors.',
      'STRAT uses the single-study special case of Appendix B initial hierarchy.',
      'Table2 Combined reporting and median-survival definitions remain unresolved.')),class='paper_survival_fit')
  if(actual%in%c('EXNEX','EXNEX_ONE')) {
    z<-x[,paste0('Z.target[',seq_len(K),']'),drop=FALSE]
    out$posterior_ex_probability<-colMeans(z)
    out$indicator_switches<-do.call(rbind,lapply(seq_along(samples),function(i){
      zz<-as.matrix(samples[[i]])[,paste0('Z.target[',seq_len(K),']'),drop=FALSE]
      data.frame(chain=i,interval=seq_len(K),switches=if(nrow(zz)>1) colSums(abs(zz[-1,,drop=FALSE]-zz[-nrow(zz),,drop=FALSE])) else rep(0,K))
    }))
  }
  out
}
