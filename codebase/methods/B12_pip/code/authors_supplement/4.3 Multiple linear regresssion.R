library(lasso2)
library(bayesplot)
library(ggplot2)
library(rstan)
library(mvtnorm)
library(arm)
library(rstanarm)


## data

data(Prostate)
S <- 2000
N <- dim(Prostate)[1]
X <- cbind(rep(1,N), Prostate[,1:8])
p <- dim(Prostate)[2]
y <- Prostate[, p]

beta_names_expr=c()
beta_names_expr[1]=expression(beta[1])
beta_names_expr[2]=expression(beta[2])
beta_names_expr[3]=expression(beta[3])
beta_names_expr[4]=expression(beta[4])
beta_names_expr[5]=expression(beta[5])
beta_names_expr[6]=expression(beta[6])
beta_names_expr[7]=expression(beta[7])
beta_names_expr[8]=expression(beta[8])
beta_names_expr[9]=expression(beta[9])
beta_names <- paste0("beta[", 9:1, "]")


################################
## CLASSICAL LM
################################

mod.lm <- lm(lpsa~., data =Prostate)
mod.lm <- lm(y~., data =Prostate[1:N,] )
mod.lm$coefficients

###################################
## LASSO
###################################

mod.lasso=l1ce(lpsa~., data = Prostate) 

summ=summary(mod.lasso)
summ$coefficients[,1]

# plot
## Fig. 5
color_scheme_set(scheme = "gray")
pdf(file="images/beta_intervals_lasso.pdf", width=6, height =5)
coefplot(summ$coefficients[,1], summ$coefficients[,2], 
         varnames=(  beta_names_expr   ), 
         cex.pts=1.2, pch.pts=15, col="black",CI=1, cex.var=1.4,
         main = "LASSO estimates")
dev.off()


#############################################
## Bayesian LM  weakly informative (rstanarm)
#############################################

mod.lm.rstanarm <- stan_glm(lpsa~., data =Prostate, 
                         family=gaussian)

prior_summary(mod.lm.rstanarm)

mod.lm.rstanarm2 <- stan_glm(lpsa~., data =Prostate, 
                             family=gaussian,
                             prior = cauchy(), 
                             prior_intercept = cauchy())

prior_summary(mod.lm.rstanarm2)
mod.rstanarm.noint <- stan_glm(lpsa~-1 +., data =Prostate)

posterior <- as.matrix(mod.lm.rstanarm)
posterior2 <- as.matrix(mod.lm.rstanarm2)

data <- list(y=y, N=N, X=X, p=p)
mod.lm.rstan <- stan(file = "prostate.stan", data= data, chains =4,
                       iter = 2000)
posterior3 <- as.array(mod.lm.rstan)

## Fig. 6

# a

pdf("images/beta_intervals_weakly.pdf")
mcmc_intervals(posterior,
               pars=c("(Intercept)", "lcavol", "lweight",
                      "age", "lbph", "svi", "lcp",
                      "gleason", "pgg45"))+
  xaxis_text(on =TRUE, size=rel(1.9))+
  yaxis_text(on =TRUE, size=rel(1.9))+
  scale_y_discrete(labels = rev((parse(text= beta_names))))+
  ggtitle("Weakly informative")+
  theme(plot.title = element_text(hjust = 0.5, size =rel(2)))+
  xlim(-2,3)
  dev.off()
mcmc_intervals(posterior2)
mcmc_intervals(posterior3, regex_pars=c("beta"))


#####################################
## Bayesian LM mixture priors (rstan)
####################################


source("prostate_function.R")


# compute psi

res_prior_mix <- prior_pred_mix(y = y, N=N, S=1000, X=X,p=p, 
                                threshold = 0.05,
                                prior_inf_location = 0,
                                prior_noninf_location = 0,
                                prior_inf_sd = 1,
                                prior_noninf_sd = 10)

#sum(as.matrix(X[,2:9])%*%as.vector(summ$coefficients[2:9,1])-y)/(N+var(y))


data_mix <- list(y=y, N=N, X=X, p=p, 
                 psi = res_prior_mix$psi,
                 prior_inf_location=0, 
                 prior_inf_sd = 1,
                 prior_noninf_location=0, 
                 prior_noninf_sd =10)
prostate_model_mix <- stan(file = "prostate_mix.stan", data= data_mix, 
                       chains =4, 
                       iter = 2000)
print(prostate_model_mix, pars=c("beta"))
posterior_mix <- as.array(prostate_model_mix)
sims_mix <- extract(prostate_model_mix)

## Fig. 6

# b
pdf("images/beta_intervals_mix.pdf")
mcmc_intervals(posterior_mix, regex_pars =c("beta"))+
  xaxis_text(on =TRUE, size=rel(1.9))+
  yaxis_text(on =TRUE, size=rel(1.9))+
  scale_y_discrete(labels = rev((parse(text= beta_names))))+
  ggtitle("Mixture")+
  theme(plot.title = element_text(hjust = 0.5, size =rel(2)))+
  xlim(-2,3)
dev.off()

## predictive informative prior

sigma2_hat <- sum(summ$residuals^2)/N
  #sum(summ$residuals^2)/N
mean_inf <- sum(y)/(N*sigma2_hat)
  #sum(as.matrix(X[,2:9])%*%as.vector(summ$coefficients[2:9,1])-y)/(N+sigma2_hat)
sd_inf <- 1
  #sqrt(sigma2_hat/(N+sigma2_hat))
data_mix2 <- list(y=y, N=N, X=X, p=p, 
                 psi = res_prior_mix$psi,
                 prior_inf_location=mean_inf, 
                 prior_inf_sd = sd_inf,
                 prior_noninf_location=0, 
                 prior_noninf_sd =10)
prostate_model_mix2 <- stan(file = "prostate_mix.stan", data= data_mix2, 
                           chains =4, 
                           iter = 2000)
print(prostate_model_mix2, pars=c("beta"))
posterior_mix2 <- as.array(prostate_model_mix2)
sims_mix2 <- extract(prostate_model_mix2)

## Fig. 6

# c
pdf("images/beta_intervals_predictive.pdf")
mcmc_intervals(posterior_mix2, regex_pars =c("beta"))+
  xaxis_text(on =TRUE, size=rel(1.9))+
  yaxis_text(on =TRUE, size=rel(1.9))+
  scale_y_discrete(labels = rev((parse(text= beta_names))))+
  ggtitle("Predictive")+
  theme(plot.title = element_text(hjust = 0.5, size =rel(2)))+
  xlim(-2,6)
dev.off()
