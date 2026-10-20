library(arm)
library(rstan)
library(rstanarm)
library(bayesplot)
library(combinat)

# Racine et al. (1986)


## data

racine <- matrix(NA, 4,3)
racine[1,] <- c(-0.86,5,0)
racine[2,] <- c(-0.3,5,1)
racine[3,]<- c(-0.05,5,3)
racine[4,] <- c(0.73, 5,5)

n <- 4

y <- racine[,3]
n_i <- racine[,2]
x <- racine[,1]
z.x <-(x-mean(x))/(2*sd(x))
input_weakly_inf <- 0

###########################
## Prior predictive checks
##########################

source("bioassay_function.R")
# weakly informative prior simulations, before the intercept
# and then beta
res_prior_alpha <- prior_pred(y=y, N=n, n_i = n_i, S=10000,  z.x =z.x, 
                        prior_inf_intercept_location = 0,
                        prior_inf_intercept_sd = 10,
                        prior_inf_location = input_weakly_inf,
                        prior_sd = 2.5,
                        component = "alpha")
res_prior_beta <- prior_pred(y=y, N=n, n_i = n_i, S=10000,  z.x =z.x, 
                              prior_inf_intercept_location = 0,
                              prior_inf_intercept_sd = 10,
                              prior_inf_location = input_weakly_inf,
                              prior_sd = 2.5,
                              component = "beta")


# compute the level of conflict with sd = 1 and sd = 2.5
T_1 = T_2.5 = c()
for (j in 1:3){
  T_1[j]<- prior_pred(y=y, N=n, n_i = n_i, S = 10000,  z.x =z.x, 
                      prior_inf_intercept_location = 0,
                      prior_inf_intercept_sd = 10,
                      prior_inf_location = input_weakly_inf,
                      prior_sd = 1,
                      component= "beta")$p_value
  T_2.5[j] <- prior_pred(y=y, N=n, n_i = n_i, S = 10000, z.x =z.x, 
                         prior_inf_intercept_location = 0,
                         prior_inf_intercept_sd = 10,
                         prior_inf_location = input_weakly_inf,
                         prior_sd = 2.5,
                         component= "beta")$p_value
}
sum(T_1<=0.05)/1000
sum(T_2.5<=0.05)/1000


# reference mixture prior simulation
res_prior_mix <- prior_pred_mix(y = y, N=n, n_i = n_i, S=10000, 
                                 z.x = z.x,
                                 prior_inf_intercept_location = 0,
                                 prior_inf_intercept_sd = 10,
                                 prior_inf_location = 0,
                                 prior_noninf_location= input_weakly_inf,
                                 prior_inf_sd = 1,
                                 prior_noninf_sd = 2.5,
                                 threshold = 0.001)
# predictive mixture prior simulation
res_prior_mix2 <- prior_pred_mix(y = y, N=n, n_i = n_i, S=10000, 
                                z.x = z.x,
                                prior_inf_intercept_location = 0,
                                prior_inf_intercept_sd = 10,
                                prior_inf_location = sum(z.x*y),
                                prior_noninf_location= input_weakly_inf,
                                prior_inf_sd = 1,
                                prior_noninf_sd = 2.5,
                                threshold = 0.001)
# predictive mixture prior simulation with adjusted intercept
res_prior_mix3 <- prior_pred_mix(y = y, N=n, n_i = n_i, S=10000, 
                                 z.x = z.x,
                                 prior_inf_intercept_location = sum(y),
                                 prior_inf_intercept_sd = 1,
                                 prior_inf_location = sum(z.x*y),
                                 prior_noninf_location= input_weakly_inf,
                                 prior_inf_sd = 1,
                                 prior_noninf_sd = 2.5,
                                 threshold = 0.001)


## Fig.3

# adj with informative prior
res_prior_beta_inf <- prior_pred(y=y, N=n, n_i = n_i, S=10000,  z.x =z.x, 
                             prior_inf_intercept_location = 0,
                             prior_inf_intercept_sd = 10,
                             prior_inf_location = input_weakly_inf,
                             prior_sd = 1,
                             component = "beta")
pdf(file="images/prior_int_inf.pdf", width=9, height=6.5)
color_scheme_set(scheme = "red")
ppc_intervals(y, res_prior_beta_inf$y_prior, size=1.5)+
  scale_x_continuous(labels=round(z.x,2))+
  xaxis_text(on =TRUE, size=22)+
  yaxis_text(on =TRUE, size=22)+
  labs(x="log(dose)", y ="y")+
  theme(axis.title.x = element_text( size=22),
        axis.title.y =element_text(size=22))+
  #geom_hline(yintercept=2, linetype="dashed", color = "blue")+
  ggtitle("Informative")+
  theme(plot.title = element_text(hjust = 0.5, size =rel(2.6)))+
  legend_text(size=rel(4))
dev.off()


# a

pdf(file="images/prior_int_weakly.pdf", width=9, height=6.5)
color_scheme_set(scheme = "red")
ppc_intervals(y, res_prior_beta$y_prior, size=1.5)+
  scale_x_continuous(labels=round(z.x,2))+
  xaxis_text(on =TRUE, size=22)+
  yaxis_text(on =TRUE, size=22)+
  labs(x="log(dose)", y ="y")+
  theme(axis.title.x = element_text( size=22),
        axis.title.y =element_text(size=22))+
  #geom_hline(yintercept=2, linetype="dashed", color = "blue")+
  ggtitle("Weakly informative")+
  theme(plot.title = element_text(hjust = 0.5, size =rel(2.6)))+
  legend_text(size=rel(4))
dev.off()


# b

pdf(file="images/prior_int_mixture.pdf", width=9, height=6.5)
color_scheme_set(scheme = "red")
ppc_intervals(y, res_prior_mix$y_prior_int[res_prior_mix$kk,,], size =1.5)+
  scale_x_continuous(labels=round(z.x,2))+
  xaxis_text(on =TRUE, size=22)+
  yaxis_text(on =TRUE, size=22)+
  labs(x="log(dose)", y ="y")+
  theme(axis.title.x = element_text( size=22),
        axis.title.y =element_text(size=22))+
 # geom_hline(yintercept=3, linetype="dashed", color = "blue")+
  ggtitle("Mixture (reference)")+
  theme(plot.title = element_text(hjust = 0.5, size =rel(2.6)))+
  legend_text(size=rel(4))
dev.off()


# c
df <- data.frame(z.x=z.x, yy=c(1,2,2,4) )
pdf(file="images/prior_int_predictive.pdf", width=9, height=6.5)
color_scheme_set(scheme = "red")
ppc_intervals(y, res_prior_mix2$y_prior_int[res_prior_mix2$kk,,], size =1.5)+
  #geom_line(aes(x=z.x, y=yy), data =df)+
  scale_x_continuous(labels=round(z.x,2))+
  xaxis_text(on =TRUE, size=22)+
  yaxis_text(on =TRUE, size=22)+
  labs(x="log(dose)", y ="y")+
  theme(axis.title.x = element_text( size=22),
        axis.title.y =element_text(size=22))+
  ggtitle("Mixture (predictive)")+
  theme(plot.title = element_text(hjust = 0.5, size =rel(2.6)))+
  #geom_segment(aes(x=z.x[1], y=yy[1], xend=z.x[2],yend= yy[2]), data=df)+
  legend_text(size=rel(4))
dev.off()

# # d
df <- data.frame(z.x=z.x, yy=c(1,2,2,4) )
pdf(file="images/prior_int_predictive_intercept.pdf", width=9, height=6.5)
color_scheme_set(scheme = "red")
ppc_intervals(y, res_prior_mix3$y_prior_int[1,,], size =1.5)+
  #geom_line(aes(x=z.x, y=yy), data =df)+
  scale_x_continuous(labels=round(z.x,2))+
  xaxis_text(on =TRUE, size=22)+
  yaxis_text(on =TRUE, size=22)+
  labs(x="log(dose)", y ="y")+
  theme(axis.title.x = element_text( size=22),
        axis.title.y =element_text(size=22))+
  ggtitle("Mixture (predictive)")+
  theme(plot.title = element_text(hjust = 0.5, size =rel(2.6)))+
  #geom_segment(aes(x=z.x[1], y=yy[1], xend=z.x[2],yend= yy[2]), data=df)+
  legend_text(size=rel(4))
dev.off()



##############################
## CLASSICAL GLM
###########################



M_1 <- glm(y/n_i~ z.x, family =binomial(link="logit"), weights= n_i)
display(M_1)

#########################################
## Bayesian weakly informative (bayesglm)
#########################################


M_2 <-  bayesglm(y/n_i~ z.x, family =binomial(link="logit"), 
                 weights =n_i, scaled = FALSE)
display(M_2)

#########################################
## Bayesian weakly informative (stan_glm)
#########################################

M_3 <- stan_glm(y/n_i~ z.x, family =binomial(link="logit"), 
                weights =n_i,
                prior = cauchy(0,2.5),
                prior_intercept= cauchy(0,10))
#get_stanmodel(M3$stanfit)
print(M_3)


#######################################
## Bayesian weakly informative (stan)
#######################################


data <- list(y=y, N=n, trials =n_i, z_x=z.x, 
             weights = n_i,
             prior_inf_location = input_weakly_inf)
M_4  <-stan(file = "racine.stan", data= data, chains =4, 
            iter = 2000)
fit4 <- extract(M_4)
print(M_4, pars =c("alpha", "beta"))
posterior_weakly <- as.matrix(M_4)
ppc_dens_overlay(y, fit4$y_rep)




#######################################
## Bayesian mixture (stan)
#######################################

# reference mixture



data <- list(y=y, N=n, trials =n_i, z_x=z.x, 
             psi = res_prior_mix$psi,
             prior_inf_intercept_location = 0,
             prior_inf_intercept_sd =10,
             prior_inf_location = input_weakly_inf,
             prior_noninf_location = input_weakly_inf,
             weights = n_i)
M_5  <-stan(file = "racine_mix.stan", data= data, chains =4, 
            iter = 2000)
print(M_5, pars =c("alpha", "beta"))
fit5 <- extract(M_5)
print(M_5, pars =c("alpha", "beta"))
posterior_mix <- as.matrix(M_5)
ppc_dens_overlay(y, fit5$y_rep)



# predictive mixture



data2 <- list(y=y, N=n, trials =n_i, z_x=z.x, 
             psi = res_prior_mix2$psi,
             prior_inf_intercept_location = 0,
             prior_inf_intercept_sd = 10,
             prior_inf_location = sum(z.x*y),
             prior_noninf_location = input_weakly_inf,
             weights = n_i)
M_5  <-stan(file = "racine_mix.stan", data= data2, chains =4, 
            iter = 2000)

fit5 <- extract(M_5)
print(M_5, pars =c("alpha", "beta"))
posterior_pred <- as.matrix(M_5)
ppc_dens_overlay(y, fit5$y_rep)


# predictive mixture with adjusted intercept


data3 <- list(y=y, N=n, trials =n_i, z_x=z.x, 
              psi = res_prior_mix2$psi,
              prior_inf_intercept_location = sum(y),
              prior_inf_intercept_sd =1,
              prior_inf_location = sum(z.x*y),
              prior_noninf_location = input_weakly_inf,
              weights = n_i)
M_6  <-stan(file = "racine_mix.stan", data= data3, chains =4, 
            iter = 2000)

fit6 <- extract(M_6)
print(M_6, pars =c("alpha", "beta"))
posterior_pred2 <- as.matrix(M_6)
ppc_dens_overlay(y, fit6$y_rep)


# Fig. 4 
model_names <- c("Weakly", "Mixture_ref", "Mixture_pred")
pdf(file="images/beta_bayesplot.pdf", width =9, height =8)
color_scheme_set(scheme = "gray")
gl_posterior <- cbind(posterior_weakly[,1], 
                      posterior_mix[,1], 
                      posterior_pred[,1])
colnames(gl_posterior)<-c("beta1", "beta2", "beta3")
mcmc_areas(gl_posterior, pars=c("beta1", "beta2", "beta3"))+
  xaxis_text(on =TRUE, size=rel(2.9))+
  yaxis_text(on =TRUE, size=rel(2.9))+
  scale_y_discrete(labels = ((parse(text= model_names))))+
  ggtitle("log(dose)")+
  theme(plot.title = element_text(hjust = 0.5, size =rel(2.6)))
dev.off()

# Fig 4. (intercepts)
model_names <- c("Weakly", "Mixture_ref", "Mixture_pred", "Mixture_pred_intercept")
pdf(file="images/alpha_bayesplot.pdf", width =9, height =8)
color_scheme_set(scheme = "gray")
gl_posterior <- cbind(posterior_weakly[,2], 
                      posterior_mix[,2], 
                      posterior_pred[,2],
                      posterior_pred2[,2])
colnames(gl_posterior)<-c("alpha1", "alpha2", "alpha3", "alpha4")
mcmc_areas(gl_posterior, pars=c("alpha1", "alpha2", "alpha3", "alpha4"))+
  xaxis_text(on =TRUE, size=rel(2.9))+
  yaxis_text(on =TRUE, size=rel(2.9))+
  scale_y_discrete(labels = ((parse(text= model_names))))+
  ggtitle("log(dose)")+
  theme(plot.title = element_text(hjust = 0.5, size =rel(2.6)))
dev.off()




