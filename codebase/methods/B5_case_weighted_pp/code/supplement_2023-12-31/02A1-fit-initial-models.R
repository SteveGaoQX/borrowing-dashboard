################################################################################
################################################################################
# EVENTS
################################################################################
################################################################################

# 2023-11-06 equal events per interval
cut.time.mod <- c(0, median(sim.data[sim.data$nu == 1, "t"])) 
inner.t        <- cut.time.mod[-1] # asssuming n.seg >= 3
diff           <- cut.time.mod[-1] - cut.time.mod[-length(cut.time.mod)] # asssuming n.seg >= 3
# cut.time.mod
sim.split          <- survSplit(sim.data, 
                                cut = cut.time.mod,
                                # cut = cut.time, 
                                end = "t", 
                                start = "t0", 
                                event = "nu", 
                                episode = "interval")
sim.split$interval <- factor(sim.split$interval - 1)
sim.split$expo     <- sim.split$t - sim.split$t0

### Loop 1) (idx_outer) fit models for historical events/cen and RCT events ####
## FORMULAS FOR EVENTS ALWAYS INVOLVE COVARIATES
formula2 <- formula(paste("nu ~ treat +", paste(cov.names, collapse=" + "), " + interval + offset(log(expo)) - 1"))
formula1 <- formula(paste("nu ~ treat +", paste(cov.names, collapse=" + "), " + offset(log(expo))"))
formula2_no_trt <- formula(paste("nu ~ ", paste(cov.names, collapse=" + "), " + interval + offset(log(expo)) - 1"))
formula1_no_trt <- formula(paste("nu ~ ", paste(cov.names, collapse=" + "), " + offset(log(expo))"))
if (n.seg >= 3){
  # Fit model for historical events
  sim.poisson <- glm(formula2_no_trt, 
                     family = poisson(link = "log"), 
                     data = sim.split[sim.split$external == 1, ])
  # Fit model for RCT events
  sim.poisson.lambda <- glm(formula2,
                            family = poisson(link = "log"), 
                            data = sim.split[sim.split$external == 0, ])
} else {
  # Fit model for historical events
  sim.poisson <- glm(formula1_no_trt, 
                     family = poisson(link = "log"), 
                     data = sim.split[sim.split$external == 1, ])
  names(sim.poisson$coefficients)[names(sim.poisson$coefficients) == "(Intercept)"] <- "interval1"
  # Fit model for RCT events
  sim.poisson.lambda <- glm(formula1,
                            family = poisson(link = "log"), 
                            data = sim.split[sim.split$external == 0, ])
  names(sim.poisson.lambda$coefficients)[names(sim.poisson.lambda$coefficients) == "(Intercept)"] <- "interval1"
}

################################################################################
################################################################################
# INSTANCES OF CENSORING
################################################################################
################################################################################

# 2023-11-19 equal events per interval
cut.time.cen <- c(0, median(sim.data[sim.data$nu == 0 & sim.data$external == 1, "t"])) 
inner.t.cen  <- cut.time.cen[-1] # asssuming n.seg >= 3
diff.cen     <- cut.time.cen[-1] - cut.time.cen[-length(cut.time.cen)] # asssuming n.seg >= 3
# cut.time.cen
sim.split.cen          <- survSplit(sim.data, 
                                    cut = cut.time.cen,
                                    # cut = cut.time, 
                                    end = "t", 
                                    start = "t0", 
                                    event = "nu", 
                                    episode = "interval")
sim.split.cen$interval <- factor(sim.split.cen$interval - 1)
sim.split.cen$expo     <- sim.split.cen$t - sim.split.cen$t0

sim.split$interval.cen <- 1 + as.numeric(inner.t.cen > inner.t) # 2023-11-19 only works with n.seg == 3

head(sim.split)
head(sim.split.cen)

### Loop 1) (idx_outer) fit models for historical events/cen and RCT events ####
if (n.seg >= 3){
  # Fit model for historical censoring
  sim.poisson.theta   <- glm(1 - nu ~ interval + offset(log(expo)) - 1,
                             family = poisson(link = "log"),
                             data = sim.split.cen[sim.split.cen$external == 1, ])
} else {
  # Fit model for historical censoring
  sim.poisson.theta   <- glm(1 - nu ~ offset(log(expo)),
                             family = poisson(link = "log"),
                             data = sim.split.cen[sim.split.cen$external == 1, ])
  names(sim.poisson.theta$coefficients)[names(sim.poisson.theta$coefficients) == "(Intercept)"] <- "interval1"
}
