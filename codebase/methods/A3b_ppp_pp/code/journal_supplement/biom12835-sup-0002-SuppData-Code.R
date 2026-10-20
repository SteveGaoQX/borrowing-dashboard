###########################################################
###      Finding z_1-c/2 so that type I error = a_d     ###
###  Nikolakopoulos et al, "Dynamic borrowing through   ###
###   adaptive power priors that control type I error"  ###
###########################################################


# See below for defining the function

aD <- 0.065

# Value for known Variance
sR=1
# Sample size of the new trial
n1=50;
# True mean (0 for type I error)
mR=0
# Prior mean
m0=0.4
# Sample size on which the prior is based on
n0=25
# 
s0 <- sR/n0
### 
# Define "significance level", defined as 1-eta in the paper
sig  <- 0.05
# Defining the s.d. of the predictive distribution
sP <- sqrt(sR/n0+sR/n1)

# Check if m0 > CV so that power> 50%
# m0 should be greater than
Ca2 <- -(sqrt(sR)*sqrt(n0+n1)*qnorm(sig)+n0*m0)/n1

As <- -(((-(sqrt(sR)*sqrt(n0+n1)*qnorm(sig)+n0*m0))/(n1*sP))-m0/sP)

#analytical type I error of fixed gamma

pnorm(sqrt(sR)*(sqrt(n0+n1)*qnorm(sig)+n0*m0)/sqrt(n1*sR))


## First run the function below

# Values
# R: number of simulated datasets from normal distribution
# n0: sample size of prior
# m0: mean of prior
# aD: desired type I error
# sig: 1-eta defined in the manuscript, "significance" of the Bayesian posterior test
# sR: true variance
# tol: stop searching if difference between two consecutive searches is < tol
# seed: R seed for replication of results

find.S(R=1e6,n0=5,n1=50,m0=.4,aD=0.065,sig=0.05,sR=1,tol=0.00001,seed=1010)

# Results
# Z_1-c/2 : as defined in the manuscript, calibration parameter for type I error control
# sigma pred: standard deviation of the predictive distribution
# maximum Z_1-c/2 : Z_1-c/2 that gives type I error equal to full borrowing, see text
# minm0 : minimum prior mean, given prior mean has to be larger than this for calculations to hold
# type I er with A =1: type I error of full borrowing


##################################### Function for finding z_1-c/2 #######################

n0=5;n1=50;aD=0.065;m0=0.3
sig=0.05
tol=0.0001
find.S <- function(R=1e6,n0=5,n1=50,m0=.4,aD=0.065,sig=0.05,sR=1,tol=0.0001,seed=1010) {
set.seed(seed)
s0 <- sR/n0
mR = 0 
sP <- sqrt(sR/n0+sR/n1)
As <- -(((-(sqrt(sR)*sqrt(n0+n1)*qnorm(sig)+n0*m0))/(n1*sP))-m0/sP)
minm0<- -(sqrt(sR)*sqrt(n0+n1)/(n0+n1))*qnorm(0.05)

X <- rnorm(R,mR,sqrt(sR/n1))
uL=min(As,1)
lL=0
S=min(As,1)
t1 <- ex.t1<- pnorm((sqrt(sR)*sqrt(n0+n1)*qnorm(sig)+n0*m0)/sqrt(sR*n1))
t2=0
if (t1<aD){S <- As} else {

while ((abs(t1-t2)>tol)& (abs(uL-lL)>tol))  {
if (t2!=0) {t1=t2}
	while ((t1>aD) & (abs(uL-lL)>tol)) {
	uL = S
	lL=lL
	S=mean(c(lL,uL))
	B<- 2*pnorm(-S)
	A1 <-   ifelse(
	(((X>(m0+(sP)*qnorm(1-B/2)))) |((X<(m0+(sP)*qnorm(B/2))))),(s0/(
	(((X-m0)/qnorm(1-B/2))^2)-sR/n1))
	,1)
	t1 <-sum(((A1*n0*m0+X*n1)/(A1*n0+n1)+ sqrt(sR/(A1*n0+n1))*qnorm(sig))>0)/R
	
	
} 
 
if (t1<pnorm((sqrt(n0+n1)*qnorm(sig)+n0*m0)/sqrt(sR*n1))) {t2=t1}
o=0
while ((t2<aD) & (abs(uL-lL)>tol)) {
o=o+1
	uL = uL
	lL=S
	S=mean(c(lL,uL))
	B<- 2*pnorm(-S)
	A1 <-   ifelse(
	(((X>(m0+(sP)*qnorm(1-B/2)))) |((X<(m0+(sP)*qnorm(B/2))))),(s0/(
	(((X-m0)/qnorm(1-B/2))^2)-sR/n1))
	,1)
	t2 <-sum(((A1*n0*m0+X*n1)/(A1*n0+n1)+ sqrt(sR/(A1*n0+n1))*qnorm(sig))>0)/R
}  
				}


					}

vals <- c(S,sP,As,minm0,ex.t1)
labls <- c("Z_1-c/2","sigma pred","maximum Z_1-c/2","minm0","type I er with A =1")

return(cbind(labls,vals))
							}

find.S(R=1e6,n0=25,n1=50,m0=.4,aD=0.065,sig=0.05,sR=1,tol=0.0001,seed=1010)

