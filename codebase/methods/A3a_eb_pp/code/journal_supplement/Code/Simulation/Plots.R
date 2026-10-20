# Plots for simulation study
## Plot function -----------------------------------------------------------------------------------

oc.plot <- function(object, x=names(list[[1]]), col, lty, ...){
  par(las=1, mar=c(4.5, 4, 1, 2) + 0.1)
  len <- length(object)
  plot(x, object[[1]], ty='n', ...)
  for(i in 1:len){
    lines(x, object[[i]], col=col[i], lty=lty[i], lwd=3)
  }
}

prior.names <- c("MAP FB", "MAP EB $\\tau$", "NPP FB", "NPP EB $\\vec\\delta$", "NPP Separate $\\vec\\delta$")
mylegend <- function(loc, 
                     text= c("MAP FB", "MAP EB $\\tau$", "NPP FB",
                             "NPP EB $\\vec\\delta$", "NPP Separate $\\vec\\delta$"),
                     lty=1,
                     cols=1:n.models,
                     ...) {
  legend(loc, lty=lty, col=cols, legend=text, cex=0.8,...)
}

mylegend2 <- function(loc, 
                      text=c( "EB Combined",
                              "EB Separate",
                              "EB Pooled",
                              "No Historical"
                      ),
                      lty=1,
                      cols=(1:n.models)[-c(1,2,3,8)],
                      ...) {
  legend(loc, lty=lty, col=cols, legend=text, cex=0.8,...)
}





## Simulation Scenario 1 ------------------------------------------------------------------------

## Power prior methods

## S1:Setup -----------------------------------------------------------------------------

par(las=1, mar=c(4, 4, 1.8, 2) + 0.1)
load("data/Study_Rand-5.rda")


mse.list <- mse.list[c(2,1,3,9)]
pow.list <- pow.list[c(2,1,3,9)]
t1e.list <- t1e.list[c(2,1,3,9)]
ess.list <- ess.list[c(2,1,3,9)]
logratio.list <- logratio.list[c(2,1,3,9)]


n.models <- 4
COLS <- c(2,"darkorchid1",3,"gray34")
LTYS <- c(1,2,3,2)


## ESS plot ----------------------------------------------------------------


par(las=1, mar=c(4, 4, 1.8, 2) + 0.1)
oc.plot(object=ess.list[-4],
        x=seq(0,1,len=100),
        col=COLS[-4],
        lty=LTYS,
        xlim=c(0,1),
        ylim=c(00,250),
        xlab='$\\theta$', 
        ylab='Prior sample size'
)

legend("topleft",
       lty=LTYS[c(2,1,3)],
       col =  COLS[c(2,1,3)],
       legend=c("EB Combined","EB Separate","EB Pooled")[c(2,1,3)],
       lwd=2)


abline(v=0.65, lty=2, col="grey")

## MSE -----------------------------------------------------------------
par(las=1, mar=c(4, 4, 1.8, 2) + 0.1)
oc.plot(object=mse.list, x=seq(0,1,len=100),
        col=COLS,
        lty=LTYS,
        ylim=c(0,.006),
        xlim=c(0.45,0.85),
        xlab='$\\theta$', ylab='Mean Squared Error ($\\times 10^{-3}$)', 
        yaxt='n')
axis(2, at=seq(0,0.006, len=7), labels=seq(0,0.006, len=7)*1000)

abline(v=0.65, lty=2, col="grey")

## Power ---------------------------------------------------------------------------
par(las=1, mar=c(4, 4, 1.8, 2) + 0.1)

oc.plot(x=seq(0,0.85, length =200),
        object=pow.list,
        col=COLS,
        lty=LTYS,
        ylim=c(.0,1),
        xlim=c(0.45,0.85),
        xlab='$\\theta$', ylab='Power'
)

abline(v=0.65, lty=2, col="grey")


## Type 1 error---------------------------------------------------------------------------
par(las=1, mar=c(4, 4, 1.8, 2) + 0.1)

oc.plot(x=seq(0,0.9, length =200),
        
        object=t1e.list,
        col=COLS,
        lty=LTYS,
        ylim=c(0,.3),
        xlim=c(0.45,0.85),
        xlab='$\\theta$', ylab='Type I Error'
)

legend("topleft",
       lty=LTYS[c(2,1,3,4)],
       col =  COLS[c(2,1,3,4)],
       legend=c("EB Combined","EB Separate","EB Pooled","No Historical")[c(2,1,3,4)],
       lwd=2)

abline(v=0.65, lty=2, col="grey")

## Ratio ---------------------------------------------------------------------------
par(las=1, mar=c(4, 4, 1.8, 2) + 0.1)

oc.plot(object=logratio.list, x=seq(0.45,0.85, len=200),
        col=COLS,
        lty=LTYS,
        ylim=c(0,log(500)),
        xlim=c(0.45,0.85),
        xlab='$\\theta$',  ylab='Power/Type 1 Error',
        yaxt='n')
axis(side=2, at=log(c(1,3,10,30,100,300)), labels=c(1,3,10,30,100,300))
abline(v=0.65, lty=2, col="grey")


## MAP and other methods

## Setup --------------------------------------------------------------------------

par(las=1, mar=c(4, 4, 2, 2) + 0.1)
load("data/Study_rand-5.rda")

mse.list.all <- mse.list[c(2,4,5,6,7,8,9)]
pow.list.all <- pow.list[c(2,4,5,6,7,8,9)]
t1e.list.all <- t1e.list[c(2,4,5,6,7,8,9)]
ess.list.all <- ess.list[c(2,4,5,6,7,8)]
logratio.list.all <- logratio.list[c(2,4,5,6,7,8,9)]


n.models <-7
LTY <-c(1,1,2,1,2,3,2)
COLS <- c("red","darkorange","darkorange3","darkblue", "blue1","royalblue1", "gray34")

## ESS ---------------------------------------------------------------------------------------

par(las=1, mar=c(4, 4, 2, 2) + 0.1)
oc.plot(object=ess.list.all,
        x=seq(0,1,len=100),
        col=COLS[-7], lty=LTY,
        xlim=c(0,1),
        ylim=c(00,250),
        xlab='$\\theta$', ylab='Prior sample size')

legend("topleft",
       lty=LTY[-8],
       col =  COLS[-8],
       legend=c("EB Combined","MAP","MAP Robust","FB $\\rho=0$","FB $\\rho=0.5$","FB Pooled"),
       lwd=2)


abline(v=0.65, lty=2, col="grey")

## MSE ----------------------------------------------------------------
par(las=1, mar=c(4, 4, 2, 2) + 0.1)
oc.plot(object=mse.list.all, x=seq(0,1,len=100),
        col=COLS, lty=LTY,
        ylim=c(0,.006),
        xlim=c(0.45,0.85),
        xlab='$\\theta$', ylab='Mean Squared Error ($\\times 10^{-3}$)', 
        yaxt='n')
axis(2, at=seq(0,0.006, len=7), labels=seq(0,0.006, len=7)*1000)


abline(v=0.65, lty=2, col="grey")

## Power --------------------------------------------------------------------------
par(las=1, mar=c(4, 4, 2, 2) + 0.1)
oc.plot(x=seq(0,0.85, length =200),
        object=pow.list.all,
        col=COLS, lty=LTY,
        ylim=c(0,1),
        xlim=c(0.45,0.85),
        xlab='$\\theta$', ylab='Power'
)



abline(v=0.65, lty=2, col="grey")

## -Type I error -----------------------------------------------------------------------
par(las=1, mar=c(4, 4, 2, 2) + 0.1)
oc.plot(x=seq(0,0.9, length =200),
        
        object=t1e.list.all,
        col=COLS, lty=LTY,
        ylim=c(0,.3),
        xlim=c(0.45,0.85),
        xlab='$\\theta$', ylab='Type I Error'
)

legend("topleft",
       lty=LTY,
       col =  COLS,
       legend=c("EB Combined","MAP","MAP Robust","FB $\\rho=0$","FB $\\rho=0.5$","FB Pooled","No Historical"),
       lwd=2)

abline(v=0.65, lty=2, col="grey")


## Ratio  -------------------------------------------------------
par(las=1, mar=c(4, 4, 1.8, 2) + 0.1)



oc.plot(object=logratio.list.all, x=seq(0.45,0.85,len=200),
        col=COLS, lty=LTY,
        ylim=c(0,log(500)),
        xlim=c(0.45,0.85),
        xlab='$\\theta$',  ylab='Power/Type 1 Error',
        yaxt='n')
axis(side=2, at=log(c(1,3,10,30,100,300)), labels=c(1,3,10,30,100,300))
abline(v=0.65, lty=2, col="grey")




## Simulation Scenario 2 ---------------------------------------------------------------

## Power prior methods --------------------------------------------------

## -S2 setup---------------------------------------------------------------
par(las=1, mar=c(4, 4, 1.8, 2) + 0.1)


load("data/Study_rand-75.rda")

mse.list <- mse.list[c(2,1,3,9)]
pow.list <- pow.list[c(2,1,3,9)]
t1e.list <- t1e.list[c(2,1,3,9)]
ess.list <- ess.list[c(2,1,3,9)]
logratio.list <- logratio.list[c(2,1,3,9)]

LTYS <- c(1,2,3,2)
n.models <- 4
COLS <- c(2,"darkorchid1",3,"gray34")

## ESS -----------------------------------------------


par(las=1, mar=c(4, 4, 1.8, 2) + 0.1)
oc.plot(object=ess.list[-4],
        x=seq(0,1,len=100),
        col=COLS[-4],
        lty=LTYS,
        xlim=c(0,1),
        ylim=c(00,500),
        xlab='$\\theta$', 
        ylab='Prior sample size'
)


abline(v=0.65, lty=2, col="grey")

## MSE --------------------------------------------
par(las=1, mar=c(4, 4, 1.8, 2) + 0.1)
oc.plot(object=mse.list, x=seq(0,1,len=100),
        col=COLS, lty=LTYS,
        ylim=c(0,.006),
        xlim=c(0.45,0.85),
        xlab='$\\theta$', ylab='Mean Squared Error ($\\times 10^{-3}$)', 
        yaxt='n')
axis(2, at=seq(0,0.006, len=7), labels=seq(0,0.006, len=7)*1000)

abline(v=0.65, lty=2, col="grey")


## Power ---------------------------------------------------------
par(las=1, mar=c(4, 4, 1.8, 2) + 0.1)

oc.plot(x=seq(0,0.85, length =200),
        object=pow.list,
        col=COLS, lty=LTYS,
        ylim=c(0,1),
        xlim=c(0.45,0.85),
        xlab='$\\theta$', ylab='Power'
)

abline(v=0.65, lty=2, col="grey")


## Type 1 Error ----------------------------------------------------------
par(las=1, mar=c(4, 4, 1.8, 2) + 0.1)

oc.plot(x=seq(0,0.9, length =200),
        object=t1e.list,
        col=COLS, lty=LTYS,
        ylim=c(0,.3),
        xlim=c(0.45,0.85),
        xlab='$\\theta$', ylab='Type I Error'
)

abline(v=0.65, lty=2, col="grey")

## Ratio ------------------------------------------------------------------
par(las=1, mar=c(4, 4, 1.8, 2) + 0.1)

oc.plot(object=logratio.list, x=seq(0.45,0.85, len=200),
        col=COLS, lty=LTYS,
        ylim=c(0,log(500)),
        xlim=c(0.45,0.85),
        xlab='$\\theta$',  ylab='Power/Type 1 Error',
        yaxt='n')
axis(side=2, at=log(c(1,3,10,30,100,300)), labels=c(1,3,10,30,100,300))
abline(v=0.65, lty=2, col="grey")



## Other methods -----------------------------------------

par(las=1, mar=c(4, 4, 2, 2) + 0.1)
load("data/Study_rand-75.rda")

mse.list.all <- mse.list[c(2,4,5,6,7,8,9)]
pow.list.all <- pow.list[c(2,4,5,6,7,8,9)]
t1e.list.all <- t1e.list[c(2,4,5,6,7,8,9)]
logratio.list.all <- logratio.list[c(2,4,5,6,7,8,9)]
ess.list.all <- ess.list[c(2,4,5,6,7,8,9)]


n.models <-7
LTY <- c(1,1,2,1,2,3,2)

COLS <- c("red","darkorange","darkorange3","darkblue", "blue1","royalblue1", "gray34")

## ESS -----------------------------------------------

par(las=1, mar=c(4, 4, 2, 2) + 0.1)
oc.plot(object=c(ess.list.all),
        x=seq(0,1,len=100),
        col=COLS[-7], lty=LTY,
        xlim=c(0,1),
        ylim=c(00,500),
        xlab='$\\theta$', ylab='Prior sample size')


abline(v=0.65, lty=2, col="grey")

## MSE ---------------------------------------------------------------------------
par(las=1, mar=c(4, 4, 2, 2) + 0.1)
oc.plot(object=mse.list.all, x=seq(0,1,len=100),
        col=COLS, lty=LTY,
        ylim=c(0,.006),
        xlim=c(0.45,0.85),
        xlab='$\\theta$', ylab='Mean Squared Error ($\\times 10^{-3}$)', 
        yaxt='n')
axis(2, at=seq(0,0.006, len=7), labels=seq(0,0.006, len=7)*1000)
abline(v=0.65, lty=2, col="grey")



## Power -------------------------------------------------
par(las=1, mar=c(4, 4, 2, 2) + 0.1)
oc.plot(x=seq(0,0.85, length =200),
        object=pow.list.all,
        col=COLS, lty=LTY,
        ylim=c(.0,1),
        xlim=c(0.45,0.85),
        xlab='$\\theta$', ylab='Power'
)

abline(v=0.65, lty=2, col="grey")

## Type I error -----------------------------------------------------
par(las=1, mar=c(4, 4, 2, 2) + 0.1)
oc.plot(x=seq(0,0.9, length =200),
        
        object=t1e.list.all,
        col=COLS, lty=LTY,
        ylim=c(0,.3),
        xlim=c(0.45,0.85),
        xlab='$\\theta$', ylab='Type I Error'
)

abline(v=0.65, lty=2, col="grey")


## Ratio --------------------------------------------------------
par(las=1, mar=c(4, 4, 1.8, 2) + 0.1)

oc.plot(object=logratio.list.all, x=seq(0.45,0.85, len=200),
        col=COLS, lty=LTY,
        ylim=c(0,log(500)),
        xlim=c(0.45,0.85),
        xlab='$\\theta$',  ylab='Power/Type 1 Error',
        yaxt='n')
axis(side=2, at=log(c(1,3,10,30,100,300)), labels=c(1,3,10,30,100,300))
abline(v=0.65, lty=2, col="grey")

