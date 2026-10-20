
par(las=1)

## Figure 1 ------------------------------------------------------------------
library(VGAM)

mu <- seq(0.3,.9, len=100)
M <- seq(0,300, len=100)
Z <- outer(mu,M, Vectorize(function(X,Y) dbetabinom.ab(65,100,Y*X, Y*(1-X) )))


# calculate the optimisation region
constr <- function(x0,n0, prior.a=1, prior.ab=2){
  x <- x0[order(x0/n0)]
  n <- n0[order(x0/n0)]
  
  x1 <- c(0,cumsum(x),sum(x)-cumsum(x)) + prior.a
  n1 <- c(0,cumsum(n),sum(n)-cumsum(n)) + prior.ab
  p1 <- x1/n1
  
  l <- length(x1)
  
  t <- matrix(seq(0,1, len=100), byrow = TRUE, nrow=l-1, ncol=100)
  
  mt <- (p1[-1]-p1[-l])*t + p1[-l]
  
  
  yt <- (rep(n,2)*x1[-(length(x)+1)] -  rep(x,2)*n1[-(length(x)+1)]) / 
    (rep(n,2) * mt - rep(x,2))
  
  return(list(mt,yt)  )
}


a <- constr(c(40,50,60), c(90,80,90))



ml <-mapply( Vectorize(function(X,Y) dbetabinom.ab(65,100,Y*X, Y*(1-X) )),
             unlist(t(a[[1]])),
             unlist(t(a[[2]])))

# make the plot
filled.contour(mu, M, Z, 
               col=gray(seq(0.9,.0,len = 10)),nlevels=10,
               xlab="$\\mu$", ylab="$M$",
               plot.axes = { axis(1); axis(2); 
                 lines(unlist(t(a[[1]])), unlist(t(a[[2]])), col="red", lwd=2);
                 points(unlist(t(a[[1]]))[401], unlist(t(a[[2]]))[401], col="red" , pch=19);
               })



