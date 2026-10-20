# simulation from a normal model with normal priors

true.par <- 10
n <- 100
theta0 <- 0
sigmap <- 4
sigmaq <- 400


s <- rnorm(n, true.par, 1)
s_bar <- mean(s)
p_value_p <- 2*(1-pnorm(  abs(s_bar-theta0)/(  (sigmap)^2+(1/n) )^(1/2) ))
# p_value_mix <- 2*(1-psi*pnorm(  abs(s_bar-theta0)/(  (sigmaq)^2+(1/n)  )^(1/2) ) - 
#     (1-psi)*pnorm(  abs(s_bar-theta0)/(  (sigmap)^2+(1/n)  )^(1/2) ) )

psi_function <- function(psi){
  2*(1-psi*pnorm(  abs(s_bar-theta0)/(  (sigmaq)^2+(1/n)  )^(1/2) ) - 
      (1-psi)*pnorm(  abs(s_bar-theta0)/(  (sigmap)^2+(1/n)  )^(1/2) ) )
}

psi_sel <- seq(0, 1, by = 0.01)
psi_final <- function(psi_sel){
  J <- length(psi_sel)
  res <- c()
 for (j in 1:J){
  res[j] <-  psi_function(psi_sel[j])
 }
  seq <- (1:J)[res > 0.25] 
  return(psi_sel[min(seq)])
}
#optim(0.1, psi_function, method ="Brent", lower=0, upper = 1)

pdf(file="Images/normalnoconfilct.pdf", height =6, width =10)
psi <- psi_final(psi_sel = psi_sel)
par(mfrow=c(1,1), oma =c(1,1,1,1))
curve(dnorm(x, mean = s_bar, sd = (sigmap^2+1/n)^(1/2)), 
  xlim=c(min(-25, s_bar-3),max(25, s_bar+3)),
  xlab = "y", cex.lab =1.6,
  ylab=expression(m[T]), ylim = c(0, 0.12), main = 
    bquote(M[T]^pi==.(round(psi_function(psi),2))~ ";" ~  
             M[T]^p==.(round(p_value_p,2)) ~ ";" ~ psi == .(round(psi,2))   ), cex.main=1.5)  
abline(v=s_bar, col="red")


curve(psi*dnorm(x, mean = theta0, sd = (sigmaq^2+1/n)^(1/2)    ) +
    (1-psi)*dnorm(x, mean = theta0, sd = (sigmap^2+1/n)^(1/2)), lty =2,  
    add=TRUE)
abline(v=s_bar, col="red")
legend(min(-27.5, s_bar-3), 0.123, c(expression(N(theta[0], tau^2+1/n)), 
  expression(psi*N(theta[0], c*tau^2+1/n)+(1-psi)*
      N(theta[0], tau^2+1/n))), lty =c(1,2), cex=1.3, bty = "n")
dev.off()



curve(psi_function)
abline(h = 0.1, col="red" )



