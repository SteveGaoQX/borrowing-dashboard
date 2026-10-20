# This file contains code for Figures 2-4 and Table 1


library(StudyPrior)
par(las=1)


## data for example -------------------------------------------------------------
#http://onlinelibrary.wiley.com/doi/10.1002/14651858.CD004267.pub4/full

clinical <- data.frame(Trial = c("Shorr", "Freire", "Kollef", "Ramirez"),
                       Year =  c(    2005,      2010,    2012,      2013),
                       CC =    c(      70,        47,      50,        18),
                       nCC =   c(     111,       67,      88,        34),
                       AM =    c(      19,        15,      13,         7),
                       nAM =   c(     111,       122,      88,        34),
                       stringsAsFactors = FALSE)

library(xtable)     
clinical.table <- data.frame(Trial = paste0(clinical$Trial, " (",clinical$Year,")"),
                             "Clinical Cure" = 
                               paste0(clinical$CC, "/", clinical$nCC,
                                      " (",signif(clinical$CC/clinical$nCC*100,2),"%)"),
                             "Mortality" = 
                               paste0(clinical$AM, "/",clinical$nAM,
                                      " (",signif(clinical$AM/clinical$nAM*100,2),"%)"),
                             stringsAsFactors = FALSE)



## Figure 2 ------------------------------------------------------------------------------
library(metafor)
rma.uni(escalc(xi = clinical$CC[1:4], ni=clinical$nCC[1:4], measure="PR")) -> meta.CC

rma.uni(escalc(xi = clinical$AM[1:4], ni=clinical$nAM[1:4], measure="PR")) -> meta.AM

rbind( c("Trial","Clinical Cure"),
       cbind(
         c(paste0(clinical$Trial,' (',clinical$Year,')')),
         c(paste0(clinical$CC,'/',clinical$nCC,"  (",round(meta.CC$yi*100,digits=0),'\\%)')))
) -> text.CC


rbind( c("Trial","All Cause Mortality"),
       cbind(
         c(paste0(clinical$Trial,' (',clinical$Year,')')),
         c(paste0(clinical$AM,'/',clinical$nAM,'  (',round(meta.AM$yi*100,digits=0),'\\%)')))
) -> text.AM



rbind( c("Trial","Clinical Cure"),
       cbind(
         c(paste0(clinical$Trial,' (',clinical$Year,')')),
         c(paste0(clinical$CC,'/',clinical$nCC,"  (",round(meta.CC$yi*100,digits=0),'\\%)')))
) -> text.CC


rbind( c("Trial","All Cause Mortality"),
       cbind(
         c(paste0(clinical$Trial,' (',clinical$Year,')')),
         c(paste0(clinical$AM,'/',clinical$nAM,'  (',round(meta.AM$yi*100,digits=0),'\\%)')))
) -> text.AM





all.dat <- 
  data.frame(means = c(meta.CC$yi, meta.AM$yi),
             lower = c(meta.CC$yi - 1.96*sqrt(meta.CC$vi),
                       meta.AM$yi - 1.96*sqrt(meta.AM$vi)),
             upper = c(meta.CC$yi + 1.96*sqrt(meta.CC$vi),
                       meta.AM$yi + 1.96*sqrt(meta.AM$vi)),
             id = c(1,2,3,4,1,2,3,4),
             Study =  rep(c(paste0(clinical$Trial,' (',clinical$Year,')'))[1:4],2),
             Values = c(c(paste0(clinical$CC,'/',clinical$nCC,"  (",round(meta.CC$yi*100,digits=0),'\\%)')),
                        c(paste0(clinical$AM,'/',clinical$nAM,'  (',round(meta.AM$yi*100,digits=0),'\\%)')))
             , stringsAsFactors = FALSE)

all.dat[5,c(1,2,3)] <-NA 
all.dat[5,6] <- "Not Reported"


par(mar=c(4.1,1,3,1))
plot.new()
plot.window(ylim=c(0.5,5), xlim=c(-.75,1.2))
text(x = -0.75, y = 1:4, labels=all.dat$Study[1:4], pos = 4)
text(x = 0.9, y = 1:4, labels=all.dat$Values[1:4], pos = 4)
text(x = -0.35, y = 1:4, labels=all.dat$Values[5:8], pos = 4)
text(x=c(-0.75,-0.35,0.9), y=5, c("Study","Mortality", "Cure"), pos=4, font=2)
points(x=all.dat$means, y=all.dat$id, pch=15, cex=1.2)
segments(x0 = all.dat$lower, x1=all.dat$upper, y0=all.dat$id)
axis(side=1, at = seq(0.0,0.9,0.1))
mtext(side=1, "\\%", at=0.45, line = 2.5, cex = 1.1)



## ----fancy-xtable-thing ---------------------------------------------------------------------------------
#' Print LaTeX tables with headings over two lines
#' 
#' @param .data A data frame with at least some of the column names having a \code{separator}.
#' @param separator A regular expression that splits the top and bottom rows. If the separator is not found in the names of \code{.data}, the function returns an error (saying you should probably just use \code{print.xtable()})
#' @param xtable.align Passed to \code{xtable}: Character vector of length equal to the number of columns of the resulting table, indicating the alignment of the corresponding columns.
#' @param booktabs Should the tabular environment produced use booktabs? Set to TRUE for (my) convenience. This will cause an error if  \verb{\usepackage{booktabs}} has not been called in LaTeX.
#' @param heading_command A (simple) LaTeX control sequence (properly escaped) to apply to each heading names.
#' @param ... Arguments passed to \code{print.xtable}. You cannot pass \code{add.to.row}, \code{include.rownames}, or \code{include.colnames} as we make use of these options in this function.  
#' @return Output intended for LaTeX. A table produced using xtable where groups of column names are put in the top row. 
#' @author Hugh Parsonage
#' @examples
#' example_df <- 
#' data.frame(yr = 2001:2005, 
#'           Revenue__foo = 1:5, 
#'           Revenue__bar = 11:15, 
#'           Revenue__baz = 21:25, 
#'           ordinary = 1:5,
#'           Expense__foo = 1:5,
#'           Expense__bar = 11:15, 
#'           Expense__baz = 21:25, 
#'           Last__foo = 1:5, 
#'           Last__baz = 2:6,
#'           last = 101:105)
#' print_2heading_xtable(example_df, separator = "__")
#' @export

print_2heading_xtable <- function(.data, 
                                  separator = "__", 
                                  xtable.align = NULL, 
                                  xtable.caption = NULL,
                                  xtable.label = NULL,
                                  booktabs = TRUE, 
                                  heading_command = "\\textbf", ...){
  orig_names <- names(.data)
  if (!any(grepl(separator, orig_names))){
    stop("No separator found in column names, so there is no point in using this function. Make sure you have specified the right separator; otherwise, just use print.xtable().")
  }
  
  if (any(c("add.to.row", "include.colnames", "include.rownames") %in% names(list(...)))){
    stop("You should not pass add.to.row, include.colnames, or include.rownames to print.xtable() via this function.")
  }
  
  
  split_names <-  grep(separator, orig_names, value = TRUE)
  split_positions <- grep(separator, orig_names, value = FALSE)
  
  # get the names before the separator
  top_headers <- gsub(paste0("^(.*)", separator, ".*$"), "\\1", split_names)
  # Where in the original table is there a new top header?
  
  orig_names_no_suffix <- 
    gsub(paste0("^(.*)", separator, ".*$"), paste0("\\1", separator), orig_names)
  
  # For cmidrule{}
  position_of_header_instance <- 
    # Need to test first column
    which(orig_names_no_suffix == dplyr::lead(orig_names_no_suffix) & 
            (orig_names_no_suffix != dplyr::lag(orig_names_no_suffix) | is.na(dplyr::lag(orig_names_no_suffix))))
  
  position_of_header_final <- 
    # Need to test final column
    which((orig_names_no_suffix != dplyr::lead(orig_names_no_suffix) | is.na(dplyr::lead(orig_names_no_suffix))) &
            orig_names_no_suffix == dplyr::lag(orig_names_no_suffix))
  
  if (length(position_of_header_instance) != length(position_of_header_final)){
    stop("This is a bug. Sorry. Please provide your data frame to the grattan package maintainer.")
  }
  
  double_row_column_names <- 
    rbind(gsub("^(.*)__(.*)$", "\\1", orig_names), gsub("^(.*)__(.*)$", "\\2", orig_names))
  
  # factor etc in table to preserve order
  top_headers_widths <- 
    as.data.frame(table(factor(double_row_column_names[1,], levels = unique(double_row_column_names[1,]))))
  
  first_row <- 
    unique(double_row_column_names[1,])
  
  first_row_formatted <- 
    paste0(heading_command, "{", first_row, "}")
  
  top_row <- character(length(first_row))
  
  # Could do paste0() directly but decided that it would 
  # avoid the point which is to add \multicolumn only to the rows that call for it.
  for (ii in seq_along(first_row)){
    if (first_row[ii] %in% top_headers){
      top_row[ii] <- paste0("\\multicolumn{", top_headers_widths$Freq[ii], "}{c}{", first_row_formatted[ii], "}")
    }
  }
  rm(ii)
  
  for_latex_top_row <- 
    paste0(paste0(top_row, collapse = " & "), "\\\\")
  
  if (booktabs){
    # (lr) to avoid cmidrule touching adjacent groups
    between_row <- paste0("\\cmidrule(lr){",  position_of_header_instance, "-", position_of_header_final, "}")
  } else {
    between_row <- paste0("\\cline{",  position_of_header_instance, "-", position_of_header_final, "}")
  }
  for_latex_between_row <- 
    paste0(paste0(between_row, collapse = ""))
  
  for_latex_second_row <- 
    paste0(heading_command, "{", double_row_column_names[2,], "}")
  
  for_latex_second_row <- 
    paste0(paste0(for_latex_second_row, collapse = " & "), "\\\\")
  
  addtorow <- list()
  addtorow$pos <- list(0, 0, 0)
  addtorow$command <- 
    paste0(paste0(c(for_latex_top_row, for_latex_between_row, for_latex_second_row)), "\n")
  
  xtable::print.xtable(xtable::xtable(.data, align = xtable.align, caption=xtable.caption, label=xtable.label), 
                       type = "latex",
                       add.to.row = addtorow, 
                       include.colnames = FALSE, 
                       include.rownames = FALSE,
                       booktabs = booktabs,
                       ...)
  
}

## Table 1 -------------------------------------------------------------------------------------
library(StudyPrior)
library(INLA)

# Clinical Cure
nh <- clinical$nCC[-4]
xh <- clinical$CC[-4]


binom.PP.EB.Sep(xh, nh, N=clinical$nCC[4],X=clinical$CC[4], mix=FALSE) -> CC.sep
binom.PP.EB(xh, nh, N=clinical$nCC[4],X=clinical$CC[4], mix=FALSE) -> CC.comb
binom.PP.EB(sum(xh), sum(nh),N=clinical$nCC[4],X=clinical$CC[4], mix=FALSE) -> CC.pool

CC.delta <- list(environment(CC.sep)$ds,environment(CC.comb)$ds,environment(CC.pool)$ds )


# All cause mortality 
clinicalAM <- clinical[-1,c(1,2,5,6)]
nh <- clinicalAM$nAM[-3]
xh <- clinicalAM$AM[-3]

binom.PP.EB.Sep(xh, nh, N=clinicalAM$nAM[3],X=clinicalAM$AM[3], mix=FALSE) -> AM.sep
binom.PP.EB(xh, nh, N=clinicalAM$nAM[3],X=clinicalAM$AM[3], mix=FALSE) -> AM.comb
binom.PP.EB(sum(xh), sum(nh), N=clinicalAM$nAM[3],X=clinicalAM$AM[3], mix=FALSE) -> AM.pool

AM.delta <- list(environment(AM.sep)$ds,environment(AM.comb)$ds,environment(AM.pool)$ds )




tabdelta <- cbind(data.frame(Study = c(paste0(clinical$Trial,' (',clinical$Year,')'))[-4],
                             Cure__Sep = CC.delta[[1]][[1]],
                             Cure__Comb = CC.delta[[2]][[1]],
                             Cure__Pool = rep(CC.delta[[3]][[1]],3),
                             Mortality__Sep = c(NA,AM.delta[[1]][[1]]),
                             Mortality__Comb = c(NA,AM.delta[[2]][[1]]),
                             Mortality__Pool = c(NA,rep(AM.delta[[3]][[1]],2))))[c(3,2,1),]

#print latex
print_2heading_xtable(tabdelta,
                      digits = 2, booktabs = FALSE, xtable.align="llrrr|rrr", heading_command="",
                      xtable.label="tab:estimates", 
                      xtable.caption="Empirical Bayes $\\vec{\\hat{\\delta}}$ values based on the limited data from the Ramirez trial for mortality (7/34) and clinical cure (18/34).",
                      hline.after=c(-1,0,3))



## Distributions for Figure 3--------------------------------------------------------------------------
library(StudyPrior)
am.eb.pp <- binom.PP.EB(clinical$AM[-c(1,4)], clinical$nAM[-c(1,4)],clinical$AM[4], clinical$nAM[4])
cc.eb.pp <- binom.PP.EB(clinical$CC[-4], clinical$nCC[-4],clinical$CC[4], clinical$nCC[4])

am.eb.pp.pool <- binom.PP.EB(sum(clinical$AM[-c(1,4)]), sum(clinical$nAM[-c(1,4)]),clinical$AM[4], clinical$nAM[4])
cc.eb.pp.pool <- binom.PP.EB(sum(clinical$CC[-4]), sum(clinical$nCC[-4]),clinical$CC[4], clinical$nCC[4])

am.eb.pp.sep <- binom.PP.EB.Sep(clinical$AM[-c(1,4)], clinical$nAM[-c(1,4)],clinical$AM[4], clinical$nAM[4])
cc.eb.pp.sep <- binom.PP.EB.Sep(clinical$CC[-4], clinical$nCC[-4],clinical$CC[4], clinical$nCC[4])

am.fb.map <- binom.MAP.FB(clinical$AM[-c(1,4)], clinical$nAM[-c(1,4)])
cc.fb.map <- binom.MAP.FB(clinical$CC[-4], clinical$nCC[-4])

am.fb.rob <- conj.approx(distr = am.fb.map, type = "beta", robust = .1)
cc.fb.rob <- conj.approx(distr = cc.fb.map, type = "beta", robust = .1)



## Prior plots -------------------------------------------------------------------------


#Clinical Cure
plot(0:1,c(0,20), ty='n', xlab="$\\theta$", ylab="Prior density", xlim=c(0.2,.9), las=1)
#EB Combined
p.cc.eb.pp <- function(p)  cc.eb.pp(p,0)
curve(p.cc.eb.pp, add=TRUE, lty=1, col=2, n=500, lwd=3)
#EB Pooled
p.cc.eb.pp.pool <- function(p)  cc.eb.pp.pool(p,0)
curve(p.cc.eb.pp.pool, add=TRUE,  col=3, n=500, lwd=3, lty=3)
#EB Separate
p.cc.eb.pp.sep <- function(p)  cc.eb.pp.sep(p,0)
curve(p.cc.eb.pp.sep, add=TRUE,  col='darkorchid1', n=500, lwd=3, lty=2)
#MAP
p.cc.fb.map <- cc.fb.map
curve(p.cc.fb.map, add=TRUE, lty=1, col="darkorange", n=500, lwd=3)
#Robust

lines(seq(0,1, len=500), eval.mixture.prior(seq(0,1, len=500), mixture.prior = cc.fb.rob), col="darkorange3", lwd=3, lty=2)
#No Historical
# lines(seq(0,1, len=500),dbeta(seq(0,1, len=500), clinical$CC[4]+1, clinical$nCC[4]-clinical$CC[4]+1), lwd=3, lty=2)
points(x=clinical$CC/clinical$nCC, y=rep(0,4), pch=c(1,1,1,16))



#Mortality

plot(0:1,c(0,20), ty='n', xlab="$\\theta$", ylab="Prior density", xlim=c(0,0.5), las=1)
#EB Combined
p.am.eb.pp <- function(p) am.eb.pp(p,0)
curve(p.am.eb.pp, add=TRUE,  col=2, n=500, lwd=3)
#EB Pooled
p.am.eb.pp.pool <- function(p) am.eb.pp.pool(p,0)
curve(p.am.eb.pp.pool, add=TRUE,  col=3, n=500, lwd=3, lty=3)
#EB Pooled
p.am.eb.pp.sep <- function(p) am.eb.pp.sep(p,0)
curve(p.am.eb.pp.sep, add=TRUE,  col='darkorchid1', n=500, lwd=3, lty=2)
#MAP
curve(am.fb.map, add=TRUE, lty=1, col="darkorange", n=500, lwd=3)
#Robust
lines(seq(0,1, len=500), eval.mixture.prior(seq(0,1, len=500), mixture.prior = am.fb.rob), col="darkorange3", lwd=3, lty=2)
#No Historical
# lines(seq(0,1, len=500),dbeta(seq(0,1, len=500), clinical$AM[4]+1, clinical$nAM[4]-clinical$AM[4]+1), lwd=3, lty=2)
points(x=(clinical$AM/clinical$nAM)[-c(1)], y=rep(0,3), pch=c(1,1,16))
legend("topright",
       lty=c(2,1,3,1,2,2), lwd=3,
       col=c("darkorchid1","red","green3","darkorange","darkorange3", "black"),
       legend=c("EB Separate","EB Combined","EB Pooled", "MAP", "MAP Robust", "No Historical"))


## Posterior plots --------------------------------------------------------------

Calc.posterior <- function(prior, X, N){
  k <- adaptIntegrate(function(p) prior(p)*dbinom(X,N,p),
                      lowerLimit = 0,
                      upperLimit = 1)$integral
  function(p) prior(p)*dbinom(X,N,p)/k
}



#Clinical Cure
plot(0:1,c(0,20), ty='n', xlab="$\\theta$", ylab="Posterior density", xlim=c(0.2,.9), las=1)
#EB Combined
p.cc.eb.pp <- Calc.posterior(function(p)  cc.eb.pp(p,0), clinical$CC[4], clinical$nCC[4])
curve(p.cc.eb.pp, add=TRUE, lty=1, col=2, n=500, lwd=3)
#EB Pooled
p.cc.eb.pp.pool <- Calc.posterior(function(p)  cc.eb.pp.pool(p,0), clinical$CC[4], clinical$nCC[4])
curve(p.cc.eb.pp.pool, add=TRUE,  col=3, n=500, lwd=3, lty=3)
#EB Separate
p.cc.eb.pp.sep <- Calc.posterior(function(p)  cc.eb.pp.sep(p,0), clinical$CC[4], clinical$nCC[4])
curve(p.cc.eb.pp.sep, add=TRUE, col='darkorchid1', n=500, lwd=3, lty=2)
#MAP
p.cc.fb.map <- Calc.posterior( cc.fb.map, clinical$CC[4], clinical$nCC[4])
curve(p.cc.fb.map, add=TRUE, lty=1, col="darkorange", n=500, lwd=3)
#Robust
p.cc.fb.rob <- posterior.mixture.prior(xs = clinical$CC[4], ns = clinical$nCC[4], mixture.prior =  cc.fb.rob)
lines(seq(0,1, len=500), eval.mixture.prior(seq(0,1, len=500), mixture.prior = p.cc.fb.rob), col="darkorange3", lwd=3, lty=2)
#No Historical
lines(seq(0,1, len=500),dbeta(seq(0,1, len=500), clinical$CC[4]+1, clinical$nCC[4]-clinical$CC[4]+1), lwd=3, lty=2)
points(x=clinical$CC/clinical$nCC, y=rep(0,4), pch=c(1,1,1,16))

########################################################################33
#Mortality
plot(0:1,c(0,20), ty='n', xlab="$\\theta$", ylab="Posterior Density", xlim=c(0,0.5), las=1)
#EB Combined
p.am.eb.pp <- Calc.posterior(function(p) am.eb.pp(p,0), clinical$AM[4], clinical$nAM[4])
curve(p.am.eb.pp, add=TRUE, lty=1, col=2, n=500, lwd=3)
#EB Pooled
p.am.eb.pp.pool <- Calc.posterior(function(p) am.eb.pp.pool(p,0), clinical$AM[4], clinical$nAM[4])
curve(p.am.eb.pp.pool, add=TRUE,  col=3, n=500, lwd=3, lty=3)
#EB Pooled
p.am.eb.pp.sep <- Calc.posterior(function(p) am.eb.pp.sep(p,0), clinical$AM[4], clinical$nAM[4])
curve(p.am.eb.pp.sep, add=TRUE,  col='darkorchid1', n=500, lwd=3, lty=2)
#MAP
p.am.fb.map <- Calc.posterior(am.fb.map, clinical$AM[4], clinical$nAM[4])
curve(p.am.fb.map, add=TRUE, lty=1, col="darkorange", n=500, lwd=3)
#Robust
p.am.fb.rob <- posterior.mixture.prior(xs = clinical$AM[4], ns = clinical$nAM[4], mixture.prior = am.fb.rob)
lines(seq(0,1, len=500), eval.mixture.prior(seq(0,1, len=500), mixture.prior = p.am.fb.rob), col="darkorange3", lwd=3, lty=2)
#No Historical
lines(seq(0,1, len=500),dbeta(seq(0,1, len=500), clinical$AM[4]+1, clinical$nAM[4]-clinical$AM[4]+1), lwd=3, lty=2)
points(x=(clinical$AM/clinical$nAM)[-3], y=rep(0,3), pch=c(1,1,16))





## Figure 4 Preparation -----------------------------------------------------------------


eb <- function(x,n,X,N){
  lik.d <- function(d) VGAM::dbetabinom.ab(X, N, 1+sum(d*x), 1+sum(d*(n-x)))
  
  opd <- BB::spg(par = rep(.005, length(x)),
                 fn = lik.d,
                 lower=rep(0, length(x)),
                 upper=rep(1, length(x)),
                 control=list(maximize=TRUE,
                              trace=FALSE))
  
  if(opd$convergence!=0) print(opd)
  
  opd$par
}


dCC <- sapply(0:clinical$nCC[4], function(X) eb(clinical$CC[-4],clinical$nCC[-4],X,clinical$nCC[4]))

sep.dCC <- sapply(0:clinical$nCC[4], function(X) sapply(1:3, function(i) eb(clinical$CC[i],clinical$nCC[i],X,clinical$nCC[4])))

pool.dCC <- sapply(0:clinical$nCC[4], function(X)  eb(sum(clinical$CC[-4]),sum(clinical$nCC[-4]),X,clinical$nCC[4]))

## Figure 4: Mirror plot ---------------------------------------------------------
XMAX <- 34

# Shorr
plot.new()
par(fig=c(0,1,0,0.5), mar=c(4.1,4.1,0,2.1), las=1)
plot(0:34, sep.dCC[1,]*.99, col="darkorchid1",
     ylim=c(0,1), xlim=c(0,XMAX),
     xlab="", yaxs='i', xaxs='i', axes=FALSE,
     ylab="", ty='b',
     lwd=3)
mtext("$x_\\star$", side=1, line=2.5, cex=1.2)
mtext("Separate $\\hat\\delta$", side=2, line=3, cex=1.2, las=0)
box()
axis(side=2, at=c(0,.2,.4,.6,.8))
axis(side=1)
abline(v=clinical$CC[1]/clinical$nCC[1]*clinical$nCC[4], lty=2, col="grey")
par(fig=c(0,1,0.5,1),mar=c(0,4.1,4.1,2.1), new=TRUE)
plot(0:34, dCC[1,]*.99, col="red",
     ylim=c(1,0), xlim=c(0,XMAX),
     xlab="", yaxs='i',xaxs='i', xaxt='n', axes=FALSE,
     ylab="", ty='b',
     lwd=3)
axis(side=2)
mtext("Combined $\\hat\\delta$", side=2, line=3, cex=1.2, las=0)
abline(h=0)
# abline(h=1)
abline(v=0)
abline(v=XMAX)
abline(v=clinical$CC[1]/clinical$nCC[1]*clinical$nCC[4], lty=2, col="grey")


# Freire

plot.new()
par(fig=c(0,1,0,0.5), mar=c(4.1,4.1,0,2.1), las=1)
plot(0:34, sep.dCC[2,]*.99, col="darkorchid1",
     ylim=c(0,1), xlim=c(0,XMAX),
     xlab="", yaxs='i', xaxs='i', axes=FALSE,
     ylab="", ty='b',
     lwd=3)
abline(v=clinical$CC[2]/clinical$nCC[2]*clinical$nCC[4], lty=2, col="grey")
mtext("$x_\\star$", side=1, line=2.5, cex=1.2)
mtext("Separate $\\hat\\delta$", side=2, line=3, cex=1.2, las=0)
box()
axis(side=2, at=c(0,.2,.4,.6,.8))
axis(side=1)

par(fig=c(0,1,0.5,1),mar=c(0,4.1,4.1,2.1), new=TRUE)
plot(0:34, dCC[2,]*.99,  col="red",
     ylim=c(1,0), xlim=c(0,XMAX),
     xlab="", yaxs='i',xaxs='i', xaxt='n', axes=FALSE,
     ylab="", ty='b',
     lwd=3)
abline(v=clinical$CC[2]/clinical$nCC[2]*clinical$nCC[4], lty=2, col="grey")
axis(side=2)
mtext("Combined $\\hat\\delta$", side=2, line=3, cex=1.2, las=0)
abline(h=0)
# abline(h=1)
abline(v=0)
abline(v=XMAX)


# Kollef

plot.new()
par(fig=c(0,1,0,0.5), mar=c(4.1,4.1,0,2.1), las=1)
plot(0:34, sep.dCC[3,]*.99, col="darkorchid1",
     ylim=c(0,1), xlim=c(0,XMAX),
     xlab="", yaxs='i', xaxs='i', axes=FALSE,
     ylab="", ty='b',
     lwd=3)
abline(v=clinical$CC[3]/clinical$nCC[3]*clinical$nCC[4], lty=2, col="grey")
mtext("$x_\\star$", side=1, line=2.5, cex=1.2)
mtext("Separate $\\hat\\delta$", side=2, line=3, cex=1.2, las=0)
box()
axis(side=2, at=c(0,.2,.4,.6,.8))
axis(side=1)

par(fig=c(0,1,0.5,1),mar=c(0,4.1,4.1,2.1), new=TRUE)
plot(0:34, dCC[3,]*.99, col="red",
     ylim=c(1,0), xlim=c(0,XMAX),
     xlab="", yaxs='i',xaxs='i', xaxt='n', axes=FALSE,
     ylab="", ty='b',
     lwd=3)
abline(v=clinical$CC[3]/clinical$nCC[3]*clinical$nCC[4], lty=2, col="grey")
axis(side=2)
mtext("Combined $\\hat\\delta$", side=2, line=3, cex=1.2, las=0)
abline(h=0)
# abline(h=1)
abline(v=0)
abline(v=XMAX)
