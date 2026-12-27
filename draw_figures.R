# Run with Rscript draw_figures.R from the replication directory.
# Reads archived results. No generation or inference is repeated.
out <- 'figures'
dir.create(out, showWarnings=FALSE)
ink <- '#1D2C37'
blue <- '#006A9B'
rust <- '#AD4717'
gray <- '#667582'
open_plot <- function(name, height) {
  pdf(file.path(out, paste0(name,'.pdf')), width=6.15, height=height, family='Helvetica',
      pointsize=10, useDingbats=FALSE, title=name)
  par(fg=ink, col=ink, col.axis=ink, col.lab=ink, xaxs='i', yaxs='i',
      mar=rep(0,4), lend=1, mgp=c(2,.4,0), tcl=-.22)
}
d <- read.csv('results/revision_sensitivity_summary.csv')
d <- subset(d, design %in% c('S3_PRODUCT','A2_PRODUCT_FULL') & Te==500)
stopifnot(nrow(d)==18L, all(d$valid==2000), all(d$failures==0))
open_plot('kernel_sensitivity', 2.60)
plot.new()
plot.window(c(-1.34,10.42),c(-7.2,32.4))
for(i in 1:3){
  b <- c(12,18,24)[i]
  x <- (i-1)*3.53 + 0:2
  lo <- x[1]-.43
  hi <- x[3]+.43
  segments(lo,c(0,10,15,20,25),hi,c(0,10,15,20,25),col='#D3DCE1',lwd=.7)
  segments(lo,5,hi,5,col=gray,lty='32',lwd=1)
  if(i==1) text(lo-.15,seq(0,25,5),seq(0,25,5),adj=1,cex=.93)
  text(x[2],27.2,bquote(italic(b)==.(b)),cex=1)
  text(x,-1.95,c('0.5','1','2'),cex=.98)
  for(j in 1:2){
    a <- d[d$bandwidth==b & d$null==(j==1),]
    a <- a[order(a$sigma_multiplier),]
    stopifnot(identical(a$sigma_multiplier,c(.5,1,2)))
    xx <- x + c(-.063,.063)[j]
    cc <- c(blue,rust)[j]
    yy <- a$rejection_frequency*100
    lines(xx,yy,lwd=1.35,col=cc,lty=c('43','solid')[j])
    segments(xx,100*a$wilson_lower,xx,100*a$wilson_upper,col=cc,lwd=1.35)
    for(zz in c('wilson_lower','wilson_upper'))
       segments(xx-.062,100*a[[zz]],xx+.062,100*a[[zz]],col=cc,lwd=1.15)
    points(xx,yy,pch=c(21,24)[j],col=cc,bg=c('white',rust)[j],cex=.93,lwd=1.25)
  }
}
text(-1.083,12.5,'Rejection frequency (%)',srt=90)
text(4.53,-5.28,expression(paste('Kernel scale  ',sigma,' / ',sigma[0])))
for(j in 1:3) {
  x <- c(.04,2.96,6.95)[j]
  cc <- c(blue,rust,gray)[j]
  segments(x,30.69,x+.74,30.69,lwd=1.35,col=cc,lty=c('43','solid','32')[j])
  if (j < 3) points(x+.37,30.69,pch=c(21,24)[j],col=cc,bg=c('white',rust)[j],cex=.93,lwd=1.25)
  text(x+.89,30.69, c('Product null','Nonlinear alternative','5% level')[j],adj=0,cex=.94)
}
invisible(dev.off())
# Compare each currency on the training scale. Spread the dots vertically
# in repeating rows by rank for legibility. Horizontal coordinates are exact.
tr <- as.matrix(read.csv('data/training_returns_scaled.csv')[,2:7])
paths <- readRDS('results/ddpm_2026102501_paths.rds')
mu <- apply(paths,c(1,3),mean)
tm <- apply(tr,2,function(x)diff(c(0,cumsum(x)),lag=471)/471)
stopifnot(identical(dim(mu),c(99L,6L)), nrow(tm)==5314L)
r <- apply(tm,2,range)
k <- ceiling(max(abs(mu),abs(tm)))
open_plot('path_means',2.84)
plot.new()
plot.window(c(-k*1.21,k*1.04),c(-.76,7.51))
xt <- seq(-k,k,by=ifelse(k>5,2,1))
segments(xt,.49,xt,6.44,lwd=.7,col=ifelse(xt==0,gray,'#DAE1E4'))
text(xt,.10,xt,cex=.95)
text(0,-.50,'Mean daily return over 471 observations (training scale)')
for(j in 1:6){
  y <- 7-j
  text(-k*1.068,y,colnames(tr)[j],adj=1)
  segments(-k,y-.40,k,y-.40,col='#DEE4E8',lwd=.55)
  points(sort(mu[,j]), y-.115+rep(c(0,.135,-.135),length.out=99),
         pch=16,col=blue,cex=.48)
  segments(r[1,j],y+.247,r[2,j],y+.247,lwd=3.2,col=rust)
}
segments(-.905*k,7.029,-.798*k,7.029,lwd=3.2,col=rust)
text(-.764*k,7.029,'Training windows (full range)',adj=0,cex=.98)
points(.19*k,7.029,pch=16,cex=.68,col=blue)
text(.236*k,7.029,'TCN-DDPM (99 paths)',adj=0,cex=.98)
invisible(dev.off())
