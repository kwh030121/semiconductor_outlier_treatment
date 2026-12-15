# Replication package: run via run_all.R or source in the same initialized R session.
# QC_ROOT is the project directory; no machine-specific absolute path is required.

setwd(QC_ROOT)

# Feedback 2: same-count random removal, 10000 draws; no model refitting.
# Run from the project root. Only the existing information_loss.csv is needed.
local({
B <- 10000L; SEED <- 42L
out <- file.path('Results_B_feedback','Figure1',paste0('run_',format(Sys.time(),'%Y%m%d_%H%M%S')))
stopifnot(!dir.exists(out)); dir.create(out,recursive=TRUE)
paths <- c(AlCu='B-4_Information_preservation',SECOM='B-7_SECOM_replication/Information')
methods <- c('M1','M2','M3','M4','M6'); labels <- c('3 sigma','IQR 1.5','IQR 3.0','Hampel','Isolation Forest')
rows <- draws <- list(); set.seed(SEED)
for(ds in names(paths)) {
 t <- read.csv(file.path('Results',paths[[ds]],'information_loss.csv'))
 t <- t[match(methods,t$Method),]; stopifnot(identical(t$Method,methods))
 n1 <- unique(t$a+t$c); n0 <- unique(t$b+t$d); stopifnot(length(n1)==1L,length(n0)==1L,n1>0,n0>0)
 r <- t$a+t$b; stopifnot(all(r>=0),all(r<=n1+n0),all(abs(t$LD-t$a/n1)<1e-10))
 # Hypergeometric draws are exactly the distribution of defect counts under
 # simple random sampling without replacement. No synthetic process data.
 for(k in unique(r)) {
  key <- paste(ds,k,sep=':'); z <- rhyper(B,n1,n0,k)
  draws[[key]] <- data.frame(Dataset=ds,Removed=k,Rep=seq_len(B),Defect_removed=z,LD=z/n1)
 }
 for(i in seq_along(methods)) {
  z <- draws[[paste(ds,r[i],sep=':')]]$Defect_removed; ci <- quantile(z/n1,c(.025,.975),names=FALSE)
  rows[[length(rows)+1L]] <- data.frame(Dataset=ds,Method=methods[i],Label=labels[i],N=n1+n0,Defects=n1,Removed=r[i],Removal_rate=r[i]/(n1+n0),Observed=t$LD[i],Expected=r[i]/(n1+n0),Random_mean=mean(z/n1),Random_sd=sd(z/n1),Low=ci[1],High=ci[2],Exceed=sum(z>=t$a[i]),B=B,MC_p=(1+sum(z>=t$a[i]))/(B+1),Exact_p=phyper(t$a[i]-1,n1,n0,r[i],lower.tail=FALSE))
 }
}
tab <- do.call(rbind,rows); raw <- do.call(rbind,draws)
tab$MC_Holm <- ave(tab$MC_p,tab$Dataset,FUN=function(x)p.adjust(x,'holm'))
tab$Exact_Holm <- ave(tab$Exact_p,tab$Dataset,FUN=function(x)p.adjust(x,'holm'))
write.csv(tab,file.path(out,'Figure1_statistics.csv'),row.names=FALSE)
write.csv(raw,file.path(out,'random_10000.csv'),row.names=FALSE)
# One figure, panels by dataset and actual removal count; all observed rules shown.
plot_figure <- function() {
 keys<-unique(paste(tab$Dataset,tab$Removed,sep=':')); par(mfrow=c(length(keys),1),mar=c(4.2,4.5,3.2,1))
 for(key in keys) {
  a<-tab[paste(tab$Dataset,tab$Removed,sep=':')==key,]; z<-raw[paste(raw$Dataset,raw$Removed,sep=':')==key,]; freq<-table(z$Defect_removed)/nrow(z); x<-as.numeric(names(freq))*100/a$Defects[1]; ymax<-max(freq)
  plot(x,as.numeric(freq),type='h',lwd=5,col='grey55',xlim=c(0,max(x,100*a$Observed)*1.12),ylim=c(0,ymax*1.55),xlab='Defective sample loss (%)',ylab='Relative frequency',main=paste(a$Dataset[1],'- removed',a$Removed[1],'of',a$N[1]))
  abline(v=100*a$Expected[1],lty=2,col='grey30'); cols<-c('#0072B2','#D55E00','#009E73','#CC79A7','#E69F00')[match(a$Method,methods)]
  for(i in seq_len(nrow(a))) { h<-ymax*(1.05+.09*(i-1)); segments(100*a$Observed[i],0,100*a$Observed[i],h,col=cols[i],lwd=1.5,lty=1); points(100*a$Observed[i],h,pch=19,col=cols[i]) }
  legend('topleft',legend=paste0(a$Label,': ',sprintf('%.2f%%',100*a$Observed),', p=',formatC(a$MC_p,format='g',digits=3)),col=cols,pch=19,bty='n',cex=.75)
 }
}
png(file.path(out,'Figure1.png'),width=2400,height=1300*length(unique(paste(tab$Dataset,tab$Removed))),res=300); plot_figure(); dev.off()
pdf(file.path(out,'Figure1.pdf'),width=8,height=4.3*length(unique(paste(tab$Dataset,tab$Removed)))); plot_figure(); dev.off()
capture.output(sessionInfo(),file=file.path(out,'sessionInfo.txt')); print(tab); message('Saved: ',out)
})
