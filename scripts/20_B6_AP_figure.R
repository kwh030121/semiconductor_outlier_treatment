# Figure 2: individual holdout AP and 95% percentile bootstrap intervals.
# Visualization only: read the results of script 13; no model refitting.
# Run from package root with QC_ROOT defined, or via run_all.R.
local({
  root <- if (exists('QC_ROOT', inherits = TRUE)) get('QC_ROOT', inherits = TRUE) else getwd()
  root <- normalizePath(root, winslash = '/', mustWork = TRUE)
  path <- Sys.getenv('QC_AP_CI_FILE', '')
  if (!nzchar(path)) {
    candidates <- list.files(file.path(root, 'Results_B_feedback', 'AP_inference'),
                             pattern = '^AP_95CI[.]csv$', recursive = TRUE, full.names = TRUE)
    if (length(candidates) != 1L) stop('Expected one AP_95CI.csv; set QC_AP_CI_FILE to the intended script 13 output.')
    path <- candidates[[1L]]
  }
  path <- normalizePath(path, winslash = '/', mustWork = TRUE)
  d <- read.csv(path, stringsAsFactors = FALSE)
  required <- c('Dataset','Model','Method','AP','Low','High','Valid','B','Defects','N')
  stopifnot(all(required %in% names(d)))
  datasets <- c('AlCu','SECOM'); models <- c('Ridge','RF','XGB'); methods <- paste0('M',0:6)
  expected <- with(expand.grid(Dataset=datasets, Model=models, Method=methods), paste(Dataset,Model,Method,sep=':'))
  keys <- with(d,paste(Dataset,Model,Method,sep=':'))
  stopifnot(nrow(d)==42L, !anyDuplicated(keys), setequal(keys,expected),
            all(is.finite(as.matrix(d[,required[4:10]]))),
            all(d$Low >= 0 & d$High <= 1 & d$Low <= d$High & d$AP >= 0 & d$AP <= 1),
            all(d$B == 2000L & d$Valid == d$B), all(d$N > 0 & d$Defects > 0 & d$Defects < d$N))
  for (ds in datasets) {
    q <- d[d$Dataset==ds,]; stopifnot(length(unique(q$N))==1L, length(unique(q$Defects))==1L)
  }
  xmax <- max(0.34, ceiling(max(c(d$High,d$AP,d$Defects/d$N))*100)/100 + 0.01)
  ticks <- seq(0, xmax, by=0.1)
  plot_figure <- function() {
    old <- par(no.readonly=TRUE); on.exit(par(old))
    par(mfrow=c(2,3), mar=c(2.7,2.0,2.2,0.5), oma=c(1.4,2.3,0.3,0.4),
        mgp=c(1.65,0.55,0), tcl=-0.25, family='sans', xaxs='i', yaxs='i')
    for (ds in datasets) for (model in models) {
      q <- d[d$Dataset==ds & d$Model==model,]; q <- q[match(methods,q$Method),]
      y <- 7:1; col <- c('#222222',rep('#21678A',6))
      plot(NA_real_,NA_real_,xlim=c(0,xmax),ylim=c(0.35,7.65),axes=FALSE,xlab='',ylab='',type='n')
      abline(v=ticks,col='#E8E8E8',lwd=0.7)
      abline(v=q$Defects[1]/q$N[1],lty=2,col='#777777',lwd=1.2)
      segments(q$Low,y,q$High,y,col=col,lwd=1.5)
      segments(q$Low,y-0.09,q$Low,y+0.09,col=col,lwd=1.2)
      segments(q$High,y-0.09,q$High,y+0.09,col=col,lwd=1.2)
      points(q$AP,y,pch=19,col=col,cex=0.85)
      axis(1,at=ticks,labels=if(ds=='SECOM') formatC(ticks,format='f',digits=1) else FALSE)
      axis(2,at=y,labels=if(model=='Ridge') methods else FALSE,las=1)
      box(bty='l'); title(main=paste(ds,model,sep=' | '),adj=0,cex.main=1.15)
      if(ds=='SECOM') mtext('AP (95% CI)',side=1,line=1.65,cex=0.85)
      if(model=='Ridge') mtext('Treatment',side=2,line=2.25,cex=0.85)
    }
  }
  save_plot <- function(file, device) {
    device(file); on.exit(dev.off()); plot_figure()
  }
  out <- dirname(path)
  save_plot(file.path(out,'Figure2.png'), function(f) png(f,width=10,height=7,units='in',res=300,bg='white'))
  save_plot(file.path(out,'Figure2.pdf'), function(f) pdf(f,width=10,height=7,useDingbats=FALSE))
  message('Figure 2 generated from 42 AP estimates: ', out)
})
