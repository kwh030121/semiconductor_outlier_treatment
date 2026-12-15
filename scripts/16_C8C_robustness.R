# C-8-C: paired stable-state holdout comparison and robustness synthesis.
# Run after scripts 00–15 from the replication package root.
# No model fitting or threshold optimization is performed here.
local({
root <- normalizePath(if (exists('QC_ROOT')) QC_ROOT else getwd(), mustWork=TRUE)
readtab <- function(p) read.csv(p, check.names=FALSE, stringsAsFactors=FALSE)
run <- function(folder, marker) {
  dirs <- list.dirs(file.path(root,folder), recursive=FALSE, full.names=TRUE)
  dirs <- dirs[file.exists(file.path(dirs,marker))]
  if(length(dirs)!=1L) stop('Expected exactly one run with ',marker,' in ',folder)
  dirs[[1L]]
}
B <- run('Results_B_convergence','B_repair_status.csv')
C <- run('Results_C','C_status.csv')
R <- run('Results_C_rate','C_rate_status.csv')
I <- run('Results_B_feedback/AP_inference','AP_difference_Holm.csv')
F <- run('Results_B_feedback/Figure1','Figure1_statistics.csv')
stopifnot(nrow(readtab(file.path(B,'B_repair_status.csv')))==4L,
          all(readtab(file.path(B,'B_repair_status.csv'))$Status=='COMPLETED'),
          nrow(readtab(file.path(C,'C_status.csv')))==4L,
          all(readtab(file.path(C,'C_status.csv'))$Status=='COMPLETED'),
          nrow(readtab(file.path(R,'C_rate_status.csv')))==2L,
          all(readtab(file.path(R,'C_rate_status.csv'))$Status %in% c('COMPLETED','REVIEW')))
out <- file.path(root,'Results_C_synthesis'); if(dir.exists(out)) stop('Output exists: ',out)
dir.create(out)
write <- function(x,n) write.csv(x,file.path(out,paste0(n,'.csv')),row.names=FALSE)
methods <- paste0('M',0:6); deletion <- c('M1','M2','M3','M4','M6')
AP <- function(y,p) {
 if(length(y)!=length(p)||any(!is.finite(p))||anyNA(y)||length(unique(y))!=2L) return(NA_real_)
 o <- order(p,decreasing=TRUE); y <- y[o]; p <- p[o]
 end <- c(which(diff(p)!=0),length(p)); tp <- cumsum(y)[end]
 sum(diff(c(0,tp))/sum(y)*tp/end)
}
bp <- file.path(B,'B-6_Predictive_utility'); cp <- file.path(C,'C-8.6_Prediction')
b <- readRDS(file.path(bp,'prediction_details.rds')); stable_pred <- readRDS(file.path(cp,'prediction_details.rds'))
bid <- readtab(file.path(bp,'test_predictions.csv')); cid <- readtab(file.path(cp,'test_predictions.csv'))
idx <- match(cid$Row_ID,bid$Row_ID)
stopifnot(!anyDuplicated(bid$Row_ID),!anyDuplicated(cid$Row_ID),!anyNA(idx),
          all(bid$Y[idx]==cid$Y),all(cid$Y%in%0:1),nrow(cid)==879L,sum(cid$Y)==24L,
          identical(as.integer(cid$Row_ID),as.integer(readRDS(file.path(C,'C_split_indices.rds'))$test)))
# The C manuscript explicitly reports NumPy default_rng(42), 437 lots.
# Reconstruct that generator using a small Python helper; grouping order is
# documented here because the historical implementation was not supplied.
raw <- read.csv(file.path(root,'Input_data/raw_data/apc_spc_AlCu_inputs_outputs.csv'),sep=';',skip=1,na.strings=c('NA','NaN',''),check.names=FALSE,colClasses='character')
stopifnot(all(cid$Row_ID%in%seq_len(nrow(raw))),all(raw$stable_state[cid$Row_ID]=='1'),all(as.integer(raw$quality_overall[cid$Row_ID])==cid$Y))
lot <- raw$lot[cid$Row_ID]; stopifnot(!anyNA(lot),length(unique(lot))==437L)
lot_file <- tempfile(fileext='.csv'); plan_file <- tempfile(fileext='.txt')
write.csv(data.frame(Lot=lot),lot_file,row.names=FALSE)
python <- Sys.getenv('QC_PYTHON',unset='python')
if(!nzchar(Sys.which(python))) stop('Install Python with NumPy or set QC_PYTHON to its executable.')
log <- system2(python,c(shQuote(file.path(root,'scripts','lot_bootstrap_numpy.py')),shQuote(lot_file),shQuote(plan_file)),stdout=TRUE,stderr=TRUE)
writeLines(log,file.path(out,'numpy_environment.txt'))
if(!is.null(attr(log,'status'))||!file.exists(plan_file)) stop('NumPy bootstrap failed: ',paste(log,collapse=' '))
plan <- lapply(strsplit(readLines(plan_file),',',fixed=TRUE),as.integer); unlink(c(lot_file,plan_file))
y <- cid$Y
stopifnot(length(plan)==2000L,all(vapply(plan,function(i)length(i)>0L&&all(i%in%seq_along(y)),logical(1))))
# R data.frame() may sanitize 'Ridge:M0' to 'Ridge.M0' when exporting CSV.
# Resolve only the exact original name or its R-sanitized equivalent.
# Verify the complete CSV vector against the RDS before subsetting.
checked_scores <- function(tab, details, key, stage) {
 aliases <- unique(c(key, make.names(key)))
 hits <- which(names(tab) %in% aliases)
 if(length(hits)!=1L) stop(stage, ': expected exactly one CSV column for ', key,
                          '; available columns: ', paste(names(tab), collapse=', '))
 if(is.null(details$predictions) || !key %in% names(details$predictions))
   stop(stage, ': missing RDS prediction key ', key)
 x <- tab[[hits]]; z <- details$predictions[[key]]
 if(!is.numeric(x) || !is.numeric(z) || length(x)!=nrow(tab) || length(z)!=nrow(tab) ||
    any(!is.finite(x)) || any(!is.finite(z)))
   stop(stage, ': invalid prediction vector for ', key)
 cmp <- all.equal(as.numeric(x),as.numeric(z),tolerance=1e-12)
 if(!isTRUE(cmp)) stop(stage, ': CSV/RDS mismatch for ', key,
                       '; max absolute difference = ', format(max(abs(x-z)),digits=17),
                       '; ', paste(cmp,collapse='; '))
 message(stage, ': ', names(tab)[hits], ' vs ', key, ' PASS')
 as.numeric(x)
}
boot <- list(); rows <- lapply(methods,function(m){
 k <- paste('Ridge',m,sep=':')
 p <- checked_scores(bid,b,k,'B')[idx]
 q <- checked_scores(cid,stable_pred,k,'C')
 stopifnot(length(p)==length(y),length(q)==length(y),all(is.finite(p)),all(is.finite(q)))
 a <- AP(y,p); z <- AP(y,q); d <- z-a
 v <- vapply(plan,function(i) AP(y[i],q[i])-AP(y[i],p[i]),numeric(1)); boot[[m]] <<- v
 v <- v[is.finite(v)]; stopifnot(length(v)>=2L)
 ci <- quantile(v,c(.025,.975),names=FALSE,type=7)
 data.frame(Method=m,B_AP=a,C_AP=z,Delta_AP=d,Low=ci[1],High=ci[2],Valid=length(v),B=length(plan),P_centered_boot=(1+sum(abs(v-d)>=abs(d)))/(1+length(v)))
})
tab <- do.call(rbind,rows); tab$P_Holm <- p.adjust(tab$P_centered_boot,'holm',n=7L)
write(tab,'same_holdout_AP');
# Reference values are transcribed from the manuscript, never used in estimation.
ref <- data.frame(Method=methods,B_AP_ref=c(.1109,.1297,.1250,.1257,.1158,.1475,.1225),C_AP_ref=c(.1430,.1489,.1427,.1439,.1447,.1803,.1453),Low_ref=c(-.0071,-.0015,.0012,.0015,-.0259,-.0423,-.0031),High_ref=c(.0834,.0445,.0550,.0519,.0874,.1095,.0866),Holm_ref=c(.7471,.6787,.7471,.7346,.7511,.7511,.7511))
audit <- cbind(tab,ref[-1]); audit$Matches_rounded_AP <- abs(audit$B_AP-audit$B_AP_ref)<=.000050001 & abs(audit$C_AP-audit$C_AP_ref)<=.000050001
audit$Matches_rounded_inference <- abs(audit$Low-audit$Low_ref)<=.000050001 & abs(audit$High-audit$High_ref)<=.000050001 & abs(audit$P_Holm-audit$Holm_ref)<=.000050001
write(audit,'manuscript_comparison'); if(!all(audit$Matches_rounded_AP & audit$Matches_rounded_inference)) warning('C-8-C differs from the rounded manuscript; inspect manuscript_comparison.csv. Do not overwrite the reference.')
 saveRDS(list(Row_ID=cid$Row_ID,Y=y,plan=plan,bootstrap_delta=boot),file.path(out,'same_holdout_details.rds'))
# Supporting figure: paired AP contrasts (unadjusted percentile intervals).
plot_delta <- function(){
 op<-par(mar=c(4.5,5,1.2,1)); on.exit(par(op))
 plot(tab$Delta_AP,seq_len(nrow(tab)),xlim=range(c(0,tab$Low,tab$High)),ylim=c(7.5,.5),yaxt='n',ylab='',xlab='AP difference (stable-trained minus all-state-trained)',pch=19,col='#164C72')
 axis(2,at=seq_len(nrow(tab)),labels=tab$Method,las=1); abline(v=0,lty=2,col='grey50')
 segments(tab$Low,seq_len(nrow(tab)),tab$High,seq_len(nrow(tab)),col='#164C72'); points(tab$Delta_AP,seq_len(nrow(tab)),pch=19,col='#164C72')
}
pdf(file.path(out,'stable_holdout_AP_difference.pdf'),width=7,height=3.8); plot_delta(); dev.off()
png(file.path(out,'stable_holdout_AP_difference.png'),width=2100,height=1140,res=300); plot_delta(); dev.off()
# Verify the candidate universe, and compare within-experiment changes from M0.
bs <- file.path(B,'B-5_Selection_stability'); cs <- file.path(C,'C-8.5_Stability')
bu <- readRDS(file.path(bs,'stability_details.rds'))$universe; cu <- readRDS(file.path(cs,'stability_details.rds'))$universe
stopifnot(length(bu)==83L,length(cu)==83L,setequal(bu,cu))
write(data.frame(Variable=bu),'common_candidate_universe')
bk <- subset(readtab(file.path(bs,'stability_summary.csv')),Model=='Lasso' & Method%in%methods)
ck <- subset(readtab(file.path(cs,'stability_summary.csv')),Model=='Lasso' & Method%in%methods)
bi <- readtab(file.path(root,'Results/B-4_Information_preservation/information_loss.csv'))
ci <- readtab(file.path(C,'C-8.4_Information/information_loss.csv'))
lookup <- function(x,m,col){stopifnot(!anyDuplicated(x$Method)); x[[col]][match(m,x$Method)]}
state <- data.frame(Method=methods,B_LD=lookup(bi,methods,'LD'),C_LD=lookup(ci,methods,'LD'),B_KI=lookup(bk,methods,'Common_KI'),C_KI=lookup(ck,methods,'Common_KI'),B_AP=tab$B_AP,C_AP=tab$C_AP)
state$B_LD[state$Method=='M5'] <- state$C_LD[state$Method=='M5'] <- 0
state$B_Delta_KI <- state$B_KI-state$B_KI[1]; state$C_Delta_KI <- state$C_KI-state$C_KI[1]
stopifnot(all(is.finite(as.matrix(state[-1])))); write(state,'state_comparison')
rate <- do.call(rbind,lapply(c('AlCu','SECOM'),function(ds){
 z <- readtab(file.path(R,ds,'rate_information.csv')); z <- z[z$Method%in%deletion,]; stopifnot(nrow(z)==15L,!anyDuplicated(z[c('Rate','Method')]),all(is.finite(z$Excess_LD)),all(is.finite(z$Exact_Holm)))
 k <- readtab(file.path(R,ds,'rate_KI.csv')); base <- k[k$Method=='M0',]; k <- k[k$Method%in%deletion,]; stopifnot(nrow(k)==30L,!anyDuplicated(k[c('Rate','Method','Model')]),all(is.finite(k$Common_KI)))
 k$Delta_KI <- k$Common_KI-base$Common_KI[match(k$Model,base$Model)]; k$Delta_individual_KI <- k$KI-base$KI[match(k$Model,base$Model)]
 data.frame(Dataset=ds,merge(z,k,by=c('Rate','Method')))
})); write(rate,'rate_robustness')
fi <- readtab(file.path(F,'Figure1_statistics.csv')); si <- readtab(file.path(C,'C-8.4_Information/random_information_comparison.csv'))
pa <- readtab(file.path(I,'AP_difference_Holm.csv')); ca <- readtab(file.path(cp,'AP_difference_Holm.csv'))
stopifnot(nrow(fi)==10L,nrow(si)==5L,nrow(pa)==36L,nrow(ca)==6L,all(is.finite(c(fi$Exact_Holm,si$Exact_Holm,pa$P_Holm,ca$P_Holm,tab$P_Holm))))
r <- subset(rate,Model=='Lasso'); al <- subset(r,Dataset=='AlCu')
summary <- data.frame(Check=c('Primary exact loss significant','Stable exact loss significant','Rate excess loss positive','Rate exact loss significant','AlCu Lasso rate KI below M0','AlCu Lasso individual KI below M0','Primary AP significant','Stable AP significant','Paired B/C AP significant'),Count=c(sum(fi$Exact_Holm<.05),sum(si$Exact_Holm<.05),sum(r$Excess_LD>0),sum(r$Exact_Holm<.05),sum(al$Delta_KI<0),sum(al$Delta_individual_KI<0),sum(pa$P_Holm<.05),sum(ca$P_Holm<.05),sum(tab$P_Holm<.05)),Total=c(10,5,30,30,15,15,36,6,7))
summary$Manuscript_count <- c(10,5,30,22,15,15,0,0,0); summary$Matches <- summary$Count==summary$Manuscript_count
write(summary,'robustness_summary'); print(summary); if(!all(summary$Matches)) warning('Robustness counts differ from manuscript.')
write(data.frame(Stage=c('B repair','C stable','C rate','B AP','B information'),Run=basename(c(B,C,R,I,F))),'source_runs')
capture.output(sessionInfo(),file=file.path(out,'sessionInfo.txt'))
})
