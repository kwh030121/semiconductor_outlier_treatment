# Replication package: run via run_all.R or source in the same initialized R session.
# QC_ROOT is the project directory; no machine-specific absolute path is required.

setwd(QC_ROOT)

# Feedback 3: no model refitting. Use full-precision RDS predictions.
local({
# If multiple completed repair runs exist, explicitly set REPAIR_RUN to the intended folder.
REPAIR_RUN <- NULL
root <- 'Results_B_convergence'
if(is.null(REPAIR_RUN)) {
 candidates<-list.dirs(root,recursive=FALSE,full.names=TRUE)
 good<-vapply(candidates,function(p){f<-file.path(p,'B_repair_status.csv'); if(!file.exists(f)) return(FALSE); z<-read.csv(f); nrow(z)==4L&&all(z$Status=='COMPLETED')},logical(1))
 stopifnot(sum(good)==1L); REPAIR_RUN<-candidates[good]
}
status<-read.csv(file.path(REPAIR_RUN,'B_repair_status.csv')); stopifnot(nrow(status)==4L,all(status$Status=='COMPLETED'))
out<-file.path('Results_B_feedback','AP_inference',paste0('run_',format(Sys.time(),'%Y%m%d_%H%M%S'))); stopifnot(!dir.exists(out)); dir.create(out,recursive=TRUE)
AP <- function(y,p) {
 if(length(y)!=length(p)||any(!is.finite(p))||length(unique(y))!=2L) return(NA_real_)
 o<-order(p,decreasing=TRUE); y<-y[o]; p<-p[o]; end<-c(which(diff(p)!=0),length(p)); tp<-cumsum(y)[end]; sum(diff(c(0,tp))/sum(y)*tp/end)
}
q95<-function(x) if(sum(is.finite(x))>=2L) unname(quantile(x[is.finite(x)],c(.025,.975))) else c(NA_real_,NA_real_)
paths<-c(AlCu='B-6_Predictive_utility',SECOM='B-7_SECOM_replication/Prediction')
allci<-alldelta<-list()
for(ds in names(paths)) {
 olddir<-file.path('Results',paths[[ds]]); newdir<-file.path(REPAIR_RUN,paths[[ds]])
 a<-readRDS(file.path(olddir,'prediction_details.rds')); b<-readRDS(file.path(newdir,'prediction_details.rds'))
 ya<-read.csv(file.path(olddir,'test_predictions.csv'),check.names=FALSE); yb<-read.csv(file.path(newdir,'test_predictions.csv'),check.names=FALSE)
 stopifnot(identical(ya$Row_ID,yb$Row_ID),identical(ya$Y,yb$Y),!anyDuplicated(ya$Row_ID),all(ya$Y%in%0:1),identical(a$ci_plan,b$ci_plan),length(a$ci_plan)==2000L)
 y<-ya$Y; plan<-a$ci_plan; stopifnot(all(vapply(plan,function(i)length(i)>0&&all(i%in%seq_along(y)),logical(1))))
 keys<-as.vector(outer(c('Ridge','RF','XGB'),paste0('M',0:6),paste,sep=':'))
 preds<-c(b$predictions[startsWith(names(b$predictions),'Ridge:')],a$predictions[!startsWith(names(a$predictions),'Ridge:')]); stopifnot(setequal(names(preds),keys),!anyDuplicated(names(preds)))
 oldtab<-read.csv(file.path(olddir,'prediction_summary.csv')); newtab<-read.csv(file.path(newdir,'prediction_summary.csv')); tab<-rbind(newtab,oldtab[oldtab$Model!='Ridge',]); stopifnot(nrow(tab)==21L)
 boot<-sapply(keys,function(k)vapply(plan,function(i) AP(y[i],preds[[k]][i]),numeric(1)))
 obs<-vapply(keys,function(k)AP(y,preds[[k]]),numeric(1)); stopifnot(all(is.finite(obs)))
 stopifnot(all(abs(obs[paste(tab$Model,tab$Method,sep=':')]-tab$AP)<1e-8))
 ci<-do.call(rbind,lapply(keys,function(k){v<-boot[,k]; q<-q95(v); data.frame(Dataset=ds,Model=sub(':.*','',k),Method=sub('.*:','',k),AP=obs[[k]],Low=q[1],High=q[2],Valid=sum(is.finite(v)),B=length(plan),Defects=sum(y==1),N=length(y))}))
 delta<-do.call(rbind,lapply(c('Ridge','RF','XGB'),function(model)do.call(rbind,lapply(paste0('M',1:6),function(m){k<-paste(model,m,sep=':'); k0<-paste(model,'M0',sep=':'); d<-obs[[k]]-obs[[k0]]; v<-boot[,k]-boot[,k0]; v<-v[is.finite(v)]; q<-q95(v)
 # Approximate two-sided null-centered bootstrap test; CI is unadjusted percentile.
 p<-if(length(v)>=2L) (1+sum(abs(v-d)>=abs(d)))/(1+length(v)) else NA_real_
 data.frame(Dataset=ds,Model=model,Method=m,Delta_AP=d,Low=q[1],High=q[2],Valid=length(v),B=length(plan),P_centered_boot=p)
 }))))
 delta$P_Holm<-p.adjust(delta$P_centered_boot,'holm',n=18L)
 allci[[ds]]<-ci; alldelta[[ds]]<-delta
 saveRDS(list(Row_ID=ya$Row_ID,Y=y,predictions=preds,plan=plan,bootstrap_AP=boot),file.path(out,paste0(ds,'_AP_details.rds')))
}
ci<-do.call(rbind,allci); delta<-do.call(rbind,alldelta)
write.csv(ci,file.path(out,'AP_95CI.csv'),row.names=FALSE); write.csv(delta,file.path(out,'AP_difference_Holm.csv'),row.names=FALSE)
writeLines(normalizePath(REPAIR_RUN,winslash='/'),file.path(out,'repair_source.txt'))
capture.output(sessionInfo(),file=file.path(out,'sessionInfo.txt')); print(delta); message('Saved: ',out)
})
