# Replication package: run via run_all.R or source in the same initialized R session.
# QC_ROOT is the project directory; no machine-specific absolute path is required.

setwd(QC_ROOT)

# B convergence repair: preserve Results; new outputs contain corrected stability and Ridge only.
# Run after restoring A-stage functions and data; project root required.
# B-4~B-7 | run from project root after sourcing A-3.3~A-3.7 functions
RUN_ALCU_STABILITY <- TRUE; RUN_ALCU_RIDGE <- TRUE
RUN_SECOM_STABILITY <- TRUE; RUN_SECOM_RIDGE <- TRUE
B_BOOT <- 200L; B_CI <- 2000L; K <- 10L; BLOCK <- 20L
SEED <- 42L
pre_dir <- file.path('Input_data','preprocessed_data')
pipeline_dir <- file.path(pre_dir,'Pipeline')
original_output <- 'Results'
output <- 'Results_B_convergence'
stopifnot(dir.exists(original_output))
dir.create(output, recursive=TRUE, showWarnings=FALSE)
methods <- paste0('M',0:6); deletion <- c('M1','M2','M3','M4','M6')
packages <- c('glmnet','isotree')
stopifnot(all(vapply(packages,requireNamespace,logical(1),quietly=TRUE)))
needed <- c('AlCu_X','AlCu_Y','AlCu','SECOM_X','SECOM_Y','fit_outlier_treatment','fit_random_treatment','prepare_model_data','apply_outlier_treatment','apply_scaler','get_random_control')
stopifnot(all(vapply(needed,exists,logical(1))))
write <- function(x,dir,name) write.csv(x,file.path(dir,paste0(name,'.csv')),row.names=FALSE)
ratio <- function(a,b) if(!is.finite(b)||b==0) NA_real_ else a/b
q95 <- function(x) if(any(is.finite(x))) unname(quantile(x[is.finite(x)],c(.025,.975))) else c(NA_real_,NA_real_)
read_exp <- function(ds,tag) readRDS(file.path(pipeline_dir,paste0(ds,'_',tag,'_experiment.rds')))
get_ds <- function(ds) {
 X <- if(ds=='AlCu') AlCu_X else SECOM_X
 y <- if(ds=='AlCu') AlCu_Y else SECOM_Y
 split <- readRDS(file.path(pre_dir,paste0(ds,'_split_index.rds')))
 full <- read_exp(ds,'full'); folds <- lapply(1:5,function(i) read_exp(ds,paste0('Fold_',i)))
 stopifnot(identical(full$train_idx,split$train),is.null(full$eval_idx),all(y %in% 0:1),nrow(X)==length(y))
 for(f in folds) stopifnot(!any(c(f$train_idx,f$eval_idx)%in%split$test))
 list(ds=ds,X=X,y=y,split=split,full=full,folds=folds)
}
# Cluster bootstrap for AlCu; moving blocks for SECOM, in chronological order
resample_plan <- function(D,idx,B,seed) {
 set.seed(seed)
 if(D$ds=='AlCu') {
  groups<-unname(split(seq_along(idx),AlCu$lot[idx])); stopifnot(sum(lengths(groups))==length(idx))
  lapply(seq_len(B),function(b) unlist(groups[sample.int(length(groups),length(groups),replace=TRUE)],use.names=FALSE))
 } else {
  n<-length(idx); L<-min(BLOCK,n)
  lapply(seq_len(B),function(b) head(as.vector(outer(0:(L-1),sample.int(n-L+1,ceiling(n/L),replace=TRUE),'+')),n))
 }
}
# shared score metrics --------------------------------------------------
AP <- function(y,p) {
 if(length(y)!=length(p)||any(!is.finite(p))||length(unique(y))!=2) return(NA_real_)
 o<-order(p,decreasing=TRUE); y<-y[o]; p<-p[o]; end<-c(which(diff(p)!=0),length(p)); tp<-cumsum(y)[end]
 sum(diff(c(0,tp))/sum(y)*tp/end)
}
metrics <- function(y,p,t) {
 z<-p>=t; a<-sum(y==1&z); b<-sum(y==0&z); c<-sum(y==1&!z); d<-sum(y==0&!z)
 den<-sqrt(as.double(a+b)*(a+c)*(d+b)*(d+c))
 c(AP=AP(y,p),MCC=if(den==0) 0 else (a*d-b*c)/den,Recall=ratio(a,a+c),Precision=ratio(a,a+b))
}
threshold <- function(y,p) { ts<-seq(.01,.99,.01); m<-vapply(ts,function(t) metrics(y,p,t)['MCC'],numeric(1)); ts[which.max(m)] }
# absolute lambda grid fixed in advance, identical across folds and rules
lambda_grid <- 10^seq(0,-4,length.out=30)
# Actual returned lambda indices, never use predict(s=unfitted lambda).
MAXIT_FIRST <- 100000L
MAXIT_RETRY <- 1000000L
AUDIT <- new.env(parent=emptyenv())
AUDIT$rows <- list(); AUDIT$context <- ''
set_context <- function(...) { AUDIT$context <- paste(...,collapse=' | '); invisible(NULL) }
log_fit <- function(alpha,requested,fit,maxit,warns,err=NA_character_) {
 returned <- if(is.null(fit)) numeric() else fit$lambda
 hit <- vapply(requested,function(v) any(abs(log(returned)-log(v))<1e-8),logical(1))
 AUDIT$rows[[length(AUDIT$rows)+1L]] <- data.frame(Context=AUDIT$context,Alpha=alpha,Maxit=maxit,Requested=length(requested),Returned=sum(hit),Min_requested=min(requested),Min_returned=if(length(returned)) min(returned) else NA_real_,Jerr=if(is.null(fit)||is.null(fit$jerr)) NA_integer_ else fit$jerr,Warning=paste(warns,collapse=' | '),Error=err)
 invisible(NULL)
}
fit_attempt <- function(md,alpha,requested,maxit) {
 warns<-character(); err<-NA_character_
 fit<-tryCatch(withCallingHandlers(glmnet::glmnet(as.matrix(md$X_train_scaled),md$y_train,family='binomial',alpha=alpha,lambda=requested,weights=md$weights$sample_weights,standardize=FALSE,maxit=maxit),warning=function(w){warns<<-c(warns,conditionMessage(w)); invokeRestart('muffleWarning')}),error=function(e){err<<-conditionMessage(e);NULL})
 log_fit(alpha,requested,fit,maxit,warns,err)
 fit
}
index_lambda <- function(fit,requested) {
 if(is.null(fit)||!length(fit$lambda)) return(rep(NA_integer_,length(requested)))
 vapply(requested,function(v){i<-which(abs(log(fit$lambda)-log(v))<1e-8); if(length(i)) i[1] else NA_integer_},integer(1))
}
reg_path <- function(md,alpha,target=NULL) {
 requested<-lambda_grid
 if(!is.null(target)) {
  j<-which(abs(log(lambda_grid)-log(target))<1e-8)
  stopifnot(length(j)==1L)
  requested<-lambda_grid[seq_len(j)]
 }
 f<-fit_attempt(md,alpha,requested,MAXIT_FIRST)
 if(anyNA(index_lambda(f,requested))) {
  f2<-fit_attempt(md,alpha,requested,MAXIT_RETRY)
  if(sum(!is.na(index_lambda(f2,requested)))>=sum(!is.na(index_lambda(f,requested)))) f<-f2
 }
 if(is.null(f)||!length(f$lambda)) stop('No fitted lambda returned')
 if(!is.null(target)&&is.na(index_lambda(f,target))) stop('Target lambda not returned after retry: ',format(target,digits=17))
 f
}
# Predict all returned columns without interpolation; select by actual lambda index.
path_predict <- function(fit,newx,requested) {
 j<-index_lambda(fit,requested)
 out<-matrix(NA_real_,nrow(newx),length(requested))
 ok<-which(!is.na(j))
 if(length(ok)) {
  p<-as.matrix(predict(fit,newx=as.matrix(newx),type='response'))
  stopifnot(ncol(p)==length(fit$lambda))
  out[,ok]<-p[,j[ok],drop=FALSE]
 }
 out
}
reg_tune <- function(fits,alpha) {
 base_context<-AUDIT$context
 ps<-lapply(seq_along(fits),function(i){
  set_context(base_context,paste0('Fold=',i))
  f<-fits[[i]]; model<-reg_path(f$model_data,alpha)
  path_predict(model,f$model_data$X_eval_scaled,lambda_grid)
 })
 set_context(base_context)
 valid_folds<-Reduce('+',lapply(ps,function(p) as.integer(apply(p,2,function(v) all(is.finite(v))))))
 p<-do.call(rbind,ps); y<-unlist(lapply(fits,function(f) f$y_eval))
 a<-rep(NA_real_,length(lambda_grid)); ok<-which(valid_folds==length(fits))
 for(j in ok) a[j]<-AP(y,p[,j])
 stopifnot(any(is.finite(a))); j<-which.max(a)
 list(lambda=lambda_grid[j],AP=a[j],threshold=threshold(y,p[,j]),grid=data.frame(lambda=lambda_grid,AP=a,Valid_folds=valid_folds,Eligible=valid_folds==length(fits)))
}
# B-5 ------------------------------------------------------------------
# Fixed full-Train candidate universe; unique occurrence IDs for bootstrap duplicates.
# Constant/all-missing bootstrap columns: constants retained, all-missing failure logged.
coef_one <- function(fit,alpha,lambda,pnames) {
 md<-prepare_model_data(fit); model<-reg_path(md,alpha,target=lambda); j<-index_lambda(model,lambda); b<-as.matrix(coef(model))[-1,j]; b<-b[pnames]
 stopifnot(all(is.finite(b))); b[md$scaler$zero_sd]<-0; b
}
stab_summary <- function(mat,k) {
 p<-ncol(mat); ok<-apply(mat,1,function(b) all(is.finite(b))&&sum(abs(b)>1e-10)>=k); z<-mat[ok,,drop=FALSE]
 sets<-lapply(seq_len(nrow(z)),function(i) { o<-order(-abs(z[i,]),seq_len(p)); head(o[abs(z[i,o])>1e-10],k) })
 inc<-matrix(0,nrow(z),p); for(i in seq_along(sets)) inc[i,sets[[i]]]<-1
 if(nrow(z)>1){r<-tcrossprod(inc); r<-r[upper.tri(r)]; corrs<-suppressWarnings(cor(t(abs(z)),method='spearman')); sp<-corrs[upper.tri(corrs)]; ki<-mean((p*r-k*k)/(k*(p-k))); ja<-mean(r/(2*k-r)); sr<-if(any(is.finite(sp))) mean(sp,na.rm=TRUE) else NA_real_}else{ki<-ja<-sr<-NA_real_}
 list(summary=data.frame(Valid=sum(ok),Invalid=sum(!ok),P=p,K=k,Kuncheva=ki,Jaccard=ja,Spearman=sr),frequency=data.frame(Variable=colnames(mat),Frequency=if(nrow(z)) colMeans(inc) else rep(NA_real_,p)),valid=ok)
}
stability_analysis <- function(D,dir) {
 e<-D$full; idx<-e$train_idx; X<-D$X[idx,e$filter$keep,drop=FALSE]; y<-D$y[idx]; pn<-names(X); stopifnot(length(pn)>K)
 draws<-resample_plan(D,idx,B_BOOT,SEED+20L)
 old<-readRDS(file.path(original_output,stability_section(D$ds),'stability_details.rds'))
 stopifnot(identical(draws,old$draws),identical(pn,old$universe))
 # Main stability comparison fixes lambda at baseline CV choice, isolating treatment under same regularization.
 alphas<-c(Lasso=1,ElasticNet=.5); tuning<-lapply(alphas,function(a) {set_context(D$ds,'Stability tuning',a);reg_tune(lapply(D$folds,function(f) f$treatments$M0),a)})
 write(do.call(rbind,lapply(names(tuning),function(n) data.frame(Model=n,tuning[[n]]$grid))),dir,'stability_lambda_grid')
 labels<-c(methods,paste0('R_',deletion)); mats<-setNames(lapply(labels,function(m) lapply(alphas,function(a) matrix(NA_real_,B_BOOT,length(pn),dimnames=list(NULL,pn)))),labels)
 errors<-list(); logerr<-function(b,m,a,e) {errors[[length(errors)+1L]]<<-data.frame(Rep=b,Method=m,Model=a,Error=conditionMessage(e))}
 for(b in seq_len(B_BOOT)) {
  i<-draws[[b]]; xb<-X[i,,drop=FALSE]; yb<-y[i]; rownames(xb)<-NULL; ids<-seq_len(nrow(xb)); cache<-list()
  for(m in methods) {
   f<-tryCatch(fit_outlier_treatment(xb,yb,m,row_id=ids,rate=.05,seed=SEED),error=function(e){logerr(b,m,'all',e);NULL})
   if(is.null(f)) next
   for(a in names(alphas)) {set_context(D$ds,'Stability',b,m,a); mats[[m]][[a]][b,]<-tryCatch(coef_one(f,alphas[[a]],tuning[[a]]$lambda,pn),error=function(e){logerr(b,m,a,e);rep(NA_real_,length(pn))})}
   if(m %in% deletion) {
    n<-length(f$removed); key<-as.character(n)
    if(!key %in% names(cache)) {
     set.seed(SEED+10000L+b*100L+n); rem<-sort(sample.int(nrow(xb),n)); cache[key]<-list(tryCatch(fit_random_treatment(xb,yb,rem,row_id=ids),error=function(e){logerr(b,paste0('R_',m),'all',e);NULL}))
    }
    r<-cache[[key]]; if(!is.null(r)) for(a in names(alphas)) {set_context(D$ds,'Stability',b,paste0('R_',m),a); mats[[paste0('R_',m)]][[a]][b,]<-tryCatch(coef_one(r,alphas[[a]],tuning[[a]]$lambda,pn),error=function(e){logerr(b,paste0('R_',m),a,e);rep(NA_real_,length(pn))})}
   }
  }
  if(b%%20==0) {
   message(D$ds,' stability ',b,'/',B_BOOT)
   # Keep an interim snapshot in case the R session is interrupted.
   saveRDS(list(completed=b,coefficients=mats,draws=draws,tuning=tuning,universe=pn,errors=errors),file.path(dir,'stability_checkpoint.rds'))
  }
 }
 rows<-freq<-list(); for(a in names(alphas)) {
  # pairwise comparisons across treatments use intersection of valid replicates (reported separately)
  common<-Reduce('&',lapply(mats,function(mm) apply(mm[[a]],1,function(v) all(is.finite(v))&&sum(abs(v)>1e-10)>=K)))
  for(m in labels) {
   z<-stab_summary(mats[[m]][[a]],K); zz<-stab_summary(mats[[m]][[a]][common,,drop=FALSE],K)
   rows[[length(rows)+1L]]<-data.frame(Method=m,Model=a,Lambda=tuning[[a]]$lambda,z$summary,Common_valid=sum(common),Common_KI=zz$summary$Kuncheva)
   freq[[length(freq)+1L]]<-data.frame(Method=m,Model=a,z$frequency)
  }
 }
 tab<-do.call(rbind,rows); write(tab,dir,'stability_summary'); write(do.call(rbind,freq),dir,'selection_frequency')
 write(if(length(errors)) do.call(rbind,errors) else data.frame(Rep=integer(),Method=character(),Model=character(),Error=character()),dir,'stability_errors')
 saveRDS(list(coefficients=mats,draws=draws,tuning=tuning,universe=pn),file.path(dir,'stability_details.rds')); tab
}
# B-6 ------------------------------------------------------------------
predict_model <- function(md,model,h,newx=NULL) {
 stopifnot(model=='Ridge')
 z<-as.matrix(if(is.null(newx)) md$X_eval_scaled else newx)
 fit<-reg_path(md,0,target=h$lambda)
 p<-path_predict(fit,z,h$lambda)
 stopifnot(all(is.finite(p))); as.numeric(p)
}
tune_model <- function(fits,model) {
 stopifnot(model=='Ridge'); t<-reg_tune(fits,0)
 list(h=data.frame(lambda=t$lambda),AP=t$AP,threshold=t$threshold,grid=t$grid)
}
# Apply frozen full-Train transformations only; no test fitting
predict_holdout <- function(D,fit,model,h) {
 idx<-D$split$test; x<-D$X[idx,fit$filter$keep,drop=FALSE]; x<-apply_outlier_treatment(x,fit$treatment)
 if(model=='Ridge') x<-apply_scaler(x,fit$model_data$scaler)
 p<-predict_model(fit$model_data,model,h,newx=x); stopifnot(length(p)==length(idx),all(is.finite(p))); p
}
prediction_analysis <- function(D,dir) {
 models<-"Ridge"; tunes<-list(); results<-list(); predictions<-list(); fixed<-list(); random<-list(); errors<-list(); gridrows<-list()
 # Tune all main conditions using validation only, before scoring test
 for(model in models) for(m in methods) {
  key<-paste(model,m,sep=':'); message(D$ds,' tuning ',key)
  set_context(D$ds,'Ridge tuning',m); t<-tune_model(lapply(D$folds,function(f)f$treatments[[m]]),model); tunes[[key]]<-t
  gridrows[[key]]<-data.frame(Model=model,Method=m,t$grid)
 }
 saveRDS(tunes,file.path(dir,'tuning.rds'))
 for(model in models) write(do.call(rbind,gridrows[startsWith(names(gridrows),paste0(model,':'))]),dir,paste0('tuning_',model))
 y<-D$y[D$split$test]; ci_plan<-resample_plan(D,D$split$test,B_CI,SEED+30L)
 old<-readRDS(file.path(original_output,prediction_section(D$ds),'prediction_details.rds'))
 stopifnot(identical(ci_plan,old$ci_plan))
 for(model in models) {
  base<-tunes[[paste(model,'M0',sep=':')]]
  for(m in methods) {
   key<-paste(model,m,sep=':'); t<-tunes[[key]]; fit<-D$full$treatments[[m]]
   set_context(D$ds,'Ridge final',m); p<-predict_holdout(D,fit,model,t$h); predictions[[key]]<-p
   results[[key]]<-data.frame(Model=model,Method=m,OOF_AP=t$AP,Threshold=t$threshold,t(metrics(y,p,t$threshold)))
   # Secondary comparison: same M0 hyperparameters AND threshold for every rule/control
   set_context(D$ds,'Ridge fixed',m); pf<-if(m=='M0') p else predict_holdout(D,fit,model,base$h)
   fixed[[key]]<-data.frame(Model=model,Method=m,t(metrics(y,pf,base$threshold)))
  }
  for(g in names(D$full$random_plans)) {
   m<-D$full$random_mapping$Method[match(g,D$full$random_mapping$Control)]
   for(b in seq_len(D$full$B)) {
    if(b%%20==0) message(D$ds,' Ridge random ',g,' ',b,'/',D$full$B)
    key<-paste(model,g,b,sep=':'); random[[key]]<-tryCatch({
     set_context(D$ds,'Ridge random',g,b); f<-get_random_control(D$full,D$X,D$y,m,b); p<-predict_holdout(D,f,model,base$h)
     data.frame(Model=model,Control=g,Rep=b,t(metrics(y,p,base$threshold)),Status='PASS',Error=NA_character_)
    },error=function(e)data.frame(Model=model,Control=g,Rep=b,AP=NA_real_,MCC=NA_real_,Recall=NA_real_,Precision=NA_real_,Status='FAIL',Error=conditionMessage(e)))
   }
  }
 }
 tab<-do.call(rbind,results); fixedtab<-do.call(rbind,fixed); randtab<-do.call(rbind,random)
 write(tab,dir,'prediction_summary'); write(fixedtab,dir,'prediction_fixed_baseline'); write(randtab,dir,'prediction_random_controls')
 comp<-do.call(rbind,lapply(models,function(model) do.call(rbind,lapply(deletion,function(m){
  g<-D$full$random_mapping$Control[match(m,D$full$random_mapping$Method)]; z<-randtab$AP[randtab$Model==model & randtab$Control==g & randtab$Status=='PASS']; ci<-q95(z); obs<-fixedtab$AP[fixedtab$Model==model&fixedtab$Method==m]
  data.frame(Model=model,Method=m,Fixed_AP=obs,Random_valid=length(z),Random_mean=if(length(z)) mean(z) else NA,Random_low=ci[1],Random_high=ci[2])
 }))))
 write(comp,dir,'prediction_random_comparison')
 # Paired cluster/block bootstrap: conditional on fitted models, no refitting
 delta<-do.call(rbind,lapply(models,function(model) do.call(rbind,lapply(setdiff(methods,'M0'),function(m){
  p<-predictions[[paste(model,m,sep=':')]]; p0<-predictions[[paste(model,'M0',sep=':')]]
  v<-vapply(ci_plan,function(i) AP(y[i],p[i])-AP(y[i],p0[i]),numeric(1)); ci<-q95(v)
  data.frame(Model=model,Method=m,Delta_AP=AP(y,p)-AP(y,p0),Low=ci[1],High=ci[2],Valid=sum(is.finite(v)))
 }))))
 write(delta,dir,'paired_AP_difference'); write(data.frame(Row_ID=D$split$test,Y=y,as.data.frame(predictions,check.names=FALSE)),dir,'test_predictions')
 png(file.path(dir,'prediction_AP.png'),width=1200,height=800,res=140); barplot(xtabs(AP~Method+Model,tab),beside=TRUE,legend.text=TRUE,ylab='Average precision'); dev.off()
 saveRDS(list(tunes=tunes,predictions=predictions,ci_plan=ci_plan),file.path(dir,'prediction_details.rds')); tab
}

# Convergence repair only -------------------------------------------------
stability_section <- function(ds) if(ds=='AlCu') 'B-5_Selection_stability' else 'B-7_SECOM_replication/Stability'
prediction_section <- function(ds) if(ds=='AlCu') 'B-6_Predictive_utility' else 'B-7_SECOM_replication/Prediction'
# Each invocation writes a new folder; no original Results files modified.
run_id <- format(Sys.time(),'%Y%m%d_%H%M%S')
output <- file.path(output,paste0('run_',run_id))
stopifnot(!dir.exists(output)); dir.create(output,recursive=TRUE)
write(data.frame(B_BOOT=B_BOOT,B_CI=B_CI,K=K,BLOCK=BLOCK,SEED=SEED,Maxit_first=MAXIT_FIRST,Maxit_retry=MAXIT_RETRY),output,'repair_settings')
status<-list()
run_repair <- function(D,section,fun) {
 dir<-file.path(output,section); dir.create(dir,recursive=TRUE,showWarnings=FALSE)
 probe<-file.path(dir,'write_test.tmp'); stopifnot(file.create(probe)); unlink(probe)
 AUDIT$rows<-list(); set_context(D$ds,section)
 err<-NA_character_; z<-tryCatch(fun(D,dir),error=function(e){err<<-conditionMessage(e);message(section,': ',err);NULL})
 if(!is.null(z)) {
  saveRDS(z,file.path(dir,'summary.rds'))
  if(grepl('Stability|stability',section)) {
   prior<-read.csv(file.path(original_output,section,'stability_summary.csv')); keys<-c('Method','Model'); cols<-c(keys,'Lambda','Valid','Common_valid','Kuncheva','Common_KI')
   comparison<-merge(prior[,cols],z[,cols],by=keys,suffixes=c('_old','_new')); comparison$Delta_KI<-comparison$Kuncheva_new-comparison$Kuncheva_old
  } else {
   prior<-read.csv(file.path(original_output,section,'prediction_summary.csv')); keys<-c('Method','Model'); cols<-c(keys,'OOF_AP','Threshold','AP','MCC','Recall','Precision')
   comparison<-merge(prior[prior$Model=='Ridge',cols],z[,cols],by=keys,suffixes=c('_old','_new')); comparison$Delta_AP<-comparison$AP_new-comparison$AP_old
  }
  write(comparison,dir,'repair_comparison')
 }
 audit<-if(length(AUDIT$rows)) do.call(rbind,AUDIT$rows) else data.frame(Context=character(),Alpha=numeric(),Maxit=integer(),Requested=integer(),Returned=integer(),Min_requested=numeric(),Min_returned=numeric(),Jerr=integer(),Warning=character(),Error=character())
 write(audit,dir,'lambda_fit_audit')
 # COMPLETED means section saved, not all repetitions necessarily valid.
 data.frame(Dataset=D$ds,Section=section,Status=if(is.null(z)) 'FAIL' else 'COMPLETED',Error=err,Fit_attempts=nrow(audit),Incomplete_attempts=sum(audit$Returned<audit$Requested),Warning_attempts=sum(nzchar(audit$Warning)))
}
for(ds in c('AlCu','SECOM')) {
 do_stab<-if(ds=='AlCu') RUN_ALCU_STABILITY else RUN_SECOM_STABILITY
 do_ridge<-if(ds=='AlCu') RUN_ALCU_RIDGE else RUN_SECOM_RIDGE
 if(!do_stab&&!do_ridge) next
 D<-get_ds(ds)
 if(do_stab) {status[[paste0(ds,'_Stability')]]<-run_repair(D,stability_section(ds),stability_analysis);write(do.call(rbind,status),output,'B_repair_status')}
 if(do_ridge) {status[[paste0(ds,'_Ridge')]]<-run_repair(D,prediction_section(ds),prediction_analysis);write(do.call(rbind,status),output,'B_repair_status')}
 rm(D);gc()
}
if(length(status)) { B_repair_status<-do.call(rbind,status); print(B_repair_status) }
capture.output(sessionInfo(),file=file.path(output,'B_repair_sessionInfo.txt'))
message('Repair output: ',normalizePath(output,winslash='/'))
