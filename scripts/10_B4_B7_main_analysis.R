# Replication package: run via run_all.R or source in the same initialized R session.
# QC_ROOT is the project directory; no machine-specific absolute path is required.


setwd(QC_ROOT)


# One-time installation
#install.packages(
#  c("glmnet", "ranger", "xgboost", "isotree")
#)


# B-4~B-7 | run from project root after sourcing A-3.3~A-3.7 functions ------


## For initial execution checks
# RUN_B4 <- TRUE
# RUN_B5 <- TRUE
# RUN_B6 <- FALSE
# RUN_B7 <- FALSE
# B_BOOT <- 5L
# B_CI <- 100L 
# K <- 10L
# BLOCK <- 20L
# SEED <- 42L

## For the full analysis
 RUN_B4 <- TRUE
 RUN_B5 <- TRUE
 RUN_B6 <- TRUE
 RUN_B7 <- TRUE
 B_BOOT <- 200L
 B_CI <- 2000L
 K <- 10L
 BLOCK <- 20L
 SEED <- 42L



pre_dir <- file.path('Input_data','preprocessed_data')
pipeline_dir <- file.path(pre_dir,'Pipeline')
output <- 'Results'; dir.create(output,showWarnings=FALSE)
methods <- paste0('M',0:6); deletion <- c('M1','M2','M3','M4','M6')
packages <- c('glmnet','ranger','xgboost','isotree')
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
# B-4 ------------------------------------------------------------------
loss <- function(y,flag) {
 a<-sum(y==1 & flag); b<-sum(y==0 & flag); c<-sum(y==1 & !flag); d<-sum(y==0 & !flag)
 data.frame(a=a,b=b,c=c,d=d,LD=ratio(a,a+c),LN=ratio(b,b+d),PM=ratio(a,a+b),
 RR=ratio(ratio(a,a+b),ratio(c,c+d)),RR_removal=ratio(ratio(a,a+c),ratio(b,b+d)),
 difference=ratio(a,a+c)-ratio(b,b+d),Fisher=if(min(a+b,c+d,a+c,b+d)>0) fisher.test(matrix(c(a,b,c,d),2),alternative='greater')$p.value else NA_real_)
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
info_analysis <- function(D,dir) {
 e<-D$full; idx<-e$train_idx; y<-D$y[idx]; X<-D$X[idx,e$filter$keep,drop=FALSE]
 boot<-resample_plan(D,idx,B_CI,SEED+10L)
 flags<-lapply(methods,function(m) seq_along(y)%in%e$treatments[[m]]$treatment$removed); names(flags)<-methods
 tab<-do.call(rbind,lapply(c('M0',deletion),function(m){
  f<-flags[[m]]; z<-loss(y,f); ci<-q95(vapply(boot,function(i) ratio(sum(y[i]==1 & f[i]),sum(y[i]==1)),numeric(1)))
  data.frame(Method=m,z,LD_low=ci[1],LD_high=ci[2])
 }))
 tab$Fisher_Holm<-p.adjust(tab$Fisher,'holm'); write(tab,dir,'information_loss')
 random<-do.call(rbind,lapply(names(e$random_plans),function(g) do.call(rbind,lapply(seq_along(e$random_plans[[g]]),function(b){
  f<-seq_along(y)%in%e$random_plans[[g]][[b]]; data.frame(Control=g,Rep=b,loss(y,f))
 }))))
 write(random,dir,'random_information')
 comp<-do.call(rbind,lapply(deletion,function(m){
  g<-e$random_mapping$Control[match(m,e$random_mapping$Method)]; z<-random$LD[random$Control==g]; obs<-tab$LD[tab$Method==m]; a<-tab$a[tab$Method==m]; r<-sum(flags[[m]])
  ci<-q95(z); data.frame(Method=m,Observed=obs,Random_mean=mean(z),Random_sd=sd(z),Low=ci[1],High=ci[2],MC_p=(1+sum(z>=obs))/(1+length(z)),Exact_p=phyper(a-1,sum(y==1),sum(y==0),r,lower.tail=FALSE))
 })); comp$Exact_Holm<-p.adjust(comp$Exact_p,'holm'); write(comp,dir,'random_information_comparison')
 w<-e$treatments$M5$treatment; changed<-w$changed; f<-rowSums(changed)>0; flags$M5<-f
 delta<-abs(as.matrix(w$X)-as.matrix(X)); s<-vapply(X,sd,numeric(1),na.rm=TRUE); s[s==0]<-NA
 mag<-sweep(delta,2,s,'/')[changed]; mag<-mag[is.finite(mag)]
 wins<-data.frame(loss(y,f),Modified_rows=sum(f),Cell_rate=sum(changed)/sum(!is.na(X)),Mean_standardized_change=if(length(mag)) mean(mag) else NA,Median_standardized_change=if(length(mag)) median(mag) else NA)
 write(wins,dir,'winsor_information')
 if(D$ds=='AlCu') {
  st<-AlCu$stable_state[idx]; out<-do.call(rbind,lapply(methods,function(m) do.call(rbind,lapply(c(0,1),function(s){i<-which(st==s);data.frame(Method=m,State=s,Event=if(m=='M5') 'Modification' else 'Removal',loss(y[i],flags[[m]][i]),Event_rate=mean(flags[[m]][i]))}))))
  write(out,dir,'stable_state_information')
  statecomp<-do.call(rbind,lapply(methods,function(m){v<-out[out$Method==m,];data.frame(Method=m,Event=v$Event[1],Unstable_rate=v$Event_rate[v$State==0],Stable_rate=v$Event_rate[v$State==1],RR_unstable_stable=ratio(v$Event_rate[v$State==0],v$Event_rate[v$State==1]))})); write(statecomp,dir,'stable_state_comparison')
 }
 png(file.path(dir,'defect_loss.png'),width=1200,height=800,res=140); barplot(100*tab$LD,names.arg=tab$Method,ylab='Defect loss (%)'); abline(h=100*sum(flags$M1)/length(y),lty=2); dev.off()
 list(loss=tab,winsor=wins,random=comp)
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
reg_path <- function(md,alpha) glmnet::glmnet(as.matrix(md$X_train_scaled),md$y_train,family='binomial',alpha=alpha,lambda=lambda_grid,weights=md$weights$sample_weights,standardize=FALSE)
reg_tune <- function(fits,alpha) {
 p<-do.call(rbind,lapply(fits,function(f) predict(reg_path(f$model_data,alpha),newx=as.matrix(f$model_data$X_eval_scaled),s=lambda_grid,type='response')))
 y<-unlist(lapply(fits,function(f) f$y_eval)); a<-apply(p,2,function(z) AP(y,z)); stopifnot(any(is.finite(a))); j<-which.max(a)
 list(lambda=lambda_grid[j],AP=a[j],threshold=threshold(y,p[,j]),grid=data.frame(lambda=lambda_grid,AP=a))
}
# B-5 ------------------------------------------------------------------
# Fixed full-Train candidate universe; unique occurrence IDs for bootstrap duplicates.
# Constant/all-missing bootstrap columns: constants retained, all-missing failure logged.
coef_one <- function(fit,alpha,lambda,pnames) {
 md<-prepare_model_data(fit); model<-reg_path(md,alpha); b<-as.matrix(coef(model,s=lambda))[-1,1]; b<-b[pnames]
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
 # Main stability comparison fixes lambda at baseline CV choice, isolating treatment under same regularization.
 alphas<-c(Lasso=1,ElasticNet=.5); tuning<-lapply(alphas,function(a) reg_tune(lapply(D$folds,function(f) f$treatments$M0),a))
 write(do.call(rbind,lapply(names(tuning),function(n) data.frame(Model=n,tuning[[n]]$grid))),dir,'stability_lambda_grid')
 labels<-c(methods,paste0('R_',deletion)); mats<-setNames(lapply(labels,function(m) lapply(alphas,function(a) matrix(NA_real_,B_BOOT,length(pn),dimnames=list(NULL,pn)))),labels)
 errors<-list(); logerr<-function(b,m,a,e) {errors[[length(errors)+1L]]<<-data.frame(Rep=b,Method=m,Model=a,Error=conditionMessage(e))}
 for(b in seq_len(B_BOOT)) {
  i<-draws[[b]]; xb<-X[i,,drop=FALSE]; yb<-y[i]; rownames(xb)<-NULL; ids<-seq_len(nrow(xb)); cache<-list()
  for(m in methods) {
   f<-tryCatch(fit_outlier_treatment(xb,yb,m,row_id=ids,rate=.05,seed=SEED),error=function(e){logerr(b,m,'all',e);NULL})
   if(is.null(f)) next
   for(a in names(alphas)) mats[[m]][[a]][b,]<-tryCatch(coef_one(f,alphas[[a]],tuning[[a]]$lambda,pn),error=function(e){logerr(b,m,a,e);rep(NA_real_,length(pn))})
   if(m %in% deletion) {
    n<-length(f$removed); key<-as.character(n)
    if(!key %in% names(cache)) {
     set.seed(SEED+10000L+b*100L+n); rem<-sort(sample.int(nrow(xb),n)); cache[key]<-list(tryCatch(fit_random_treatment(xb,yb,rem,row_id=ids),error=function(e){logerr(b,paste0('R_',m),'all',e);NULL}))
    }
    r<-cache[[key]]; if(!is.null(r)) for(a in names(alphas)) mats[[paste0('R_',m)]][[a]][b,]<-tryCatch(coef_one(r,alphas[[a]],tuning[[a]]$lambda,pn),error=function(e){logerr(b,paste0('R_',m),a,e);rep(NA_real_,length(pn))})
   }
  }
  if(b%%20==0) message(D$ds,' stability ',b,'/',B_BOOT)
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
grids<-list(Ridge=data.frame(lambda=lambda_grid),RF=expand.grid(mult=c(.5,1,2),node=c(1L,5L,10L)),XGB=expand.grid(rounds=c(100L,300L),depth=c(3L,5L),eta=c(.03,.1)))
predict_model <- function(md,model,h,newx=NULL) {
 if(model=='Ridge') {
  x<-as.matrix(md$X_train_scaled); z<-as.matrix(if(is.null(newx)) md$X_eval_scaled else newx)
  fit<-reg_path(md,0); return(as.numeric(predict(fit,z,s=h$lambda,type='response')))
 }
 x<-md$X_train; z<-if(is.null(newx)) md$X_eval else newx
 if(model=='RF') {
  fit<-ranger::ranger(x=x,y=factor(md$y_train,levels=0:1),probability=TRUE,num.trees=300L,mtry=max(1L,min(ncol(x),as.integer(round(h$mult*sqrt(ncol(x)))))),min.node.size=h$node,class.weights=md$weights$class_weights,seed=SEED,num.threads=1L)
  return(as.numeric(predict(fit,data=z)$predictions[,'1']))
 }
 d<-xgboost::xgb.DMatrix(as.matrix(x),label=md$y_train,weight=md$weights$sample_weights)
 fit<-xgboost::xgb.train(params=list(objective='binary:logistic',eval_metric='logloss',max_depth=h$depth,eta=h$eta,subsample=.8,colsample_bytree=.8,scale_pos_weight=1,nthread=1,seed=SEED),data=d,nrounds=h$rounds,verbose=0)
 as.numeric(predict(fit,xgboost::xgb.DMatrix(as.matrix(z))))
}
tune_model <- function(fits,model) {
 g<-grids[[model]]; y<-unlist(lapply(fits,function(f)f$y_eval)); scores<-rep(NA_real_,nrow(g)); preds<-vector('list',nrow(g)); errors<-rep(NA_character_,nrow(g))
 if(model=='Ridge') { t<-reg_tune(fits,0); return(list(h=data.frame(lambda=t$lambda),AP=t$AP,threshold=t$threshold,grid=t$grid)) }
 for(j in seq_len(nrow(g))) {
  preds[[j]]<-tryCatch(unlist(lapply(fits,function(f)predict_model(f$model_data,model,g[j,,drop=FALSE]))),error=function(e){errors[j]<<-conditionMessage(e);NULL})
  if(!is.null(preds[[j]])) scores[j]<-AP(y,preds[[j]])
 }
 stopifnot(any(is.finite(scores))); j<-which.max(scores)
 list(h=g[j,,drop=FALSE],AP=scores[j],threshold=threshold(y,preds[[j]]),grid=data.frame(g,AP=scores,Error=errors))
}
# Apply frozen full-Train transformations only; no test fitting
predict_holdout <- function(D,fit,model,h) {
 idx<-D$split$test; x<-D$X[idx,fit$filter$keep,drop=FALSE]; x<-apply_outlier_treatment(x,fit$treatment)
 if(model=='Ridge') x<-apply_scaler(x,fit$model_data$scaler)
 p<-predict_model(fit$model_data,model,h,newx=x); stopifnot(length(p)==length(idx),all(is.finite(p))); p
}
prediction_analysis <- function(D,dir) {
 models<-names(grids); tunes<-list(); results<-list(); predictions<-list(); fixed<-list(); random<-list(); errors<-list(); gridrows<-list()
 # Tune all main conditions using validation only, before scoring test
 for(model in models) for(m in methods) {
  key<-paste(model,m,sep=':'); message(D$ds,' tuning ',key)
  t<-tune_model(lapply(D$folds,function(f)f$treatments[[m]]),model); tunes[[key]]<-t
  gridrows[[key]]<-data.frame(Model=model,Method=m,t$grid)
 }
 saveRDS(tunes,file.path(dir,'tuning.rds'))
 for(model in models) write(do.call(rbind,gridrows[startsWith(names(gridrows),paste0(model,':'))]),dir,paste0('tuning_',model))
 y<-D$y[D$split$test]; ci_plan<-resample_plan(D,D$split$test,B_CI,SEED+30L)
 for(model in models) {
  base<-tunes[[paste(model,'M0',sep=':')]]
  for(m in methods) {
   key<-paste(model,m,sep=':'); t<-tunes[[key]]; fit<-D$full$treatments[[m]]
   p<-predict_holdout(D,fit,model,t$h); predictions[[key]]<-p
   results[[key]]<-data.frame(Model=model,Method=m,OOF_AP=t$AP,Threshold=t$threshold,t(metrics(y,p,t$threshold)))
   # Secondary comparison: same M0 hyperparameters AND threshold for every rule/control
   pf<-if(m=='M0') p else predict_holdout(D,fit,model,base$h)
   fixed[[key]]<-data.frame(Model=model,Method=m,t(metrics(y,pf,base$threshold)))
  }
  for(g in names(D$full$random_plans)) {
   m<-D$full$random_mapping$Method[match(g,D$full$random_mapping$Control)]
   for(b in seq_len(D$full$B)) {
    key<-paste(model,g,b,sep=':'); random[[key]]<-tryCatch({
     f<-get_random_control(D$full,D$X,D$y,m,b); p<-predict_holdout(D,f,model,base$h)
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
# Run each section; failures retained and later sections continue --------
run_section <- function(ds,section,fun,D) {
 dir<-file.path(output,section); dir.create(dir,recursive=TRUE,showWarnings=FALSE)
 tryCatch({ z<-fun(D,dir); saveRDS(z,file.path(dir,'summary.rds')); data.frame(Dataset=ds,Section=section,Status='COMPLETED',Error=NA_character_) },error=function(e){message(section,': ',conditionMessage(e));data.frame(Dataset=ds,Section=section,Status='FAIL',Error=conditionMessage(e))})
}
status<-list()
if(RUN_B4||RUN_B5||RUN_B6) {
 D<-get_ds('AlCu')
 if(RUN_B4) status[['B4']]<-run_section('AlCu','B-4_Information_preservation',info_analysis,D)
 if(RUN_B5) status[['B5']]<-run_section('AlCu','B-5_Selection_stability',stability_analysis,D)
 if(RUN_B6) status[['B6']]<-run_section('AlCu','B-6_Predictive_utility',prediction_analysis,D)
 rm(D); gc()
}
if(RUN_B7) {
 D<-get_ds('SECOM')
 status[['B7_info']]<-run_section('SECOM','B-7_SECOM_replication/Information',info_analysis,D)
 status[['B7_stab']]<-run_section('SECOM','B-7_SECOM_replication/Stability',stability_analysis,D)
 status[['B7_pred']]<-run_section('SECOM','B-7_SECOM_replication/Prediction',prediction_analysis,D)
}
if(length(status)) { B_status<-do.call(rbind,status); print(B_status); write(B_status,output,'B_status') }
capture.output(sessionInfo(),file=file.path(output,'B_sessionInfo.txt'))
