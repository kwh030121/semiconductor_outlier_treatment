# Replication package: run via run_all.R or source in the same initialized R session.
# QC_ROOT is the project directory; no machine-specific absolute path is required.

setwd(QC_ROOT)

# C-8-B | deletion rate sensitivity, 1%, 5%, 10%, both datasets.
# 5% results reused from original B + completed convergence repair.
# New rates: all five deletion rules, both selection models, all three prediction models.
# Only primary metrics; random information null from exact hypergeometric simulation.
local({
REPAIR_RUN <- NULL # set explicitly if more than one completed repair run
RATES <- c(.01,.10)
B_BOOT <- 200L; B_CI <- 2000L; K <- 10L; BLOCK <- 20L; SEED <- 42L
B_RANDOM_INFO <- 10000L
pre_dir <- file.path('Input_data','preprocessed_data'); pipeline_dir <- file.path(pre_dir,'Pipeline')
original_output <- 'Results'
methods <- paste0('M',0:6); deletion <- c('M1','M2','M3','M4','M6')
needed <- c('AlCu_X','AlCu_Y','AlCu','SECOM_X','SECOM_Y','fit_preprocessing_pipeline','fit_outlier_treatment','prepare_model_data','apply_outlier_treatment','apply_scaler')
stopifnot(all(vapply(needed,exists,logical(1),inherits=TRUE)),all(vapply(c('glmnet','ranger','xgboost','isotree'),requireNamespace,logical(1),quietly=TRUE)))
if(is.null(REPAIR_RUN)) {
 candidates<-list.dirs('Results_B_convergence',recursive=FALSE,full.names=TRUE)
 good<-vapply(candidates,function(p){f<-file.path(p,'B_repair_status.csv'); if(!file.exists(f)) return(FALSE); z<-read.csv(f); nrow(z)==4L&&all(z$Status=='COMPLETED')},logical(1))
 stopifnot(sum(good)==1L); REPAIR_RUN<-candidates[good]
}
status<-read.csv(file.path(REPAIR_RUN,'B_repair_status.csv')); stopifnot(nrow(status)==4L,all(status$Status=='COMPLETED'))
output<-file.path('Results_C_rate',paste0('run_',format(Sys.time(),'%Y%m%d_%H%M%S'))); stopifnot(!dir.exists(output)); dir.create(output,recursive=TRUE)
writeLines(normalizePath(REPAIR_RUN,winslash='/'),file.path(output,'repair_source.txt'))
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
coef_one <- function(fit,alpha,lambda,pnames) {
 md<-prepare_model_data(fit); model<-reg_path(md,alpha,target=lambda); j<-index_lambda(model,lambda); b<-as.matrix(coef(model))[-1,j]; b<-b[pnames]
 stopifnot(all(is.finite(b))); b[md$scaler$zero_sd]<-0; b
}
stab_summary <- function(mat,k) {
 p<-ncol(mat); ok<-if(nrow(mat)==0L) logical(0) else apply(mat,1,function(b) all(is.finite(b))&&sum(abs(b)>1e-10)>=k); z<-mat[ok,,drop=FALSE]
 sets<-lapply(seq_len(nrow(z)),function(i) { o<-order(-abs(z[i,]),seq_len(p)); head(o[abs(z[i,o])>1e-10],k) })
 inc<-matrix(0,nrow(z),p); for(i in seq_along(sets)) inc[i,sets[[i]]]<-1
 if(nrow(z)>1){r<-tcrossprod(inc); r<-r[upper.tri(r)]; corrs<-suppressWarnings(cor(t(abs(z)),method='spearman')); sp<-corrs[upper.tri(corrs)]; ki<-mean((p*r-k*k)/(k*(p-k))); ja<-mean(r/(2*k-r)); sr<-if(any(is.finite(sp))) mean(sp,na.rm=TRUE) else NA_real_}else{ki<-ja<-sr<-NA_real_}
 list(summary=data.frame(Valid=sum(ok),Invalid=sum(!ok),P=p,K=k,Kuncheva=ki,Jaccard=ja,Spearman=sr),frequency=data.frame(Variable=colnames(mat),Frequency=if(nrow(z)) colMeans(inc) else rep(NA_real_,p)),valid=ok)
}
grids<-list(Ridge=data.frame(lambda=lambda_grid),RF=expand.grid(mult=c(.5,1,2),node=c(1L,5L,10L)),XGB=expand.grid(rounds=c(100L,300L),depth=c(3L,5L),eta=c(.03,.1)))
predict_model <- function(md,model,h,newx=NULL) {
 if(model=='Ridge') {
  x<-as.matrix(md$X_train_scaled); z<-as.matrix(if(is.null(newx)) md$X_eval_scaled else newx)
  fit<-reg_path(md,0,target=h$lambda); return(as.numeric(path_predict(fit,z,h$lambda)))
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
# Existing 5% data: full precision coefficients and predictions.
sections<-function(ds) if(ds=='AlCu') c(info='B-4_Information_preservation',stab='B-5_Selection_stability',pred='B-6_Predictive_utility') else c(info='B-7_SECOM_replication/Information',stab='B-7_SECOM_replication/Stability',pred='B-7_SECOM_replication/Prediction')
run_dataset<-function(ds,dir) {
 D<-get_ds(ds); sec<-sections(ds); idx<-D$full$train_idx; y<-D$y[idx]; yt<-D$y[D$split$test]
 oldstab<-readRDS(file.path(REPAIR_RUN,sec['stab'],'stability_details.rds'))
 oldpred<-readRDS(file.path(original_output,sec['pred'],'prediction_details.rds')); newpred<-readRDS(file.path(REPAIR_RUN,sec['pred'],'prediction_details.rds'))
 oldcsv<-read.csv(file.path(original_output,sec['pred'],'test_predictions.csv')); newcsv<-read.csv(file.path(REPAIR_RUN,sec['pred'],'test_predictions.csv'))
 stopifnot(identical(oldcsv$Row_ID,newcsv$Row_ID),all(oldcsv$Row_ID==D$split$test),all(oldcsv$Y==yt),all(newcsv$Y==yt),identical(oldpred$ci_plan,newpred$ci_plan))
 draws<-resample_plan(D,idx,B_BOOT,SEED+20L); stopifnot(identical(draws,oldstab$draws)); pn<-D$full$filter$keep; stopifnot(identical(pn,oldstab$universe))
 X<-D$X[idx,pn,drop=FALSE]; alphas<-c(Lasso=1,ElasticNet=.5); stopifnot(all(names(alphas)%in%names(oldstab$tuning)))
 basepred<-c(newpred$predictions,oldpred$predictions[!startsWith(names(oldpred$predictions),'Ridge:')]); stopifnot(length(basepred)==21L,!anyDuplicated(names(basepred)))
 baseinfo<-read.csv(file.path(original_output,sec['info'],'information_loss.csv')); stopifnot(all(baseinfo$a+baseinfo$c==sum(y==1)))
 mats<-list(); info<-list(); pred<-list(); err<-list(); tune_rows<-list(); pred_store<-list()
 add_error<-function(rate,method,stage,rep,model,e) {err[[length(err)+1L]]<<-data.frame(Rate=rate,Method=method,Stage=stage,Rep=rep,Model=model,Error=conditionMessage(e))}
 info_row<-function(rate,m,a,r) {
  set.seed(SEED+as.integer(rate*10000)+r); z<-rhyper(B_RANDOM_INFO,sum(y==1),sum(y==0),r); ld<-a/sum(y==1)
  data.frame(Rate=rate,Method=m,Removed=r,Actual_rate=r/length(y),Defect_removed=a,LD=ld,Random_mean=mean(z)/sum(y==1),Excess_LD=ld-r/length(y),MC_p=if(m=='M0') NA_real_ else (1+sum(z>=a))/(1+length(z)),Exact_p=if(m=='M0') NA_real_ else phyper(a-1,sum(y==1),sum(y==0),r,lower.tail=FALSE))
 }
 # Baseline and Winsor do not have a deletion-rate dose. Keep once at Rate=NA.
 for(m in c('M0','M5')) mats[[m]]<-oldstab$coefficients[[m]]
 for(m in deletion) mats[[paste(.05,m,sep=':')]]<-oldstab$coefficients[[m]]
 for(i in seq_len(nrow(baseinfo))) {m<-baseinfo$Method[i]; info[[length(info)+1L]]<-info_row(if(m=='M0') 0 else .05,m,baseinfo$a[i],baseinfo$a[i]+baseinfo$b[i])}
 for(k in names(basepred)) {m<-sub('.*:','',k); model<-sub(':.*','',k); rate<-if(m%in%deletion) .05 else NA_real_; pred[[length(pred)+1L]]<-data.frame(Rate=rate,Method=m,Model=model,AP=AP(yt,basepred[[k]]),Source='B_reused'); pred_store[[paste(rate,k,sep=':')]]<-basepred[[k]]}
 for(rate in RATES) {
  for(m in deletion) {
   key<-paste(rate,m,sep=':'); message(ds,' rate ',rate,' method ',m)
   # Same original row splits and same pre-removal filters, re-estimate downstream parameters.
   fit_one<-function(e) {
    f<-fit_preprocessing_pipeline(data=D$X,y=D$y,train_idx=e$train_idx,eval_idx=e$eval_idx,method=m,filter_fit=e$filter,rate=rate,seed=SEED)
    nrem<-length(f$treatment$removed); cap<-floor(length(e$train_idx)*rate)
    stopifnot(nrem<=cap,m!='M6'||nrem==cap,identical(f$filter$keep,e$filter$keep),identical(f$eval_idx,e$eval_idx))
    f
   }
   full<-tryCatch(fit_one(D$full),error=function(e){add_error(rate,m,'Full',NA,'all',e);NULL})
   # A failed full pipeline is logged; do not fabricate an information-loss result.
   if(!is.null(full)) {r<-length(full$treatment$removed); a<-sum(D$y[full$treatment$removed_id]==1); stopifnot(r<=floor(length(idx)*rate),m!='M6'||r==floor(length(idx)*rate)); info[[length(info)+1L]]<-info_row(rate,m,a,r)}
   mats[[key]]<-lapply(alphas,function(a)matrix(NA_real_,B_BOOT,length(pn),dimnames=list(NULL,pn)))
   for(j in seq_len(B_BOOT)) {
    i<-draws[[j]]; xb<-X[i,,drop=FALSE]; rownames(xb)<-NULL
    f<-tryCatch(fit_outlier_treatment(xb,y[i],m,row_id=seq_len(nrow(xb)),rate=rate,seed=SEED),error=function(e){add_error(rate,m,'Bootstrap',j,'all',e);NULL})
    if(!is.null(f) && (length(f$removed)>floor(nrow(xb)*rate)||(m=='M6'&&length(f$removed)!=floor(nrow(xb)*rate)))) {add_error(rate,m,'Bootstrap',j,'all',simpleError('Removal count does not match rate')); f<-NULL}
    if(!is.null(f)) for(a in names(alphas)) {
     set_context(ds,rate,m,'Bootstrap',j,a)
     mats[[key]][[a]][j,]<-tryCatch(coef_one(f,alphas[[a]],oldstab$tuning[[a]]$lambda,pn),error=function(e){add_error(rate,m,'Bootstrap',j,a,e);rep(NA_real_,length(pn))})
    }
    if(j%%20L==0L) {message(ds,' ',key,' bootstrap ',j,'/',B_BOOT); saveRDS(list(matrices=mats,rate=rate,method=m,completed=j,errors=err),file.path(dir,'checkpoint.rds'))}
   }
   if(!is.null(full)) {
    folds<-tryCatch(lapply(D$folds,fit_one),error=function(e){add_error(rate,m,'CV',NA,'all',e);NULL})
    if(!is.null(folds)) for(model in names(grids)) {
     set_context(ds,rate,m,'Tune',model)
     tryCatch({
      t<-tune_model(folds,model); tune_rows[[paste(key,model)]]<-data.frame(Rate=rate,Method=m,Model=model,t$grid)
      set_context(ds,rate,m,'Test',model); p<-predict_holdout(D,full,model,t$h)
      pred[[length(pred)+1L]]<-data.frame(Rate=rate,Method=m,Model=model,AP=AP(yt,p),Source='New'); pred_store[[paste(rate,model,m,sep=':')]]<-p
     },error=function(e)add_error(rate,m,'Prediction',NA,model,e))
    }
   }
   saveRDS(list(matrices=mats,information=info,prediction=pred,predictions=pred_store,errors=err,tuning=tune_rows),file.path(dir,'checkpoint.rds'))
  }
 }
 # Keep all planned rows, including failures. Common valid repetitions across all rates/rules.
 ki<-list(); for(a in names(alphas)) {
  common<-Reduce('&',lapply(mats,function(mm) apply(mm[[a]],1,function(v)all(is.finite(v))&&sum(abs(v)>1e-10)>=K)))
  for(key in names(mats)) {
   m<-sub('.*:','',key); rate<-if(grepl(':',key)) as.numeric(sub(':.*','',key)) else NA_real_; z<-stab_summary(mats[[key]][[a]],K); q<-stab_summary(mats[[key]][[a]][common,,drop=FALSE],K)
   ki[[length(ki)+1L]]<-data.frame(Rate=rate,Method=m,Model=a,KI=z$summary$Kuncheva,Valid=z$summary$Valid,Common_KI=q$summary$Kuncheva,Common_valid=sum(common),P=length(pn),K=K,Lambda=oldstab$tuning[[a]]$lambda)
  }
 }
 it<-do.call(rbind,info); it$Exact_Holm<-p.adjust(it$Exact_p,'holm',n=15L); it$MC_Holm<-p.adjust(it$MC_p,'holm',n=15L)
 # Ensure missing results cannot be mistaken for successful conditions.
 expected<-expand.grid(Rate=c(.01,.05,.10),Method=deletion,stringsAsFactors=FALSE)
 it<-rbind(it[it$Method=='M0',],merge(expected,it,by=c('Rate','Method'),all.x=TRUE,sort=FALSE))
 pt<-do.call(rbind,pred); expectedp<-merge(expected,data.frame(Model=names(grids)))
 pt<-rbind(pt[pt$Method%in%c('M0','M5'),],merge(expectedp,pt,by=c('Rate','Method','Model'),all.x=TRUE,sort=FALSE))
 kt<-do.call(rbind,ki)
 write(it,dir,'rate_information'); write(kt,dir,'rate_KI'); write(pt,dir,'rate_AP')
 wins<-read.csv(file.path(original_output,sec['info'],'winsor_information.csv')); write(wins,dir,'winsor_unchanged')
 errors<-if(length(err))do.call(rbind,err) else data.frame(Rate=numeric(),Method=character(),Stage=character(),Rep=integer(),Model=character(),Error=character()); write(errors,dir,'rate_errors')
 saveRDS(list(matrices=mats,draws=draws,predictions=pred_store,Row_ID=D$split$test,Y=yt,tuning=tune_rows),file.path(dir,'rate_details.rds'))
 data.frame(Dataset=ds,Status=if(anyNA(it$LD)||anyNA(pt$AP)||anyNA(kt$Common_KI)||nrow(errors)>0||any(kt$Valid<B_BOOT)) 'REVIEW' else 'COMPLETED',Errors=nrow(errors),Min_valid=min(kt$Valid),Common_valid=min(kt$Common_valid))
}
status<-list()
for(ds in c('AlCu','SECOM')) {
 dir<-file.path(output,ds); dir.create(dir); AUDIT$rows<-list()
 status[[ds]]<-tryCatch(run_dataset(ds,dir),error=function(e){message(ds,': ',conditionMessage(e)); data.frame(Dataset=ds,Status='FAIL',Errors=NA_integer_,Min_valid=NA_integer_,Common_valid=NA_integer_)})
 if(length(AUDIT$rows)) write(do.call(rbind,AUDIT$rows),dir,'lambda_fit_audit')
 write(do.call(rbind,status),output,'C_rate_status'); gc()
}
write(data.frame(B_BOOT=B_BOOT,K=K,B_RANDOM_INFO=B_RANDOM_INFO,SEED=SEED),output,'settings'); capture.output(sessionInfo(),file=file.path(output,'sessionInfo.txt')); print(do.call(rbind,status)); message('Saved: ',output)
})




