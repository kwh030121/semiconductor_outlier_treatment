# Replication package: run via run_all.R or source in the same initialized R session.
# QC_ROOT is the project directory; no machine-specific absolute path is required.

setwd(QC_ROOT)

# C-8-A | Convergence-checked stable-state restricted sensitivity analysis (AlCu only)
# Run from the project root, after A-stage functions and raw objects are loaded.
# This script NEVER sources or executes B, and reads no Results/ B outputs.
# Output: Results_C (separate from Results). Use a separate R session only
# after B finishes, to avoid competing for CPU/RAM.
local({
RUN_C_INFO <- TRUE
RUN_C_STABILITY <- TRUE
RUN_C_PREDICTION <- TRUE
# Set FALSE for a development-only run without any test feature/label access.
RUN_C_TEST <- TRUE
B_BOOT <- 200L
B_CI <- 2000L
B_RANDOM <- 100L
K <- 10L
SEED <- 42L
BLOCK <- 20L # unused: AlCu uses Lot cluster bootstrap
pre_dir <- file.path('Input_data','preprocessed_data')
output <- 'Results_C'
methods <- paste0('M',0:6)
deletion <- c('M1','M2','M3','M4','M6')
required <- c('AlCu','AlCu_X','AlCu_Y','build_experiment_set',
 'validate_experiment_set','fit_outlier_treatment','fit_random_treatment',
 'prepare_model_data','apply_outlier_treatment','apply_scaler','get_random_control')
stopifnot(all(vapply(required,exists,logical(1),inherits=TRUE)),
 requireNamespace('glmnet',quietly=TRUE),requireNamespace('isotree',quietly=TRUE))
if(!dir.exists(pre_dir)) stop('Set working directory to the project root.')
# Never mix old partial outputs with new runs: unique run directory.
dir.create(output,showWarnings=FALSE)
output <- file.path(output,paste0('run_',format(Sys.time(),'%Y%m%d_%H%M%S')))
if(dir.exists(output)) stop('Run directory already exists.')
dir.create(output,recursive=TRUE)
message('C output: ',output)
write <- function(x,dir,name) write.csv(x,file.path(dir,paste0(name,'.csv')),row.names=FALSE)
ratio <- function(a,b) if(!is.finite(b)||b==0) NA_real_ else a/b
q95 <- function(x) if(any(is.finite(x))) unname(quantile(x[is.finite(x)],c(.025,.975))) else c(NA_real_,NA_real_)

# C-8.2/3: preserve original split/fold row IDs; refit filters on stable Train.
make_C_data <- function() {
 X <- AlCu_X; y <- AlCu_Y; st <- AlCu$stable_state
 stopifnot(is.data.frame(X),nrow(X)==length(y),nrow(AlCu)==nrow(X),
           length(st)==nrow(X),!anyNA(st),all(st %in% 0:1),
           !('stable_state' %in% names(X)))
 s <- readRDS(file.path(pre_dir,'AlCu_split_index.rds'))
 f <- readRDS(file.path(pre_dir,'AlCu_CV_folds.rds'))
 stopifnot(length(f)==5L,!anyDuplicated(c(s$train,s$test)),
           setequal(c(s$train,s$test),seq_len(nrow(X))))
 stable <- function(i) i[st[i]==1]
 tr <- stable(s$train); te <- stable(s$test)
 folds <- lapply(f,function(a) list(train=stable(a$train),validation=stable(a$validation)))
 two <- function(i) length(i)>1L && !anyNA(y[i]) && setequal(unique(y[i]),c(0,1))
 check <- function(a,b) {
  stopifnot(!anyDuplicated(c(a,b)),!anyNA(AlCu$lot[c(a,b)]),
            length(intersect(AlCu$lot[a],AlCu$lot[b]))==0L,
            all(st[c(a,b)]==1))
  # Because these are subsets of previously audited A indices, time and
  # batch/wafer disjointness are inherited if row order has not changed.
 }
 check(tr,te); stopifnot(two(tr))
 for(a in folds) {
  stopifnot(all(c(a$train,a$validation)%in%tr),two(a$train),two(a$validation))
  check(a$train,a$validation)
 }
 # Record class counts for development only; test labels are not inspected
 # for reporting until the final evaluation branch is enabled.
 counts <- function(tag,i,report_y=TRUE) data.frame(Split=tag,N=length(i),
   Normal=if(report_y) sum(y[i]==0) else NA_integer_,
   Defect=if(report_y) sum(y[i]==1) else NA_integer_,
   Defect_rate=if(report_y) mean(y[i]==1) else NA_real_)
 tab <- rbind(counts('Full_train',tr),counts('Stable_test',te,FALSE),
   do.call(rbind,lapply(seq_along(folds),function(i) rbind(
    counts(paste0('Fold_',i,'_train'),folds[[i]]$train),
    counts(paste0('Fold_',i,'_validation'),folds[[i]]$validation)))))
 write(tab,output,'C_split_counts')
 saveRDS(list(train=tr,test=te,folds=folds),file.path(output,'C_split_indices.rds'))
 pdir <- file.path(output,'Pipeline'); dir.create(pdir)
 build <- function(a,b,tag) {
  message('C preprocessing: ',tag)
  z <- build_experiment_set(data=X,y=y,train_idx=a,eval_idx=b,
         filter_fit=NULL,B=B_RANDOM,rate=.05,seed=SEED)
  stopifnot(isTRUE(validate_experiment_set(z)))
  saveRDS(z,file.path(pdir,paste0(tag,'_experiment.rds')))
  z
 }
 full <- build(tr,NULL,'full')
 ef <- lapply(seq_along(folds),function(i) build(folds[[i]]$train,folds[[i]]$validation,paste0('Fold_',i)))
 es <- c(list(Full=full),setNames(ef,paste0('Fold_',seq_along(ef))))
 ft <- do.call(rbind,lapply(names(es),function(n) data.frame(Split=n,es[[n]]$filter$summary)))
 write(ft,output,'C_filter_summary')
 shape <- do.call(rbind,lapply(names(es),function(n) do.call(rbind,lapply(methods,function(m){
  z<-es[[n]]$treatments[[m]]; md<-z$model_data
  data.frame(Split=n,Method=m,Train_before=length(z$train_idx),Train_after=nrow(md$X_train),
   Eval_N=length(z$eval_idx),Variables=ncol(md$X_train),Zero_SD=length(md$scaler$zero_sd),
   Normal=sum(md$y_train==0),Defect=sum(md$y_train==1))
 }))))
 write(shape,output,'C_treatment_summary')
 write(do.call(rbind,lapply(names(es),function(n) data.frame(Split=n,es[[n]]$random_mapping))),output,'C_random_mapping')
 list(ds='AlCu',X=X,y=y,split=list(train=tr,test=te),full=full,folds=ef)
}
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
 if(is.null(random)) random<-data.frame(Control=character(),Rep=integer(),LD=numeric())
 write(random,dir,'random_information')
 comp<-do.call(rbind,lapply(deletion,function(m){
  g<-e$random_mapping$Control[match(m,e$random_mapping$Method)]; z<-if(is.na(g)) rep(0,e$B) else random$LD[random$Control==g]; obs<-tab$LD[tab$Method==m]; a<-tab$a[tab$Method==m]; r<-sum(flags[[m]])
  ci<-q95(z); data.frame(Method=m,Observed=obs,Random_mean=mean(z),Random_sd=sd(z),Low=ci[1],High=ci[2],MC_p=(1+sum(z>=obs))/(1+length(z)),Exact_p=phyper(a-1,sum(y==1),sum(y==0),r,lower.tail=FALSE))
 })); comp$Exact_Holm<-p.adjust(comp$Exact_p,'holm'); write(comp,dir,'random_information_comparison')
 w<-e$treatments$M5$treatment; changed<-w$changed; f<-rowSums(changed)>0; flags$M5<-f
 delta<-abs(as.matrix(w$X)-as.matrix(X)); s<-vapply(X,sd,numeric(1),na.rm=TRUE); s[s==0]<-NA
 mag<-sweep(delta,2,s,'/')[changed]; mag<-mag[is.finite(mag)]
 wins<-data.frame(loss(y,f),Modified_rows=sum(f),Cell_rate=sum(changed)/sum(!is.na(X)),Mean_standardized_change=if(length(mag)) mean(mag) else NA,Median_standardized_change=if(length(mag)) median(mag) else NA)
 write(wins,dir,'winsor_information')
 png(file.path(dir,'defect_loss.png'),width=1200,height=800,res=140); barplot(100*tab$LD,names.arg=tab$Method,ylab='Defect loss (%)'); abline(h=100*floor(.05*length(y))/length(y),lty=2); dev.off()
 list(loss=tab,winsor=wins,random=comp)
}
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
stability_analysis <- function(D,dir) {
 e<-D$full; idx<-e$train_idx; X<-D$X[idx,e$filter$keep,drop=FALSE]; y<-D$y[idx]; pn<-names(X); stopifnot(length(pn)>K)
 draws<-resample_plan(D,idx,B_BOOT,SEED+20L)
 # Main stability comparison fixes lambda at baseline CV choice, isolating treatment under same regularization.
 alphas<-c(Lasso=1); tuning<-lapply(alphas,function(a) {set_context(D$ds,"Stability tuning",a); reg_tune(lapply(D$folds,function(f) f$treatments$M0),a)})
 write(do.call(rbind,lapply(names(tuning),function(n) data.frame(Model=n,tuning[[n]]$grid))),dir,'stability_lambda_grid')
 labels<-c(methods,paste0('R_',deletion)); mats<-setNames(lapply(labels,function(m) lapply(alphas,function(a) matrix(NA_real_,B_BOOT,length(pn),dimnames=list(NULL,pn)))),labels)
 errors<-list(); logerr<-function(b,m,a,e) {errors[[length(errors)+1L]]<<-data.frame(Rep=b,Method=m,Model=a,Error=conditionMessage(e))}
 for(b in seq_len(B_BOOT)) {
  i<-draws[[b]]; xb<-X[i,,drop=FALSE]; yb<-y[i]; rownames(xb)<-NULL; ids<-seq_len(nrow(xb)); cache<-list()
  for(m in methods) {
   f<-tryCatch(fit_outlier_treatment(xb,yb,m,row_id=ids,rate=.05,seed=SEED),error=function(e){logerr(b,m,'all',e);NULL})
   if(is.null(f)) next
   for(a in names(alphas)) mats[[m]][[a]][b,]<-tryCatch({set_context(D$ds,"Stability",b,m,a); coef_one(f,alphas[[a]],tuning[[a]]$lambda,pn)},error=function(e){logerr(b,m,a,e);rep(NA_real_,length(pn))})
   if(m %in% deletion) {
    n<-length(f$removed); key<-as.character(n)
    if(!key %in% names(cache)) {
     set.seed(SEED+10000L+b*100L+n); rem<-sort(sample.int(nrow(xb),n)); cache[key]<-list(tryCatch(fit_random_treatment(xb,yb,rem,row_id=ids),error=function(e){logerr(b,paste0('R_',m),'all',e);NULL}))
    }
    r<-cache[[key]]; if(!is.null(r)) for(a in names(alphas)) mats[[paste0('R_',m)]][[a]][b,]<-tryCatch({set_context(D$ds,"Stability",b,paste0("R_",m),a); coef_one(r,alphas[[a]],tuning[[a]]$lambda,pn)},error=function(e){logerr(b,paste0('R_',m),a,e);rep(NA_real_,length(pn))})
   }
  }
  if(b%%20==0) { message(D$ds,' stability ',b,'/',B_BOOT); saveRDS(list(completed=b,coefficients=mats,draws=draws,tuning=tuning,universe=pn,errors=errors),file.path(dir,'stability_checkpoint.rds')) }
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

# C-8.6: one representative model pre-specified independently of B results.
predict_model <- function(md,model,h,newx=NULL) {
 stopifnot(model=='Ridge')
 z<-as.matrix(if(is.null(newx)) md$X_eval_scaled else newx)
 as.numeric(path_predict(reg_path(md,0,target=h$lambda),z,h$lambda))
}
tune_model <- function(fits,model) {
 stopifnot(model=='Ridge'); t<-reg_tune(fits,0)
 list(h=data.frame(lambda=t$lambda),AP=t$AP,threshold=t$threshold,grid=t$grid)
}
predict_holdout <- function(D,fit,model,h) {
 idx<-D$split$test; x<-D$X[idx,fit$filter$keep,drop=FALSE]; x<-apply_outlier_treatment(x,fit$treatment)
 if(model=='Ridge') x<-apply_scaler(x,fit$model_data$scaler)
 p<-predict_model(fit$model_data,model,h,newx=x); stopifnot(length(p)==length(idx),all(is.finite(p))); p
}
prediction_analysis <- function(D,dir) {
 models<-'Ridge'; tunes<-list(); results<-list(); predictions<-list(); fixed<-list(); random<-list(); errors<-list(); gridrows<-list()
 # Tune all main conditions using validation only, before scoring test
 for(model in models) for(m in methods) {
  key<-paste(model,m,sep=':'); message(D$ds,' tuning ',key)
  set_context(D$ds,"Ridge tuning",m); t<-tune_model(lapply(D$folds,function(f)f$treatments[[m]]),model); tunes[[key]]<-t
  gridrows[[key]]<-data.frame(Model=model,Method=m,t$grid)
 }
 saveRDS(tunes,file.path(dir,'tuning.rds'))
 write(do.call(rbind,lapply(names(tunes),function(k) data.frame(Key=k,OOF_AP=tunes[[k]]$AP,Threshold=tunes[[k]]$threshold,Lambda=tunes[[k]]$h$lambda))),dir,'tuning_selected')
 for(model in models) write(do.call(rbind,gridrows[startsWith(names(gridrows),paste0(model,':'))]),dir,paste0('tuning_',model))
 if(!RUN_C_TEST) return(do.call(rbind,lapply(names(tunes),function(k) data.frame(Key=k,OOF_AP=tunes[[k]]$AP,Threshold=tunes[[k]]$threshold,Lambda=tunes[[k]]$h$lambda))))
 y<-D$y[D$split$test]; stopifnot(!anyNA(y),setequal(unique(y),c(0,1)))
 write(data.frame(N=length(y),Normal=sum(y==0),Defect=sum(y==1),Defect_rate=mean(y==1)),dir,'stable_test_counts')
 ci_plan<-resample_plan(D,D$split$test,B_CI,SEED+30L)
 for(model in models) {
  base<-tunes[[paste(model,'M0',sep=':')]]
  for(m in methods) {
   key<-paste(model,m,sep=':'); t<-tunes[[key]]; fit<-D$full$treatments[[m]]
   set_context(D$ds,"Ridge final",m); p<-predict_holdout(D,fit,model,t$h); predictions[[key]]<-p
   results[[key]]<-data.frame(Model=model,Method=m,OOF_AP=t$AP,Threshold=t$threshold,t(metrics(y,p,t$threshold)))
   # Secondary comparison: same M0 hyperparameters AND threshold for every rule/control
   set_context(D$ds,'Ridge fixed',m); pf<-if(m=='M0') p else predict_holdout(D,fit,model,base$h)
   fixed[[key]]<-data.frame(Model=model,Method=m,t(metrics(y,pf,base$threshold)))
  }
  for(g in names(D$full$random_plans)) {
   m<-D$full$random_mapping$Method[match(g,D$full$random_mapping$Control)]
   for(b in seq_len(D$full$B)) {
    if(b%%20L==0L) message('C Ridge random ',g,' ',b,'/',D$full$B)
    key<-paste(model,g,b,sep=':'); random[[key]]<-tryCatch({
     set_context(D$ds,"Ridge random",g,b); f<-get_random_control(D$full,D$X,D$y,m,b); p<-predict_holdout(D,f,model,base$h)
     data.frame(Model=model,Control=g,Rep=b,t(metrics(y,p,base$threshold)),Status='PASS',Error=NA_character_)
    },error=function(e)data.frame(Model=model,Control=g,Rep=b,AP=NA_real_,MCC=NA_real_,Recall=NA_real_,Precision=NA_real_,Status='FAIL',Error=conditionMessage(e)))
   }
  }
 }
 tab<-do.call(rbind,results); fixedtab<-do.call(rbind,fixed); randtab<-do.call(rbind,random); if(is.null(randtab)) randtab<-data.frame(Model=character(),Control=character(),Rep=integer(),AP=numeric(),MCC=numeric(),Recall=numeric(),Precision=numeric(),Status=character(),Error=character())
 write(tab,dir,'prediction_summary'); write(fixedtab,dir,'prediction_fixed_baseline'); write(randtab,dir,'prediction_random_controls')
 comp<-do.call(rbind,lapply(models,function(model) do.call(rbind,lapply(deletion,function(m){
  g<-D$full$random_mapping$Control[match(m,D$full$random_mapping$Method)]; z<-if(is.na(g)) rep(fixedtab$AP[fixedtab$Method==m],D$full$B) else randtab$AP[randtab$Model==model & randtab$Control==g & randtab$Status=='PASS']; ci<-q95(z); obs<-fixedtab$AP[fixedtab$Model==model&fixedtab$Method==m]
  data.frame(Model=model,Method=m,Fixed_AP=obs,Random_valid=length(z),Random_mean=if(length(z)) mean(z) else NA,Random_low=ci[1],Random_high=ci[2])
 }))))
 write(comp,dir,'prediction_random_comparison')
 # Paired cluster/block bootstrap: conditional on fitted models, no refitting
 delta<-do.call(rbind,lapply(models,function(model) do.call(rbind,lapply(setdiff(methods,'M0'),function(m){
  p<-predictions[[paste(model,m,sep=':')]]; p0<-predictions[[paste(model,'M0',sep=':')]]
  v<-vapply(ci_plan,function(i) AP(y[i],p[i])-AP(y[i],p0[i]),numeric(1)); ci<-q95(v)
  data.frame(Model=model,Method=m,Delta_AP=AP(y,p)-AP(y,p0),Low=ci[1],High=ci[2],Valid=sum(is.finite(v)))
 }))))
 write(delta,dir,'paired_AP_difference');
 ci_tab<-do.call(rbind,lapply(names(predictions),function(key){p<-predictions[[key]]; v<-vapply(ci_plan,function(i) AP(y[i],p[i]),numeric(1)); q<-q95(v); data.frame(Model='Ridge',Method=sub('.*:','',key),AP=AP(y,p),Low=q[1],High=q[2],Valid=sum(is.finite(v)),B=length(ci_plan))})); write(ci_tab,dir,'AP_95CI')
 delta$P_centered_boot<-vapply(seq_len(nrow(delta)),function(j){p<-predictions[[paste('Ridge',delta$Method[j],sep=':')]]; p0<-predictions[['Ridge:M0']]; d<-delta$Delta_AP[j]; v<-vapply(ci_plan,function(i) AP(y[i],p[i])-AP(y[i],p0[i]),numeric(1)); v<-v[is.finite(v)]; if(length(v)<2L) NA_real_ else (1+sum(abs(v-d)>=abs(d)))/(1+length(v))},numeric(1)); delta$P_Holm<-p.adjust(delta$P_centered_boot,'holm',n=6L); write(delta,dir,'AP_difference_Holm'); write(data.frame(Row_ID=D$split$test,Y=y,as.data.frame(predictions,check.names=FALSE)),dir,'test_predictions')
 png(file.path(dir,'prediction_AP.png'),width=1200,height=800,res=140); barplot(xtabs(AP~Method+Model,tab),beside=TRUE,legend.text=TRUE,ylab='Average precision'); dev.off()
 saveRDS(list(tunes=tunes,predictions=predictions,ci_plan=ci_plan),file.path(dir,'prediction_details.rds')); tab
}

# Save warnings and errors per section, without overwriting B outputs.
run_C <- function(section,fun,D=NULL) {
 dir<-file.path(output,section); dir.create(dir,recursive=TRUE,showWarnings=FALSE)
 warns<-character(); err<-NA_character_; AUDIT$rows<-list(); set_context(section)
 value<-tryCatch(withCallingHandlers(if(is.null(D)) fun() else fun(D,dir),
   warning=function(w){warns<<-c(warns,conditionMessage(w)); invokeRestart('muffleWarning')}),
   error=function(e){err<<-conditionMessage(e); message(section,': ',err);NULL})
 write(data.frame(Warning=warns),dir,'warnings'); if(length(AUDIT$rows)) write(do.call(rbind,AUDIT$rows),dir,'lambda_fit_audit')
 if(is.na(err) && section!='C-8.2_3_Preparation') saveRDS(value,file.path(dir,'summary.rds'))
 list(value=value,status=data.frame(Section=section,Status=if(is.na(err)) 'COMPLETED' else 'FAIL',Warnings=length(warns),Error=err))
}
status<-list(); p<-run_C('C-8.2_3_Preparation',make_C_data); status[['Preparation']]<-p$status
D<-p$value; rm(p)
if(!is.null(D)) {
 if(RUN_C_INFO) {z<-run_C('C-8.4_Information',info_analysis,D); status[['Information']]<-z$status;rm(z)}
 if(RUN_C_STABILITY) {z<-run_C('C-8.5_Stability',stability_analysis,D); status[['Stability']]<-z$status;rm(z)}
 if(RUN_C_PREDICTION) {z<-run_C('C-8.6_Prediction',prediction_analysis,D); status[['Prediction']]<-z$status;rm(z)}
}
C_status<-do.call(rbind,status);print(C_status);write(C_status,output,'C_status')
write(data.frame(B_BOOT=B_BOOT,B_CI=B_CI,B_RANDOM=B_RANDOM,K=K,Seed=SEED,Test_evaluation=RUN_C_TEST),output,'C_settings')
capture.output(sessionInfo(),file=file.path(output,'C_sessionInfo.txt'))
message('C results saved to: ',output)
# C-8.7 comparison is deliberately NOT executed. Later join B and C test
# predictions by Row_ID, verify identical Y, and recompute metrics on stable rows.
})
