# D-9: exploratory multicriteria assessment using saved, unrounded estimates.
# No model fitting, new hypothesis tests, or arbitrary aggregate weights.
local({
root <- normalizePath(if(exists('QC_ROOT')) QC_ROOT else getwd(),mustWork=TRUE)
readtab <- function(p) read.csv(p,check.names=FALSE,stringsAsFactors=FALSE)
run <- function(folder,marker){d<-list.dirs(file.path(root,folder),recursive=FALSE,full.names=TRUE); d<-d[file.exists(file.path(d,marker))]; stopifnot(length(d)==1L); d[[1L]]}
B<-run('Results_B_convergence','B_repair_status.csv'); C<-run('Results_C','C_status.csv'); R<-run('Results_C_rate','C_rate_status.csv'); I<-run('Results_B_feedback/AP_inference','AP_95CI.csv')
stopifnot(file.exists(file.path(root,'Results_C_synthesis','robustness_summary.csv')))
out<-file.path(root,'Results_D'); if(dir.exists(out)) stop('Output already exists'); dir.create(out)
write<-function(x,n) write.csv(x,file.path(out,paste0(n,'.csv')),row.names=FALSE)
methods<-paste0('M',0:6); deletion<-c('M1','M2','M3','M4','M6'); eligible<-c('M0',deletion)
join <- function(info,ki,ap,keys){
 stopifnot(!anyDuplicated(info[keys]),!anyDuplicated(ki[c(keys,'Model')]),!anyDuplicated(ap[c(keys,'Model')]))
 names(ki)[names(ki)=='Model']<-'Selection'; names(ap)[names(ap)=='Model']<-'Prediction'
 z<-merge(merge(info,ki,by=keys),ap,by=keys)
 stopifnot(all(is.finite(z$LD)),all(is.finite(z$Common_KI)),all(is.finite(z$AP)))
 z
}
# An exact dominance comparison of saved point estimates (no rounding or tolerance).
pareto <- function(z){
 stopifnot(!anyDuplicated(z$Condition)); x<-cbind(-z$LD,z$Common_KI,z$AP)
 z$Nondominated<-vapply(seq_len(nrow(x)),function(i)!any(vapply(seq_len(nrow(x)),function(j)j!=i&&all(x[j,]>=x[i,])&&any(x[j,]>x[i,]),logical(1))),logical(1)); z
}
assess<-function(z,expected){
 groups<-split(z,interaction(z$Dataset,z$Selection,z$Prediction,drop=TRUE)); stopifnot(all(lengths(lapply(groups,function(g)g$Condition))==expected))
 do.call(rbind,lapply(groups,pareto))
}
summary<-function(z){do.call(rbind,lapply(split(z,interaction(z$Dataset,z$Selection,z$Prediction,drop=TRUE)),function(g){g<-g[order(g$Method,g$Rate,na.last=FALSE),]; data.frame(Dataset=g$Dataset[1],Selection=g$Selection[1],Prediction=g$Prediction[1],Nondominated=paste(g$Condition[g$Nondominated],collapse=', '))}))}
primary<-rates<-wins<-list(); aps<-readtab(file.path(I,'AP_95CI.csv'))
for(ds in c('AlCu','SECOM')){
 ip<-if(ds=='AlCu') 'B-4_Information_preservation' else 'B-7_SECOM_replication/Information'; kp<-if(ds=='AlCu') 'B-5_Selection_stability' else 'B-7_SECOM_replication/Stability'
 info<-readtab(file.path(root,'Results',ip,'information_loss.csv'))[,c('Method','LD')]; info<-info[info$Method%in%eligible,]; info<-rbind(info,data.frame(Method='M5',LD=0))
 ki<-readtab(file.path(B,kp,'stability_summary.csv')); ki<-ki[ki$Method%in%methods,c('Method','Model','Common_KI')]
 ap<-aps[aps$Dataset==ds,c('Method','Model','AP')]
 z<-join(info,ki,ap,'Method'); stopifnot(nrow(z)==42L)
 z$Dataset<-ds; z$Rate<-ifelse(z$Method%in%deletion,.05,NA_real_); z$Condition<-z$Method
 primary[[ds]]<-z
 wins[[ds]]<-data.frame(Dataset=ds,readtab(file.path(root,'Results',ip,'winsor_information.csv')))
 ri<-readtab(file.path(R,ds,'rate_information.csv'))[,c('Rate','Method','LD')]; rk<-readtab(file.path(R,ds,'rate_KI.csv'))[,c('Rate','Method','Model','Common_KI')]; ra<-readtab(file.path(R,ds,'rate_AP.csv'))[,c('Rate','Method','Model','AP')]
 # Use one M0 row per model; M0 has no deletion dose. M5 is excluded from Pareto.
 ri$Rate[ri$Method=='M0']<-NA_real_; ri<-rbind(ri,data.frame(Rate=NA_real_,Method='M5',LD=0))
 z<-join(ri,rk,ra,c('Rate','Method')); stopifnot(nrow(z)==102L)
 z$Dataset<-ds; z$Condition<-ifelse(is.na(z$Rate),z$Method,paste0(z$Method,' / ',round(100*z$Rate),'%')); rates[[ds]]<-z
}
p<-do.call(rbind,primary); r<-do.call(rbind,rates); write(p,'primary_three_axes'); write(r,'rate_three_axes'); write(do.call(rbind,wins),'winsor_information_separate')
pf<-assess(subset(p,Method%in%eligible),6L); rf<-assess(subset(r,Method%in%eligible),16L); stopifnot(length(unique(interaction(pf$Dataset,pf$Selection,pf$Prediction)))==12L,length(unique(interaction(rf$Dataset,rf$Selection,rf$Prediction)))==12L)
# The reference sets below are transcribed from Table S6 only for verification.
# They do not enter dominance calculations.
check_sets <- function(actual,ref,name){
 z<-merge(actual,ref,by=c('Dataset','Selection','Prediction'),all=TRUE)
 z$Matches<-mapply(function(a,b) !is.na(a)&&!is.na(b)&&setequal(strsplit(a,', ',fixed=TRUE)[[1]],strsplit(b,', ',fixed=TRUE)[[1]]),z$Nondominated,z$Reference)
 write(z,name); if(!all(z$Matches)) warning('Pareto sets differ from manuscript: ',name)
}
check_sets(summary(pf),data.frame(Dataset=c("AlCu","AlCu","AlCu","AlCu","AlCu","AlCu","SECOM","SECOM","SECOM","SECOM","SECOM","SECOM"),Selection=c("Lasso","Lasso","Lasso","ElasticNet","ElasticNet","ElasticNet","Lasso","Lasso","Lasso","ElasticNet","ElasticNet","ElasticNet"),Prediction=c("Ridge","RF","XGB","Ridge","RF","XGB","Ridge","RF","XGB","Ridge","RF","XGB"),Reference=c("M0, M2, M3","M0, M2, M3","M0, M1, M2","M0, M2","M0, M2, M3, M4","M0, M1, M2","M0, M1, M2, M3, M4, M6","M0, M1, M2, M4","M0, M1, M2, M4, M6","M0, M1, M3, M4, M6","M0, M1, M2, M4","M0, M1, M2, M4, M6"),stringsAsFactors=FALSE),'primary_pareto_manuscript_check')
check_sets(summary(rf),data.frame(Dataset=c("AlCu","AlCu","AlCu","AlCu","AlCu","AlCu","SECOM","SECOM","SECOM","SECOM","SECOM","SECOM"),Selection=c("Lasso","Lasso","Lasso","ElasticNet","ElasticNet","ElasticNet","Lasso","Lasso","Lasso","ElasticNet","ElasticNet","ElasticNet"),Prediction=c("Ridge","RF","XGB","Ridge","RF","XGB","Ridge","RF","XGB","Ridge","RF","XGB"),Reference=c("M0, M2 / 1%, M2 / 5%, M3 / 1%, M3 / 10%, M4 / 1%","M0, M2 / 1%, M2 / 5%, M2 / 10%, M3 / 1%, M3 / 5%, M3 / 10%","M0, M1 / 5%, M2 / 5%, M2 / 10%, M4 / 10%","M0, M2 / 1%, M2 / 5%, M3 / 1%, M3 / 10%, M4 / 1%","M0, M2 / 1%, M2 / 5%, M2 / 10%, M3 / 1%, M3 / 5%, M3 / 10%, M4 / 1%, M4 / 5%","M0, M1 / 5%, M2 / 5%, M2 / 10%, M3 / 10%, M4 / 1%, M4 / 10%","M0, M1 / 1%, M1 / 5%, M3 / 1%, M3 / 10%","M0, M1 / 1%, M1 / 5%, M2 / 5%, M2 / 10%, M3 / 10%, M4 / 5%, M4 / 10%, M6 / 10%","M0, M1 / 1%, M1 / 5%, M3 / 10%, M6 / 1%","M0, M1 / 1%, M1 / 5%, M3 / 1%, M3 / 10%, M6 / 10%","M0, M1 / 1%, M1 / 5%, M2 / 5%, M2 / 10%, M3 / 10%, M4 / 5%, M4 / 10%, M6 / 10%","M0, M1 / 1%, M1 / 5%, M3 / 1%, M3 / 10%, M6 / 1%"),stringsAsFactors=FALSE),'rate_pareto_manuscript_check')
write(pf,'primary_pareto_all'); write(summary(pf),'primary_pareto_sets'); write(rf,'rate_pareto_all'); write(summary(rf),'rate_pareto_sets')
# Stable-state Pareto uses the stable-trained model and its own holdout.
# Do not substitute B predictions restricted to C holdout for the primary B Pareto.
si<-readtab(file.path(C,'C-8.4_Information/information_loss.csv'))[,c('Method','LD')]; sk<-readtab(file.path(C,'C-8.5_Stability/stability_summary.csv')); sk<-sk[sk$Method%in%eligible,c('Method','Model','Common_KI')]; sa<-readtab(file.path(C,'C-8.6_Prediction/prediction_summary.csv')); sa<-sa[sa$Method%in%eligible,c('Method','Model','AP')]
s<-join(si,sk,sa,'Method'); stopifnot(nrow(s)==6L); s$Condition<-s$Method; s$Rate<-ifelse(s$Method=='M0',NA_real_,.05); s$Dataset<-'AlCu_stable'
sp<-pareto(s); write(sp,'stable_pareto_all'); write(summary(sp),'stable_pareto_sets'); check_sets(summary(sp),data.frame(Dataset='AlCu_stable',Selection='Lasso',Prediction='Ridge',Reference='M0, M1'),'stable_pareto_manuscript_check')
write(readtab(file.path(C,'C-8.4_Information/winsor_information.csv')),'winsor_stable_information')
# Separate M5 comparison preserves modification diagnostics; LD=0 is not zero information alteration.
write(subset(p,Method%in%c('M0','M5')),'winsor_primary_comparison')
write(subset(r,Method%in%c('M0','M5')),'winsor_rate_common_set_comparison')
# Figure 3: LD versus XGBoost AP, colour = Lasso Common_KI, symbol = nominal rate.
f<-subset(r,Selection=='Lasso' & Prediction=='XGB' & Method%in%eligible); write(f,'Figure3_data')
plot_tradeoff<-function(){
 op<-par(mfrow=c(1,2),mar=c(4.7,4.5,3,1.2),oma=c(2,0,0,0)); on.exit(par(op))
 pal<-colorRampPalette(c('#DCEAF3','#164C72'))(100); lim<-range(f$Common_KI); ix<-function(x) pmax(1,pmin(100,1+floor(99*(x-lim[1])/diff(lim))))
 for(ds in c('AlCu','SECOM')){
  z<-f[f$Dataset==ds,]; sym<-c('0.01'=16,'0.05'=17,'0.1'=15)[as.character(z$Rate)]; sym[z$Method=='M0']<-18
  plot(100*z$LD,z$AP,pch=sym,col=pal[ix(z$Common_KI)],cex=1.4,xlab='Defective sample loss (%)',ylab='XGBoost AP',main=ds,xlim=c(0,max(100*z$LD)*1.12))
  label<-z$Method=='M0'|(z$Rate==.10 & z$Method==(if(ds=='AlCu') 'M4' else 'M3')); label[is.na(label)]<-FALSE
  text(100*z$LD[label],z$AP[label],z$Condition[label],pos=3,cex=.72)
  legend('topleft',c('M0','1%','5%','10%'),pch=c(18,16,17,15),bty='n',cex=.75)
  legend('bottomright',legend=sprintf('KI %.3f',seq(lim[1],lim[2],length.out=3)),pch=16,col=pal[c(1,50,100)],bty='n',cex=.70)
 }
 mtext('Saved point estimates; M5 assessed separately',side=1,outer=TRUE,line=.3,cex=.85)
}
pdf(file.path(out,'Figure3.pdf'),width=8,height=4.2); plot_tradeoff(); dev.off()
png(file.path(out,'Figure3.png'),width=2400,height=1260,res=300); plot_tradeoff(); dev.off()
write(f[(f$Dataset=='AlCu' & f$Method%in%c('M0','M4') & (is.na(f$Rate)|f$Rate==.10))|(f$Dataset=='SECOM' & f$Method%in%c('M0','M3') & (is.na(f$Rate)|f$Rate==.10)),],'tradeoff_examples')
write(data.frame(Stage=c('B repair','C stable','C rate','B AP'),Run=basename(c(B,C,R,I))),'source_runs'); capture.output(sessionInfo(),file=file.path(out,'sessionInfo.txt'))
print(summary(pf)); print(summary(rf)); print(summary(sp))
})
