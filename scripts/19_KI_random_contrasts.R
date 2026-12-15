# Paired conditional KI contrasts against size-matched random deletion.
# The two stored delta-versus-M0 vectors share the same resampling indices.
local({
  root <- normalizePath(if (exists('QC_ROOT')) QC_ROOT else getwd(), mustWork=TRUE)
  base <- file.path(root, 'Results_Feedback')
  runs <- list.dirs(base, recursive=FALSE, full.names=TRUE)
  datasets <- c('AlCu','SECOM')
  out <- file.path(root,'Results_KI_random')
  if (dir.exists(out)) stop('Results_KI_random already exists; archive it before rerunning.')
  rows <- list()
  for (ds in datasets) {
    csv <- paste0(ds,'_F3_KI.csv'); rds <- paste0(ds,'_F3_bootstrap.rds')
    candidates <- runs[file.exists(file.path(runs,csv)) & file.exists(file.path(runs,rds))]
    candidates <- candidates[vapply(candidates,function(d) {
      f <- file.path(d,'status.csv'); if (!file.exists(f)) return(FALSE)
      s <- read.csv(f); any(s$Dataset==ds & s$Feedback==3 & s$Status=='COMPLETED')
    },logical(1))]
    if(length(candidates)!=1L) stop('Expected exactly one completed F3 run for ',ds)
    z <- read.csv(file.path(candidates,csv),stringsAsFactors=FALSE)
    draws <- readRDS(file.path(candidates,rds))
    for (a in c('Lasso','ElasticNet')) for (k in c(5L,10L,20L)) {
      for (m in c('M1','M2','M3','M4','M6')) {
        r <- paste0('R_',m)
        x <- z[z$Model==a & z$K==k & z$Method==m,]
        y <- z[z$Model==a & z$K==k & z$Method==r,]
        stopifnot(nrow(x)==1L,nrow(y)==1L,x$Common_valid==y$Common_valid)
        v <- draws[[paste(a,k,m,sep=':')]]
        w <- draws[[paste(a,k,r,sep=':')]]
        stopifnot(length(v)==2000L,length(w)==2000L,all(is.finite(v)),all(is.finite(w)))
        q <- unname(quantile(v-w,c(.025,.975),type=7))
        rows[[length(rows)+1L]] <- data.frame(Dataset=ds,Model=a,K=k,Method=m,Delta=x$KI-y$KI,Low=q[1],High=q[2])
      }
    }
  }
  result <- do.call(rbind,rows)
  stopifnot(nrow(result)==60L)
  ref <- read.csv(file.path(root,'validation','KI_random_contrasts_reference.csv'))
  keys <- c('Dataset','Model','K','Method')
  key <- function(z) do.call(paste,c(z[keys],sep=':'))
  stopifnot(!anyDuplicated(key(result)),!anyDuplicated(key(ref)),setequal(key(result),key(ref)))
  ref <- ref[match(key(result),key(ref)),]
  audit <- result[keys]
  for (v in c('Delta','Low','High')) {
    audit[[paste0(v,'_reference')]] <- ref[[v]]
    audit[[paste0(v,'_actual')]] <- result[[v]]
    audit[[paste0(v,'_matches')]] <- abs(ref[[v]]-result[[v]]) <= 1e-10
  }
  audit$Matches <- Reduce('&',audit[c('Delta_matches','Low_matches','High_matches')])
  dir.create(out)
  write.csv(result,file.path(out,'KI_random_contrasts.csv'),row.names=FALSE)
  write.csv(audit,file.path(out,'KI_random_contrasts_audit.csv'),row.names=FALSE)
  if(!all(audit$Matches)) stop('Random-control KI contrast mismatch; inspect audit.')
  message('Random-control KI contrasts: 60/60 reference comparisons passed.')
})
