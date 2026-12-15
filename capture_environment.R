# Run in the original analysis environment BEFORE updating packages.
root <- normalizePath(getwd(), mustWork=TRUE)
stopifnot(file.exists(file.path(root,'run_all.R')))
out <- file.path(root,'environment_local')
dir.create(out,showWarnings=FALSE)
pkgs <- c('dplyr','isotree','glmnet','ranger','xgboost','Matrix','Rcpp','renv')
versions <- vapply(pkgs,function(p) if(requireNamespace(p,quietly=TRUE)) as.character(packageVersion(p)) else NA_character_,character(1))
write.csv(data.frame(Package=pkgs,Version=versions),file.path(out,'package_versions.csv'),row.names=FALSE)
writeLines(capture.output(sessionInfo()),file.path(out,'sessionInfo.txt'))
py <- Sys.getenv('QC_PYTHON','python')
if(nzchar(Sys.which(py))) {
  info <- system2(py,c('-c',shQuote('import sys, numpy; print(sys.version); print("numpy="+numpy.__version__)')),stdout=TRUE,stderr=TRUE)
  writeLines(info,file.path(out,'python_versions.txt'))
}
print(versions)
message('Environment records: ',out)
