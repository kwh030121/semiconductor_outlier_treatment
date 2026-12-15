# Run from the extracted package root: Rscript run_all.R
# Optional: Rscript run_all.R /path/to/package
args <- commandArgs(trailingOnly = TRUE)
QC_ROOT <- normalizePath(if (length(args)) args[[1L]] else getwd(), winslash = "/", mustWork = TRUE)
setwd(QC_ROOT)
stopifnot(file.exists(file.path(QC_ROOT, "run_all.R")))
required_data <- file.path(QC_ROOT, "Input_data", "raw_data", c("apc_spc_AlCu_inputs_outputs.csv", "secom/secom.data", "secom/secom_labels.data"))
if (any(!file.exists(required_data))) stop("Missing data: ", paste(required_data[!file.exists(required_data)], collapse = ", "))
packages <- c("dplyr", "isotree", "glmnet", "ranger", "xgboost")
missing <- packages[!vapply(packages, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing)) stop("Install missing packages using install_packages.R: ", paste(missing, collapse = ", "))
# Avoid mixing old outputs with new ones; use a fresh extracted copy for each run.
outputs <- c("Results", "Results_B_convergence", "Results_B_feedback", "Results_C", "Results_C_rate", "Results_C_synthesis", "Results_D", "Results_Feedback", "Results_KI_random")
if (any(file.exists(file.path(QC_ROOT, outputs)))) stop("Existing outputs detected. Run in a clean package copy.")
dir.create(file.path(QC_ROOT, "Input_data", "preprocessed_data"), recursive = TRUE, showWarnings = FALSE)
capture.output(sessionInfo(), file = file.path(QC_ROOT, "sessionInfo_start.txt"))
write.csv(data.frame(package=packages,version=vapply(packages,function(p) as.character(packageVersion(p)),character(1))), file.path(QC_ROOT,"package_versions.csv"), row.names=FALSE)
# Explicitly run every analysis, regardless of a previous interactive selection.
Sys.setenv(QC_FEEDBACK = "1,2,3,4,5")
steps <- sort(list.files(file.path(QC_ROOT, "scripts"), pattern = "^[0-9][0-9]_.*[.]R$", full.names = TRUE))
stopifnot(length(steps) == 20L)
python <- Sys.getenv("QC_PYTHON", "python")
stopifnot(nzchar(Sys.which(python)))
if (system2(python, c("-c", shQuote("import numpy"))) != 0L) stop("NumPy is required.")
for (script in steps) {
  setwd(QC_ROOT)
  message("Running ", basename(script))
  source(script, local = .GlobalEnv, encoding = "UTF-8", print.eval = TRUE)
  if (basename(script) == "18_feedback_analysis.R") {
    dirs <- list.dirs(file.path(QC_ROOT, "Results_Feedback"), recursive=FALSE)
    stopifnot(length(dirs)==1L)
    feedback_status <- read.csv(file.path(dirs,"status.csv"))
    stopifnot(nrow(feedback_status)==9L, all(feedback_status$Status=="COMPLETED"))
  }
  if (basename(script) == "10_B4_B7_main_analysis.R") {
    status <- read.csv(file.path(QC_ROOT,"Results","B_status.csv"))
    stopifnot(nrow(status)==6L, all(status$Status=="COMPLETED"))
  }
}
setwd(QC_ROOT)
capture.output(sessionInfo(), file = "sessionInfo_end.txt")
message("Supplied analysis scripts finished. Inspect all status and audit files, including C-rate REVIEW flags.")
