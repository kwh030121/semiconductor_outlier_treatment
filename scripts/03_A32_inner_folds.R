# Replication package: run via run_all.R or source in the same initialized R session.
# QC_ROOT is the project directory; no machine-specific absolute path is required.
## 1. Load existing training data ----------------------------
setwd(file.path(QC_ROOT, "Input_data"))

# Partition indices saved in A-3.1
AlCu_split <- readRDS(
  "preprocessed_data/AlCu_split_index.rds"
)
SECOM_split <- readRDS(
  "preprocessed_data/SECOM_split_index.rds"
)
# Original row identifiers in the training data
train_idx_A <- AlCu_split$train
train_idx_S <- SECOM_split$train
# Check training sample sizes
length(train_idx_A)
length(train_idx_S)


## 2. Construct expanding-window chronological folds ------------------------------

# (1) Define the fold-generation function
make_expanding_folds <- function(train_idx) {
  # Total training sample size
  n <- length(train_idx)
  # Define partition boundaries
  boundaries <- floor(n * (5:10) / 10)
  # List for storing folds
  folds <- vector("list", 5)
  # Generate five folds
  for (i in 1:5) {
    train <- train_idx[
      seq_len(boundaries[i])
    ]
    validation <- train_idx[
      (boundaries[i] + 1):boundaries[i + 1]
    ]
    folds[[i]] <- list(
      train = train,
      validation = validation
    )
  }
  names(folds) <- paste0("Fold_", 1:5)
  return(folds)
}

# (2) Apply to the datasets
A_folds_raw <- make_expanding_folds(
  train_idx_A
)
S_folds_raw <- make_expanding_folds(
  train_idx_S
)
# Inspect the structure of fold 1
str(A_folds_raw[[1]])
# Inspect sample sizes by fold
sapply(A_folds_raw, function(fold) {
  c(
    Train = length(fold$train),
    Validation = length(fold$validation)
  )
})
sapply(S_folds_raw, function(fold) {
  c(
    Train = length(fold$train),
    Validation = length(fold$validation)
  )
})



## 3. Validate temporal separation and lot/batch overlap --------------------------------

# (1) Prepare time variables
parse_A_time <- function(x) {
  as.POSIXct(
    x,
    format = "%Y-%m-%d %H:%M:%S",
    tz = "UTC"
  )
}
AlCu_time <- parse_A_time(AlCu$runstart)
AlCu_end <- parse_A_time(AlCu$runend)
AlCu_batch_start <- parse_A_time(
  AlCu$batchstart
)
AlCu_batch_end <- parse_A_time(
  AlCu$batchend
)
SECOM_time <- as.POSIXct(
  SECOM_label$time,
  format = "%d/%m/%Y %H:%M:%S",
  tz = "UTC"
)
    # Check missingness in time and group information
stopifnot(
  !anyNA(AlCu_time),
  !anyNA(AlCu_end),
  !anyNA(AlCu_batch_start),
  !anyNA(AlCu_batch_end),
  !anyNA(SECOM_time),
  !anyNA(AlCu$lot),
  !anyNA(AlCu$bat_id),
  !anyNA(AlCu$wafer_id)
)


# (2.1) Validate AlCu
check_A_fold <- function(fold) {
  tr <- fold$train
  va <- fold$validation
  data.frame(
    # Number of shared lots
    Lot_overlap = length(intersect(
      AlCu$lot[tr],
      AlCu$lot[va]
    )),
    # Number of shared batch IDs
    Batch_overlap = length(intersect(
      AlCu$bat_id[tr],
      AlCu$bat_id[va]
    )),
    # Number of shared wafer IDs
    Wafer_overlap = length(intersect(
      AlCu$wafer_id[tr],
      AlCu$wafer_id[va]
    )),
    # Check separation of process start times
    Start_time_OK =
      max(AlCu_time[tr]) <
      min(AlCu_time[va]),
    # Check separation of process intervals
    Run_time_OK =
      max(AlCu_end[tr]) <
      min(AlCu_time[va]),
    # Check separation of batch intervals
    Batch_time_OK =
      max(AlCu_batch_end[tr]) <
      min(AlCu_batch_start[va])
  )
}
A_check_before <- do.call(
  rbind,
  lapply(A_folds_raw, check_A_fold)
)
A_check_before
        ## The initial partitioning scheme produces boundary violations in folds 2 and 4.

# (2.2) Validate SECOM
check_S_fold <- function(fold) {
  tr <- fold$train
  va <- fold$validation
  
  data.frame(
    Start_time_OK =
      max(SECOM_time[tr]) <
      min(SECOM_time[va])
  )
}
S_check_before <- do.call(
  rbind,
  lapply(S_folds_raw, check_S_fold)
)
S_check_before
        ## SECOM meets all chronological partitioning criteria;
        ## lot/batch checks are omitted because these identifiers are unavailable.


## 4. Handle overlapping observations ----------------------------

# (1) Define a function to purge overlapping AlCu observations
purge_A_fold <- function(fold) {
  tr <- fold$train
  va <- fold$validation
  # 1. Check shared group membership
  lot_dup <- AlCu$lot[tr] %in%
    AlCu$lot[va]
  batch_dup <- AlCu$bat_id[tr] %in%
    AlCu$bat_id[va]
  wafer_dup <- AlCu$wafer_id[tr] %in%
    AlCu$wafer_id[va]
  # 2. Check overlapping process start times
  start_overlap <- AlCu_time[tr] >=
    min(AlCu_time[va])
  # 3. Check overlapping process intervals
  run_overlap <- AlCu_end[tr] >=
    min(AlCu_time[va])
  # 4. Check overlapping batch intervals
  batch_overlap <- AlCu_batch_end[tr] >=
    min(AlCu_batch_start[va])
  # 5. Exclude observations satisfying any of these conditions
  remove <- lot_dup |
    batch_dup |
    wafer_dup |
    start_overlap |
    run_overlap |
    batch_overlap
  # Return the adjusted fold
  return(list(
    train = tr[!remove],
    validation = va,
    purged = tr[remove]
  ))
}

# (2) Apply to all folds
A_folds <- lapply(
  A_folds_raw,
  purge_A_fold
)
    # Retain the original SECOM folds because no temporal overlap was found.
S_folds <- S_folds_raw
    # Number of excluded observations by fold
sapply(A_folds, function(fold) {
  length(fold$purged)
})
    # Inspect the original row identifiers of excluded observations
lapply(A_folds, function(fold) {
  fold$purged
})

# (3) Revalidate after boundary adjustment
A_check_after <- do.call(
  rbind,
  lapply(A_folds, check_A_fold)
)
A_check_after



## 5. Inspect class distributions by fold ---------------------
fold_summary <- function(folds, y) {
  result <- lapply(seq_along(folds), function(i) {
    tr <- folds[[i]]$train
    va <- folds[[i]]$validation
    data.frame(
      Fold = i,
      Train_N = length(tr),
      Train_Normal = sum(y[tr] == 0),
      Train_Defect = sum(y[tr] == 1),
      Val_N = length(va),
      Val_Normal = sum(y[va] == 0),
      Val_Defect = sum(y[va] == 1),
      Train_Defect_Rate =
        round(mean(y[tr] == 1) * 100, 2),
      Val_Defect_Rate =
        round(mean(y[va] == 1) * 100, 2)
    )
  })
  return(do.call(rbind, result))
}

A_fold_summary <- fold_summary(
  A_folds,
  AlCu_Y
)
S_fold_summary <- fold_summary(
  S_folds,
  SECOM_Y
)
A_fold_summary
S_fold_summary
    ## Both classes are present in the training and validation portions of every fold in both datasets.
    ## The minimum class-composition requirement for binary classification training and validation is satisfied.
    ## However, some validation folds contain very few defective observations.



## 5. Assess feasibility of stable_state sensitivity analysis -------------------
stable_summary <- lapply(
  seq_along(A_folds),
  function(i) {
    tr <- A_folds[[i]]$train
    va <- A_folds[[i]]$validation
    # Select stable-state observations only
    tr_stable <- tr[
      AlCu$stable_state[tr] == 1
    ]
    va_stable <- va[
      AlCu$stable_state[va] == 1
    ]
    data.frame(
      Fold = i,
      Train_Stable_N = length(tr_stable),
      Train_Stable_Defect =
        sum(AlCu_Y[tr_stable] == 1),
      Val_Stable_N = length(va_stable),
      Val_Stable_Defect =
        sum(AlCu_Y[va_stable] == 1)
    )
  }
)
stable_summary <- do.call(
  rbind,
  stable_summary
)
stable_summary

# 
# 
# 6. Final validation and save fold indices -------------------------
# 
# (1) Final validation
# validate_folds <- function(
#     folds, outer_train, outer_test, time, y) {
#   Validate each fold
#   for (fold in folds) {
#     tr <- fold$train
#     va <- fold$validation
#     stopifnot(
#       Check that observations belong to the original training partition
#       all(tr %in% outer_train),
#       all(va %in% outer_train),
#       Check that the final test data are excluded
#       length(intersect(tr, outer_test)) == 0,
#       length(intersect(va, outer_test)) == 0,
#       Check overlap between inner training and validation data
#       length(intersect(tr, va)) == 0,
#       Check chronological separation
#       max(time[tr]) < min(time[va]),
#       Check that both classes are present
#       setequal(unique(y[tr]), c(0, 1)),
#       setequal(unique(y[va]), c(0, 1))
#     )
#   }
#   Check overlap among validation windows
#   all_validation <- unlist(
#     lapply(folds, function(fold) {
#       fold$validation
#     })
#   )
#   stopifnot(
#     anyDuplicated(all_validation) == 0
#   )
#   Check that each observation after the initial training window
#   is used for validation exactly once.
#   n_initial <- floor(length(outer_train) / 2)
#   expected_validation <- outer_train[
#     (n_initial + 1):length(outer_train)
#   ]
#   stopifnot(
#     identical(
#       as.integer(all_validation),
#       as.integer(expected_validation)
#     )
#   )
#   return(TRUE)
# }
# validate_folds(
#   A_folds,
#   AlCu_split$train,
#   AlCu_split$test,
#   AlCu_time,
#   AlCu_Y
# )
# validate_folds(
#   S_folds,
#   SECOM_split$train,
#   SECOM_split$test,
#   SECOM_time,
#   SECOM_Y
# )
# Additional AlCu group and process-interval checks
# stopifnot(
#   all(A_check_after$Lot_overlap == 0),
#   all(A_check_after$Batch_overlap == 0),
#   all(A_check_after$Wafer_overlap == 0),
#   all(A_check_after$Start_time_OK),
#   all(A_check_after$Run_time_OK),
#   all(A_check_after$Batch_time_OK)
# )
# print("Inner cross-validation structure validated")
# 
# 
# (2) Save indices
dir.create(
  "preprocessed_data",
  showWarnings = FALSE
)
# Save final folds
saveRDS(
  A_folds,
  "preprocessed_data/AlCu_CV_folds.rds"
)
saveRDS(
  S_folds,
  "preprocessed_data/SECOM_CV_folds.rds"
)
# Save class distributions
write.csv(
  A_fold_summary,
  "preprocessed_data/AlCu_CV_summary.csv",
  row.names = FALSE
)
write.csv(
  S_fold_summary,
  "preprocessed_data/SECOM_CV_summary.csv",
  row.names = FALSE
)
# Save boundary validation results
write.csv(
  A_check_before,
  "preprocessed_data/AlCu_CV_check_before.csv"
)
write.csv(
  A_check_after,
  "preprocessed_data/AlCu_CV_check_after.csv"
)




