# Replication package: run via run_all.R or source in the same initialized R session.
# QC_ROOT is the project directory; no machine-specific absolute path is required.
## 1. Load data ---------------------------------------------------------
setwd(file.path(QC_ROOT, "Input_data", "raw_data"))
  library(dplyr)

# (1) AlCu data
AlCu <- read.csv(
  "apc_spc_AlCu_inputs_outputs.csv",
  sep = ";",
  skip = 1,
  na.strings = c("NA", "NaN", ""),
  check.names = FALSE
)
  # Preserve original row identifiers
AlCu$row_id <- seq_len(nrow(AlCu))
  # Predictors and outcome
AlCu_X <- AlCu[, 11:120]
AlCu_Y <- AlCu$quality_overall
  # Inspect the data structure
dim(AlCu_X)
table(AlCu_Y)

# (2) SECOM data
setwd(file.path(QC_ROOT, "Input_data", "raw_data", "secom"))
SECOM_X <- read.table(
  "secom.data",
  header = FALSE,
  na.strings = c("NA", "NaN")
)

SECOM_label <- read.table(
  "secom_labels.data",
  header = FALSE,
  quote = "\"",
  stringsAsFactors = FALSE
)
colnames(SECOM_label) <- c("quality", "time")
  # Preserve original row identifiers
SECOM_label$row_id <- seq_len(nrow(SECOM_label))
  # Recode acceptable outcomes from -1 to 0
SECOM_Y <- ifelse(
  SECOM_label$quality == -1, 0, 1
)
  # Inspect the data structure
dim(SECOM_X)
table(SECOM_Y)


## 2. Convert and validate time variables -----------------------------------------------

# (1) AlCu dataset
AlCu_time <- as.POSIXct(
  AlCu$runstart,
  format = "%Y-%m-%d %H:%M:%S",
  tz = "UTC"
)
  # Inspect conversion results
head(AlCu_time)
  # Check for failed conversions and missing values
sum(is.na(AlCu_time))
  # Check whether records are already chronologically ordered
!is.unsorted(AlCu_time)
  # Overall collection period
range(AlCu_time)

# (2) SECOM dataset
SECOM_time <- as.POSIXct(
  SECOM_label$time,
  format = "%d/%m/%Y %H:%M:%S",
  tz = "UTC"
)
head(SECOM_time)
sum(is.na(SECOM_time))
!is.unsorted(SECOM_time)
range(SECOM_time)


## 3. Chronological train/test partitioning ---------------------------------------------------

# (1) AlCu dataset
    # Chronological ordering indices
idx_A <- order(AlCu_time, AlCu$row_id)
    # Training sample size
n_A <- floor(nrow(AlCu) * 0.8)
    # Train/test row indices
train_idx_A <- idx_A[1:n_A]
test_idx_A <- idx_A[
  (n_A + 1):nrow(AlCu)
]
    # Partition predictors
A_train_X <- AlCu_X[train_idx_A, , drop = FALSE]
A_test_X  <- AlCu_X[test_idx_A, , drop = FALSE]
    # Partition outcomes
A_train_Y <- AlCu_Y[train_idx_A]
A_test_Y  <- AlCu_Y[test_idx_A]
    # Partition metadata
A_train_meta <- AlCu[train_idx_A,
                     c(1:10, which(names(AlCu) == "stable_state"),
                       which(names(AlCu) == "row_id"))]
A_test_meta <- AlCu[test_idx_A,
                    c(1:10, which(names(AlCu) == "stable_state"),
                      which(names(AlCu) == "row_id"))]

# (2) SECOM dataset
    # Chronological ordering indices
idx_S <- order(SECOM_time, SECOM_label$row_id)
    # Training sample size
n_S <- floor(nrow(SECOM_X) * 0.8)
    # Train/test row indices
train_idx_S <- idx_S[1:n_S]
test_idx_S <- idx_S[
  (n_S + 1):nrow(SECOM_X)
]
    # Partition predictors
S_train_X <- SECOM_X[train_idx_S, , drop = FALSE]
S_test_X  <- SECOM_X[test_idx_S, , drop = FALSE]
    # Partition outcomes
S_train_Y <- SECOM_Y[train_idx_S]
S_test_Y  <- SECOM_Y[test_idx_S]
    # Partition metadata
S_train_meta <- SECOM_label[
  train_idx_S, c("time", "row_id")
]
S_test_meta <- SECOM_label[
  test_idx_S, c("time", "row_id")
]



## 4.1 Validate temporal boundaries and lot/batch overlap ---------------------------------------
# Latest start time in AlCu training data
max(AlCu_time[train_idx_A])
# Earliest start time in AlCu test data
min(AlCu_time[test_idx_A])
# Validate chronological partitioning in AlCu
max(AlCu_time[train_idx_A]) <
  min(AlCu_time[test_idx_A])
# Validate chronological partitioning in SECOM
max(SECOM_time[train_idx_S]) <
  min(SECOM_time[test_idx_S])

AlCu_end <- as.POSIXct(
  AlCu$runend,
  format = "%Y-%m-%d %H:%M:%S",
  tz = "UTC"
)
AlCu_batch_start <- as.POSIXct(
  AlCu$batchstart,
  format = "%Y-%m-%d %H:%M:%S",
  tz = "UTC"
)
AlCu_batch_end <- as.POSIXct(
  AlCu$batchend,
  format = "%Y-%m-%d %H:%M:%S",
  tz = "UTC"
)
# Check for overlapping process intervals
max(AlCu_end[train_idx_A]) <
  min(AlCu_time[test_idx_A])
# Check for overlapping batch intervals
max(AlCu_batch_end[train_idx_A]) <
  min(AlCu_batch_start[test_idx_A])

## 4.2 Check overlap --------------------------------------------------------------
# Check lot overlap
lot_overlap <- intersect(
  A_train_meta$lot,
  A_test_meta$lot
)
# Check batch ID overlap
batch_overlap <- intersect(
  A_train_meta$bat_id,
  A_test_meta$bat_id
)
# Check wafer ID overlap
wafer_overlap <- intersect(
  A_train_meta$wafer_id,
  A_test_meta$wafer_id
)
# Number of overlapping identifiers
length(lot_overlap)
length(batch_overlap)
length(wafer_overlap)
# Lot counts by train/test partition
length(unique(A_train_meta$lot))
length(unique(A_test_meta$lot))



## 5. Inspect partitioning results and class distributions ------------------------------------------
## Assess whether each dataset supports model training and evaluation of defect prediction.
split_summary <- function(y) {
  data.frame(
    Total = length(y),
    Normal = sum(y == 0),
    Defect = sum(y == 1),
    Defect_rate = round(mean(y == 1) * 100, 2)
  )
}
# Create the summary table
split_result <- rbind(
  "AlCu_Train" = split_summary(A_train_Y),
  "AlCu_Test"  = split_summary(A_test_Y),
  "SECOM_Train" = split_summary(S_train_Y),
  "SECOM_Test"  = split_summary(S_test_Y)
)
split_result


## 6. Inspect stable_state distribution --------------------------------------------------
# Acceptable/defective counts by process state in training data
A_train_state <- table(
  stable_state = A_train_meta$stable_state,
  quality = A_train_Y
)
# Acceptable/defective counts by process state in test data
A_test_state <- table(
  stable_state = A_test_meta$stable_state,
  quality = A_test_Y
)
A_train_state
A_test_state
# Defect prevalence by process state
prop.table(A_train_state, margin = 1) * 100
prop.table(A_test_state, margin = 1) * 100
      # Only 24 defective test observations are available in the stable-state subset; interpret performance uncertainty carefully.
      # Report confidence intervals in the stable-state sensitivity analysis.



## 7. Final validation and save partition indices -------------------------------------------

# (1) Final validation
# AlCu
stopifnot(
  nrow(A_train_X) == length(A_train_Y),
  nrow(A_test_X) == length(A_test_Y),
  length(intersect(train_idx_A, test_idx_A)) == 0,
  
  length(union(train_idx_A, test_idx_A)) ==
    nrow(AlCu),
  length(lot_overlap) == 0,
  length(batch_overlap) == 0,
  length(wafer_overlap) == 0,
  !anyNA(AlCu_time),
  !anyNA(AlCu_Y),
  max(AlCu_time[train_idx_A]) <
    min(AlCu_time[test_idx_A]),
  max(AlCu_end[train_idx_A]) <
    min(AlCu_time[test_idx_A]),
  max(AlCu_batch_end[train_idx_A]) <
    min(AlCu_batch_start[test_idx_A]),
  length(unique(A_train_Y)) == 2,
  length(unique(A_test_Y)) == 2
)

# SECOM
stopifnot(
  nrow(SECOM_X) == nrow(SECOM_label),
  all(SECOM_label$quality %in% c(-1, 1)),
  nrow(S_train_X) == length(S_train_Y),
  nrow(S_test_X) == length(S_test_Y),
  length(intersect(train_idx_S, test_idx_S)) == 0,
  length(union(train_idx_S, test_idx_S)) ==
    nrow(SECOM_X),
  !anyNA(SECOM_time),
  !anyNA(SECOM_Y),
  max(SECOM_time[train_idx_S]) <
    min(SECOM_time[test_idx_S]),
  length(unique(S_train_Y)) == 2,
  length(unique(S_test_Y)) == 2
)

print("Train/test partition validation completed")

# (2) Save partition indices
setwd(file.path(QC_ROOT, "Input_data"))

# Create the output directory
dir.create(
  "preprocessed_data",
  showWarnings = FALSE
)
# Save AlCu partition indices
saveRDS(
  list(
    train = train_idx_A,
    test = test_idx_A
  ),
  "preprocessed_data/AlCu_split_index.rds"
)
# Save SECOM partition indices
saveRDS(
  list(
    train = train_idx_S,
    test = test_idx_S
  ),
  "preprocessed_data/SECOM_split_index.rds"
)
# Save the partitioning summary table
write.csv(
  split_result,
  "preprocessed_data/split_summary.csv",
  row.names = TRUE
)


# Reload the saved results as follows in subsequent scripts
#AlCu_split <- readRDS(
#  "Processed_data/AlCu_split_index.rds"
#)
#train_idx_A <- AlCu_split$train
#test_idx_A  <- AlCu_split$test
