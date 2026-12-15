# Replication package: run via run_all.R or source in the same initialized R session.
# QC_ROOT is the project directory; no machine-specific absolute path is required.
## 1. Load data -----------------------------------------------------------
# 1.1 AlCu data
  # (1) Load data
setwd(file.path(QC_ROOT, "Input_data", "raw_data"))
library(dplyr)
AlCu <- read.csv(
  "apc_spc_AlCu_inputs_outputs.csv",
  sep = ";",
  skip = 1,
  header = TRUE,
  na.strings = c("NA", "NaN", ""),
  check.names = FALSE
)
  # (2) Extract APC features (columns 12-121)
AlCu_X <- AlCu[, 11:120]
  # (3) Binary defect outcome
AlCu_Y <- AlCu$quality_overall
  # (4) Inspect the data structure
dim(AlCu)
dim(AlCu_X)
table(AlCu_Y)

# 1.2 SECOM data
  # (1) Load data
setwd(file.path(QC_ROOT, "Input_data", "raw_data", "secom"))
SECOM_X <- read.table(
  "secom.data",
  header = FALSE,
  na.strings = c("NaN", "NA")
)
SECOM_label <- read.table(
  "secom_labels.data",
  header = FALSE
)
  # (2) Assign feature names
colnames(SECOM_label) <- c("quality", "time")
  # (3) Recode acceptable outcomes from -1 to 0
SECOM_Y <- ifelse(
  SECOM_label$quality == -1, 0, 1
)
  # (4) Inspect the data structure
dim(SECOM_X)
table(SECOM_Y)


## 2. Train/test partitioning to prevent data leakage -----------------------------------
# 2.1 AlCu: chronological 80:20 split
  # Joseph (2022), Optimal Ratio for Data Splitting
  # (1) Convert the time variable
AlCu_time <- as.POSIXct(
  AlCu$runstart,
  format = "%Y-%m-%d %H:%M:%S",
  tz = "UTC"
)
  # (2) Chronological ordering indices
idx_A <- order(AlCu_time)
  # (3) Training sample size
n_A <- floor(nrow(AlCu) * 0.8)
  # (4) Train/test indices
train_idx_A <- idx_A[1:n_A]
test_idx_A <- idx_A[
  (n_A + 1):nrow(AlCu)
]
  # (5) Partition the data
A_train <- AlCu_X[train_idx_A, ]
A_test  <- AlCu_X[test_idx_A, ]
A_train_Y <- AlCu_Y[train_idx_A]
A_test_Y  <- AlCu_Y[test_idx_A]
  # (Additional check) Check for overlapping lots
intersect(
  AlCu$lot[train_idx_A],
  AlCu$lot[test_idx_A]
)
  # Inspect the partitioning results
dim(A_train)
dim(A_test)
table(A_train_Y)
table(A_test_Y)

# 2.2 SECOM: chronological 80:20 split
SECOM_time <- as.POSIXct(
  SECOM_label$time,
  format = "%d/%m/%Y %H:%M:%S",
  tz = "UTC"
)
# (2) Chronological ordering indices
idx_S <- order(SECOM_time)
# (3) Training sample size
n_S <- floor(nrow(SECOM_X) * 0.8)
# (4) Train/test indices
train_idx_S <- idx_S[1:n_S]
test_idx_S <- idx_S[
  (n_S + 1):nrow(SECOM_X)
]
# (5) Partition the data
S_train <- SECOM_X[train_idx_S, ]
S_test  <- SECOM_X[test_idx_S, ]
S_train_Y <- SECOM_Y[train_idx_S]
S_test_Y  <- SECOM_Y[test_idx_S]
# Inspect the partitioning results
dim(S_train)
dim(S_test)
table(S_train_Y)
table(S_test_Y)


## 3. Common feature filtering (define the candidate features for outlier detection) -------------------------
## Remove features with excessive missingness, constant features, and exact duplicate columns before outlier detection.

common_filter <- function(data) {
  # 1. Calculate feature-wise missingness
  missing_rate <- colMeans(is.na(data))
  # Remove features with missingness of at least 30%
  data1 <- data[, missing_rate < 0.3,
                drop = FALSE]
  # 2. Identify constant features
  constant <- sapply(data1, function(x) {
    length(unique(na.omit(x))) <= 1
  })
  # Remove constant features
  data2 <- data1[, !constant,
                 drop = FALSE]
  # 3. Remove exact duplicate columns
  duplicate <- duplicated(as.list(data2))
  
  data3 <- data2[, !duplicate,
                 drop = FALSE]
  # Print filtering results
  print(c(
    original = ncol(data),
    high_missing = sum(missing_rate >= 0.3),
    constant = sum(constant),
    duplicate = sum(duplicate),
    remaining = ncol(data3)
  ))
  return(data3)
}
A_train_f <- common_filter(A_train)
S_train_f <- common_filter(S_train)



## 4. Rule-specific outlier detection at the individual measurement level ------------------
##    Examine 3-sigma, IQR 1.5/3.0, and Hampel rules.
# 4.1 Define outlier detection rules
detect_outlier <- function(data, method) {
  result <- sapply(data, function(x) {
    # Rule 1: 3-sigma
    if (method == "3sigma") {
      
      center <- mean(x, na.rm = TRUE)
      spread <- sd(x, na.rm = TRUE)
      
      lower <- center - 3 * spread
      upper <- center + 3 * spread
    }
    # Rules 2-3: IQR 1.5 or IQR 3.0
    if (method %in% c("IQR1.5", "IQR3.0")) {
      Q1 <- quantile(x, 0.25, na.rm = TRUE)
      Q3 <- quantile(x, 0.75, na.rm = TRUE)
      spread <- Q3 - Q1
      k <- ifelse(method == "IQR1.5", 1.5, 3)
      lower <- Q1 - k * spread
      upper <- Q3 + k * spread
    }
    # Rule 4: Hampel
    if (method == "Hampel") {
      center <- median(x, na.rm = TRUE)
      spread <- mad(
        x,
        constant = 1.4826,
        na.rm = TRUE
      )
      lower <- center - 3 * spread
      upper <- center + 3 * spread
    }
    # Features for which the detection criterion cannot be applied
    if (!is.finite(spread) || spread == 0) {
      return(rep(NA, length(x)))
    }
    # Return outlier indicators
    return(x < lower | x > upper)
  })
  return(result)
}

# 4.2 Apply the rules to AlCu and SECOM (TRUE indicates an outlier)
# AlCu
A_3sigma <- detect_outlier(
  A_train_f, "3sigma"
)
A_IQR15 <- detect_outlier(
  A_train_f, "IQR1.5"
)
A_IQR30 <- detect_outlier(
  A_train_f, "IQR3.0"
)
A_Hampel <- detect_outlier(
  A_train_f, "Hampel"
)
# SECOM
S_3sigma <- detect_outlier(
  S_train_f, "3sigma"
)
S_IQR15 <- detect_outlier(
  S_train_f, "IQR1.5"
)
S_IQR30 <- detect_outlier(
  S_train_f, "IQR3.0"
)
S_Hampel <- detect_outlier(
  S_train_f, "Hampel"
)
# 4.3 Inspect detection results
head(A_IQR15[, 1:5])



## 5. Compare row-deletion criteria to select the final row-level procedure ------------------------
# 5.1 Criterion 1: row-wise number of flagged measurements
  # (1) Define a function to calculate deletion counts and proportions
count_test <- function(flag) {
  count <- rowSums(flag, na.rm = TRUE)
  criteria <- c(1, 3, 5)
  result <- sapply(criteria, function(k) {
    mean(count >= k) * 100
  })
  names(result) <- c("At least 1",
                     "At least 3",
                     "At least 5")
  return(round(result, 2))
}
  # (2) Deletion rates when a row contains at least 1, 3, or 5 flagged measurements
A_count_result <- rbind(
  "3sigma" = count_test(A_3sigma),
  "IQR1.5" = count_test(A_IQR15),
  "IQR3.0" = count_test(A_IQR30),
  "Hampel" = count_test(A_Hampel)
)
S_count_result <- rbind(
  "3sigma" = count_test(S_3sigma),
  "IQR1.5" = count_test(S_IQR15),
  "IQR3.0" = count_test(S_IQR30),
  "Hampel" = count_test(S_Hampel)
)
A_count_result
S_count_result

# 5.2 Criterion 2: row-wise proportion of flagged measurements
  # (1) Define the calculation function
ratio_test <- function(flag) {
  count <- rowSums(flag, na.rm = TRUE)
  valid <- rowSums(!is.na(flag))
  ratio <- count / valid
  ratio[valid == 0] <- NA
  criteria <- c(
    0.01, 0.03, 0.05,
    0.075, 0.10, 0.15
  )
  result <- sapply(criteria, function(r) {
    remove <- !is.na(ratio) & ratio >= r
    mean(remove) * 100
  })
  names(result) <- paste0(
    criteria * 100, "%"
  )
  return(round(result, 2))
}
  # (2) Deletion rates for row-wise outlier proportions of at least 0.01, 0.03, 0.05, 0.10, or 0.15
A_ratio_result <- rbind(
  "3sigma" = ratio_test(A_3sigma),
  "IQR1.5" = ratio_test(A_IQR15),
  "IQR3.0" = ratio_test(A_IQR30),
  "Hampel" = ratio_test(A_Hampel)
)
S_ratio_result <- rbind(
  "3sigma" = ratio_test(S_3sigma),
  "IQR1.5" = ratio_test(S_IQR15),
  "IQR3.0" = ratio_test(S_IQR30),
  "Hampel" = ratio_test(S_Hampel)
)
A_ratio_result
S_ratio_result
  # (3) Inspect retained defective observations for classification
check_remaining <- function(flag, y, r = 0.05) {
  count <- rowSums(flag, na.rm = TRUE)
  valid <- rowSums(!is.na(flag))
  ratio <- count / valid
  remove <- !is.na(ratio) & ratio >= r
  data.frame(
    total = length(y),
    removed = sum(remove),
    removal_rate = mean(remove) * 100,
    normal_remaining = sum(y[!remove] == 0),
    defect_remaining = sum(y[!remove] == 1)
  )
}
check_remaining(A_Hampel, A_train_Y, 0.05)
check_remaining(S_Hampel, S_train_Y, 0.05)

# 5.3 Criterion 3: remove up to 5% of rows with the highest outlier proportions
  # (1) Define the function
top_ratio_remove <- function(flag, rate = 0.05) {
      # Row-wise number of flagged measurements
  count <- rowSums(flag, na.rm = TRUE)
      # Row-wise number of eligible features
  valid <- rowSums(!is.na(flag))
      # Row-wise outlier proportion
  ratio <- count / valid
      # Restrict candidates to rows containing at least one outlier
  candidates <- which(
    !is.na(ratio) & ratio > 0
  )
      # Maximum number of rows to remove
  n_remove <- ceiling(nrow(flag) * rate)
      # Reproducible random tie-breaking
  set.seed(42)
  ranked <- candidates[
    order(
      -ratio[candidates],
      runif(length(candidates))
    )
  ]
      # Remove rows only from the eligible outlier candidates
  remove_idx <- head(ranked, n_remove)
  return(remove_idx)
}
  # (2) Apply each outlier criterion
remove_A <- top_ratio_remove(
  A_IQR15, rate = 0.05
)
      # Number of deleted observations
length(remove_A)
      # Actual deletion fraction
length(remove_A) /
  nrow(A_train_f) * 100
      # Data after outlier treatment
A_IQR15_clean <- A_train_f[
  -remove_A, , drop = FALSE
]
A_IQR15_Y_clean <- A_train_Y[-remove_A]
dim(A_IQR15_clean)
table(A_IQR15_Y_clean)


## 6. Evaluate Winsorization (extent of measurement modification) ----------------------------
##    Winsorization, the fifth treatment rule, does not delete rows;
##      therefore, no row-deletion criterion is needed.
# 6.1 Define the function
winsorize_data <- function(data) {
  result <- as.data.frame(
    lapply(data, function(x) {
      lower <- quantile(
        x, 0.01, na.rm = TRUE
      )
      upper <- quantile(
        x, 0.99, na.rm = TRUE
      )
      x[x < lower & !is.na(x)] <- lower
      x[x > upper & !is.na(x)] <- upper
      return(x)
    })
  )
  return(result)
}
# 6.2 Apply Winsorization to AlCu and SECOM
A_winsor <- winsorize_data(A_train_f)
S_winsor <- winsorize_data(S_train_f)
    # Identify measurements that actually changed
A_changed <- A_train_f != A_winsor
S_changed <- S_train_f != S_winsor
    # Number of modified measurements
sum(A_changed, na.rm = TRUE)
sum(S_changed, na.rm = TRUE)
    # Number of modified rows
sum(rowSums(A_changed,
            na.rm = TRUE) >= 1)
sum(rowSums(S_changed,
            na.rm = TRUE) >= 1)



## 7. Evaluate Isolation Forest (multivariate outlier detection) -------------------------------
## Isolation Forest does not flag outliers separately for each feature;
## it uses measurements jointly to assign a row-level anomaly score.
## Remove the 5% of rows with the highest anomaly scores.

#install.packages("isotree")
library(isotree)

# 7.1 Impute missing values using medians
median_impute <- function(data) {
  result <- as.data.frame(
    lapply(data, function(x) {
      med <- median(x, na.rm = TRUE)
      x[is.na(x)] <- med
      return(x)
    })
  )
  return(result)
}
A_IF_input <- median_impute(A_train_f)
S_IF_input <- median_impute(S_train_f)

# 7.2 Fit Isolation Forest to AlCu
    # (1) Fit the model
set.seed(42)
A_IF <- isolation.forest(
  data = A_IF_input,
  ntrees = 200,
  sample_size = 256,
  ndim = 1,
  seed = 42,
  nthreads = 1
)
                    # Row-level anomaly scores
A_IF_score <- predict(
  A_IF,
  A_IF_input,
  type = "score"
)
head(A_IF_score)
    # (2) Remove the top 5% of anomaly scores
n_remove_A <- ceiling(
  nrow(A_IF_input) * 0.05
)
                    # Sort anomaly scores in descending order
set.seed(42)
A_IF_remove <- head(
  order(-A_IF_score,
        runif(length(A_IF_score))),
  n_remove_A
)
                    # Indices of retained observations
A_IF_keep <- !seq_len(nrow(A_train_f)) %in%
  A_IF_remove
                    # Delete observations from the original training data
A_IF_clean <- A_train_f[
  A_IF_keep, , drop = FALSE
]
A_IF_Y_clean <- A_train_Y[A_IF_keep]
dim(A_IF_clean)
table(A_IF_Y_clean)

# 7.3 Fit Isolation Forest to SECOM
S_IF <- isolation.forest(
  data = S_IF_input,
  ntrees = 200,
  sample_size = 256,
  ndim = 1,
  seed = 42,
  nthreads = 1
)
S_IF_score <- predict(
  S_IF,
  S_IF_input,
  type = "score"
)
n_remove_S <- ceiling(
  nrow(S_IF_input) * 0.05
)
set.seed(42)
S_IF_remove <- head(
  order(-S_IF_score,
        runif(length(S_IF_score))),
  n_remove_S
)
S_IF_keep <- !seq_len(nrow(S_train_f)) %in%
  S_IF_remove
S_IF_clean <- S_train_f[
  S_IF_keep, , drop = FALSE
]
S_IF_Y_clean <- S_train_Y[S_IF_keep]
dim(S_IF_clean)
table(S_IF_Y_clean)






