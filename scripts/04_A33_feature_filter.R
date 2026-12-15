# Replication package: run via run_all.R or source in the same initialized R session.
# QC_ROOT is the project directory; no machine-specific absolute path is required.

## A. Load partitioned data from earlier stages ------------------------------
setwd(file.path(QC_ROOT, "Input_data"))

# Partition indices saved in A-3.1
AlCu_split <- readRDS(
  "preprocessed_data/AlCu_split_index.rds"
)
SECOM_split <- readRDS(
  "preprocessed_data/SECOM_split_index.rds"
)
# Cross-validation indices saved in A-3.2
A_folds <- readRDS(
  "preprocessed_data/AlCu_CV_folds.rds"
)
S_folds <- readRDS(
  "preprocessed_data/SECOM_CV_folds.rds"
)
# Extract full training data
A_train_X <- AlCu_X[
  AlCu_split$train, , drop = FALSE
]
S_train_X <- SECOM_X[
  SECOM_split$train, , drop = FALSE
]
# Inspect the data structure
dim(A_train_X)
dim(S_train_X)


## B. Inspect feature-level descriptive information -------------------------------------------------

## B-1. Inspect missingness
# AlCu
A_missing_rate <- colMeans(
  is.na(A_train_X)
)

# SECOM
S_missing_rate <- colMeans(
  is.na(S_train_X)
)

# Sort by decreasing missingness
sort(A_missing_rate, decreasing = TRUE)

sort(S_missing_rate, decreasing = TRUE)


## B-2. Identify constant features
A_unique <- sapply(
  A_train_X,
  function(x) {
    length(unique(na.omit(x)))
  }
)

S_unique <- sapply(
  S_train_X,
  function(x) {
    length(unique(na.omit(x)))
  }
)

# Features with exactly one unique observed value
names(A_unique[A_unique == 1])

names(S_unique[S_unique == 1])

# Features with all measurements missing
names(A_unique[A_unique == 0])

names(S_unique[S_unique == 0])


## B-3. Inspect modal proportions
mode_ratio <- function(x) {
  
  # Exclude missing values
  x <- x[!is.na(x)]
  
  # Return NA if no valid measurements are available
  if (length(x) == 0) {
    return(NA_real_)
  }
  
  # Calculate the modal proportion
  max(table(x)) / length(x)
}

A_mode_ratio <- sapply(
  A_train_X, mode_ratio
)

S_mode_ratio <- sapply(
  S_train_X, mode_ratio
)

# Features with modal proportions of at least 80%
A_mode_ratio[
  !is.na(A_mode_ratio) &
    A_mode_ratio >= 0.8
]

S_mode_ratio[
  !is.na(S_mode_ratio) &
    S_mode_ratio >= 0.8
]



A_low_info <- A_mode_ratio[
  !is.na(A_mode_ratio) &
    A_mode_ratio >= 0.8 &
    A_unique > 1
]

S_low_info <- S_mode_ratio[
  !is.na(S_mode_ratio) &
    S_mode_ratio >= 0.8 &
    S_unique > 1
]

A_low_info
S_low_info


## C. Define the common feature-filtering function ---------------------------------------------

## C-1. Define the function
fit_common_filter <- function(
    data,
    missing_cut = 0.30,
    low_info_cut = 0.80) {
  
  stopifnot(
    is.data.frame(data),
    nrow(data) > 0,
    all(sapply(data, is.numeric)),
    !anyDuplicated(names(data))
  )
  
  # 1. Remove features with high missingness
  missing_rate <- colMeans(is.na(data))
  
  high_missing <- names(data)[
    missing_rate >= missing_cut
  ]
  
  data1 <- data[
    , missing_rate < missing_cut,
    drop = FALSE
  ]
  
  # 2. Remove constant features
  constant <- sapply(data1, function(x) {
    length(unique(na.omit(x))) <= 1
  })
  
  constant_vars <- names(data1)[constant]
  
  data2 <- data1[
    , !constant,
    drop = FALSE
  ]
  
  # 3. Remove exact duplicate columns
  duplicate <- duplicated(as.list(data2))
  
  duplicate_vars <- names(data2)[duplicate]
  
  data3 <- data2[
    , !duplicate,
    drop = FALSE
  ]
  
  # 4. Identify nonconstant low-information features
  mode <- sapply(data3, mode_ratio)
  
  low_info_vars <- names(data3)[
    !is.na(mode) & mode >= low_info_cut
  ]
  
  # 5. Summarize filtering results
  result <- list(
    
    keep = names(data3),
    
    removed_high_missing = high_missing,
    
    removed_constant = constant_vars,
    
    removed_duplicate = duplicate_vars,
    
    low_info = low_info_vars,
    
    missing_rate = missing_rate,
    
    summary = data.frame(
      Original = ncol(data),
      High_missing = length(high_missing),
      Constant = length(constant_vars),
      Duplicate = length(duplicate_vars),
      Remaining = ncol(data3),
      Low_info_retained = length(low_info_vars)
    )
  )
  
  stopifnot(
    length(result$keep) > 0,
    ncol(data) ==
      length(result$keep) +
      length(high_missing) +
      length(constant_vars) +
      length(duplicate_vars)
  )
  
  return(result)
}

## C-2. Apply the function
A_filter <- fit_common_filter(
  A_train_X
)

S_filter <- fit_common_filter(
  S_train_X
)

# Filtering summary table
A_filter$summary
S_filter$summary

# Retained feature names
A_filter$keep
S_filter$keep

# Removed feature names
A_filter$removed_high_missing
S_filter$removed_constant

# Retained low-information feature names
A_filter$low_info
S_filter$low_info



## D. Compare missingness thresholds (20%, 30%, 40%, and 50%) -----------------------------
compare_missing_cut <- function(data) {
  
  cuts <- c(0.20, 0.30, 0.40, 0.50)
  
  result <- lapply(cuts, function(cut) {
    
    # Filter using the specified missingness threshold
    fit <- fit_common_filter(
      data,
      missing_cut = cut
    )
    
    # Extract retained process features
    retained <- data[
      , fit$keep,
      drop = FALSE
    ]
    
    # Missingness of retained features
    remaining_missing <- colMeans(
      is.na(retained)
    )
    
    data.frame(
      
      Threshold = cut * 100,
      
      fit$summary,
      
      Remaining_missing_rate = round(
        mean(is.na(retained)) * 100, 2
      ),
      
      Max_missing_rate = round(
        max(remaining_missing) * 100, 2
      )
    )
  })
  
  return(do.call(rbind, result))
}

# Apply to the datasets
A_cut_result <- compare_missing_cut(
  A_train_X
)

S_cut_result <- compare_missing_cut(
  S_train_X
)

A_cut_result
S_cut_result



## E. Apply independent feature filtering to each training fold ----------------------------
fit_fold_filters <- function(data, folds) {
  
  result <- lapply(folds, function(fold) {
    
    # Extract only the training data in the current fold
    train_data <- data[
      fold$train, ,
      drop = FALSE
    ]
    
    # Estimate the filter using only the current training fold
    fit_common_filter(
      train_data,
      missing_cut = 0.30,
      low_info_cut = 0.80
    )
  })
  
  return(result)
}

# Apply the function
A_fold_filters <- fit_fold_filters(
  AlCu_X,
  A_folds
)

S_fold_filters <- fit_fold_filters(
  SECOM_X,
  S_folds
)


# Summarize results by fold
summarise_fold_filters <- function(filters) {
  
  result <- lapply(
    seq_along(filters),
    function(i) {
      
      data.frame(
        Fold = i,
        filters[[i]]$summary
      )
    }
  )
  
  return(do.call(rbind, result))
}
A_filter_summary <- summarise_fold_filters(
  A_fold_filters
)

S_filter_summary <- summarise_fold_filters(
  S_fold_filters
)

A_filter_summary
S_filter_summary



## F. Apply training-derived filtering criteria to validation and test data

## 1. Define the function
apply_common_filter <- function(data, fit) {
  
  # Check that all required features are present
  stopifnot(
    all(fit$keep %in% names(data))
  )
  
  # Retain only the features selected in training data
  result <- data[
    , fit$keep,
    drop = FALSE
  ]
  
  return(result)
}

## 2. Apply to AlCu fold 1
# Original training and validation data for fold 1
A_F1_train <- AlCu_X[
  A_folds[[1]]$train, ,
  drop = FALSE
]

A_F1_val <- AlCu_X[
  A_folds[[1]]$validation, ,
  drop = FALSE
]

# Filter estimated from fold 1 training data
A_F1_filter <- A_fold_filters[[1]]

# Apply the same filter
A_F1_train_f <- apply_common_filter(
  A_F1_train,
  A_F1_filter
)

A_F1_val_f <- apply_common_filter(
  A_F1_val,
  A_F1_filter
)

dim(A_F1_train_f)
dim(A_F1_val_f)



## G. Apply feature filtering to each fold -----------------------------------------

## 1. Define the function
validate_filter <- function(data, folds, filters) {
  
  for (i in seq_along(folds)) {
    
    # Original fold data
    tr <- data[
      folds[[i]]$train, ,
      drop = FALSE
    ]
    
    va <- data[
      folds[[i]]$validation, ,
      drop = FALSE
    ]
    
    # Filter estimated from training data
    fit <- filters[[i]]
    
    # Apply the filter
    tr_f <- apply_common_filter(tr, fit)
    va_f <- apply_common_filter(va, fit)
    
    stopifnot(
      
      # Preserve the number of observations
      nrow(tr) == nrow(tr_f),
      nrow(va) == nrow(va_f),
      
      # Check matching feature names and order between training and validation
      identical(names(tr_f), names(va_f)),
      
      # Validate missingness of retained training features
      all(colMeans(is.na(tr_f)) < 0.30),
      
      # Verify that constant features are absent
      all(sapply(tr_f, function(x) {
        length(unique(na.omit(x))) > 1
      })),
      
      # Verify that exact duplicate features are absent
      !anyDuplicated(as.list(tr_f))
    )
  }
  
  return(TRUE)
}


## 2. Apply the function
validate_filter(
  AlCu_X,
  A_folds,
  A_fold_filters
)

validate_filter(
  SECOM_X,
  S_folds,
  S_fold_filters
)

## 3. Inspect unions and intersections of retained feature sets across folds
# AlCu feature sets
A_sets <- lapply(
  A_fold_filters,
  function(x) x$keep
)

# SECOM feature sets
S_sets <- lapply(
  S_fold_filters,
  function(x) x$keep
)

# Features retained in every fold
length(Reduce(intersect, A_sets))
length(Reduce(intersect, S_sets))

# Features retained in at least one fold
length(Reduce(union, A_sets))
length(Reduce(union, S_sets))


# 
# H. Save filtering criteria and results -------------------------------------------
dir.create(
  "preprocessed_data",
  showWarnings = FALSE
)

# Filtering criteria by fold
saveRDS(
  A_fold_filters,
  "preprocessed_data/AlCu_CV_filters.rds"
)

saveRDS(
  S_fold_filters,
  "preprocessed_data/SECOM_CV_filters.rds"
)

# Full-training filtering criteria
saveRDS(
  A_filter,
  "preprocessed_data/AlCu_full_train_filter.rds"
)

saveRDS(
  S_filter,
  "preprocessed_data/SECOM_full_train_filter.rds"
)

# Comparison of missingness thresholds
write.csv(
  A_cut_result,
  "preprocessed_data/AlCu_missing_cut_result.csv",
  row.names = FALSE
)

write.csv(
  S_cut_result,
  "preprocessed_data/SECOM_missing_cut_result.csv",
  row.names = FALSE
)

# Filtering results by fold
write.csv(
  A_filter_summary,
  "preprocessed_data/AlCu_CV_filter_summary.csv",
  row.names = FALSE
)

write.csv(
  S_filter_summary,
  "preprocessed_data/SECOM_CV_filter_summary.csv",
  row.names = FALSE
)
