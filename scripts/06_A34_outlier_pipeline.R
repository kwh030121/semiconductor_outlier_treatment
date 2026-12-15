# Replication package: run via run_all.R or source in the same initialized R session.
# QC_ROOT is the project directory; no machine-specific absolute path is required.

## 1. Load data from earlier stages ---------------------------------------------
setwd(file.path(QC_ROOT, "Input_data"))

# Data partition indices
AlCu_split <- readRDS(
  "preprocessed_data/AlCu_split_index.rds"
)

SECOM_split <- readRDS(
  "preprocessed_data/SECOM_split_index.rds"
)

# Common feature-filtering criteria for full training data
A_filter <- readRDS(
  "preprocessed_data/AlCu_full_train_filter.rds"
)

S_filter <- readRDS(
  "preprocessed_data/SECOM_full_train_filter.rds"
)

# Fold indices
A_folds <- readRDS(
  "preprocessed_data/AlCu_CV_folds.rds"
)

S_folds <- readRDS(
  "preprocessed_data/SECOM_CV_folds.rds"
)

# Feature-filtering criteria by fold
A_fold_filters <- readRDS(
  "preprocessed_data/AlCu_CV_filters.rds"
)

S_fold_filters <- readRDS(
  "preprocessed_data/SECOM_CV_filters.rds"
)


# AlCu
A_train_f <- AlCu_X[
  AlCu_split$train,
  A_filter$keep,
  drop = FALSE
]

A_train_y <- AlCu_Y[AlCu_split$train]

# SECOM
S_train_f <- SECOM_X[
  SECOM_split$train,
  S_filter$keep,
  drop = FALSE
]

S_train_y <- SECOM_Y[SECOM_split$train]

dim(A_train_f)
dim(S_train_f)



## 2. Estimate univariate outlier detection criteria --------------------------------
## 3sigma, IQR1.5/3.0, Hampel

## 2.1 Estimate outlier thresholds
fit_outlier_bounds <- function(data, method) {
  
  stopifnot(
    method %in% c(
      "3sigma",
      "IQR1.5",
      "IQR3.0",
      "Hampel"
    )
  )
  
  result <- lapply(data, function(x) {
    
    # Use only valid observed measurements
    x <- x[!is.na(x)]
    
    # Exclude features with insufficient valid measurements
    if (length(x) < 2) {
      return(c(
        lower = NA_real_,
        upper = NA_real_
      ))
    }
    
    # M1: 3 sigma
    if (method == "3sigma") {
      
      center <- mean(x)
      spread <- sd(x)
      
      lower <- center - 3 * spread
      upper <- center + 3 * spread
    }
    
    # M2, M3: IQR
    if (method %in% c("IQR1.5", "IQR3.0")) {
      
      q <- quantile(
        x,
        probs = c(0.25, 0.75),
        type = 7,
        names = FALSE
      )
      
      spread <- q[2] - q[1]
      
      k <- ifelse(
        method == "IQR1.5",
        1.5, 3
      )
      
      lower <- q[1] - k * spread
      upper <- q[2] + k * spread
    }
    
    # M4: Hampel
    if (method == "Hampel") {
      
      center <- median(x)
      
      spread <- mad(
        x,
        constant = 1.4826
      )
      
      lower <- center - 3 * spread
      upper <- center + 3 * spread
    }
    
    # Exclude zero-dispersion features from detection
    if (!is.finite(spread) || spread <= 0) {
      
      return(c(
        lower = NA_real_,
        upper = NA_real_
      ))
    }
    
    return(c(
      lower = lower,
      upper = upper
    ))
  })
  
  return(
    as.data.frame(do.call(rbind, result))
  )
}

# Apply to the data
A_IQR15_bounds <- fit_outlier_bounds(
  A_train_f,
  method = "IQR1.5"
)

head(A_IQR15_bounds)

## 2.2 Identify outliers at the individual measurement level
detect_outlier_flags <- function(data, bounds) {
  
  stopifnot(
    identical(
      names(data),
      rownames(bounds)
    )
  )
  
  result <- lapply(
    seq_len(ncol(data)),
    function(j) {
      
      x <- data[[j]]
      
      lower <- bounds$lower[j]
      upper <- bounds$upper[j]
      
      # Features ineligible for detection
      if (is.na(lower) || is.na(upper)) {
        
        return(
          rep(NA, length(x))
        )
      }
      
      # Determine outlier status
      return(
        x < lower | x > upper
      )
    }
  )
  
  result <- do.call(cbind, result)
  
  colnames(result) <- names(data)
  
  return(result)
}

# Apply to the data
A_IQR15_flags <- detect_outlier_flags(
  A_train_f,
  A_IQR15_bounds
)

head(A_IQR15_flags[, 1:5])

## 3. Select up to 5% of rows with the highest outlier proportions

#3-1. Calculate row-wise outlier proportions
# Retain the settings established in A-2.

select_outlier_rows <- function(
    flags,
    rate = 0.05,
    seed = 42) {
  
  stopifnot(
    rate >= 0,
    rate < 1
  )
  
  # Row-wise outlier counts
  count <- rowSums(
    flags,
    na.rm = TRUE
  )
  
  # Number of valid features eligible for detection
  valid <- rowSums(
    !is.na(flags)
  )
  
  # Row-wise outlier proportions
  ratio <- count / valid
  
  ratio[valid == 0] <- NA_real_
  
  # Restrict candidates to rows containing outliers
  candidates <- which(
    !is.na(ratio) & ratio > 0
  )
  
  # Maximum number of observations to remove
  n_remove <- floor(
    nrow(flags) * rate
  )
  
  # Random numbers for tie-breaking
  set.seed(seed)
  
  tie_key <- runif(nrow(flags))
  
  # Sort outlier proportions in descending order
  ranked <- candidates[
    order(
      -ratio[candidates],
      tie_key[candidates]
    )
  ]
  
  # Rows selected for deletion
  removed <- head(
    ranked,
    n_remove
  )
  
  return(list(
    removed = removed,
    count = count,
    valid = valid,
    ratio = ratio,
    target_n = n_remove,
    actual_n = length(removed)
  ))
}




A_IQR15_selection <- select_outlier_rows(
  A_IQR15_flags,
  rate = 0.05,
  seed = 42
)

# Number of rows selected for deletion
A_IQR15_selection$actual_n

# Row identifiers selected for deletion
head(A_IQR15_selection$removed)

# Outlier proportions among selected rows
head(
  A_IQR15_selection$ratio[
    A_IQR15_selection$removed
  ]
)


floor(4166 * 0.05)
# 208

floor(1253 * 0.05)
# 62



## 4. Implement Winsorization ---------------------------------------

## 4.1 Estimate quantile bounds from training data
fit_winsor_bounds <- function(
    data,
    probs = c(0.01, 0.99)) {
  
  result <- lapply(data, function(x) {
    
    quantile(
      x,
      probs = probs,
      na.rm = TRUE,
      type = 7,
      names = FALSE
    )
  })
  
  result <- do.call(rbind, result)
  
  colnames(result) <- c(
    "lower", "upper"
  )
  
  result <- as.data.frame(result)
  
  stopifnot(
    all(is.finite(as.matrix(result)))
  )
  
  return(result)
}

## 4.2 Apply the estimated bounds
apply_winsor <- function(data, bounds) {
  
  stopifnot(
    identical(
      names(data),
      rownames(bounds)
    )
  )
  
  result <- data
  
  for (j in seq_len(ncol(result))) {
    
    lower <- bounds$lower[j]
    upper <- bounds$upper[j]
    
    result[[j]] <- pmin(
      pmax(result[[j]], lower),
      upper
    )
  }
  
  return(result)
}


## 4-3. Apply to full training data
# AlCu
A_winsor_bounds <- fit_winsor_bounds(
  A_train_f
)

A_winsor <- apply_winsor(
  A_train_f,
  A_winsor_bounds
)

# SECOM
S_winsor_bounds <- fit_winsor_bounds(
  S_train_f
)

S_winsor <- apply_winsor(
  S_train_f,
  S_winsor_bounds
)

# Check row and column counts
dim(A_winsor)
dim(S_winsor)



## 5. Implement Isolation Forest ---------------------------------------

## 5.1 Install the package
# One-time installation
#install.packages("isotree")
library(isotree)

## 5.2 Fit Isolation Forest and identify rows for deletion
fit_isolation_forest <- function(
    data,
    rate = 0.05,
    seed = 42) {
  
  # 1. Estimate medians for detection
  temp_medians <- fit_median_imputer(
    data
  )
  
  # 2. Temporarily impute missing values
  temp_data <- apply_median_imputer(
    data,
    temp_medians
  )
  
  # 3. Train Isolation Forest
  set.seed(seed)
  
  model <- isotree::isolation.forest(
    data = temp_data,
    ntrees = 200,
    sample_size = min(256, nrow(data)),
    ndim = 1,
    seed = seed,
    nthreads = 1
  )
  
  # 4. Anomaly scores
  scores <- predict(
    model,
    temp_data,
    type = "score"
  )
  
  stopifnot(
    length(scores) == nrow(data),
    all(is.finite(scores))
  )
  
  # 5. Deletion count
  n_remove <- floor(
    nrow(data) * rate
  )
  
  # 6. Resolve ties
  set.seed(seed)
  
  tie_key <- runif(nrow(data))
  
  # 7. Select the 5% of rows with the highest anomaly scores
  removed <- head(
    order(-scores, tie_key),
    n_remove
  )
  
  return(list(
    model = model,
    scores = scores,
    removed = removed,
    temp_medians = temp_medians
  ))
}

## 5.3 Apply to the data
A_IF <- fit_isolation_forest(
  A_train_f
)

S_IF <- fit_isolation_forest(
  S_train_f
)

# Number of rows selected for deletion
length(A_IF$removed)

length(S_IF$removed)

# Distribution of anomaly scores
summary(A_IF$scores)
summary(S_IF$scores)


# =========================================================================
## 5. Implement all seven outlier treatment rules in one function ----------------------
fit_outlier_treatment <- function(
    data,
    y,
    method,
    row_id = seq_len(nrow(data)),
    rate = 0.05,
    seed = 42) {
  
  stopifnot(
    nrow(data) == length(y),
    nrow(data) == length(row_id),
    !anyDuplicated(row_id),
    all(y %in% c(0, 1)),
    method %in% c(
      "M0", "M1", "M2",
      "M3", "M4", "M5", "M6"
    )
  )
  
  # Initialize the core objects
  treated <- data
  removed <- integer(0)
  
  bounds <- NULL
  scores <- NULL
  
  # Record whether measurements were modified
  changed <- matrix(
    FALSE,
    nrow = nrow(data),
    ncol = ncol(data),
    dimnames = list(NULL, names(data))
  )
  
  # 1. M0: no additional treatment
  if (method == "M0") {
    
    treated <- data
  }
  
  # 2. M1-M4: univariate row deletion
  if (method %in% c(
    "M1", "M2", "M3", "M4")) {
    
    method_name <- c(
      M1 = "3sigma",
      M2 = "IQR1.5",
      M3 = "IQR3.0",
      M4 = "Hampel"
    )
    
    bounds <- fit_outlier_bounds(
      data,
      method_name[[method]]
    )
    
    flags <- detect_outlier_flags(
      data,
      bounds
    )
    
    selection <- select_outlier_rows(
      flags,
      rate = rate,
      seed = seed
    )
    
    removed <- selection$removed
    scores <- selection$ratio
  }
  
  # 3. M5: Winsorization
  if (method == "M5") {
    
    bounds <- fit_winsor_bounds(
      data
    )
    
    treated <- apply_winsor(
      data,
      bounds
    )
    
    # Modified cells among originally valid measurements
    changed <- !is.na(data) &
      (as.matrix(data) !=
         as.matrix(treated))
    
    changed[is.na(changed)] <- FALSE
  }
  
  # 4. M6: Isolation Forest
  if (method == "M6") {
    
    fit_IF <- fit_isolation_forest(
      data,
      rate = rate,
      seed = seed
    )
    
    removed <- fit_IF$removed
    scores <- fit_IF$scores
  }
  
  # 5. Determine retained rows
  keep <- !seq_len(nrow(data)) %in%
    removed
  
  # 6. Retained original data after treatment
  retained_X <- treated[
    keep, ,
    drop = FALSE
  ]
  
  retained_y <- y[keep]
  
  # Check that neither class has been lost
  stopifnot(
    setequal(unique(retained_y), c(0, 1))
  )
  
  # 7. Estimate final medians
  medians <- fit_median_imputer(
    retained_X
  )
  
  # 8. Perform final median imputation
  final_X <- apply_median_imputer(
    retained_X,
    medians
  )
  
  return(list(
    method = method,
    
    X = final_X,
    y = retained_y,
    
    row_id = row_id[keep],
    
    removed = removed,
    removed_id = row_id[removed],
    
    bounds = bounds,
    medians = medians,
    
    scores = scores,
    changed = changed,
    
    original_n = nrow(data)
  ))
}

## Apply the function
A_M1 <- fit_outlier_treatment(
  data = A_train_f,
  y = A_train_y,
  method = "M1",
  row_id = AlCu_split$train
)

# Data structure after outlier treatment
dim(A_M1$X)

# Number of retained defective observations
table(A_M1$y)

# Original row identifiers of deleted observations
head(A_M1$removed_id)

# Final medians
head(A_M1$medians)


# ================================================================
## 6. Define the validation/test transformation function -----------------------------------
apply_outlier_treatment <- function(
    data,
    fit) {
  
  stopifnot(
    identical(
      names(data),
      names(fit$medians)
    )
  )
  
  original_n <- nrow(data)
  
  result <- data
  
  # Apply clipping bounds only for Winsorization
  if (fit$method == "M5") {
    
    result <- apply_winsor(
      result,
      fit$bounds
    )
  }
  
  # Apply medians estimated from training data
  result <- apply_median_imputer(
    result,
    fit$medians
  )
  
  # Do not delete evaluation rows
  stopifnot(
    nrow(result) == original_n,
    identical(
      names(result),
      names(data)
    )
  )
  
  return(result)
}



## 7. Apply the seven outlier treatment rules to the datasets ------------------------

# 7-1. Apply all seven rules to full training data
methods <- paste0("M", 0:6)

# AlCu
A_treatments <- lapply(
  methods,
  function(m) {
    
    fit_outlier_treatment(
      data = A_train_f,
      y = A_train_y,
      method = m,
      row_id = AlCu_split$train,
      rate = 0.05,
      seed = 42
    )
  }
)

names(A_treatments) <- methods

# SECOM
S_treatments <- lapply(
  methods,
  function(m) {
    
    fit_outlier_treatment(
      data = S_train_f,
      y = S_train_y,
      method = m,
      row_id = SECOM_split$train,
      rate = 0.05,
      seed = 42
    )
  }
)

names(S_treatments) <- methods


## 7-2. Inspect row and column counts by treatment rule
summarise_treatment_shape <- function(
    treatments) {
  
  result <- lapply(
    treatments,
    function(fit) {
      
      data.frame(
        
        Method = fit$method,
        
        Original_N = fit$original_n,
        
        Removed_N =
          length(fit$removed),
        
        Retained_N =
          nrow(fit$X),
        
        Variables =
          ncol(fit$X),
        
        Missing_cells =
          sum(is.na(fit$X))
      )
    }
  )
  
  return(do.call(rbind, result))
}

A_shape_result <- summarise_treatment_shape(
  A_treatments
)

S_shape_result <- summarise_treatment_shape(
  S_treatments
)

A_shape_result
S_shape_result


## 7-3. Apply to inner training/validation folds
# Original row indices for AlCu fold 1
tr_idx <- A_folds[[1]]$train

va_idx <- A_folds[[1]]$validation

# Common feature list for fold 1
keep_vars <- A_fold_filters[[1]]$keep

# Train
A_F1_train <- AlCu_X[
  tr_idx,
  keep_vars,
  drop = FALSE
]

# Validation
A_F1_val <- AlCu_X[
  va_idx,
  keep_vars,
  drop = FALSE
]

# Training defect labels
A_F1_y <- AlCu_Y[tr_idx]


## Application example 1 (IQR 1.5)
A_F1_M2 <- fit_outlier_treatment(
  data = A_F1_train,
  y = A_F1_y,
  method = "M2",
  row_id = tr_idx
)

# Process validation data
A_F1_M2_val <- apply_outlier_treatment(
  A_F1_val,
  A_F1_M2
)

dim(A_F1_M2$X)

dim(A_F1_M2_val)




## Application example 2 (Winsorization)

A_F1_M5 <- fit_outlier_treatment(
  data = A_F1_train,
  y = A_F1_y,
  method = "M5",
  row_id = tr_idx
)

A_F1_M5_val <- apply_outlier_treatment(
  A_F1_val,
  A_F1_M5
)

dim(A_F1_M5$X)

dim(A_F1_M5_val)



## 8. Validate outlier treatment results -------------------------------------------------

## 8-1. Define the training-data validation function
validate_train_treatment <- function(
    original,
    y,
    row_id,
    fit) {
  
  removed <- fit$removed
  
  keep <- !seq_len(nrow(original)) %in%
    removed
  
  stopifnot(
    
    # Preserve the feature structure
    identical(
      names(original),
      names(fit$X)
    ),
    
    # Check equal row counts in X and Y
    nrow(fit$X) == length(fit$y),
    
    # Check matching original row identifiers
    identical(
      fit$row_id,
      row_id[keep]
    ),
    
    # Check the order and values of Y
    identical(
      fit$y,
      y[keep]
    ),
    
    # Validate deletion counts
    length(removed) <=
      floor(nrow(original) * 0.05),
    
    # Verify absence of missing and non-finite values
    all(
      is.finite(as.matrix(fit$X))
    )
  )
  
  # Preserve rows under M0 and Winsorization
  if (fit$method %in% c("M0", "M5")) {
    
    stopifnot(
      nrow(fit$X) == nrow(original)
    )
  }
  
  # Verify preservation of originally observed measurements
  # Winsorization is an exception.
  if (fit$method != "M5") {
    
    retained <- original[
      keep, ,
      drop = FALSE
    ]
    
    observed <- !is.na(retained)
    
    stopifnot(
      all(
        as.matrix(retained)[observed] ==
          as.matrix(fit$X)[observed]
      )
    )
  }
  
  return(TRUE)
}


## 9-2. Validate all training treatment rules
A_validation <- sapply(
  A_treatments,
  function(fit) {
    
    validate_train_treatment(
      original = A_train_f,
      y = A_train_y,
      row_id = AlCu_split$train,
      fit = fit
    )
  }
)

S_validation <- sapply(
  S_treatments,
  function(fit) {
    
    validate_train_treatment(
      original = S_train_f,
      y = S_train_y,
      row_id = SECOM_split$train,
      fit = fit
    )
  }
)

A_validation
S_validation


## 9-3. Validate the validation data
validate_evaluation_treatment <- function(
    original,
    processed,
    fit) {
  
  stopifnot(
    
    # Preserve evaluation rows
    nrow(original) == nrow(processed),
    
    # Preserve feature counts and order
    identical(
      names(original),
      names(processed)
    ),
    
    # Verify absence of missing and non-finite values
    all(
      is.finite(as.matrix(processed))
    )
  )
  
  observed <- !is.na(original)
  
  if (fit$method == "M5") {
    
    expected <- apply_winsor(
      original,
      fit$bounds
    )
    
  } else {
    
    expected <- original
  }
  
  # Check that observed values follow the specified transformation rule
  stopifnot(
    all(
      as.matrix(processed)[observed] ==
        as.matrix(expected)[observed]
    )
  )
  
  # Verify correct application of training medians
  expected <- apply_median_imputer(
    expected,
    fit$medians
  )
  
  stopifnot(
    identical(
      as.matrix(processed),
      as.matrix(expected)
    )
  )
  
  return(TRUE)
}

# Application example
validate_evaluation_treatment(
  A_F1_val,
  A_F1_M2_val,
  A_F1_M2
)

validate_evaluation_treatment(
  A_F1_val,
  A_F1_M5_val,
  A_F1_M5
)



## 10. Validate all folds ------------------------------------------------

check_all_folds <- function(
    data, y, folds, filters) {
  
  methods <- paste0("M", 0:6)
  
  results <- list()
  
  k <- 1
  
  for (i in seq_along(folds)) {
    
    tr <- folds[[i]]$train
    va <- folds[[i]]$validation
    
    keep_vars <- filters[[i]]$keep
    
    X_train <- data[
      tr, keep_vars, drop = FALSE
    ]
    
    X_val <- data[
      va, keep_vars, drop = FALSE
    ]
    
    for (m in methods) {
      
      result <- tryCatch({
        
        fit <- fit_outlier_treatment(
          data = X_train,
          y = y[tr],
          method = m,
          row_id = tr
        )
        
        val_processed <-
          apply_outlier_treatment(
            X_val, fit
          )
        
        validate_train_treatment(
          X_train, y[tr], tr, fit
        )
        
        validate_evaluation_treatment(
          X_val, val_processed, fit
        )
        
        data.frame(
          Fold = i,
          Method = m,
          Train_before = length(tr),
          Train_after = nrow(fit$X),
          Val_before = length(va),
          Val_after = nrow(val_processed),
          Variables = ncol(fit$X),
          Removed = length(fit$removed),
          Status = "PASS",
          Error = NA_character_
        )
        
      }, error = function(e) {
        
        data.frame(
          Fold = i,
          Method = m,
          Train_before = length(tr),
          Train_after = NA_integer_,
          Val_before = length(va),
          Val_after = NA_integer_,
          Variables = length(keep_vars),
          Removed = NA_integer_,
          Status = "FAIL",
          Error = conditionMessage(e)
        )
      })
      
      results[[k]] <- result
      
      k <- k + 1
    }
  }
  
  return(do.call(rbind, results))
}

## Apply to both datasets
A_fold_treatment_check <- check_all_folds(
  data = AlCu_X,
  y = AlCu_Y,
  folds = A_folds,
  filters = A_fold_filters
)

S_fold_treatment_check <- check_all_folds(
  data = SECOM_X,
  y = SECOM_Y,
  folds = S_folds,
  filters = S_fold_filters
)

# Inspect success and failure counts
table(A_fold_treatment_check$Status)

table(S_fold_treatment_check$Status)

# Identify conditions producing errors
subset(
  A_fold_treatment_check,
  Status == "FAIL"
)

subset(
  S_fold_treatment_check,
  Status == "FAIL"
)


## 11. Final test-data processing procedure ----------------------------------------
# Use for subsequent final model fitting and evaluation.

A_test_f <- AlCu_X[
  AlCu_split$test,
  A_filter$keep,
  drop = FALSE
]

# Apply the IQR 1.5 rule
A_test_M2 <- apply_outlier_treatment(
  A_test_f,
  A_treatments$M2
)

# Apply Winsorization
A_test_M5 <- apply_outlier_treatment(
  A_test_f,
  A_treatments$M5
)



## 12. Save results ---------------------------------------------------------
# dir.create(
#   "preprocessed_data",
#   showWarnings = FALSE
# )
# 
# Full-training data-structure validation results
# write.csv(
#   A_shape_result,
#   "preprocessed_data/AlCu_treatment_shape.csv",
#   row.names = FALSE
# )
# 
# write.csv(
#   S_shape_result,
#   "preprocessed_data/SECOM_treatment_shape.csv",
#   row.names = FALSE
# )
# 
# Complete fold-level validation results
# write.csv(
#   A_fold_treatment_check,
#   "preprocessed_data/AlCu_CV_treatment_check.csv",
#   row.names = FALSE
# )
# 
# write.csv(
#   S_fold_treatment_check,
#   "preprocessed_data/SECOM_CV_treatment_check.csv",
#   row.names = FALSE
# )
# 
# Record the Isolation Forest package version
# packageVersion("isotree")
# 
# Record the R and package environment
# capture.output(
#   sessionInfo(),
#   file = "preprocessed_data/A-3.5_sessionInfo.txt"
# )
# 
