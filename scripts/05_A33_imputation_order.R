# Replication package: run via run_all.R or source in the same initialized R session.
# QC_ROOT is the project directory; no machine-specific absolute path is required.

## A. Load earlier results --------------------------------------------------
setwd(file.path(QC_ROOT, "Input_data"))


# Full-training partition indices
AlCu_split <- readRDS(
  "preprocessed_data/AlCu_split_index.rds"
)

SECOM_split <- readRDS(
  "preprocessed_data/SECOM_split_index.rds"
)

# Filtering criteria saved in A-3.3
A_filter <- readRDS(
  "preprocessed_data/AlCu_full_train_filter.rds"
)

S_filter <- readRDS(
  "preprocessed_data/SECOM_full_train_filter.rds"
)

# Extract filtered process features from full training data
A_train_f <- AlCu_X[
  AlCu_split$train,
  A_filter$keep,
  drop = FALSE
]

S_train_f <- SECOM_X[
  SECOM_split$train,
  S_filter$keep,
  drop = FALSE
]

dim(A_train_f)
dim(S_train_f)


## B. Inspect missingness distribution -----------------------------------------------------
missing_summary <- function(data) {
  
  data.frame(
    Rows = nrow(data),
    
    Variables = ncol(data),
    
    Missing_cells = sum(is.na(data)),
    
    Cell_missing_rate =
      mean(is.na(data)) * 100,
    
    Missing_rows =
      sum(!complete.cases(data)),
    
    Row_missing_rate =
      mean(!complete.cases(data)) * 100,
    
    Complete_rows =
      sum(complete.cases(data))
  )
}

A_missing_result <- missing_summary(A_train_f)

S_missing_result <- missing_summary(S_train_f)

A_missing_result
S_missing_result



## C. Median imputation -----------------------------------------------------

# 1. Define a function to estimate medians
fit_median_imputer <- function(data) {
  
  medians <- sapply(data, function(x) {
    median(x, na.rm = TRUE)
  })
  
  # Identify features for which medians cannot be estimated
  stopifnot(
    all(is.finite(medians))
  )
  
  return(medians)
}

# 2. Define a function to apply medians
apply_median_imputer <- function(
    data, medians) {
  
  stopifnot(
    identical(names(data), names(medians))
  )
  
  result <- data
  
  for (j in names(result)) {
    
    missing <- is.na(result[[j]])
    
    result[[j]][missing] <- medians[[j]]
  }
  
  stopifnot(
    all(is.finite(as.matrix(result)))
  )
  
  return(result)
}

# 3. Apply median imputation
# Estimate medians from training data
A_medians <- fit_median_imputer(A_train_f)

S_medians <- fit_median_imputer(S_train_f)

# Perform median imputation
A_imputed <- apply_median_imputer(
  A_train_f, A_medians
)

S_imputed <- apply_median_imputer(
  S_train_f, S_medians
)

# Check missingness after imputation
sum(is.na(A_imputed))

sum(is.na(S_imputed))


## D. Assess the effect of median imputation ---------------------------------------------
compare_sd <- function(original, imputed) {
  
  sd_before <- sapply(
    original,
    sd,
    na.rm = TRUE
  )
  
  sd_after <- sapply(
    imputed,
    sd
  )
  
  data.frame(
    
    Variable = names(original),
    
    SD_before = sd_before,
    
    SD_after = sd_after,
    
    Reduction_rate =
      (1 - sd_after / sd_before) * 100
  )
}

# Apply to the datasets
A_sd_result <- compare_sd(
  A_train_f, A_imputed
)

S_sd_result <- compare_sd(
  S_train_f, S_imputed
)

# Summarize proportional reductions
summary(A_sd_result$Reduction_rate)

summary(S_sd_result$Reduction_rate)

# Identify features with large changes in standard deviation
head(
  A_sd_result[
    order(
      -A_sd_result$Reduction_rate
    ), ],
  10
)

head(
  S_sd_result[
    order(
      -S_sd_result$Reduction_rate
    ), ],
  10
)


## E. Define outlier detection functions -------------------------------------------
## Use the previously specified detection and treatment criteria.

detect_outlier <- function(data, method) {
  
  stopifnot(
    method %in% c(
      "3sigma", "IQR1.5",
      "IQR3.0", "Hampel"
    )
  )
  
  result <- lapply(data, function(x) {
    
    # 3 sigma
    if (method == "3sigma") {
      
      center <- mean(x, na.rm = TRUE)
      spread <- sd(x, na.rm = TRUE)
      
      lower <- center - 3 * spread
      upper <- center + 3 * spread
    }
    
    # IQR
    if (method %in% c("IQR1.5", "IQR3.0")) {
      
      q <- quantile(
        x,
        probs = c(0.25, 0.75),
        na.rm = TRUE,
        type = 7
      )
      
      spread <- q[2] - q[1]
      
      k <- ifelse(
        method == "IQR1.5",
        1.5, 3
      )
      
      lower <- q[1] - k * spread
      upper <- q[2] + k * spread
    }
    
    # Hampel
    if (method == "Hampel") {
      
      center <- median(
        x, na.rm = TRUE
      )
      
      spread <- mad(
        x,
        constant = 1.4826,
        na.rm = TRUE
      )
      
      lower <- center - 3 * spread
      upper <- center + 3 * spread
    }
    
    # Features ineligible for detection
    if (!is.finite(spread) || spread <= 0) {
      
      return(
        rep(NA, length(x))
      )
    }
    
    # Detect outliers
    return(
      x < lower | x > upper
    )
  })
  
  return(
    as.matrix(
      as.data.frame(result)
    )
  )
}


## F. Compare outlier detection before and after imputation ---------------------------------
compare_detection_order <- function(
    original, imputed) {
  
  methods <- c(
    "3sigma", "IQR1.5",
    "IQR3.0", "Hampel"
  )
  
  result <- lapply(methods, function(m) {
    
    # Detect outliers before imputation
    before <- detect_outlier(
      original, m
    )
    
    # Detect outliers after imputation
    after <- detect_outlier(
      imputed, m
    )
    
    # Compare only originally observed measurements
    observed <- !is.na(original)
    
    # Cells eligible for detection in both conditions
    common <- observed &
      !is.na(before) &
      !is.na(after)
    
    # Number of outliers
    n_before <- sum(
      before & observed,
      na.rm = TRUE
    )
    
    n_after <- sum(
      after & observed,
      na.rm = TRUE
    )
    
    # Among cells eligible in both conditions,
    # count changes in outlier status.
    changed <- sum(
      (before != after) & common,
      na.rm = TRUE
    )
    
    data.frame(
      
      Method = m,
      
      Before = n_before,
      
      After = n_after,
      
      Difference =
        n_after - n_before,
      
      Increase_rate = ifelse(
        n_before > 0,
        (n_after / n_before - 1) * 100,
        NA_real_
      ),
      
      Changed_flags = changed,
      
      Eligible_before = sum(
        colSums(!is.na(before)) > 0
      ),
      
      Eligible_after = sum(
        colSums(!is.na(after)) > 0
      )
    )
  })
  
  return(do.call(rbind, result))
}

# Apply to the datasets
A_order_result <- compare_detection_order(
  A_train_f,
  A_imputed
)

S_order_result <- compare_detection_order(
  S_train_f,
  S_imputed
)

A_order_result
S_order_result


## G. Compare the actual rows selected for deletion --------------------------------------

# 1. Define the deletion-selection function
top_ratio_remove <- function(
    flag,
    rate = 0.05,
    tie_method = "row_order") {
  
  stopifnot(
    tie_method %in%
      c("row_order", "random")
  )
  
  # Row-wise outlier counts
  count <- rowSums(
    flag, na.rm = TRUE
  )
  
  # Row-wise number of eligible features
  valid <- rowSums(
    !is.na(flag)
  )
  
  # Row-wise outlier proportions
  ratio <- count / valid
  
  ratio[valid == 0] <- NA
  
  # Restrict candidates to rows containing outliers
  candidates <- which(
    !is.na(ratio) & ratio > 0
  )
  
  # Maximum deletion count
  n_remove <- floor(
    nrow(flag) * rate
  )
  
  # Tie-breaking criterion
  if (tie_method == "random") {
    
    set.seed(42)
    tie_key <- runif(nrow(flag))
    
  } else {
    
    tie_key <- seq_len(nrow(flag))
  }
  
  # Sort outlier proportions in descending order
  ranked <- candidates[
    order(
      -ratio[candidates],
      tie_key[candidates]
    )
  ]
  
  return(
    head(ranked, n_remove)
  )
}


# 2. Define the function for comparing deletion targets
compare_removed_rows <- function(
    original,
    imputed,
    tie_method = "row_order") {
  
  methods <- c(
    "3sigma", "IQR1.5",
    "IQR3.0", "Hampel"
  )
  
  result <- lapply(methods, function(m) {
    
    flag_before <- detect_outlier(
      original, m
    )
    
    flag_after <- detect_outlier(
      imputed, m
    )
    
    # Rows selected for deletion by each procedure
    remove_before <- top_ratio_remove(
      flag_before,
      tie_method = tie_method
    )
    
    remove_after <- top_ratio_remove(
      flag_after,
      tie_method = tie_method
    )
    
    # Rows deleted by both procedures
    common <- intersect(
      remove_before,
      remove_after
    )
    
    # Union of deleted rows
    union_set <- union(
      remove_before,
      remove_after
    )
    
    data.frame(
      
      Method = m,
      
      Removed_before =
        length(remove_before),
      
      Removed_after =
        length(remove_after),
      
      Common =
        length(common),
      
      Only_before =
        length(setdiff(
          remove_before, remove_after
        )),
      
      Only_after =
        length(setdiff(
          remove_after, remove_before
        )),
      
      Overlap_rate = ifelse(
        length(remove_before) > 0,
        length(common) /
          length(remove_before) * 100,
        NA_real_
      ),
      
      Jaccard = ifelse(
        length(union_set) > 0,
        length(common) /
          length(union_set),
        NA_real_
      )
    )
  })
  
  return(do.call(rbind, result))
}


# 3. Apply to the datasets
A_removed_result <- compare_removed_rows(
  A_train_f,
  A_imputed
)

S_removed_result <- compare_removed_rows(
  S_train_f,
  S_imputed
)

A_removed_result
S_removed_result


# 4. Results using the final tie-breaking procedure
A_removed_seed42 <- compare_removed_rows(
  A_train_f,
  A_imputed,
  tie_method = "random"
)

S_removed_seed42 <- compare_removed_rows(
  S_train_f,
  S_imputed,
  tie_method = "random"
)

A_removed_seed42
S_removed_seed42


## H. Final validation and save results ----------------------------------------------

# 1. Validate median imputation
validate_imputation <- function(
    original, imputed) {
  
  observed <- !is.na(original)
  
  stopifnot(
    
    # Preserve row and column counts
    identical(
      dim(original),
      dim(imputed)
    ),
    
    # Preserve feature names and order
    identical(
      names(original),
      names(imputed)
    ),
    
    # Check for missing and non-finite values
    all(is.finite(as.matrix(imputed))),
    
    # Check that originally observed measurements are unchanged
    all(
      as.matrix(original)[observed] ==
        as.matrix(imputed)[observed]
    )
  )
  
  return(TRUE)
}

validate_imputation(
  A_train_f,
  A_imputed
)

validate_imputation(
  S_train_f,
  S_imputed
)

# 2. Save preliminary experiment results
#dir.create(
#  "preprocessed_data",
#  showWarnings = FALSE
#)

#saveRDS(
#  list(
#    missing = A_missing_result,
#    sd = A_sd_result,
#    detection = A_order_result,
#    removed = A_removed_result,
#    removed_seed42 = A_removed_seed42
#  ),
#  "preprocessed_data/AlCu_imputation_pilot.rds"
#)

#saveRDS(
#  list(
#    missing = S_missing_result,
#    sd = S_sd_result,
#    detection = S_order_result,
#    removed = S_removed_result,
#    removed_seed42 = S_removed_seed42
#  ),
#  "preprocessed_data/SECOM_imputation_pilot.rds"
#)

#write.csv(
#  A_order_result,
#  "preprocessed_data/AlCu_detection_order.csv",
#  row.names = FALSE
#)

#write.csv(
#  S_order_result,
#  "preprocessed_data/SECOM_detection_order.csv",
#  row.names = FALSE
#)

#write.csv(
#  A_removed_result,
#  "preprocessed_data/AlCu_removal_order.csv",
#  row.names = FALSE
#)

#write.csv(
#  S_removed_result,
#  "preprocessed_data/SECOM_removal_order.csv",
#  row.names = FALSE
#)


