# Replication package: run via run_all.R or source in the same initialized R session.
# QC_ROOT is the project directory; no machine-specific absolute path is required.

setwd(file.path(QC_ROOT, "Input_data", "preprocessed_data"))

## 1. Load functions from earlier scripts ----------------

## 1.1 Inspect files
pipeline_dir <- "Pipeline"

# Inner cross-validation experiment files
A_cv_files <- file.path(
  pipeline_dir,
  paste0(
    "AlCu_Fold_", 1:5,
    "_experiment.rds"
  )
)

S_cv_files <- file.path(
  pipeline_dir,
  paste0(
    "SECOM_Fold_", 1:5,
    "_experiment.rds"
  )
)

# Full-training experiment files
A_full_file <- file.path(
  pipeline_dir,
  "AlCu_full_experiment.rds"
)

S_full_file <- file.path(
  pipeline_dir,
  "SECOM_full_experiment.rds"
)

# All validation targets
experiment_files <- c(
  A_cv_files,
  S_cv_files,
  A_full_file,
  S_full_file
)

# Check file existence
file_check <- data.frame(
  File = experiment_files,
  Exists = file.exists(experiment_files)
)

file_check

stopifnot(all(file_check$Exists))


## 1.2 Check functions
required_functions <- c(
  "fit_common_filter",
  "apply_common_filter",
  "fit_median_imputer",
  "apply_median_imputer",
  "fit_outlier_bounds",
  "detect_outlier_flags",
  "select_outlier_rows",
  "fit_winsor_bounds",
  "apply_winsor",
  "fit_outlier_treatment",
  "apply_outlier_treatment",
  "fit_scaler",
  "apply_scaler",
  "fit_class_weights",
  "prepare_model_data",
  "fit_preprocessing_pipeline",
  "build_experiment_set",
  "make_random_removal_plan",
  "get_random_control",
  "validate_experiment_set"
)

function_check <- sapply(
  required_functions,
  function(x) {
    exists(x, mode = "function")
  }
)

function_check

stopifnot(all(function_check))



## 2. Revalidate partitioning and data integrity --------------------------

## 2.1 Create a registry of validation targets
experiment_registry <- data.frame(
  
  Dataset = rep(
    c("AlCu", "SECOM"), each = 6
  ),
  
  Split = rep(
    c(paste0("Fold_", 1:5), "Full"),
    times = 2
  ),
  
  File = c(
    A_cv_files,
    A_full_file,
    S_cv_files,
    S_full_file
  )
)

experiment_registry

## 2.2 Associate original objects with each dataset
dataset_registry <- list(
  
  AlCu = list(
    X = AlCu_X,
    y = AlCu_Y,
    split = AlCu_split,
    folds = A_folds,
    time = AlCu_time
  ),
  
  SECOM = list(
    X = SECOM_X,
    y = SECOM_Y,
    split = SECOM_split,
    folds = S_folds,
    time = SECOM_time
  )
)

## 2.3 Define the partition-validation function
audit_split <- function(
    experiment,
    dataset,
    split_name) {
  
  tr <- experiment$train_idx
  va <- experiment$eval_idx
  
  outer_train <- dataset$split$train
  outer_test <- dataset$split$test
  
  # 1. Check membership in the full training partition
  stopifnot(
    all(tr %in% outer_train),
    !anyDuplicated(tr),
    length(intersect(tr, outer_test)) == 0
  )
  
  # 2. Full-training experiment
  if (split_name == "Full") {
    
    stopifnot(
      identical(tr, outer_train),
      is.null(va)
    )
    
  } else {
    
    # Extract the fold number
    i <- as.integer(
      sub("Fold_", "", split_name)
    )
    
    expected <- dataset$folds[[i]]
    
    # Check agreement with the previously finalized fold
    stopifnot(
      identical(tr, expected$train),
      identical(va, expected$validation),
      
      all(va %in% outer_train),
      
      !anyDuplicated(va),
      
      length(intersect(tr, va)) == 0,
      
      length(intersect(va, outer_test)) == 0,
      
      max(dataset$time[tr]) <
        min(dataset$time[va])
    )
  }
  
  return(TRUE)
}

## 2.4 Additional validation of AlCu group boundaries
audit_alcu_groups <- function(tr, va) {
  
  stopifnot(
    
    # No group overlap
    length(intersect(
      AlCu$lot[tr], AlCu$lot[va]
    )) == 0,
    
    length(intersect(
      AlCu$bat_id[tr], AlCu$bat_id[va]
    )) == 0,
    
    length(intersect(
      AlCu$wafer_id[tr], AlCu$wafer_id[va]
    )) == 0,
    
    # No overlapping process intervals
    max(AlCu_end[tr]) <
      min(AlCu_time[va]),
    
    # No overlapping batch intervals
    max(AlCu_batch_end[tr]) <
      min(AlCu_batch_start[va])
  )
  
  return(TRUE)
}


## 2.5 Check train/test boundaries
audit_alcu_groups(
  AlCu_split$train,
  AlCu_split$test
)


## 3. Validate outlier detection and deletion rules ----------------------

## 3.1 Numerical comparison helper function
assert_equal <- function(
    actual,
    expected,
    label,
    tolerance = 1e-8) {
  
  result <- all.equal(
    actual,
    expected,
    tolerance = tolerance
  )
  
  if (!isTRUE(result)) {
    
    stop(
      paste(
        label,
        paste(result, collapse = "; ")
      )
    )
  }
  
  invisible(TRUE)
}

## 3.2 Independently calculate univariate detection thresholds
reference_bounds <- function(data, method) {
  
  result <- lapply(data, function(x) {
    
    x <- x[!is.na(x)]
    
    if (length(x) < 2) {
      return(c(
        lower = NA_real_,
        upper = NA_real_
      ))
    }
    
    if (method == "M1") {
      
      center <- mean(x)
      
      spread <- sqrt(
        sum((x - center)^2) /
          (length(x) - 1)
      )
      
      lower <- center - 3 * spread
      upper <- center + 3 * spread
      
    } else if (method %in% c("M2", "M3")) {
      
      q <- quantile(
        x,
        c(0.25, 0.75),
        type = 7,
        names = FALSE
      )
      
      spread <- q[2] - q[1]
      
      k <- ifelse(method == "M2", 1.5, 3)
      
      lower <- q[1] - k * spread
      upper <- q[2] + k * spread
      
    } else if (method == "M4") {
      
      center <- median(x)
      
      spread <- 1.4826 *
        median(abs(x - center))
      
      lower <- center - 3 * spread
      upper <- center + 3 * spread
      
    } else {
      
      stop("Unknown method")
    }
    
    if (!is.finite(spread) || spread <= 0) {
      
      return(c(
        lower = NA_real_,
        upper = NA_real_
      ))
    }
    
    c(
      lower = lower,
      upper = upper
    )
  })
  
  as.data.frame(
    do.call(rbind, result)
  )
}


## 3.3 Independent Winsorization validation function
reference_winsor <- function(data, bounds) {
  
  result <- data
  
  for (j in seq_len(ncol(data))) {
    
    x <- data[[j]]
    
    lower <- bounds$lower[j]
    upper <- bounds$upper[j]
    
    # Measurements below the lower bound
    low <- which(x < lower)
    
    # Measurements above the upper bound
    high <- which(x > upper)
    
    result[[j]][low] <- lower
    result[[j]][high] <- upper
  }
  
  return(result)
}


## 3.4 Validate all deletion and transformation rules
audit_outlier_rule <- function(original, fit) {
  
  method <- fit$method
  
  removed <- fit$removed
  
  n <- nrow(original)
  
  # Validate original row positions selected for deletion
  stopifnot(
    !anyDuplicated(removed),
    
    all(removed %in% seq_len(n)),
    
    length(removed) <= floor(n * 0.05)
  )
  
  # No row deletion under M0 or M5
  if (method %in% c("M0", "M5")) {
    
    stopifnot(length(removed) == 0)
  }
  
  # M1~M4
  if (method %in% paste0("M", 1:4)) {
    
    expected_bounds <- reference_bounds(
      original, method
    )
    
    assert_equal(
      fit$bounds,
      expected_bounds,
      "Outlier bounds mismatch"
    )
    
    # Determine outlier status using thresholds
    flags <- matrix(
      NA,
      nrow = n,
      ncol = ncol(original)
    )
    
    for (j in seq_len(ncol(original))) {
      
      lower <- expected_bounds$lower[j]
      upper <- expected_bounds$upper[j]
      
      if (!is.na(lower) && !is.na(upper)) {
        
        flags[, j] <-
          original[[j]] < lower |
          original[[j]] > upper
      }
    }
    
    # Row-wise outlier proportions
    valid <- rowSums(!is.na(flags))
    
    ratio <- rowSums(
      flags, na.rm = TRUE
    ) / valid
    
    ratio[valid == 0] <- NA_real_
    
    # Compare with saved scores
    assert_equal(
      fit$scores,
      ratio,
      "Outlier score mismatch"
    )
    
    candidates <- which(
      !is.na(ratio) & ratio > 0
    )
    
    # Check actual deletion counts
    expected_n <- min(
      floor(n * 0.05),
      length(candidates)
    )
    
    stopifnot(
      length(removed) == expected_n
    )
    
    # Reproduce tie-breaking using seed 42
    set.seed(42)
    
    tie_key <- runif(n)
    
    ranked <- candidates[
      order(
        -ratio[candidates],
        tie_key[candidates]
      )
    ]
    
    expected_removed <- head(
      ranked, expected_n
    )
    
    stopifnot(
      setequal(removed, expected_removed)
    )
  }
  
  # M5: Winsorization
  if (method == "M5") {
    
    q <- t(vapply(
      original,
      function(x) {
        
        quantile(
          x,
          c(0.01, 0.99),
          na.rm = TRUE,
          names = FALSE,
          type = 7
        )
      },
      numeric(2)
    ))
    
    colnames(q) <- c("lower", "upper")
    
    expected_bounds <- as.data.frame(q)
    
    assert_equal(
      fit$bounds,
      expected_bounds,
      "Winsorization bounds mismatch"
    )
    
    expected_X <- reference_winsor(
      original,
      expected_bounds
    )
    
    original_matrix <- as.matrix(original)
    
    changed <- !is.na(original_matrix) &
      original_matrix != as.matrix(expected_X)
    
    changed[is.na(changed)] <- FALSE
    
    assert_equal(
      unname(fit$changed),
      unname(changed),
      "Winsorization changed-cell mismatch"
    )
  }
  
  # M6: Isolation Forest
  if (method == "M6") {
    
    stopifnot(
      length(fit$scores) == n,
      all(is.finite(fit$scores)),
      length(removed) == floor(n * 0.05)
    )
    
    set.seed(42)
    
    tie_key <- runif(n)
    
    expected_removed <- head(
      order(-fit$scores, tie_key),
      floor(n * 0.05)
    )
    
    stopifnot(
      setequal(removed, expected_removed)
    )
  }
  
  # No modified cells under M0-M4 or M6
  if (method != "M5") {
    
    stopifnot(
      !any(fit$changed)
    )
  }
  
  return(TRUE)
}



## 4. Validate median imputation, standardization, and class weighting ---------------

audit_model_data <- function(
    original,
    y,
    row_id,
    pipeline,
    evaluation = NULL,
    y_eval = NULL,
    eval_id = NULL) {
  
  fit <- pipeline$treatment
  
  md <- pipeline$model_data
  
  # 1. Extract retained observations
  keep <- !seq_len(nrow(original)) %in%
    fit$removed
  
  expected_X <- original
  
  # 2. Apply Winsorization
  if (fit$method == "M5") {
    
    expected_X <- reference_winsor(
      original,
      fit$bounds
    )
  }
  
  # 3. Retained original observations after deletion
  expected_X <- expected_X[
    keep, , drop = FALSE
  ]
  
  expected_y <- y[keep]
  
  # 4. Check original row identifiers and Y
  stopifnot(
    identical(fit$row_id, row_id[keep]),
    identical(fit$removed_id, row_id[fit$removed]),
    identical(fit$y, expected_y),
    identical(md$y_train, expected_y),
    identical(md$row_id, row_id[keep])
  )
  
  # 5. Directly calculate retained-training medians
  expected_medians <- vapply(
    expected_X,
    median,
    numeric(1),
    na.rm = TRUE
  )
  
  stopifnot(
    all(is.finite(expected_medians))
  )
  
  assert_equal(
    fit$medians,
    expected_medians,
    "Median imputation parameter mismatch"
  )
  
  # 6. Directly perform median imputation
  for (j in names(expected_X)) {
    
    missing <- is.na(expected_X[[j]])
    
    expected_X[[j]][missing] <-
      expected_medians[[j]]
  }
  
  # Validate median imputation results
  assert_equal(
    fit$X,
    expected_X,
    "Imputed Train mismatch"
  )
  
  assert_equal(
    md$X_train,
    expected_X,
    "Model Train mismatch"
  )
  
  # 7. Directly calculate standardization parameters
  center <- colMeans(expected_X)
  
  original_sd <- vapply(
    expected_X,
    sd,
    numeric(1)
  )
  
  scale_value <- original_sd
  
  scale_value[original_sd == 0] <- 1
  
  assert_equal(
    md$scaler$center,
    center,
    "Scaling center mismatch"
  )
  
  assert_equal(
    md$scaler$scale,
    scale_value,
    "Scaling scale mismatch"
  )
  
  assert_equal(
    md$scaler$original_sd,
    original_sd,
    "Original SD mismatch"
  )
  
  stopifnot(
    identical(
      md$scaler$zero_sd,
      names(original_sd)[original_sd == 0]
    )
  )
  
  # 8. Directly calculate standardized values
  expected_scaled <- as.data.frame(
    sweep(
      sweep(
        as.matrix(expected_X),
        2, center, "-"
      ),
      2, scale_value, "/"
    )
  )
  
  assert_equal(
    md$X_train_scaled,
    expected_scaled,
    "Scaled Train mismatch"
  )
  
  # 9. Directly calculate class weights
  n <- length(expected_y)
  
  n0 <- sum(expected_y == 0)
  n1 <- sum(expected_y == 1)
  
  stopifnot(n0 > 0, n1 > 0)
  
  expected_weights <- ifelse(
    expected_y == 0,
    n / (2 * n0),
    n / (2 * n1)
  )
  
  assert_equal(
    md$weights$sample_weights,
    expected_weights,
    "Class weight mismatch"
  )
  
  assert_equal(
    md$weights$class_weights,
    c(
      "0" = n / (2 * n0),
      "1" = n / (2 * n1)
    ),
    "Class-level weight mismatch"
  )
  
  # 10. Validate validation-data processing
  if (!is.null(evaluation)) {
    
    expected_eval <- evaluation
    
    if (fit$method == "M5") {
      
      expected_eval <- reference_winsor(
        expected_eval,
        fit$bounds
      )
    }
    
    # Apply training medians
    for (j in names(expected_eval)) {
      
      missing <- is.na(expected_eval[[j]])
      
      expected_eval[[j]][missing] <-
        expected_medians[[j]]
    }
    
    # Apply training standardization parameters
    expected_eval_scaled <- as.data.frame(
      sweep(
        sweep(
          as.matrix(expected_eval),
          2, center, "-"
        ),
        2, scale_value, "/"
      )
    )
    
    assert_equal(
      md$X_eval,
      expected_eval,
      "Evaluation imputation mismatch"
    )
    
    assert_equal(
      md$X_eval_scaled,
      expected_eval_scaled,
      "Evaluation scaling mismatch"
    )
    
    stopifnot(
      identical(pipeline$eval_idx, eval_id),
      identical(pipeline$y_eval, y_eval),
      nrow(md$X_eval) == nrow(evaluation),
      identical(
        names(md$X_eval),
        names(md$X_train)
      ),
      all(is.finite(
        as.matrix(md$X_eval_scaled)
      ))
    )
    
  } else {
    
    stopifnot(
      is.null(md$X_eval),
      is.null(md$X_eval_scaled),
      is.null(pipeline$y_eval)
    )
  }
  
  # 11. Validate the final data state
  stopifnot(
    nrow(md$X_train) == length(md$y_train),
    
    all(is.finite(as.matrix(md$X_train))),
    
    all(is.finite(
      as.matrix(md$X_train_scaled)
    )),
    
    identical(
      names(md$X_train),
      names(original)
    )
  )
  
  return(TRUE)
}


## 5. Final validation of all primary analysis conditions -----------------------

## 5.1 Define the experiment-object validation function
audit_main_experiment <- function(
    experiment,
    dataset,
    dataset_name,
    split_name) {
  
  # Validate data partitioning
  audit_split(
    experiment,
    dataset,
    split_name
  )
  
  tr <- experiment$train_idx
  va <- experiment$eval_idx
  
  # Validate AlCu groups
  if (
    dataset_name == "AlCu" &&
    !is.null(va)
  ) {
    
    audit_alcu_groups(tr, va)
  }
  
  # Validate existing experiment-object structure
  validate_experiment_set(experiment)
  
  # Re-estimate the filter from original training data
  expected_filter <- fit_common_filter(
    dataset$X[tr, , drop = FALSE],
    missing_cut = 0.30,
    low_info_cut = 0.80
  )
  
  # Compare with the previously saved filter
  assert_equal(
    experiment$filter,
    expected_filter,
    "Common filter mismatch"
  )
  
  keep_vars <- expected_filter$keep
  
  X_train <- dataset$X[
    tr, keep_vars, drop = FALSE
  ]
  
  # Validate feature-filtering results
  stopifnot(
    all(colMeans(is.na(X_train)) < 0.30),
    
    all(vapply(
      X_train,
      function(x) {
        length(unique(na.omit(x))) > 1
      },
      logical(1)
    )),
    
    !anyDuplicated(as.list(X_train))
  )
  
  X_eval <- NULL
  
  if (!is.null(va)) {
    
    X_eval <- dataset$X[
      va, keep_vars, drop = FALSE
    ]
  }
  
  # Iterate over the seven treatment rules
  results <- lapply(
    names(experiment$treatments),
    function(m) {
      
      p <- experiment$treatments[[m]]
      
      error_message <- tryCatch({
        
        audit_outlier_rule(
          X_train,
          p$treatment
        )
        
        audit_model_data(
          original = X_train,
          y = dataset$y[tr],
          row_id = tr,
          pipeline = p,
          evaluation = X_eval,
          y_eval = if (is.null(va)) {
            NULL
          } else {
            dataset$y[va]
          },
          eval_id = va
        )
        
        NA_character_
        
      }, error = function(e) {
        
        conditionMessage(e)
      })
      
      data.frame(
        
        Dataset = dataset_name,
        
        Split = split_name,
        
        Method = m,
        
        Train_before = length(tr),
        
        Train_after =
          nrow(p$model_data$X_train),
        
        Removed =
          length(p$treatment$removed),
        
        Variables =
          ncol(p$model_data$X_train),
        
        Zero_SD =
          length(
            p$model_data$scaler$zero_sd
          ),
        
        Normal =
          sum(p$model_data$y_train == 0),
        
        Defect =
          sum(p$model_data$y_train == 1),
        
        Status = ifelse(
          is.na(error_message),
          "PASS", "FAIL"
        ),
        
        Error = error_message
      )
    }
  )
  
  do.call(rbind, results)
}


## 5.2 Repeat validation for all files
main_audit_list <- vector(
  "list",
  nrow(experiment_registry)
)

for (i in seq_len(nrow(experiment_registry))) {
  
  info <- experiment_registry[i, ]
  
  message(
    "Main audit: ",
    info$Dataset, " / ",
    info$Split
  )
  
  main_audit_list[[i]] <- tryCatch({
    
    experiment <- readRDS(info$File)
    
    audit_main_experiment(
      experiment = experiment,
      dataset = dataset_registry[[info$Dataset]],
      dataset_name = info$Dataset,
      split_name = info$Split
    )
    
  }, error = function(e) {
    
    # Record validation failures of the experiment object itself
    data.frame(
      Dataset = info$Dataset,
      Split = info$Split,
      Method = paste0("M", 0:6),
      Train_before = NA_integer_,
      Train_after = NA_integer_,
      Removed = NA_integer_,
      Variables = NA_integer_,
      Zero_SD = NA_integer_,
      Normal = NA_integer_,
      Defect = NA_integer_,
      Status = "FAIL",
      Error = conditionMessage(e)
    )
  })
}

main_audit <- do.call(
  rbind,
  main_audit_list
)


## 5.3 Inspect validation results
# Total number of validated conditions
nrow(main_audit)

# Success and failure counts
table(main_audit$Status)

# Validation results by dataset
table(
  main_audit$Dataset,
  main_audit$Status
)

# Failed conditions
subset(
  main_audit,
  Status == "FAIL"
)



## 6. Validate all random deletion controls -------------------------

## 6.1 Define the random deletion validation function
audit_random_experiment <- function(
    experiment,
    dataset,
    dataset_name,
    split_name) {
  
  results <- list()
  
  k <- 1
  
  tr <- experiment$train_idx
  va <- experiment$eval_idx
  
  keep_vars <- experiment$filter$keep
  
  X_train <- dataset$X[
    tr, keep_vars, drop = FALSE
  ]
  
  X_eval <- NULL
  
  if (!is.null(va)) {
    
    X_eval <- dataset$X[
      va, keep_vars, drop = FALSE
    ]
  }
  
  # Iterate by matched deletion-count control
  for (control in names(
    experiment$random_plans
  )) {
    
    message(
      dataset_name, " / ",
      split_name, " / ",
      control
    )
    
    mapping <- subset(
      experiment$random_mapping,
      Control == control
    )
    
    # Representative rule sharing the same control
    method <- mapping$Method[1]
    
    expected_n <- mapping$Removed_N[1]
    
    stopifnot(
      length(unique(mapping$Removed_N)) == 1
    )
    
    # Validate 100 replications
    for (b in seq_len(experiment$B)) {
      
      planned <- experiment$random_plans[[control]][[b]]
      
      result <- tryCatch({
        
        # Execute the actual random deletion pipeline
        p <- get_random_control(
          
          experiment = experiment,
          
          data = dataset$X,
          
          y = dataset$y,
          
          method = method,
          
          repetition = b
        )
        
        # Verify deletion counts and deleted rows
        stopifnot(
          length(p$treatment$removed) ==
            expected_n,
          
          setequal(
            p$treatment$removed,
            planned
          ),
          
          !anyDuplicated(planned),
          
          identical(
            p$treatment$removed_id,
            tr[planned]
          ),
          
          identical(p$train_idx, tr),
          
          identical(p$eval_idx, va),
          
          !any(p$treatment$changed),
          
          identical(
            p$filter$keep,
            keep_vars
          )
        )
        
        # Independently validate subsequent preprocessing
        audit_model_data(
          
          original = X_train,
          
          y = dataset$y[tr],
          
          row_id = tr,
          
          pipeline = p,
          
          evaluation = X_eval,
          
          y_eval = if (is.null(va)) {
            NULL
          } else {
            dataset$y[va]
          },
          
          eval_id = va
        )
        
        data.frame(
          
          Dataset = dataset_name,
          
          Split = split_name,
          
          Control = control,
          
          Repetition = b,
          
          Removed = expected_n,
          
          Retained = nrow(p$treatment$X),
          
          Zero_SD = length(
            p$model_data$scaler$zero_sd
          ),
          
          Normal = sum(p$treatment$y == 0),
          
          Defect = sum(p$treatment$y == 1),
          
          Status = "PASS",
          
          Error = NA_character_
        )
        
      }, error = function(e) {
        
        data.frame(
          Dataset = dataset_name,
          Split = split_name,
          Control = control,
          Repetition = b,
          Removed = expected_n,
          Retained = NA_integer_,
          Zero_SD = NA_integer_,
          Normal = NA_integer_,
          Defect = NA_integer_,
          Status = "FAIL",
          Error = conditionMessage(e)
        )
      })
      
      results[[k]] <- result
      
      k <- k + 1
    }
  }
  
  do.call(rbind, results)
}


## 6.2 Execute all random deletion controls
random_audit_list <- vector(
  "list",
  nrow(experiment_registry)
)

for (i in seq_len(nrow(experiment_registry))) {
  
  info <- experiment_registry[i, ]
  
  experiment <- readRDS(info$File)
  
  random_audit_list[[i]] <-
    audit_random_experiment(
      
      experiment = experiment,
      
      dataset =
        dataset_registry[[info$Dataset]],
      
      dataset_name = info$Dataset,
      
      split_name = info$Split
    )
  
  rm(experiment)
  
  gc()
}

random_audit <- do.call(
  rbind,
  random_audit_list
)


## 6.3 Inspect validation results
# Actual number of validated random deletion conditions
nrow(random_audit)

# Success and failure counts
table(random_audit$Status)

# Validation results by dataset
table(
  random_audit$Dataset,
  random_audit$Status
)

# Failed conditions
subset(
  random_audit,
  Status == "FAIL"
)


## 7. Validate prevention of data leakage --------------------------

## 7.1 Define the evaluation-data perturbation function
audit_no_leakage <- function(
    data,
    y,
    train_idx,
    eval_idx,
    method) {
  
  stopifnot(
    length(intersect(
      train_idx, eval_idx
    )) == 0
  )
  
  # 1. Execute the pipeline using original data
  original_fit <- fit_preprocessing_pipeline(
    
    data = data,
    y = y,
    
    train_idx = train_idx,
    
    eval_idx = eval_idx,
    
    method = method,
    
    filter_fit = NULL,
    
    rate = 0.05,
    seed = 42
  )
  
  # 2. Create a copy for validation
  modified_data <- data
  modified_y <- y
  
  
  # 3. Artificially perturb validation predictors
  for (j in seq_len(ncol(modified_data))) {
    
    if (is.integer(modified_data[[j]])) {
      
      modified_data[eval_idx, j] <- 0L
      
    } else if (is.numeric(modified_data[[j]])) {
      
      modified_data[eval_idx, j] <- 0
      
    }
  }
  
  
  # Set some validation measurements to NA
  na_idx <- eval_idx[
    seq(1, length(eval_idx), by = 2)
  ]
  
  if (is.integer(modified_data[[1]])) {
    
    modified_data[na_idx, 1] <- NA_integer_
    
  } else {
    
    modified_data[na_idx, 1] <- NA_real_
  }
  
  
  # 4. Reverse validation labels
  if (is.integer(modified_y)) {
    
    modified_y[eval_idx] <-
      1L - modified_y[eval_idx]
    
  } else {
    
    modified_y[eval_idx] <-
      1 - modified_y[eval_idx]
  }
  
  
  # 5. Verify that training data themselves are unchanged
  stopifnot(
    
    identical(
      data[train_idx, , drop = FALSE],
      modified_data[
        train_idx, ,
        drop = FALSE
      ]
    ),
    
    identical(
      y[train_idx],
      modified_y[train_idx]
    )
  )
  # 6. Rerun using perturbed evaluation data
  modified_fit <- fit_preprocessing_pipeline(
    
    data = modified_data,
    
    y = modified_y,
    
    train_idx = train_idx,
    
    eval_idx = eval_idx,
    
    method = method,
    
    filter_fit = NULL,
    
    rate = 0.05,
    seed = 42
  )
  
  # 7. Compare common feature filters
  assert_equal(
    original_fit$filter,
    modified_fit$filter,
    "Leakage detected: filter"
  )
  
  # 8. Compare outlier treatment results
  assert_equal(
    original_fit$treatment,
    modified_fit$treatment,
    "Leakage detected: treatment"
  )
  
  # 9. Compare training preprocessing results and parameters
  fields <- c(
    "X_train",
    "X_train_scaled",
    "y_train",
    "row_id",
    "scaler",
    "weights"
  )
  
  for (field in fields) {
    
    assert_equal(
      original_fit$model_data[[field]],
      modified_fit$model_data[[field]],
      paste("Leakage detected:", field)
    )
  }
  
  # 10. Verify that evaluation labels are correctly propagated
  stopifnot(
    identical(
      modified_fit$y_eval,
      modified_y[eval_idx]
    )
  )
  
  return(TRUE)
}


## Apply to all folds
leakage_results <- list()

k <- 1

for (dataset_name in c("AlCu", "SECOM")) {
  
  dataset <- dataset_registry[[dataset_name]]
  
  for (i in 1:5) {
    
    fold <- dataset$folds[[i]]
    
    for (m in paste0("M", 0:6)) {
      
      error_message <- tryCatch({
        
        audit_no_leakage(
          
          data = dataset$X,
          
          y = dataset$y,
          
          train_idx = fold$train,
          
          eval_idx = fold$validation,
          
          method = m
        )
        
        NA_character_
        
      }, error = function(e) {
        
        conditionMessage(e)
      })
      
      leakage_results[[k]] <- data.frame(
        
        Dataset = dataset_name,
        
        Fold = i,
        
        Method = m,
        
        Status = ifelse(
          is.na(error_message),
          "PASS", "FAIL"
        ),
        
        Error = error_message
      )
      
      k <- k + 1
    }
  }
}

leakage_audit <- do.call(
  rbind,
  leakage_results
)

table(leakage_audit$Status)

subset(
  leakage_audit,
  Status == "FAIL"
)




## 8. Validate analysis reproducibility ------------------------------------

## 8.1 Compare saved results with rerun results
audit_reproducibility <- function(
    experiment, dataset) {
  
  # Rerun the complete experiment using saved settings
  rebuilt <- build_experiment_set(
    
    data = dataset$X,
    
    y = dataset$y,
    
    train_idx = experiment$train_idx,
    
    eval_idx = experiment$eval_idx,
    
    filter_fit = NULL,
    
    B = experiment$B,
    
    rate = experiment$rate,
    
    seed = experiment$seed
  )
  
  # Common filter
  assert_equal(
    experiment$filter,
    rebuilt$filter,
    "Reproducibility: filter"
  )
  
  # Results for each of the seven treatment rules
  for (m in names(experiment$treatments)) {
    
    assert_equal(
      experiment$treatments[[m]],
      rebuilt$treatments[[m]],
      paste("Reproducibility:", m)
    )
  }
  
  # Random deletion controls
  stopifnot(
    identical(
      experiment$random_plans,
      rebuilt$random_plans
    ),
    
    identical(
      experiment$random_mapping,
      rebuilt$random_mapping
    )
  )
  
  return(TRUE)
}


## 8.2 Validate reproducibility of the 12 experiment objects
reproducibility_list <- vector(
  "list",
  nrow(experiment_registry)
)

for (i in seq_len(nrow(experiment_registry))) {
  
  info <- experiment_registry[i, ]
  
  experiment <- readRDS(info$File)
  
  error_message <- tryCatch({
    
    audit_reproducibility(
      experiment,
      dataset_registry[[info$Dataset]]
    )
    
    NA_character_
    
  }, error = function(e) {
    
    conditionMessage(e)
  })
  
  reproducibility_list[[i]] <- data.frame(
    
    Dataset = info$Dataset,
    
    Split = info$Split,
    
    Status = ifelse(
      is.na(error_message),
      "PASS", "FAIL"
    ),
    
    Error = error_message
  )
}

reproducibility_audit <- do.call(
  rbind,
  reproducibility_list
)

table(reproducibility_audit$Status)

subset(
  reproducibility_audit,
  Status == "FAIL"
)


## 9. Validate edge cases and failure conditions ------------------------------

## 9.1 Identify constant features after outlier treatment
# Constant features arising in primary analysis conditions
main_zero_sd <- subset(
  main_audit,
  Zero_SD > 0
)

main_zero_sd

# Constant features arising after random deletion
random_zero_sd <- subset(
  random_audit,
  Zero_SD > 0
)

random_zero_sd

# Inspect constant features
zero_sd_variables <- list()

k <- 1

for (i in seq_len(nrow(experiment_registry))) {
  
  info <- experiment_registry[i, ]
  
  experiment <- readRDS(info$File)
  
  for (m in names(experiment$treatments)) {
    
    vars <- experiment$treatments[[m]]$model_data$scaler$zero_sd
    
    if (length(vars) > 0) {
      
      zero_sd_variables[[k]] <- data.frame(
        Dataset = info$Dataset,
        Split = info$Split,
        Method = m,
        Variable = vars
      )
      
      k <- k + 1
    }
  }
}

zero_sd_result <- if (
  length(zero_sd_variables) > 0
) {
  
  do.call(rbind, zero_sd_variables)
  
} else {
  
  data.frame(
    Dataset = character(0),
    Split = character(0),
    Method = character(0),
    Variable = character(0)
  )
}

zero_sd_result


## 9.2 Check for insufficient retained defective observations
# Summarize retained defective observations by primary analysis condition
summary(main_audit$Defect)

# Summarize retained defective observations by random deletion condition
summary(random_audit$Defect)

# Sort primary analysis conditions by increasing defective sample count
head(
  main_audit[
    order(main_audit$Defect), ],
  10
)

# Sort random deletion conditions by increasing defective sample count
head(
  random_audit[
    order(random_audit$Defect), ],
  10
)

## 9.3 Test synthetic edge cases
expect_error <- function(expr) {
  
  result <- tryCatch({
    
    force(expr)
    
    FALSE
    
  }, error = function(e) {
    
    TRUE
  })
  
  return(result)
}

# (1) Case 1: feature with all values missing
example_missing <- data.frame(
  X1 = c(1, 2, 3),
  X2 = c(NA_real_, NA_real_, NA_real_)
)

test_missing <- expect_error(
  fit_median_imputer(example_missing)
)

test_missing
    ## TRUE indicates a successful check.

# (2) Case 2: loss of an outcome class
test_single_class <- expect_error(
  fit_class_weights(
    c(0, 0, 0, 0)
  )
)

test_single_class
    ## TRUE indicates a successful check.

# (3) Case 3: constant feature after outlier treatment
example_constant <- data.frame(
  X1 = c(10, 10, 10, 10),
  X2 = c(1, 2, 3, 4)
)

example_scaler <- fit_scaler(
  example_constant
)

example_scaled <- apply_scaler(
  example_constant,
  example_scaler
)

test_constant <-
  example_scaler$scale["X1"] == 1 &&
  all(example_scaled$X1 == 0)

test_constant

# (4) Case 4: data without outlier candidates
example_flags <- matrix(
  FALSE,
  nrow = 100,
  ncol = 5
)

example_selection <- select_outlier_rows(
  example_flags,
  rate = 0.05,
  seed = 42
)

test_no_candidates <-
  length(example_selection$removed) == 0

test_no_candidates

## Summary of edge-case validation results
exception_audit <- data.frame(
  
  Test = c(
    "All-missing variable",
    "Single class",
    "Zero SD",
    "No outlier candidates"
  ),
  
  Status = ifelse(
    c(
      test_missing,
      test_single_class,
      test_constant,
      test_no_candidates
    ),
    "PASS",
    "FAIL"
  )
)

exception_audit


## 10. Consolidate and save final validation results -----------------------------

## 10.1 Check actual number of random deletion validation targets
expected_random_n <- 0

for (file in experiment_registry$File) {
  
  experiment <- readRDS(file)
  
  expected_random_n <-
    expected_random_n +
    sum(lengths(experiment$random_plans))
}

expected_random_n


## 10.2 Create the validation summary table
make_audit_summary <- function(
    name, result, expected) {
  
  actual <- nrow(result)
  
  passed <- sum(result$Status == "PASS",
                na.rm = TRUE)
  
  failed <- sum(result$Status == "FAIL",
                na.rm = TRUE)
  
  data.frame(
    
    Validation = name,
    
    Expected = expected,
    
    Actual = actual,
    
    PASS = passed,
    
    FAIL = failed,
    
    Final_status = ifelse(
      
      actual == expected &&
        passed == expected &&
        failed == 0,
      
      "PASS",
      
      "FAIL"
    )
  )
}

final_audit <- rbind(
  
  make_audit_summary(
    "Main conditions",
    main_audit,
    84
  ),
  
  make_audit_summary(
    "Random controls",
    random_audit,
    expected_random_n
  ),
  
  make_audit_summary(
    "Leakage prevention",
    leakage_audit,
    70
  ),
  
  make_audit_summary(
    "Reproducibility",
    reproducibility_audit,
    12
  ),
  
  make_audit_summary(
    "Exception handling",
    exception_audit,
    4
  )
)

final_audit



# 10.3 Save result files
audit_dir <- file.path(
  pipeline_dir,
  "Final_validation"
)

dir.create(
  audit_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

# Primary analysis condition validation
write.csv(
  main_audit,
  file.path(audit_dir, "01_main_audit.csv"),
  row.names = FALSE
)

# Random deletion validation
write.csv(
  random_audit,
  file.path(audit_dir, "02_random_audit.csv"),
  row.names = FALSE
)

# Data leakage validation
write.csv(
  leakage_audit,
  file.path(audit_dir, "03_leakage_audit.csv"),
  row.names = FALSE
)

# Reproducibility validation
write.csv(
  reproducibility_audit,
  file.path(
    audit_dir,
    "04_reproducibility_audit.csv"
  ),
  row.names = FALSE
)

# Edge-case validation
write.csv(
  exception_audit,
  file.path(
    audit_dir,
    "05_exception_audit.csv"
  ),
  row.names = FALSE
)

# List of constant features after treatment
write.csv(
  zero_sd_result,
  file.path(
    audit_dir,
    "06_zero_sd_variables.csv"
  ),
  row.names = FALSE
)

# Final validation summary table
write.csv(
  final_audit,
  file.path(
    audit_dir,
    "07_final_audit_summary.csv"
  ),
  row.names = FALSE
)

# Save the complete validation result object
saveRDS(
  list(
    main = main_audit,
    random = random_audit,
    leakage = leakage_audit,
    reproducibility = reproducibility_audit,
    exception = exception_audit,
    zero_sd = zero_sd_result,
    summary = final_audit
  ),
  file.path(
    audit_dir,
    "A-3.8_final_validation.rds"
  )
)

# Record the R execution environment
capture.output(
  sessionInfo(),
  file = file.path(
    audit_dir,
    "A-3.8_sessionInfo.txt"
  )
)


## 10.4 Check final completion criteria
# Results of all validation checks
final_audit

# Final completion status
stopifnot(
  all(final_audit$Final_status == "PASS")
)

cat(
  "A-3.8 Final preprocessing pipeline validation completed\n"
)



final_audit




