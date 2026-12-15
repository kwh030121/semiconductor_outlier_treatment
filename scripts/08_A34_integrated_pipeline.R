# Replication package: run via run_all.R or source in the same initialized R session.
# QC_ROOT is the project directory; no machine-specific absolute path is required.
setwd(file.path(QC_ROOT, "Input_data", "preprocessed_data"))

## 1. Check required functions from earlier scripts -------------------
required_functions <- c(
  "fit_common_filter",
  "apply_common_filter",
  
  "fit_median_imputer",
  "apply_median_imputer",
  
  "fit_outlier_treatment",
  "apply_outlier_treatment",
  
  "fit_scaler",
  "apply_scaler",
  
  "fit_class_weights",
  "prepare_model_data",
  
  "validate_train_treatment",
  "validate_evaluation_treatment",
  "validate_scaling",
  "validate_class_weights"
)

# Check whether functions exist
function_check <- sapply(
  required_functions,
  function(x) {
    exists(x, mode = "function")
  }
)

function_check

# Identify missing functions
names(function_check)[!function_check]

stopifnot(all(function_check))


## 2. Integrated preprocessing function ----------------------------

## 2-1. Define the integrated preprocessing function
fit_preprocessing_pipeline <- function(
    data,
    y,
    train_idx,
    eval_idx = NULL,
    method,
    filter_fit = NULL,
    rate = 0.05,
    seed = 42) {
  
  # 1. Validate input data
  stopifnot(
    nrow(data) == length(y),
    
    length(train_idx) > 1,
    
    all(train_idx %in%
          seq_len(nrow(data))),
    
    !anyDuplicated(train_idx)
  )
  
  if (!is.null(eval_idx)) {
    
    stopifnot(
      length(eval_idx) > 0,
      
      all(eval_idx %in%
            seq_len(nrow(data))),
      
      !anyDuplicated(eval_idx),
      
      length(intersect(
        train_idx, eval_idx
      )) == 0
    )
  }
  
  # 2. Extract original training data
  X_train_raw <- data[
    train_idx, ,
    drop = FALSE
  ]
  
  y_train <- y[train_idx]
  
  # 3. Estimate common feature-filtering criteria
  if (is.null(filter_fit)) {
    
    filter_fit <- fit_common_filter(
      X_train_raw,
      missing_cut = 0.30,
      low_info_cut = 0.80
    )
  }
  
  # 4. Filter training features
  X_train <- apply_common_filter(
    X_train_raw,
    filter_fit
  )
  
  # 5. Filter evaluation features
  X_eval <- NULL
  
  if (!is.null(eval_idx)) {
    
    X_eval <- apply_common_filter(
      data[eval_idx, , drop = FALSE],
      filter_fit
    )
  }
  
  # 6. Apply outlier treatment and median imputation
  treatment_fit <- fit_outlier_treatment(
    data = X_train,
    y = y_train,
    method = method,
    row_id = train_idx,
    rate = rate,
    seed = seed
  )
  
  # 7. Apply standardization and class weighting
  model_data <- prepare_model_data(
    treatment_fit,
    evaluation_data = X_eval
  )
  
  # 8. Evaluation labels
  y_eval <- NULL
  
  if (!is.null(eval_idx)) {
    y_eval <- y[eval_idx]
  }
  
  # 9. Return results
  return(list(
    
    method = method,
    
    train_idx = train_idx,
    eval_idx = eval_idx,
    
    y_eval = y_eval,
    
    filter = filter_fit,
    
    treatment = treatment_fit,
    
    model_data = model_data,
    
    rate = rate,
    seed = seed
  ))
}


## 2-2. Apply to the data

## AlCu Fold1 
A_F1_M2_pipeline <-
  fit_preprocessing_pipeline(
    
    data = AlCu_X,
    
    y = AlCu_Y,
    
    train_idx =
      A_folds[[1]]$train,
    
    eval_idx =
      A_folds[[1]]$validation,
    
    method = "M2",
    
    filter_fit =
      A_fold_filters[[1]]
  )

# Training data before standardization
dim(
  A_F1_M2_pipeline$model_data$X_train
)

# Training data after standardization
dim(
  A_F1_M2_pipeline$model_data$X_train_scaled
)

# Validation data after standardization
dim(
  A_F1_M2_pipeline$model_data$X_eval_scaled
)

# Original row identifiers of deleted observations
head(
  A_F1_M2_pipeline$treatment$removed_id
)

# Class weights
A_F1_M2_pipeline$model_data$weights$class_weights



## 3. Generate size-matched random deletion controls ---------------------------

make_random_removal_plan <- function(
    n,
    n_remove,
    B = 100,
    seed = 42) {
  
  stopifnot(
    n > 1,
    n_remove >= 0,
    n_remove < n,
    n_remove == floor(n_remove),
    B >= 1,
    B == floor(B)
  )
  
  # Set the random seed
  set.seed(seed)
  
  # Generate B random deletion samples
  result <- lapply(
    seq_len(B),
    function(b) {
      
      sort(sample.int(
        n = n,
        size = n_remove,
        replace = FALSE
      ))
    }
  )
  
  names(result) <- paste0(
    "Random_", seq_len(B)
  )
  
  return(result)
}


## 4. Implement preprocessing after random deletion --------------------

## 4-1. Define the random deletion treatment function
fit_random_treatment <- function(
    data,
    y,
    removed,
    row_id = seq_len(nrow(data))) {
  
  # Validate inputs
  stopifnot(
    nrow(data) == length(y),
    
    nrow(data) == length(row_id),
    
    !anyDuplicated(row_id),
    
    !anyDuplicated(removed),
    
    all(removed %in%
          seq_len(nrow(data)))
  )
  
  # 1. Identify retained observations
  keep <- !seq_len(nrow(data)) %in%
    removed
  
  # 2. Apply random deletion
  retained_X <- data[
    keep, ,
    drop = FALSE
  ]
  
  retained_y <- y[keep]
  
  # Check that both classes remain present
  stopifnot(
    setequal(
      unique(retained_y),
      c(0, 1)
    )
  )
  
  # 3. Estimate medians from retained training data
  medians <- fit_median_imputer(
    retained_X
  )
  
  # 4. Perform median imputation
  final_X <- apply_median_imputer(
    retained_X,
    medians
  )
  
  # 5. Return results using the same structure
  # as the existing outlier treatment object.
  return(list(
    
    method = "Random",
    
    X = final_X,
    y = retained_y,
    
    row_id = row_id[keep],
    
    removed = removed,
    removed_id = row_id[removed],
    
    bounds = NULL,
    medians = medians,
    
    scores = NULL,
    
    changed = matrix(
      FALSE,
      nrow = nrow(data),
      ncol = ncol(data),
      dimnames = list(
        NULL, names(data)
      )
    ),
    
    original_n = nrow(data)
  ))
}

## 4-2. Random deletion pipeline
fit_random_pipeline <- function(
    data,
    y,
    reference_fit,
    removed) {
  
  # Partition indices of the reference outlier treatment
  train_idx <- reference_fit$train_idx
  eval_idx <- reference_fit$eval_idx
  
  # Identical common feature list
  filter_fit <- reference_fit$filter
  
  # Verify that the deletion count matches the actual deletion count
  stopifnot(
    length(removed) ==
      length(
        reference_fit$treatment$removed
      )
  )
  
  # Filter training features
  X_train <- apply_common_filter(
    data[train_idx, , drop = FALSE],
    filter_fit
  )
  
  # Filter evaluation features
  X_eval <- NULL
  
  if (!is.null(eval_idx)) {
    
    X_eval <- apply_common_filter(
      data[eval_idx, , drop = FALSE],
      filter_fit
    )
  }
  
  # Apply random deletion and median imputation
  treatment_fit <- fit_random_treatment(
    data = X_train,
    y = y[train_idx],
    removed = removed,
    row_id = train_idx
  )
  
  # Apply standardization and weighting
  model_data <- prepare_model_data(
    treatment_fit,
    evaluation_data = X_eval
  )
  
  return(list(
    
    method = "Random",
    
    reference_method =
      reference_fit$method,
    
    train_idx = train_idx,
    eval_idx = eval_idx,
    
    y_eval = reference_fit$y_eval,
    
    filter = filter_fit,
    
    treatment = treatment_fit,
    
    model_data = model_data
  ))
}


## 4-3. Application example
# Actual IQR 1.5 deletion count
n_remove <- length(
  A_F1_M2_pipeline$treatment$removed
)

# Generate 100 random deletion plans
A_F1_random_plan <-
  make_random_removal_plan(
    
    n = length(
      A_F1_M2_pipeline$train_idx
    ),
    
    n_remove = n_remove,
    
    B = 100,
    
    seed = 42
  )

# Implement the first random deletion control
A_F1_random1 <- fit_random_pipeline(
  
  data = AlCu_X,
  
  y = AlCu_Y,
  
  reference_fit =
    A_F1_M2_pipeline,
  
  removed =
    A_F1_random_plan[[1]]
)


## 4-4. Compare data structures across the two conditions
# IQR 1.5
dim(
  A_F1_M2_pipeline$model_data$X_train
)

# Random deletion
dim(
  A_F1_random1$model_data$X_train
)

# Compare deletion counts
length(
  A_F1_M2_pipeline$treatment$removed
)

length(
  A_F1_random1$treatment$removed
)




## 5. Construct the seven treatment rules and random controls jointly --------------------

## 5-1. Construct seven rules within the same training partition
build_experiment_set <- function(
    data,
    y,
    train_idx,
    eval_idx = NULL,
    filter_fit = NULL,
    B = 100,
    rate = 0.05,
    seed = 42) {
  
  # 1. Apply common feature filtering
  if (is.null(filter_fit)) {
    
    filter_fit <- fit_common_filter(
      data[train_idx, , drop = FALSE],
      missing_cut = 0.30,
      low_info_cut = 0.80
    )
  }
  
  # 2. Seven outlier treatment rules
  methods <- paste0("M", 0:6)
  
  treatments <- lapply(
    methods,
    function(m) {
      
      fit_preprocessing_pipeline(
        
        data = data,
        y = y,
        
        train_idx = train_idx,
        eval_idx = eval_idx,
        
        method = m,
        
        filter_fit = filter_fit,
        
        rate = rate,
        seed = seed
      )
    }
  )
  
  names(treatments) <- methods
  
  # 3. Extract row-deletion rules only
  removal_methods <- c(
    "M1", "M2", "M3", "M4", "M6"
  )
  
  # 4. Inspect actual deletion counts
  removal_counts <- sapply(
    treatments[removal_methods],
    function(fit) {
      
      length(
        fit$treatment$removed
      )
    }
  )
  
  # 5. Consolidate identical deletion counts
  unique_counts <- sort(
    unique(removal_counts)
  )
  
  # Exclude conditions with zero actual deletions
  unique_counts <- unique_counts[
    unique_counts > 0
  ]
  
  # 6. Generate random deletion plans by deletion count
  random_plans <- lapply(
    unique_counts,
    function(n_remove) {
      
      make_random_removal_plan(
        
        n = length(train_idx),
        
        n_remove = n_remove,
        
        B = B,
        
        seed = seed + n_remove
      )
    }
  )
  
  names(random_plans) <- paste0(
    "Random_", unique_counts
  )
  
  # 7. Match treatment rules to their controls
  random_mapping <- data.frame(
    
    Method = removal_methods,
    
    Removed_N =
      as.integer(removal_counts),
    
    Control = ifelse(
      removal_counts > 0,
      paste0(
        "Random_", removal_counts
      ),
      NA_character_
    )
  )
  
  return(list(
    
    train_idx = train_idx,
    eval_idx = eval_idx,
    
    filter = filter_fit,
    
    treatments = treatments,
    
    random_plans = random_plans,
    
    random_mapping = random_mapping,
    
    B = B,
    rate = rate,
    seed = seed
  ))
}


## 5-2. Apply to AlCu fold 1
A_F1_experiment <- build_experiment_set(
  
  data = AlCu_X,
  y = AlCu_Y,
  
  train_idx =
    A_folds[[1]]$train,
  
  eval_idx =
    A_folds[[1]]$validation,
  
  filter_fit =
    A_fold_filters[[1]],
  
  B = 100,
  rate = 0.05,
  seed = 42
)


## 5-3. Apply to SECOM fold 1
S_F1_experiment <- build_experiment_set(
  
  data = SECOM_X,
  y = SECOM_Y,
  
  train_idx =
    S_folds[[1]]$train,
  
  eval_idx =
    S_folds[[1]]$validation,
  
  filter_fit =
    S_fold_filters[[1]],
  
  B = 100,
  rate = 0.05,
  seed = 42
)


## 5-4. Inspect results
# Treatment rules
names(A_F1_experiment$treatments)

names(S_F1_experiment$treatments)

# Mapping of treatment rules to random deletion controls
A_F1_experiment$random_mapping

S_F1_experiment$random_mapping

# List of generated controls
names(A_F1_experiment$random_plans)

names(S_F1_experiment$random_plans)




## 6. Implement the 100 random deletion control replications ----------------

## 6-1. Retrieve the random control for a specified rule
get_random_control <- function(
    experiment,
    data,
    y,
    method,
    repetition = 1) {
  
  # Identify the corresponding control
  mapping <- experiment$random_mapping
  
  row <- mapping[
    mapping$Method == method, ,
    drop = FALSE
  ]
  
  stopifnot(
    nrow(row) == 1,
    !is.na(row$Control),
    repetition >= 1,
    repetition <= experiment$B,
    repetition == floor(repetition)
  )
  
  control_name <- row$Control
  
  # Deletion targets for the current replication
  removed <- experiment$random_plans[[control_name]][[repetition]]
  
  # Reference outlier treatment results
  reference_fit <- experiment$treatments[[method]]
  
  # Execute the random deletion pipeline
  return(
    fit_random_pipeline(
      
      data = data,
      y = y,
      
      reference_fit = reference_fit,
      
      removed = removed
    )
  )
}


## 6-2. Application example
# Control matched to M2 in AlCu fold 1
# Tenth random deletion replication

A_F1_random10 <- get_random_control(
  
  experiment = A_F1_experiment,
  
  data = AlCu_X,
  y = AlCu_Y,
  
  method = "M2",
  
  repetition = 10
)

dim(
  A_F1_random10$model_data$X_train
)

length(
  A_F1_random10$treatment$removed
)




## 7. Integrated pipeline for all folds and full training data --------------------

## 7-1. Define the fold-level execution and saving function
build_cv_experiments <- function(
    data,
    y,
    folds,
    filters,
    dataset_name,
    B = 100,
    rate = 0.05,
    seed = 42,
    output_dir = "Pipeline") {
  
  dir.create(
    output_dir,
    recursive = TRUE,
    showWarnings = FALSE
  )
  
  stopifnot(
    length(folds) == length(filters)
  )
  
  results <- vector(
    "list",
    length(folds)
  )
  
  for (i in seq_along(folds)) {
    
    message(
      dataset_name,
      " : Fold ", i,
      " execution"
    )
    
    result <- tryCatch({
      
      # Integrated preprocessing by fold
      experiment <- build_experiment_set(
        
        data = data,
        y = y,
        
        train_idx =
          folds[[i]]$train,
        
        eval_idx =
          folds[[i]]$validation,
        
        filter_fit =
          filters[[i]],
        
        B = B,
        rate = rate,
        seed = seed
      )
      
      # Output path
      file_path <- file.path(
        
        output_dir,
        
        paste0(
          dataset_name,
          "_Fold_",
          i,
          "_experiment.rds"
        )
      )
      
      # Save the experiment object
      saveRDS(
        experiment,
        file_path
      )
      
      data.frame(
        
        Dataset = dataset_name,
        
        Fold = i,
        
        Methods = length(
          experiment$treatments
        ),
        
        Random_groups = length(
          experiment$random_plans
        ),
        
        Random_plans = sum(
          lengths(
            experiment$random_plans
          )
        ),
        
        File = file_path,
        
        Status = "PASS",
        
        Error = NA_character_
      )
      
    }, error = function(e) {
      
      data.frame(
        
        Dataset = dataset_name,
        
        Fold = i,
        
        Methods = NA_integer_,
        
        Random_groups = NA_integer_,
        
        Random_plans = NA_integer_,
        
        File = NA_character_,
        
        Status = "FAIL",
        
        Error = conditionMessage(e)
      )
    })
    
    results[[i]] <- result
  }
  
  return(do.call(rbind, results))
}


## 7-2. Apply to all AlCu folds
A_pipeline_result <- build_cv_experiments(
  
  data = AlCu_X,
  
  y = AlCu_Y,
  
  folds = A_folds,
  
  filters = A_fold_filters,
  
  dataset_name = "AlCu",
  
  B = 100
)

A_pipeline_result


## 7-3. Apply to all SECOM folds
S_pipeline_result <- build_cv_experiments(
  
  data = SECOM_X,
  
  y = SECOM_Y,
  
  folds = S_folds,
  
  filters = S_fold_filters,
  
  dataset_name = "SECOM",
  
  B = 100
)

S_pipeline_result


## 7-4. Inspect overall execution status
pipeline_result <- rbind(
  A_pipeline_result,
  S_pipeline_result
)

# Execution status
table(pipeline_result$Status)

# Identify failed folds
subset(
  pipeline_result,
  Status == "FAIL"
)



## 8. Configure experiments for full training data ---------------------

## 8-1. AlCu
A_full_experiment <- build_experiment_set(
  
  data = AlCu_X,
  y = AlCu_Y,
  
  train_idx = AlCu_split$train,
  
  eval_idx = NULL,
  
  filter_fit = A_filter,
  
  B = 100,
  
  rate = 0.05,
  
  seed = 42
)

## 8-2. SECOM
S_full_experiment <- build_experiment_set(
  
  data = SECOM_X,
  y = SECOM_Y,
  
  train_idx = SECOM_split$train,
  
  eval_idx = NULL,
  
  filter_fit = S_filter,
  
  B = 100,
  
  rate = 0.05,
  
  seed = 42
)


## Save results
saveRDS(
  A_full_experiment,
  "Pipeline/AlCu_full_experiment.rds"
)

saveRDS(
  S_full_experiment,
  "Pipeline/SECOM_full_experiment.rds"
)
















## Validation

## 1. Validate matched deletion counts and random deletion ---------------
validate_experiment_set <- function(
    experiment) {
  
  treatments <- experiment$treatments
  
  # 1. Check all seven treatment rules
  stopifnot(
    identical(
      names(treatments),
      paste0("M", 0:6)
    )
  )
  
  # 2. Check the common feature set
  for (fit in treatments) {
    
    stopifnot(
      
      identical(
        names(fit$model_data$X_train),
        experiment$filter$keep
      ),
      
      identical(
        fit$train_idx,
        experiment$train_idx
      ),
      
      identical(
        fit$eval_idx,
        experiment$eval_idx
      )
    )
    
    # Preserve validation observations
    if (!is.null(experiment$eval_idx)) {
      
      stopifnot(
        nrow(fit$model_data$X_eval) ==
          length(experiment$eval_idx)
      )
    }
  }
  
  # 3. Validate random deletion controls
  mapping <- experiment$random_mapping
  
  for (i in seq_len(nrow(mapping))) {
    
    method <- mapping$Method[i]
    control <- mapping$Control[i]
    
    expected_n <- length(
      treatments[[method]]$treatment$removed
    )
    
    stopifnot(
      mapping$Removed_N[i] ==
        expected_n
    )
    
    # No control is needed when the deletion count is zero.
    if (expected_n == 0) {
      
      stopifnot(is.na(control))
      
      next
    }
    
    plans <- experiment$random_plans[[control]]
    
    # Check replication counts
    stopifnot(
      length(plans) == experiment$B
    )
    
    # Check all replications
    for (removed in plans) {
      
      stopifnot(
        
        length(removed) == expected_n,
        
        !anyDuplicated(removed),
        
        all(removed %in%
              seq_len(
                length(experiment$train_idx)
              ))
      )
    }
  }
  
  return(TRUE)
}

# Apply to full training data
validate_experiment_set(
  A_full_experiment
)

validate_experiment_set(
  S_full_experiment
)

# Apply to all folds
for (dataset in c("AlCu", "SECOM")) {
  
  for (i in 1:5) {
    
    file_path <- file.path(
      
      "Pipeline",
      
      paste0(
        dataset,
        "_Fold_",
        i,
        "_experiment.rds"
      )
    )
    
    experiment <- readRDS(file_path)
    
    result <- validate_experiment_set(
      experiment
    )
    
    print(
      paste(
        dataset,
        "Fold", i,
        result
      )
    )
    
    rm(experiment)
  }
}


## 2. Verify actual execution of random deletion preprocessing ----------------
# First random-control replication for AlCu fold 1
random_fit <- get_random_control(
  
  experiment = A_F1_experiment,
  
  data = AlCu_X,
  y = AlCu_Y,
  
  method = "M2",
  
  repetition = 1
)

# Corresponding reference treatment results
reference_fit <-
  A_F1_experiment$treatments$M2



stopifnot(
  
  # Identical deletion counts
  length(
    random_fit$treatment$removed
  ) ==
    length(
      reference_fit$treatment$removed
    ),
  
  # Identical retained sample sizes
  nrow(random_fit$model_data$X_train) ==
    nrow(reference_fit$model_data$X_train),
  
  # Identical feature sets
  identical(
    names(random_fit$model_data$X_train),
    names(reference_fit$model_data$X_train)
  ),
  
  # Identical evaluation observations
  identical(
    random_fit$eval_idx,
    reference_fit$eval_idx
  )
)

# Validate standardization
validate_scaling(
  
  random_fit$model_data$X_train,
  
  random_fit$model_data$X_train_scaled,
  
  random_fit$model_data$scaler
)

# Validate class weights
validate_class_weights(
  
  random_fit$model_data$y_train,
  
  random_fit$model_data$weights
)





## Number of constructed conditions ------------------
# Number of random deletion plans for inner folds
cv_random_n <- sum(
  pipeline_result$Random_plans,
  na.rm = TRUE
)

# Number of random deletion plans for full training data
full_random_n <- sum(
  lengths(A_full_experiment$random_plans)
) + sum(
  lengths(S_full_experiment$random_plans)
)

# Actual number of primary analysis conditions
main_n <- sum(
  pipeline_result$Methods,
  na.rm = TRUE
) +
  length(A_full_experiment$treatments) +
  length(S_full_experiment$treatments)

data.frame(
  
  Main_conditions = main_n,
  
  CV_random_plans = cv_random_n,
  
  Full_random_plans = full_random_n,
  
  Total_conditions =
    main_n + cv_random_n + full_random_n
)


# 
# 
# Save results ------------------------------
# 
# 1. Save the execution summary table
# setwd(file.path(QC_ROOT, "Input_data", "preprocessed_data"))
# write.csv(
#   
#   pipeline_result,
#   
#   "Pipeline/CV_pipeline_result.csv",
#   
#   row.names = FALSE
# )
# 
# write.csv(
#   
#   A_full_experiment$random_mapping,
#   
#   "Pipeline/AlCu_random_mapping.csv",
#   
#   row.names = FALSE
# )
# 
# write.csv(
#   
#   S_full_experiment$random_mapping,
#   
#   "Pipeline/SECOM_random_mapping.csv",
#   
#   row.names = FALSE
# )
# 
# capture.output(
#   
#   sessionInfo(),
#   
#   file =
#     "Pipeline/A-3.7_sessionInfo.txt"
# )
