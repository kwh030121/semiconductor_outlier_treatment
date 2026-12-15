# Replication package: run via run_all.R or source in the same initialized R session.
# QC_ROOT is the project directory; no machine-specific absolute path is required.
## 1. Prepare existing outlier treatment results -----------------------------
setwd(file.path(QC_ROOT, "Input_data"))

# Check that required objects exist
required_objects <- c(
  "A_treatments", "S_treatments",
  "A_folds", "S_folds",
  "A_fold_filters", "S_fold_filters",
  "AlCu_X", "AlCu_Y",
  "SECOM_X", "SECOM_Y"
)

stopifnot(
  all(sapply(
    required_objects,
    exists
  ))
)

# Inspect the outlier treatment rules
names(A_treatments)
names(S_treatments)

# Data structure of the untreated baseline
dim(A_treatments$M0$X)
dim(S_treatments$M0$X)


## 2. Define Z-score standardization functions ------------------------------

## 2.1 Estimate standardization parameters
fit_scaler <- function(data) {
  
  stopifnot(
    nrow(data) >= 2,
    all(is.finite(as.matrix(data)))
  )
  
  # Feature-wise means
  center <- colMeans(data)
  
  # Feature-wise sample standard deviations
  original_sd <- sapply(data, sd)
  
  stopifnot(
    all(is.finite(center)),
    all(is.finite(original_sd))
  )
  
  # Features with zero standard deviation
  zero_sd <- original_sd == 0
  
  # Standard deviations used for scaling
  scale_value <- original_sd
  
  # Prevent division by zero
  scale_value[zero_sd] <- 1
  
  return(list(
    center = center,
    scale = scale_value,
    original_sd = original_sd,
    zero_sd = names(data)[zero_sd]
  ))
}


## 2.2 Apply standardization
apply_scaler <- function(data, scaler) {
  
  stopifnot(
    identical(
      names(data),
      names(scaler$center)
    )
  )
  
  result <- scale(
    as.matrix(data),
    center = scaler$center,
    scale = scaler$scale
  )
  
  result <- as.data.frame(result)
  
  stopifnot(
    all(is.finite(as.matrix(result)))
  )
  
  return(result)
}


## 2.3 Apply to the data
# AlCu data treated using IQR 1.5
A_M2_X <- A_treatments$M2$X

# Estimate standardization parameters
A_M2_scaler <- fit_scaler(
  A_M2_X
)

# Apply standardization
A_M2_scaled <- apply_scaler(
  A_M2_X,
  A_M2_scaler
)

# Inspect the data structure
dim(A_M2_scaled)

# Inspect means and standard deviations after standardization
head(colMeans(A_M2_scaled))

head(sapply(A_M2_scaled, sd))

# Identify features that became constant after treatment
A_M2_scaler$zero_sd




## 3. Validate standardization results -----------------------------------

## 3.1 Define the validation function
validate_scaling <- function(
    original, scaled, scaler) {
  
  # Nonconstant features after treatment
  nonconstant <- !names(original) %in%
    scaler$zero_sd
  
  # Means and standard deviations after scaling
  means <- colMeans(scaled)
  sds <- sapply(scaled, sd)
  
  stopifnot(
    
    # Preserve row and feature counts
    identical(
      dim(original),
      dim(scaled)
    ),
    
    # Preserve feature names and order
    identical(
      names(original),
      names(scaled)
    ),
    
    # Verify absence of missing and non-finite values
    all(is.finite(as.matrix(scaled))),
    
    # Check that means are close to zero
    all(abs(means) < 1e-8),
    
    # Check that nonconstant features have unit standard deviation
    all(
      abs(sds[nonconstant] - 1) < 1e-8
    ),
    
    # Check that constant features have zero standard deviation
    all(
      abs(sds[!nonconstant]) < 1e-8
    )
  )
  
  return(TRUE)
}

## 3.2 Apply the validation function
validate_scaling(
  A_M2_X,
  A_M2_scaled,
  A_M2_scaler
)

## 3.3 Standardize and validate all treatment rules
check_all_scalers <- function(treatments) {
  
  result <- lapply(
    treatments,
    function(fit) {
      
      scaler <- fit_scaler(fit$X)
      
      scaled <- apply_scaler(
        fit$X,
        scaler
      )
      
      validate_scaling(
        fit$X,
        scaled,
        scaler
      )
      
      data.frame(
        Method = fit$method,
        Rows = nrow(scaled),
        Variables = ncol(scaled),
        Zero_SD = length(scaler$zero_sd),
        Max_Abs_Mean =
          max(abs(colMeans(scaled))),
        Status = "PASS"
      )
    }
  )
  
  return(do.call(rbind, result))
}

A_scale_result <- check_all_scalers(
  A_treatments
)

S_scale_result <- check_all_scalers(
  S_treatments
)

A_scale_result
S_scale_result



## 4. Define the class-weight estimation function --------------------------

## 4-1. Estimate balanced class weights
fit_class_weights <- function(y) {
  
  stopifnot(
    all(y %in% c(0, 1)),
    setequal(unique(y), c(0, 1))
  )
  
  # Total sample size
  n <- length(y)
  
  # Numbers of acceptable and defective observations
  n0 <- sum(y == 0)
  n1 <- sum(y == 1)
  
  # Balanced weights by class
  w0 <- n / (2 * n0)
  w1 <- n / (2 * n1)
  
  # Class-level weights
  class_weights <- c(
    "0" = w0,
    "1" = w1
  )
  
  # Observation-level weights
  sample_weights <- ifelse(
    y == 0,
    w0,
    w1
  )
  
  return(list(
    n = n,
    n0 = n0,
    n1 = n1,
    class_weights = class_weights,
    sample_weights = sample_weights,
    weight_ratio = w1 / w0,
    scale_pos_weight = n0 / n1
  ))
}


## 4-2. Apply to the untreated baseline M0
A_M0_weights <- fit_class_weights(
  A_treatments$M0$y
)

S_M0_weights <- fit_class_weights(
  S_treatments$M0$y
)

# Class-level weights
A_M0_weights$class_weights

S_M0_weights$class_weights

# Observation-level weights
head(A_M0_weights$sample_weights)

# Defective-to-acceptable class-weight ratio
A_M0_weights$weight_ratio

S_M0_weights$weight_ratio


## 4-3. Validate weight assignment
validate_class_weights <- function(
    y, weight_fit) {
  
  w <- weight_fit$sample_weights
  
  stopifnot(
    length(w) == length(y),
    all(is.finite(w)),
    all(w > 0),
    
    # Sum of all weights equals the sample size
    isTRUE(all.equal(
      sum(w),
      as.numeric(length(y))
    )),
    
    # Equal total weight for acceptable and defective classes
    isTRUE(all.equal(
      sum(w[y == 0]),
      sum(w[y == 1])
    ))
  )
  
  return(TRUE)
}


validate_class_weights(
  A_treatments$M0$y,
  A_M0_weights
)

validate_class_weights(
  S_treatments$M0$y,
  S_M0_weights
)


## 5. Compare class weights across outlier treatment rules --------------

summarise_class_weights <- function(
    treatments) {
  
  result <- lapply(
    treatments,
    function(fit) {
      
      weights <- fit_class_weights(
        fit$y
      )
      
      validate_class_weights(
        fit$y,
        weights
      )
      
      data.frame(
        
        Method = fit$method,
        
        Remaining_N = weights$n,
        
        Normal_N = weights$n0,
        
        Defect_N = weights$n1,
        
        Defect_rate =
          weights$n1 / weights$n * 100,
        
        Normal_weight =
          weights$class_weights[["0"]],
        
        Defect_weight =
          weights$class_weights[["1"]],
        
        Weight_ratio =
          weights$weight_ratio,
        
        Status = "PASS"
      )
    }
  )
  
  return(do.call(rbind, result))
}

## Apply to the datasets
A_weight_result <- summarise_class_weights(
  A_treatments
)

S_weight_result <- summarise_class_weights(
  S_treatments
)

A_weight_result
S_weight_result

## Visualize differences in weights

barplot(
  A_weight_result$Weight_ratio,
  names.arg = A_weight_result$Method,
  main = "AlCu Class Weight Ratio",
  xlab = "Outlier Treatment",
  ylab = "Defect / Normal Weight"
)

barplot(
  S_weight_result$Weight_ratio,
  names.arg = S_weight_result$Method,
  main = "SECOM Class Weight Ratio",
  xlab = "Outlier Treatment",
  ylab = "Defect / Normal Weight"
)

stopifnot(
  
  identical(
    A_treatments$M0$y,
    A_treatments$M5$y
  ),
  
  identical(
    S_treatments$M0$y,
    S_treatments$M5$y
  ),
  
  isTRUE(all.equal(
    fit_class_weights(
      A_treatments$M0$y
    )$class_weights,
    
    fit_class_weights(
      A_treatments$M5$y
    )$class_weights
  )),
  
  isTRUE(all.equal(
    fit_class_weights(
      S_treatments$M0$y
    )$class_weights,
    
    fit_class_weights(
      S_treatments$M5$y
    )$class_weights
  ))
)



## 6. Integrate standardization and class weighting ---------------------------

prepare_model_data <- function(
    treatment_fit,
    evaluation_data = NULL) {
  
  # 1. Training data after outlier treatment and imputation
  X_train <- treatment_fit$X
  y_train <- treatment_fit$y
  
  # 2. Estimate training standardization parameters
  scaler <- fit_scaler(X_train)
  
  # 3. Standardize training data
  X_train_scaled <- apply_scaler(
    X_train,
    scaler
  )
  
  # 4. Estimate class weights
  weight_fit <- fit_class_weights(
    y_train
  )
  
  # 5. Process evaluation data
  X_eval <- NULL
  X_eval_scaled <- NULL
  
  if (!is.null(evaluation_data)) {
    
    # Apply outlier treatment and median imputation
    X_eval <- apply_outlier_treatment(
      evaluation_data,
      treatment_fit
    )
    
    # Apply standardization parameters estimated from training data
    X_eval_scaled <- apply_scaler(
      X_eval,
      scaler
    )
  }
  
  return(list(
    
    method = treatment_fit$method,
    
    # Training data before and after standardization
    X_train = X_train,
    X_train_scaled = X_train_scaled,
    
    # Outcomes and original row identifiers
    y_train = y_train,
    row_id = treatment_fit$row_id,
    
    # Evaluation data before and after standardization
    X_eval = X_eval,
    X_eval_scaled = X_eval_scaled,
    
    # Standardization parameters
    scaler = scaler,
    
    # Class weights
    weights = weight_fit
  ))
}

## Apply to the data
A_M2_model_data <- prepare_model_data(
  A_treatments$M2
)

# Standardized training data
dim(A_M2_model_data$X_train_scaled)

# Unstandardized training data
dim(A_M2_model_data$X_train)

# Outcome variable
table(A_M2_model_data$y_train)

# Observation-level weights
head(
  A_M2_model_data$weights$sample_weights
)


## 7. Apply to and validate all inner folds -------------------------------

## 7-1. Define the integrated validation function
check_scaling_weights_folds <- function(
    data, y, folds, filters) {
  
  methods <- paste0("M", 0:6)
  
  results <- list()
  
  k <- 1
  
  for (i in seq_along(folds)) {
    
    tr <- folds[[i]]$train
    va <- folds[[i]]$validation
    
    keep_vars <- filters[[i]]$keep
    
    # Apply common feature filtering
    X_train <- data[
      tr, keep_vars,
      drop = FALSE
    ]
    
    X_val <- data[
      va, keep_vars,
      drop = FALSE
    ]
    
    for (m in methods) {
      
      result <- tryCatch({
        
        # 1. Apply outlier treatment and imputation
        fit <- fit_outlier_treatment(
          data = X_train,
          y = y[tr],
          method = m,
          row_id = tr
        )
        
        # 2. Apply standardization and weighting
        model_data <- prepare_model_data(
          fit,
          evaluation_data = X_val
        )
        
        # 3. Validate training standardization
        validate_scaling(
          model_data$X_train,
          model_data$X_train_scaled,
          model_data$scaler
        )
        
        # 4. Validate class weights
        validate_class_weights(
          model_data$y_train,
          model_data$weights
        )
        
        # 5. Validate the validation-data structure
        stopifnot(
          
          # Preserve observations
          nrow(model_data$X_eval) ==
            length(va),
          
          nrow(model_data$X_eval_scaled) ==
            length(va),
          
          # Check feature-structure consistency
          identical(
            names(model_data$X_train_scaled),
            names(model_data$X_eval_scaled)
          ),
          
          # Verify absence of non-finite values
          all(is.finite(
            as.matrix(
              model_data$X_eval_scaled
            )
          )),
          
          # Verify correct application of training parameters
          isTRUE(all.equal(
            as.matrix(
              model_data$X_eval_scaled
            ),
            scale(
              as.matrix(model_data$X_eval),
              center =
                model_data$scaler$center,
              scale =
                model_data$scaler$scale
            ),
            check.attributes = FALSE
          ))
        )
        
        # Store results
        data.frame(
          Fold = i,
          Method = m,
          Train_N =
            nrow(model_data$X_train),
          Validation_N =
            nrow(model_data$X_eval),
          Variables =
            ncol(model_data$X_train),
          Zero_SD =
            length(model_data$scaler$zero_sd),
          Normal_N =
            model_data$weights$n0,
          Defect_N =
            model_data$weights$n1,
          Weight_ratio =
            model_data$weights$weight_ratio,
          Status = "PASS",
          Error = NA_character_
        )
        
      }, error = function(e) {
        
        data.frame(
          Fold = i,
          Method = m,
          Train_N = NA_integer_,
          Validation_N = length(va),
          Variables = length(keep_vars),
          Zero_SD = NA_integer_,
          Normal_N = NA_integer_,
          Defect_N = NA_integer_,
          Weight_ratio = NA_real_,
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


## 7-2. Apply to both datasets
A_scale_weight_check <-
  check_scaling_weights_folds(
    data = AlCu_X,
    y = AlCu_Y,
    folds = A_folds,
    filters = A_fold_filters
  )

S_scale_weight_check <-
  check_scaling_weights_folds(
    data = SECOM_X,
    y = SECOM_Y,
    folds = S_folds,
    filters = S_fold_filters
  )

## 7-3. Check successful execution
table(A_scale_weight_check$Status)

table(S_scale_weight_check$Status)


subset(
  A_scale_weight_check,
  Status == "FAIL"
)

subset(
  S_scale_weight_check,
  Status == "FAIL"
)


## 7-4. Identify constant features after treatment
subset(
  A_scale_weight_check,
  Zero_SD > 0
)

subset(
  S_scale_weight_check,
  Zero_SD > 0
)


## 7-5. Inspect class-weight distributions by fold
summary(
  A_scale_weight_check$Weight_ratio
)

summary(
  S_scale_weight_check$Weight_ratio
)

boxplot(
  Weight_ratio ~ Method,
  data = A_scale_weight_check,
  main = "AlCu Weight Ratio by Treatment",
  xlab = "Treatment",
  ylab = "Defect / Normal Weight"
)

boxplot(
  Weight_ratio ~ Method,
  data = S_scale_weight_check,
  main = "SECOM Weight Ratio by Treatment",
  xlab = "Treatment",
  ylab = "Defect / Normal Weight"
)


# 
# 8. Save results -----------------------------------
# dir.create(
#   "Processed_data",
#   showWarnings = FALSE
# )
# 
# Full-training standardization validation results
# write.csv(
#   A_scale_result,
#   "Processed_data/AlCu_scaling_result.csv",
#   row.names = FALSE
# )
# 
# write.csv(
#   S_scale_result,
#   "preprocessed_data/SECOM_scaling_result.csv",
#   row.names = FALSE
# )
# 
# Full-training class-weight results
# write.csv(
#   A_weight_result,
#   "preprocessed_data/AlCu_weight_result.csv",
#   row.names = FALSE
# )
# 
# write.csv(
#   S_weight_result,
#   "preprocessed_data/SECOM_weight_result.csv",
#   row.names = FALSE
# )
# 
# Complete inner-fold validation results
# write.csv(
#   A_scale_weight_check,
#   "preprocessed_data/AlCu_CV_scaling_weight.csv",
#   row.names = FALSE
# )
# 
# write.csv(
#   S_scale_weight_check,
#   "preprocessed_data/SECOM_CV_scaling_weight.csv",
#   row.names = FALSE
# )
# 
# Save the R execution environment
# capture.output(
#   sessionInfo(),
#   file = "preprocessed_data/A-3.6_sessionInfo.txt"
# )
