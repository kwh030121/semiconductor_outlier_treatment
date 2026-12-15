# Replication package: run via run_all.R or source in the same initialized R session.
# QC_ROOT is the project directory; no machine-specific absolute path is required.
# Data inspection

# [A] Assess whether V2 underwent the outlier removal reported in the source study ------------
# (Check whether modal values account for at least 80% of observations.)

## 1. Load data
setwd(file.path(QC_ROOT, "Input_data", "raw_data"))
library(dplyr)
data <- read.csv(
  "apc_spc_AlCu_inputs_outputs.csv",
  sep = ";",
  skip = 1,
  header = TRUE,
  na.strings = c("", "NA")
)

## 2. Assess variables with high modal frequencies (80% threshold)
# 2-1. Calculate the proportion of observations equal to each variable's mode
same_ratio <- sapply(data, function(x) {
  if (all(is.na(x))) return(NA_real_)
  max(prop.table(table(x)))
})
# 2-2. Convert to a data frame and identify variables meeting the 80% threshold
same_result <- data.frame(
  variable = names(same_ratio),
  ratio = as.numeric(same_ratio)
) %>%
  filter(ratio > 0.8) %>%
  mutate(ratio = round(ratio * 100, 2)) %>%
  arrange(desc(ratio))
same_result


# [B] Inspect row counts, lot/equipment counts, defect prevalence, and stable_state distribution -------------------

## 1. Check the number of rows
nrow(data)
ncol(data)
dim(data)   # Check the numbers of rows and columns simultaneously


## 2. Lot and equipment counts
# Number of unique lots
n_distinct(data$lot, na.rm = TRUE)
# Number of unique equipment identifiers
n_distinct(data$equipment, na.rm = TRUE)
# Number of unique machine identifiers
n_distinct(data$machine, na.rm = TRUE)


## 3. Defect prevalence (quality_overall)
# Counts of acceptable and defective observations
table(data$quality_overall)
# Percentages of acceptable and defective observations
round(prop.table(table(data$quality_overall)) * 100, 2)
# Calculate defect prevalence only
mean(data$quality_overall == 1, na.rm = TRUE) * 100


## 4. Inspect the stable_state distribution
# Counts by process state
table(data$stable_state)
# Percentages by process state
round(prop.table(table(data$stable_state)) * 100, 2)
# Combine counts and percentages in a data frame
data %>%
  count(stable_state) %>%
  mutate(ratio = round(n / sum(n) * 100, 2))
