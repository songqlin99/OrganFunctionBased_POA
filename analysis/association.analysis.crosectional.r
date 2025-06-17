library(data.table)
library(dplyr)

fit_glm_and_extract <- function(data, Status, organGap, cov) {
  
  # Combine column names into a character vector
  var <- c(organGap, cov, Status)
  
  # Check if all columns in `var` exist in `data`
  if (!all(var %in% names(data))) {
    stop(sprintf(
      "Error: The following columns are missing from the dataset: %s", 
      paste(setdiff(var, names(data)), collapse = ", ")
    ))
  }
  
  # Subset the data.table with the specified columns
  data.x <- data[, ..var, with = FALSE]
  
  # Rename columns for consistency
  colnames(data.x) <- c("organGap", cov, "Status")
  
  # Standardize the `organGap` variable
  data.x$organGap <- scale(data.x$organGap)
  
  # Determine the type of the `Status` variable
  if (is.factor(data.x$Status)) {
    message("Status is a factor (categorical variable). Performing logistic regression.")
    status_type <- "Factor (Categorical)"
    
    # Perform logistic regression if Status is a factor
    model <- glm(Status ~ ., data = data.x, family = "binomial")
  } else if (is.numeric(data.x$Status)) {
    message("Status is numeric (continuous variable). Performing linear regression.")
    status_type <- "Numeric (Continuous)"
    
    # Perform linear regression if Status is numeric
    model <- lm(Status ~ ., data = data.x)
  } else {
    stop("Error: 'Status' must be either a factor or a numeric variable.")
  }
  
  # Extract model summary and coefficients
  summary_model <- summary(model)
  coef_info <- data.table(
    Organ = organGap,
    Status = Status,
    Status_Type = status_type,  # Add the Status type column
    coef = summary_model$coefficients[2, 1],  # Coefficient
    se = summary_model$coefficients[2, 2],    # Standard error
    t_or_z = summary_model$coefficients[2, 3], # t-value or z-value
    p = summary_model$coefficients[2, 4]      # p-value
  )
  return(coef_info)
}

rm(list = ls()); gc()

# Load dataset
alldata <- fread('../data/demo.all.cros.data.csv')

# Convert data formats
numVars0 <- c('age', 'townsend', 'AgingIndicators1', 'AgingIndicators2', 'AgingIndicators3')
fctVars0 <- c('sex', 'assessment_centre', 'ethnic', 'IPAQ', 'smoke_status', "Disease1", "Disease2", "Disease3")
alldata[, (fctVars0) := lapply(.SD, as.factor), .SDcols = fctVars0]
alldata[, (numVars0) := lapply(.SD, as.numeric), .SDcols = numVars0]

# Define variables
cov <- c("age", "sex", "townsend", "assessment_centre", "ethnic", "IPAQ", "smoke_status")
AimGroup <- c('AgingIndicators1', 'AgingIndicators2', 'AgingIndicators3', "Disease1", "Disease2", "Disease3")
organ <- c("Body", "Cardiovascular", "Hepatic", "Immune", "Metabolic", "Musculoskeletal", "Pulmonary", "Renal")
organGap <- paste0(organ, "Gap")


# Wrapper function for running analysis
run_analysis <- function(data, aim_group, organ_gap, covariates) {
  results <- rbindlist(
    lapply(aim_group, function(istatus) {
      message(sprintf("Analyzing Status: %s", istatus))  # Log the analysis progress
      rbindlist(
        lapply(organ_gap, function(iorgan) {
          fit_glm_and_extract(data = data, Status = istatus, organGap = iorgan, cov = covariates)
        }),
        use.names = TRUE, fill = TRUE  # Ensure all columns are aligned when binding
      )
    }),
    use.names = TRUE, fill = TRUE
  )
  return(results)
}


# Perform analysis and add result labels
rlt <- run_analysis(alldata, AimGroup, organGap, cov)
print(rlt)
