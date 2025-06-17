# Load necessary libraries
library(readxl)
library(glmnet)
library(leaps)
library(caret)
library(data.table)
library(dplyr)
library(tidyr)
library(MASS)
library(ggplot2)
library(writexl)
options(stringsAsFactors = FALSE)

# Configure parameters
config <- list(
  shap_file_path = "./data/FeatureImportance_%s_shap.xlsx", # SHAP file path template
  prot_file_path = "./data/demo.protData.csv",         # Protein data path
  ba_file_path = "./data/demo.phenobaData.csv",            # Biological age data path
  threshold = 0.0001,                                 # R² difference threshold
  cv_folds = 5,                                       # Number of cross-validation folds
  random_seed = 1234,                                 # Random seed
  top_features = 100,                                 # Number of top important features to extract
  max_features = 99,                                  # Maximum number of features for stepwise regression
  results_dir = "./output"                           # Directory for saving results
)

# Set the random seed
set.seed(config$random_seed)

# Create results directory
if (!dir.exists(config$results_dir)) {
  dir.create(config$results_dir)
}

# Function 1: Data preprocessing
preprocess_data <- function(prot_path, ba_path) {
  prot.data <- fread(prot_path)
  ba.data <- fread(ba_path)
  
  # Get common 'eid' and align data
  common_eid <- intersect(prot.data$eid, ba.data$eid)
  prot.data <- prot.data[eid %in% common_eid]
  ba.data <- ba.data[eid %in% common_eid]
  
  # Sort by 'eid'
  setkey(prot.data, eid)
  setkey(ba.data, eid)
  
  # Randomly sample 80% of the data as the training set
  sample_idx <- sample(seq_len(nrow(prot.data)), size = floor(0.8 * nrow(prot.data)), replace = FALSE)
  
  # Check if IDs match
  if (!all(prot.data[sample_idx, eid] == ba.data[sample_idx, eid])) {
    stop("Subset ID mismatched!")
  }
  
  # Split the dataset
  in_x <- as.data.frame(prot.data[sample_idx, -1, with = FALSE])
  in_y <- as.data.frame(ba.data[sample_idx, -1, with = FALSE])
  out_x <- as.data.frame(prot.data[-sample_idx, -1, with = FALSE])
  out_y <- as.data.frame(ba.data[-sample_idx, -1, with = FALSE])
  
  list(in_x = in_x, in_y = in_y, out_x = out_x, out_y = out_y)
}

# Function 2: Read SHAP data
read_shap_data <- function(file_path, iorgan) {
  shap_file <- sprintf(file_path, iorgan)
  if (!file.exists(shap_file)) {
    stop(paste("Error: SHAP file not found at:", shap_file))
  }
  read_excel(shap_file)
}

# Function 3: Feature selection
select_features <- function(shap_data, top_features) {
  top_protein <- shap_data[1:top_features, ]$feature
  if (length(top_protein) == 0) {
    stop("Error: No features selected. Check SHAP data.")
  }
  top_protein
}

# Function 4: Prepare training data
prepare_training_data <- function(in_x, in_y, features, iorgan) {
  train_x <- in_x[, features, drop = FALSE] %>% as.matrix() %>% scale
  train_y <- in_y[, iorgan] %>% as.numeric()
  
  # Handle missing values
  if (sum(is.na(train_y)) > 0) {
    train_y[is.na(train_y)] <- mean(train_y, na.rm = TRUE)
  }
  
  # Merge into a data frame
  dat1 <- data.frame(BA = train_y, train_x) %>% na.omit()
  if (nrow(dat1) == 0) {
    stop("Error: Training data is empty after preprocessing.")
  }
  dat1
}

# Function 5: Perform stepwise regression
perform_stepwise_regression <- function(dat1, threshold, max_features) {
  models <- regsubsets(BA ~ ., dat1, nvmax = max_features, method = "forward")
  rsq <- summary(models)$rsq
  
  # Calculate R² differences and determine the optimal number of features
  rsq_diff <- diff(rsq)
  optimal_diff <- which(rsq_diff < threshold)[1]
  
  # If no optimal number of features is found, return all features
  if (is.na(optimal_diff)) {
    optimal_diff <- ncol(dat1) - 1
  }
  
  selected_features <- summary(models)$which[optimal_diff, -1]
  selected_feature_names <- names(selected_features)[selected_features]
  
  list(selected_features = selected_feature_names, optimal_diff = optimal_diff)
}

# Function 6: Train linear regression model
train_model <- function(dat1, selected_features) {
  new_train_data <- dat1[, c("BA", selected_features)]
  scaled_features <- scale(new_train_data[, selected_features])
  new_train_data <- data.frame(BA = new_train_data$BA, scaled_features)
  
  # Train the linear regression model
  lm(BA ~ ., data = new_train_data)
}

# Function 7: Model evaluation
evaluate_model <- function(model, train_data, test_data, selected_features, cv_folds) {
  # Cross-validation
  cv_results <- train(BA ~ ., data = train_data, method = "lm",
                      trControl = trainControl(method = "cv", number = cv_folds))
  cv_metrics <- data.frame(
    R2 = cv_results$results$Rsquared[1],
    RMSE = cv_results$results$RMSE[1],
    MAE = cv_results$results$MAE[1]
  )
  
  # Test set evaluation
  test_predictions <- predict(model, newdata = test_data)
  test_metrics <- data.frame(
    R2 = cor(test_data$BA, test_predictions)^2,
    RMSE = sqrt(mean((test_data$BA - test_predictions)^2)),
    MAE = mean(abs(test_data$BA - test_predictions))
  )
  
  list(cv = cv_metrics, test = test_metrics)
}

# Function 8: Save results
save_results <- function(coefficients, metrics, iorgan, optimal_diff, results_dir) {
  timestamp <- format(Sys.time(), "%Y%m%d_%H%M%S")
  coefficients_df <- data.frame(Feature = names(coefficients), Coefficient = coefficients)
  write.csv(coefficients_df,
            file = file.path(results_dir, paste0("MiniCoef_", iorgan, "_", optimal_diff, "_", timestamp, ".csv")), 
            row.names = FALSE)
  
  write.csv(metrics$test, 
            file = file.path(results_dir, paste0("Metrics_", iorgan, "_", timestamp, ".csv")), 
            row.names = FALSE)
}

# Main process, take body for example
data <- preprocess_data(config$prot_file_path, config$ba_file_path)
iorgan <- "Body"
shap_data <- read_shap_data(config$shap_file_path, iorgan)
features <- select_features(shap_data, config$top_features)
dat1 <- prepare_training_data(data$in_x, data$in_y, features, iorgan)
regression_results <- perform_stepwise_regression(dat1, config$threshold, config$max_features)
selected_features <- regression_results$selected_features
optimal_diff <- regression_results$optimal_diff

model <- train_model(dat1, selected_features)
test_data <- data.frame(BA = data$out_y[[iorgan]], data$out_x[, selected_features, drop = FALSE])

metrics <- evaluate_model(model, dat1, test_data, selected_features, config$cv_folds)
save_results(coef(model), metrics, iorgan, optimal_diff, config$results_dir)