#---------------------------------------------------------

# Script Overview:
#   1. Reads user data, UKBB protein data, and UKBB organ BA data via command-line arguments.
#   2. Constructs `phenodat` and `proteindat` based on parameters and aligns IDs.
#   3. Performs data preprocessing (removal of proteins with high missing rates, mean imputation, 
#      missing pattern detection, log transformation, and secondary adjustment).
#   4. Saves the corrected residual data.
#---------------------------------------------------------
# Load necessary packages

suppressPackageStartupMessages({
  library(optparse)
  library(data.table)
  library(dplyr)
  library(glmnet)
  library(writexl)
})

#==============================
# Command Line Argument Definitions
#==============================

# Note: All parameters are required except --region_column and --sex_column,
# so no default values are set for the required arguments.

option_list <- list(
  make_option(c("--userdata"), type = "character", 
              help = "Path to user data file (CSV format)", metavar = "character"),
  make_option(c("--ukbbprot"), type = "character", 
              help = "Path to UKBB protein prepared file (CSV format)", metavar = "character"),
  make_option(c("--ukbbba"), type = "character", 
              help = "Path to UKBB organ BA file (CSV format)", metavar = "character"),
  make_option(c("--sampleid"), type = "integer", 
              help = "Column index for sample ID in user data", metavar = "number"),
  make_option(c("--protein_from_column"), type = "integer", 
              help = "Starting column index for protein data", metavar = "number"),
  make_option(c("--protein_end_column"), type = "integer", 
              help = "Ending column index for protein data", metavar = "number"),
  make_option(c("--region_column"), type = "character", default = "NULL",
              help = "Column index for region (use 'NULL' if not available)", metavar = "character"),
  make_option(c("--sex_column"), type = "character", default = "NULL",
              help = "Column index for sex (use 'NULL' if not available)", metavar = "character"),
  make_option(c("--precise_qc"), type = "character", 
              help = "Whether to perform precise QC (YES/NO)", metavar = "character"),
  make_option(c("--output_prediction"), type = "character", 
              help = "Path to save prediction results (CSV format)", metavar = "character"),
  make_option(c("--output_statistics"), type = "character", 
              help = "Path to save prediction statistics (XLSX format)", metavar = "character")
)

opt_parser <- OptionParser(option_list = option_list)
opt <- parse_args(opt_parser)

#==============================
# Verify All Required Parameters Are Provided
#==============================
required_fields <- c("userdata", "ukbbprot", "ukbbba", "sampleid", 
                     "protein_from_column", "protein_end_column", "precise_qc",
                     "output_prediction", "output_statistics")
for (field in required_fields) {
  if (is.null(opt[[field]]) || opt[[field]] == "") {
    print_help(opt_parser)
    stop(paste("Missing required parameter:", field))
  }
}
#==============================
# Parse and Validate Parameters
#==============================
user_data_file <- opt$userdata
if (!grepl("\\.csv$", user_data_file, ignore.case = TRUE)) {
  stop("Error: User data file (userdata) must be in CSV format!")
}

ukbb_prot_file <- opt$ukbbprot
if (!grepl("\\.csv$", ukbb_prot_file, ignore.case = TRUE)) {
  stop("Error: UKBB protein data (ukbbprot) must be in CSV format!")
}

ukbb_ba_file <- opt$ukbbba
if (!grepl("\\.csv$", ukbb_ba_file, ignore.case = TRUE)) {
  stop("Error: UKBB organ BA data (ukbbba) must be in CSV format!")
}

sampleid            <- opt$sampleid
protein_from_column <- opt$protein_from_column
protein_end_column  <- opt$protein_end_column

user_prediction <- opt$output_prediction
if (!grepl("\\.csv$", user_prediction, ignore.case = TRUE)) {
  warning("Warning: output_prediction file does not have a .csv extension, automatically appending .csv")
  user_prediction <- paste0(user_prediction, ".csv")
}

output_statistics <- opt$output_statistics
if (!grepl("\\.xlsx$", output_statistics, ignore.case = TRUE)) {
  warning("Warning: output_statistics file does not have a .xlsx extension, automatically appending .xlsx")
  output_statistics <- paste0(output_statistics, ".xlsx")
}

# Other parameters remain unchanged

region_column <- if (tolower(opt$region_column) == "null") NULL else as.integer(opt$region_column)
sex_column    <- if (tolower(opt$sex_column) == "null") NULL else as.integer(opt$sex_column)

precise_qc <- tolower(opt$precise_qc)  # 
if (precise_qc %in% c("yes", "true")) {
  accept_selection <- FALSE
} else if (precise_qc %in% c("no", "false")) {
  accept_selection <- TRUE
} else {
  stop("Error: Invalid value for --precise_qc. Use 'YES' or 'NO'.")
}

#==============================
# Load Data Files
#==============================
userdata <- fread(user_data_file)
ukbb_prot <- fread(ukbb_prot_file)
ukbb_ba   <- fread(ukbb_ba_file)

# Convert sample ID to character format

userdata <- userdata %>% mutate(across(where(is.numeric), ~na_if(.x, 0)))
userdata[[sampleid]] <- as.character(userdata[[sampleid]])

#==============================
# Construct `proteindat` and `phenodat`
#==============================

# `proteindat`: Select sample ID and protein data columns, and rename the first column to "id"

proteindat <- userdata[, c(sampleid, protein_from_column:protein_end_column), with = FALSE]
setnames(proteindat, 1, "id")

# `phenodat`: Contains at least the sample ID; add region and sex columns if provided.

phenodat <- data.table(id = userdata[[sampleid]])
if (!is.null(region_column)) {
  phenodat[, Region := userdata[[region_column]]]
}
if (!is.null(sex_column)) {
  phenodat[, Sex := userdata[[sex_column]]]
}

#==============================
# Align `phenodat` and `proteindat` by ID
#==============================
common_ids <- intersect(as.character(proteindat$id), as.character(phenodat$id))
if (length(common_ids) == 0) {
  stop("No common IDs found between `proteindat` and `phenodat`!")
} else {
  proteindat <- proteindat[as.character(id) %in% common_ids]
  phenodat   <- phenodat[id %in% common_ids]
}

# Convert categorical variables to factors

phenodat$Region <- as.factor(phenodat$Region)
phenodat$Sex <- as.factor(phenodat$Sex)

# Convert protein column names to lowercase (excluding the ID column)

non_id_indices <- which(names(proteindat) != "id")
names(proteindat)[non_id_indices] <- tolower(names(proteindat)[non_id_indices])

# Sort data by ID

setorder(proteindat, id)
setorder(phenodat, id)

if (identical(as.character(proteindat$id), as.character(phenodat$id))) {
  cat("ID alignment successful!\n")
} else {
  cat("ID alignment discrepancy detected. Please check your data.\n")
}

#==============================
# Data Processing Function Definitions
#==============================

# (1) Remove proteins with high missing rates (features with a missing rate above the threshold will be removed)

dt_remove_missing <- function(dt, threshold = 0.2) {
  setDT(dt)
  id_col <- names(dt)[1]
  features <- names(dt)[-1]

  # Convert 0 values to NA
  dt[, (features) := lapply(.SD, function(x) {
      x[x == 0] <- NA 
      as.numeric(x)   
    }), .SDcols = features]
  # Calculate the proportion of NA values
  na_ratio <- dt[, lapply(.SD, function(x) mean(is.na(x))), .SDcols = features]
  # Select features with NA ratio <= threshold
  
  valid_cols <- names(na_ratio)[na_ratio <= threshold]
  message(sprintf("Feature filtering completed: Original features %d → Retained features %d (Threshold %.0f%%)",
                  length(features), length(valid_cols), threshold * 100))

  # Return result (keep ID and filtered features)
  dt[, c(id_col, valid_cols), with = FALSE]
}

# (2) Perform mean imputation for proteins with low missing rates
impute_missing_with_mean <- function(dt, threshold = 0.05) {
  setDT(dt)  # Ensure dt is a data.table
  numeric_cols <- names(dt)[sapply(dt, is.numeric)]  # Identify numeric columns
  
  # Replace 0 with NA
  dt[, (numeric_cols) := lapply(.SD, function(x) {
    x[x == 0] <- NA  # Replace all 0s with NA
    as.numeric(x)    # Ensure the return value is numeric
  }), .SDcols = numeric_cols]

  # Perform mean imputation for columns with NA proportion below the threshold
  dt[, (numeric_cols) := lapply(.SD, function(x) {
    valid_obs <- sum(!is.na(x))  # Count non-NA values
    if (valid_obs == 0) return(x)  # If all values are NA, return as-is

    na_ratio <- mean(is.na(x))  # Calculate the proportion of NA values
    if (na_ratio < threshold) {
      mean_value <- mean(x, na.rm = TRUE)  # Compute the mean (excluding NA values)
      x[is.na(x)] <- mean_value           # Fill NA values with the mean
    }
    as.numeric(x)  # Ensure the return value is numeric
  }), .SDcols = numeric_cols]

  return(dt)
}
# (3) Detect missing patterns

detect_missing_pattern <- function(dt, accept_threshold = TRUE, threshold = 0.1) {

  # Ensure dt is a data.table

  setDT(dt)

  # Extract ID column and feature columns

  id_col <- names(dt)[1]
  features <- names(dt)[-1]

  # Generate missing pattern: NA as 0, non-NA as 1
  missing_pattern <- dt[, lapply(.SD, function(x) ifelse(is.na(x), 0, 1)), .SDcols = features]

  # Combine the missing pattern for each row into a string
  dt[, pattern := apply(missing_pattern, 1, paste, collapse = ",")]

  # Count the number and proportion of samples for each pattern
  pattern_counts <- dt[, .N, by = pattern]
  total_samples <- nrow(dt)
  pattern_counts[, proportion := N / total_samples]

  # If accept_threshold is FALSE and the number of missing patterns exceeds 100,
  # re-run this function with accept_threshold set to TRUE

  if (!accept_threshold && nrow(pattern_counts) > 100) {
    message("The number of missing patterns exceeds 100. Exceeded computational resource limits.")
    return(detect_missing_pattern(dt, accept_threshold = TRUE, threshold = threshold))
  }

  # Assign group labels based on the accept_threshold parameter

  if (accept_threshold) {
    pattern_counts[proportion < threshold, group := "G0"]
    pattern_counts[proportion >= threshold, group := paste0("G", seq_len(.N))]
  } else {
    pattern_counts[, group := paste0("G", seq_len(.N))]
  }

  # Determine the training features for each group
  pattern_train_features <- pattern_counts[, {
    if (.BY$group == "G0") {
      list(train_features = list(features))
    } else {
      current_patterns <- .SD$pattern
      subset_dt <- dt[pattern %in% current_patterns, features, with = FALSE]
      

      if (nrow(subset_dt) == 0) {
        valid_features <- features
      } else {
        mean_nonzero <- colMeans(subset_dt != 0)
        valid_features <- features[which(mean_nonzero == 1)]
        if (length(valid_features) == 0) valid_features <- features
      }
      list(train_features = list(valid_features))
    }

  }, by = group]

  # Split data by group and remove the pattern column

  pattern_dfs <- list()
  for (grp in pattern_train_features$group) {
    selected_features <- pattern_train_features[group == grp, train_features][[1]]
    if (any(is.na(selected_features)) || length(selected_features) == 0) {
      selected_features <- features
    }
    patterns_in_group <- pattern_counts[group == grp, pattern]
    dt_subset <- dt[pattern %in% patterns_in_group, c(id_col, selected_features), with = FALSE]
    dt_subset[, pattern := NULL]
    pattern_dfs[[grp]] <- dt_subset
  }

  return(pattern_dfs)
}

# (4) Protein data preprocessing: perform log10(x+1) transformation
transfer_log10x1 <- function(dt) {
  id_col <- names(dt)[1]  # Get the ID column name
  features <- names(dt)[-1]  # Get the feature column names

  # Apply log10(x + 1) transformation on feature columns and handle NA values
  dt_trans <- dt[, lapply(.SD, function(x) {
    safe_vals <- ifelse(x + 1 <= 0, NA_real_, x)  # Replace invalid values with NA
    log_vals <- log10(safe_vals + 1)  # Perform log10(x + 1) transformation
    log_vals[is.na(log_vals)] <- 0  # Replace NA values with 0
    as.numeric(log_vals)  # Ensure the return value is numeric
  }), .SDcols = features]

  # Combine the transformed feature columns with the ID column
  dt_trans <- cbind(dt[, ..id_col], dt_trans)
  setnames(dt_trans, c(id_col, features))
  return(dt_trans)
}

# (5) Secondary adjustment using covariates: adjust protein data using covariates and return standardized residuals.

correct_and_extract_scaled_residuals <- function(phenodat, proteindat, prots, covariates = c("Sex", "Region")) {

  # Standardize the name of the ID column

  names(phenodat)[names(phenodat) %in% c("ID", "Id")] <- "id"
  names(proteindat)[names(proteindat) %in% c("ID", "Id")] <- "id"

  if (!("id" %in% names(phenodat))) {
    stop("Error: 'id' column must be present in phenotype data!")
  }

  # Keep only covariates present in phenodat

  valid_covariates <- intersect(covariates, names(phenodat))
  if (length(valid_covariates) == 0) {
    message("No valid covariates provided, proceeding to standardize protein data directly.")
  }

  alldat <- merge(phenodat, proteindat, by = "id")

  scale_with_na <- function(x) {
    idx <- !is.na(x)
    if (sum(idx) > 1) { # Check if there is more than one non-NA value
      x[idx] <- (x[idx] - mean(x[idx])) / sd(x[idx])
    } else if (sum(idx) == 1) { # If only one non-NA value, set it to 0
      x[idx] <- 0 
    }
    return(x)
  }

  # Filter covariates that show variation in the data

  real_covariates <- valid_covariates[sapply(valid_covariates, function(v) {
    length(unique(alldat[[v]][!is.na(alldat[[v]])])) > 1
  })]

  if (length(real_covariates) == 0) {
    message("Covariates do not vary, directly standardizing protein data.")
    res_mtx <- sapply(prots, function(prot) scale_with_na(alldat[[prot]]))
  } else {
    res_mtx <- sapply(prots, function(prot) {
      formula_str <- paste(prot, "~", paste(real_covariates, collapse = " + "))
      model <- lm(as.formula(formula_str), data = alldat, na.action = na.exclude)
      res <- residuals(model)
      scale_with_na(res)
    })
  }

  res_pro <- as.data.frame(res_mtx)
  if (is.null(dim(res_mtx))) {
    res_pro <- data.frame(res_mtx)
    colnames(res_pro) <- prots
  } else {
    colnames(res_pro) <- prots
  }

  # Replace NaN values with 0

  res_pro[is.na(res_pro)] <- 0

  result_dt <- data.table(id = alldat$id)
  result_dt <- cbind(result_dt, res_pro)
  return(result_dt)
}

# (6) Define run_lasso function: train a LASSO model for a single response variable and return the model and performance metrics.

run_lasso <- function(X, y, lambda_value = NULL, alpha = 1, family = "gaussian", ...) {

  # Ensure X is in matrix format (required by glmnet)

  X <- as.matrix(X)

  # If no lambda_value is provided, get the default lambda sequence from glmnet and use the median value

  if (is.null(lambda_value)) {
    lasso_fit <- glmnet(X, y, alpha = alpha, family = family, ...)
    lambda_value <- median(lasso_fit$lambda)
  }

  # Train the final LASSO model using the specified lambda_value (without cross-validation)

  final_model <- glmnet(X, y, alpha = alpha, lambda = lambda_value, family = family, ...)

  # Predict on the training set

  y_pred <- predict(final_model, X, s = lambda_value)

  # Calculate performance metrics: R², MAE, and RMSE

  SSE <- sum((y - y_pred)^2)
  SST <- sum((y - mean(y))^2)
  R2 <- 1 - SSE / SST
  MAE <- mean(abs(y - y_pred))
  RMSE <- sqrt(mean((y - y_pred)^2))

  return(list(model = final_model,
              lambda = lambda_value,
              R2 = R2,
              MAE = MAE,
              RMSE = RMSE))
}

train_lasso_models <- function(X, y, alpha = 1, family = "gaussian", ...) {

  # Check if y is multivariate (matrix or data.frame)

  if (is.null(dim(y))) {
    return(run_lasso(X, y, alpha = alpha, family = family, ...))
  } else {
    models <- apply(y, 2, function(y_col) {
      run_lasso(X, y_col, alpha = alpha, family = family, ...)
    })
    return(models)
  }
}

#==============================
# Main Workflow: Data Preprocessing and Model Training
#==============================

# 1. Identify common proteins that are present in both `proteindat` and `ukbb_prot`

detected_prots <- intersect(colnames(proteindat)[-1], colnames(ukbb_prot)[-1])
ukbb_prot_sub <- ukbb_prot[, c("eid", detected_prots), with = FALSE]
proteindat_sub <- proteindat[, c("id", detected_prots), with = FALSE]

# Remove proteins with high missing rates (threshold = 20%) and impute missing values (threshold = 5%)

protein_imputed <- proteindat_sub %>%
  dt_remove_missing(threshold = 0.2) %>%
  impute_missing_with_mean(threshold = 0.05)

selected_prots <- colnames(protein_imputed)[-1]

# 2. Detect missing patterns

protein_list <- detect_missing_pattern(protein_imputed, accept_threshold = accept_selection)
cat("Number of missing patterns detected:", length(names(protein_list)), "\n")

# 3. If the 'pattern' column exists in protein_imputed, remove it to ensure correct ID alignment later

if ("pattern" %in% names(protein_imputed)) {
  protein_imputed <- protein_imputed %>% select(-pattern)
}

# 3. Check final ID alignment

if (identical(as.character(protein_imputed$id), as.character(phenodat$id))) {
  cat("Final ID alignment check passed.\n")
} else {
  cat("Final ID alignment check failed. Please verify your data.\n")
}

# 4. Train models based on different feature sets corresponding to each missing pattern using UKBB data

cat("The number of missing patterns is:", length(names(protein_list)), "\n")

model_results <- lapply(names(protein_list), function(i) {

  # Record the start time for processing the current pattern

  start_time <- Sys.time()

  # -------------------------------
  # 4.1. Data Extraction and Preprocessing
  # -------------------------------

  # Extract the data for the current missing pattern from protein_list

  dat0 <- protein_list[[i]]

  # Get the feature names used in the current group (all columns except the ID)

  feature <- dat0[, -1, with = FALSE] %>% names()

  # Get sample IDs

  ids <- dat0[[1]]

  # Determine the common sample IDs between ukbb_prot_sub and ukbb_ba based on "eid"

  common_ids <- intersect(ukbb_prot_sub$eid, ukbb_ba$eid)

  # Filter data from both datasets to use only common sample IDs

  protX <- ukbb_prot_sub[eid %in% common_ids, c("eid", feature), with = FALSE]
  baY   <- ukbb_ba[eid %in% common_ids, ]

  # -------------------------------
  # 4.2. Data Formatting and Sorting
  # -------------------------------

  protX[, eid := as.character(eid)]
  baY[, eid := as.character(eid)]

  setkey(protX, eid)
  setkey(baY, eid)

  stopifnot(identical(protX$eid, baY$eid))
  cat("\n========== Finished Processing Data ==========\n")

  # -------------------------------
  # 4.3. Model Training
  # -------------------------------

  lasso_models <- train_lasso_models(protX[, -1], baY[, -1], alpha = 1)

  # -------------------------------
  # 4.4. Extract and Print Model Evaluation Metrics
  # -------------------------------

  lasso_results_dt <- data.table(
    Organ = names(lasso_models),
    R2_job = sapply(lasso_models, function(m) m$R2),
    MAE_job = sapply(lasso_models, function(m) m$MAE),
    RMSE_job = sapply(lasso_models, function(m) m$RMSE)
  )

  cat("\n========== Pattern", i, " ==========\n")
  print(format(lasso_results_dt, justify = "left"), row.names = FALSE)

  cat("\nNumber of features used in the current missing pattern:", length(feature), 
      ", Number of samples:", length(ids), "\n")

  end_time <- Sys.time()
  run_time <- difftime(end_time, start_time, units = "secs")
  cat("Training time for pattern", i, ":", run_time, "seconds\n")

  list(feature = feature, id = ids, model = lasso_models, eval = lasso_results_dt)
})
names(model_results) <- names(protein_list)

# 5. Secondary adjustment using covariates
# Perform log10(x+1) transformation on the protein data

log_pro <- transfer_log10x1(protein_imputed)

# Perform secondary adjustment on protein data to obtain standardized residuals

res.pro <- correct_and_extract_scaled_residuals(phenodat = phenodat,
                                                proteindat = log_pro,
                                                prots = selected_prots,
                                                covariates = c("Sex", "Region"))

# Check ID alignment between protein_imputed and phenodat

if (identical(as.character(protein_imputed$id), as.character(phenodat$id))) {
  cat("\nID matched \n")
} else {
  cat("\nID not matched\n")
}

Table_BA <- data.table()
stats_list <- list()
for (i in names(model_results)) {
  rlt <- model_results[[i]]
  features_used <- as.character(rlt$feature)  # Features used in the current pattern
  ids <- as.character(rlt$id)                 # Sample IDs for the current pattern
  model <- rlt$model                          # Models for the current pattern
  eval.tmp <- rlt$eval

  # Extract data from res.pro based on the features for the current pattern

  res.pro_df <- as.data.frame(res.pro)
  res.pro_df$id <- as.character(res.pro_df$id)
  input_df <- res.pro_df[res.pro_df$id %in% ids, c("id", features_used), drop = FALSE]
  X_test <- as.matrix(input_df[, setdiff(names(input_df), "id")])

  # Predict for each organ (response variable)

  pred_list <- lapply(model, function(mod) {
    predict(mod$model, newx = X_test)
  })

  pred_df <- as.data.frame(pred_list)
  colnames(pred_df) <- names(model)

  # Save evaluation metrics

  stats_tmp <- lapply(split(eval.tmp, eval.tmp$Organ), function(df) {
    data.table(id = input_df$id, df[, -1])
  })

  for (organ in names(stats_tmp)) {
    if (organ %in% names(stats_list)) {
      # If the organ already exists, merge the data
      stats_list[[organ]] <- rbindlist(list(stats_list[[organ]], stats_tmp[[organ]]), fill = TRUE)
    } else {
      # Otherwise, assign it directly
      stats_list[[organ]] <- stats_tmp[[organ]]
    }
  }
  final_df <- cbind(id = input_df$id, pred_df)
  Table_BA <- rbind(Table_BA, final_df)
}

write.csv(Table_BA, file = user_prediction, quote = FALSE, row.names = FALSE)
write_xlsx(stats_list, path = output_statistics)
cat("Prediction completed successfully.\n")
