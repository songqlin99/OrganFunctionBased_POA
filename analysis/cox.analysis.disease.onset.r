library(data.table)
library(dplyr)
library(survival)
library(pROC)


# Define a function to calculate the standard error (SE) based on Bootstrap
bootstrap_se <- function(beta_values) {
  quantiles <- quantile(beta_values, probs = c(0.025, 0.975), na.rm = TRUE)
  se <- (quantiles[2] - quantiles[1]) / (2 * 1.96)
  return(se)
}

# Define a function to perform Bootstrap Cox Regression Analysis
bootstrap_cox_analysis <- function(rdata, bags, numcovs, fctcovs, disease_group, n_bootstrap = 100, seed = 1234) {
  
  #' Perform Bootstrap Cox Regression Analysis
  #'
  #' @param rdata Data table containing the input data.
  #' @param bags List of organ groups (e.g., organGAP).
  #' @param numcovs Numeric covariates.
  #' @param fctcovs Factor covariates.
  #' @param disease_group List of disease groups for analysis.
  #' @param n_bootstrap Number of bootstrap iterations (default: 100).
  #' @param seed Random seed for reproducibility (default: 1234).
  #' @return Data table containing the bootstrap results.
  #'
  #' @export
  
  # Load required R packages
  library(data.table)   # For efficient data manipulation
  library(survival)     # For Cox Regression model implementation
  library(dplyr)        # For pipeline operators and data manipulation
  library(progress)     # For progress bar creation
  
  # Calculate the total number of tasks
  total_iterations <- length(bags) * length(disease_group) * n_bootstrap
  
  # Create a progress bar
  pb <- progress_bar$new(
    format = "  Running [:bar] :percent in :elapsed, ETA: :eta",  # Progress bar format
    total = total_iterations,    # Total number of tasks
    clear = FALSE,               # Whether to clear the progress bar
    width = 60                   # Width of the progress bar
  )
  
  # Initialize a list to store the results
  bootstrap_results_list <- vector("list", length = total_iterations)
  result_index <- 1  # Result counter
  
  # Iterate over each bag and disease group
  for (ibag in bags) {
    for (idisease in disease_group) {
      
      # Print the current task information
      message(sprintf("\nProcessing bag: %s, disease: %s\n", ibag, idisease))
      
      # Data preprocessing
      data.x <- rdata[, c("eid", ibag, paste0(idisease, "_occur"),
                          paste0(idisease, "_duration"), numcovs, fctcovs), with = FALSE]
      data.x <- na.omit(data.x)  # Remove missing values
      
      # If the data is empty, log a warning and skip
      if (nrow(data.x) == 0) {
        warning(sprintf("No valid data for bag: %s, disease: %s", ibag, idisease))
        next
      }
      
      # Convert numeric and factor variables to the appropriate types
      data.x[, (numcovs) := lapply(.SD, as.numeric), .SDcols = numcovs]
      data.x[, (fctcovs) := lapply(.SD, as.factor), .SDcols = fctcovs]
      # Standardize the ibag variable
      data.x[[ibag]] <- scale(data.x[[ibag]])
      
      # Perform Bootstrap iterations
      for (b in 1:n_bootstrap) {
        # Set random seed (ensure reproducibility)
        set.seed(seed + b + as.numeric(factor(ibag)) + as.numeric(factor(idisease)))
        
        # Perform Bootstrap sampling (random sampling with replacement)
        N <- nrow(data.x)  # Get the number of samples
        ind_rnd <- sample(N, N, replace = TRUE)
        dat_boot <- data.x[ind_rnd, ]  # Generate the Bootstrap dataset
        
        # Update column names
        colnames(dat_boot)[2:4] <- c("ibag", "status", "duration")
        
        # Construct the formula
        covariates <- c(numcovs, fctcovs)  # Combine numeric and factor variables
        myformula <- as.formula(paste('Surv(duration, status) ~ ibag +',
                                      paste(covariates, collapse = "+")))
        
        # Fit the Cox regression model
        mod <- tryCatch(
          coxph(myformula, data = dat_boot[, -1], x = TRUE),  # x=TRUE saves the design matrix
          error = function(e) {
            warning(sprintf("Cox model failed for bag: %s, disease: %s, bootstrap iteration: %d", 
                            ibag, idisease, b))
            return(NULL)
          }
        )
        
        # Skip the iteration if the model fitting fails
        if (is.null(mod)) next
        
        # Extract model results
        tmp <- summary(mod)$coefficients %>% as.data.frame()
        colnames(tmp) <- c("beta", "hr", "se_beta", "z", "p")
        tmp$var <- rownames(summary(mod)$coefficients)  # Dynamically get variable names
        tmp$status <- idisease  # Add disease group information
        tmp$bootstrap_iteration <- b  # Current Bootstrap iteration
        tmp$bag <- ibag  # Current bag information
        
        # Store the result into the list
        bootstrap_results_list[[result_index]] <- as.data.table(tmp)
        result_index <- result_index + 1
        
        # Update the progress bar
        pb$tick()
      }
    }
  }
  
  # Combine all results
  bootstrap_results <- rbindlist(bootstrap_results_list[1:(result_index - 1)])  # Remove empty list elements
  
  # Return the final results table
  return(bootstrap_results)
}


# Load the dataset
alldata <- fread('./data/demo.disease.onset.poa.csv')
# Define disease groups and organ gap variables
disease.group <- c('Mortality','Disease1','Disease2','Disease3')
organ <- c('Body','Cardiovascular','Hepatic','Immune','Metabolic','Musculoskeletal','Pulmonary','Renal')
organGAP <- paste0(organ, 'Gap')

# Define numeric and factor covariates
numcovs = c('age')
fctcovs = c("sex","region","ethnic")


# Perform the Bootstrap Cox analysis
rlt=bootstrap_cox_analysis(rdata=alldata, bags=organGAP, numcovs = numcovs, fctcovs = fctcovs, disease_group=disease.group, n_bootstrap = 100, seed = 1234)
rlt=rlt[var=='ibag']

# Summarize the results
clean.rlt <- rlt[, .(
  beta_mean = mean(beta, na.rm = TRUE),                    # Calculate mean of beta
  beta_se = bootstrap_se(beta),                           # Calculate standard error
  z_value = mean(beta, na.rm = TRUE) / bootstrap_se(beta), # Calculate Z-value
  final_p = 2 * (1 - pnorm(abs(mean(beta, na.rm = TRUE) / bootstrap_se(beta)))) # Calculate two-tailed P-value
), by = .(status, bag)] %>%
  mutate(
    hr = exp(beta_mean),                                   # Calculate hazard ratio (HR)
    hr_lower = exp(beta_mean - 1.96 * beta_se),            # Calculate lower bound of 95% CI
    hr_upper = exp(beta_mean + 1.96 * beta_se)             # Calculate upper bound of 95% CI
  )

# Print the summarized results
print(clean.rlt)