library(data.table)
library(dplyr)

extreme_ager_identification <- function(dat, set) {
  
  #' Identify Extreme Ager, Extreme Younger, and Normal Ager Across Organs
  #'
  #' @param dat A data frame containing the raw data. Each row represents an individual, 
  #'            and columns include organ-specific measurements (gaps) and other variables.
  #' @param set A character vector of column names in `dat` corresponding to organ-specific 
  #'            measurements (e.g., "BodyGap", "CardiovascularGap").
  #'
  #' @details 
  #' This function standardizes the specified columns in `set` and classifies the values 
  #' into three categories:
  #' - **Extreme Ager (EA=1)**: Values > 2 (after standardization).
  #' - **Extreme Younger (EA=-1)**: Values < -2 (after standardization).
  #' - **Normal Ager (EA=0)**: Values between -2 and 2 (inclusive).
  #'
  #' It also calculates summary statistics for each organ, including the number and percentage 
  #' of extreme agers and extreme younger individuals. The function renames the processed columns 
  #' to reflect the classification status.
  #'
  #' @return A list with two components:
  #' - **num_stats**: A data frame summarizing the number and percentage of extreme agers 
  #'   and extreme younger individuals for each organ.
  #' - **EA_dat**: A data frame containing the original data with updated columns to reflect 
  #'   the classification.
  #'
  #' @export
  
  dat <- as.data.frame(dat)  # Ensure the input is a data frame
  
  # Standardize the values in the specified columns
  
  dat[, set] <- scale(dat[, set])
  
  # Initialize a dataframe to store statistics
  
  dfnum <- data.frame(
    Organ = character(), 
    EAnum = numeric(), 
    EApercent = numeric(), 
    EYnum = numeric(), 
    EYpercent = numeric(), 
    stringsAsFactors = FALSE
  )
  
  # Process each organ gap in the set
  
  for (i in set) {
    # Assign values based on thresholds
    dat[which(dat[, i] > -2 & dat[, i] < 2), i] <- 0  # Normal Ager
    dat[which(dat[, i] > 2), i] <- 1  # Extreme Ager
    dat[which(dat[, i] < -2), i] <- -1  # Extreme Younger
    
    
    # Calculate the number and percentage of extreme agers and extreme younger individuals
    age_n <- length(which(dat[, i] == 1))  # Extreme Ager
    age_percent <- age_n / nrow(dat) * 100
    
    young_n <- length(which(dat[, i] == -1))  # Extreme Younger
    young_percent <- young_n / nrow(dat) * 100
    
    # Append results to the dataframe
    result_num <- data.frame(
      Organ = i,
      EAnum = age_n,
      EApercent = age_percent,
      EYnum = young_n,
      EYpercent = young_percent,
      stringsAsFactors = FALSE
    )
    dfnum <- rbind(dfnum, result_num)
    
  }
  
  # Rename columns to reflect extreme aging status
  
  colnames(dat)[colnames(dat) %in% set] <- gsub(
    x = colnames(dat)[colnames(dat) %in% set],
    replacement = "EA", 
    pattern = "Gap"
  )
  
  # Return results as a list
  
  rlt <- list(dfnum, dat)
  names(rlt) <- c('num_stats', 'EA_dat')
  return(rlt)
}

alldata <- fread('./data/demo.disease.onset.poa.csv')
setDF(alldata)

organ <- c('Body','Cardiovascular','Hepatic','Immune','Metabolic','Musculoskeletal','Pulmonary','Renal')
organGap <- paste0(organ, 'Gap')
results=extreme_ager_identification(alldata, organGap)
print(results$num_stats)
print(results$EA_dat)
