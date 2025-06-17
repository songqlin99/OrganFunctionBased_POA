rm(list=ls());gc()

library(survival)    
library(survminer)   
library(data.table)
library(dplyr)
library(ggplot2)
library(grid)
library(ggpubr)

rdat1 <- fread('./data/demo.extreme.ager.csv')
disease_group=c('Mortality','Disease1','Disease2','Disease3')

# Take Body for example
p.rlt <- data.table()
p.details <- data.table()
for (idisease in disease_group) {
  selcols <- c(paste0(idisease, "_occur"), paste0(idisease, "_duration"), "BodyEA")
  tmpda <- rdat1[, ..selcols]
  
  # Rename columns for consistency
  colnames(tmpda) <- c('event', 'time', 'Group')
  
  # Convert Group to a factor with specified levels
  tmpda$Group <- factor(tmpda$Group, levels = c("-1", "0", "1"))
  
  # Check if there is more than one group
  unique_groups <- unique(tmpda$Group[!is.na(tmpda$Group)])  # Exclude NA values
  if (length(unique_groups) <= 1) {
    message(sprintf("Skipping disease '%s': Only 1 group found.", idisease))
    next  # Skip to the next disease
  }
  
  # Perform survival difference analysis
  diff <- survdiff(Surv(time, event) ~ Group, data = tmpda)
  pValue <- diff$p
  
  # Format p-value
  if (pValue < 0.001) {
    pValue <- "p<0.001"
  } else {
    pValue <- paste0("p=", sprintf("%.03f", pValue))
  }
  
  # Extract information from survdiff object
  group_names <- names(diff$n)  # Group names
  group_sizes <- diff$n         # Sample sizes per group
  
  # Observed and expected events
  observed <- diff$obs
  expected <- diff$exp
  
  # Calculate (O-E)^2/E and (O-E)^2/V
  oe_sq_e <- (observed - expected)^2 / expected
  oe_sq_v <- (observed - expected)^2 / diag(diff$var)
  
  # Extract chi-squared statistic and p-value
  chi_sq <- diff$chisq
  p_value <- 1 - pchisq(chi_sq, df = length(group_names) - 1)
  
  # Create results data frame
  results <- data.frame(
    Group = group_names,
    Sample_Size = as.vector(group_sizes),
    Observed = observed,
    Expected = expected,
    OE_Sq_E = round(oe_sq_e, 4),
    OE_Sq_V = round(oe_sq_v, 4)
  )
  #colnames(results) <- c("Group","Sample_Size","Observed","Expected","OE_Sq_E","OE_Sq_V")
  
  # Add global chi-squared statistic and p-value
  global_stats <- data.frame(
    Group = "Overall",
    Sample_Size = sum(group_sizes),
    Observed = NA,
    Expected = NA,
    OE_Sq_E = round(chi_sq, 4),
    OE_Sq_V = round(p_value, 4)
  )
  
  # Ensure global stats match the column structure of results
  colnames(global_stats) <- colnames(results)
  results <- rbind(results, global_stats)
  
  # Add p-value and chi-squared statistic to results
  results$p_value <- p_value
  results$chi_sq <- chi_sq
  
  results$disease = idisease
  results$organ='Body'
  
  # Append summary statistics to the results table
  p.tmp <- data.table(disease = idisease, p.value = p_value, chi_sq = chi_sq, organ='Body')
  p.rlt <- rbind(p.rlt, p.tmp)
  p.details <- rbind(p.details,results)
}

print(p.rlt)
print(p.details)

