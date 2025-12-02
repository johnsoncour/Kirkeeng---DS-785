library(dplyr)
library(tidyverse)
library(tidyr)
library(readxl)
library(writexl)

###################################################################
df <- read_excel('global_chemical_list.xlsx')

########## Splitting observations into multiple csv's ##########
########## because TEST can read 300 at a time #################

number <- seq(1, nrow(df), 1)
df <- data.frame(number, df$SMILES_final)

# Number of chemicals per csv so TEST can read it
obs_per_csv <- 290

# Calculate the number of files needed
num_files <- ceiling(nrow(df) / obs_per_csv)

# Loop to split and save the data frame
for (ii in 1:num_files) {
  # Calculate start and end row indices for the current subset
  start_row <- (ii - 1) * obs_per_csv + 1
  end_row <- min(ii * obs_per_csv, nrow(df)) # Ensure not to exceed data frame rows
  
  # Extract the subset
  subset_df <- df[start_row:end_row, ]
  
  # Define the output file name
  file_name <- paste0("TEST/global_SMILES_", ii, ".csv")
  
  # Write the subset to a CSV file
  write.csv(subset_df[,2], file = file_name, row.names = FALSE)
}