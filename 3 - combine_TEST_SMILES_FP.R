library(dplyr)
library(tidyverse)
library(tidyr)
library(readxl)
library(writexl)

###################################################################
df <- read_excel('global_chemical_list.xlsx')

########## Merging TEST descriptors and MOA data ##########

# Combining TEST descriptor csvs
csv_folder_path_TEST <- "C:/...." 
file_list <- list.files(path = csv_folder_path_TEST, pattern = "\\.csv$", full.names = TRUE)

TEST_descriptors <- file_list %>%
  lapply(read_csv) %>%
  bind_rows()

TEST_descriptors <- TEST_descriptors %>% dplyr::select(-c('Index', 'ID', 'Error'))
colnames(TEST_descriptors)[colnames(TEST_descriptors) == 'Query'] <- 'SMILES_final'

# Combining TEST MOA csvs
csv_folder_path_TEST <- "C:/...." 
file_list <- list.files(path = csv_folder_path_TEST, pattern = "\\.csv$", full.names = TRUE)

TEST_moa <- file_list %>%
  lapply(read_csv) %>%
  bind_rows()

TEST_moa <- TEST_moa %>% dplyr::select(c('Query', 'Predicted MOA'))
colnames(TEST_moa)[colnames(TEST_moa) == 'Query'] <- 'SMILES_final'

# Combining all TEST data
TEST_all <- unique(merge(TEST_descriptors, TEST_moa, by = 'SMILES_final', all.y = TRUE)) 

########## Combining Applegate and TEST data ##########
TEST_df <- merge(df, TEST_all, by = "SMILES_final")
TEST_df <- TEST_df[!is.na(TEST_df$SmilesRan),]

writexl::write_xlsx(TEST_df[order(TEST_df$Rep_No),], 'global_TEST.xlsx')

#######################################################

########## Pulling TEST's standardized SMILES to run in rdkit for fingerprints ##########

FP_df <- TEST_df %>% select(c('SmilesRan', 'Rep_No', 'selective', 'Predicted MOA'))
FP_df$`Predicted MOA`[FP_df$`Predicted MOA` == 'N/A'] <- NA
FP_df <- na.omit(FP_df)

write.csv(FP_df[order(FP_df$Rep_No),], 'SMILES_for_FP.csv', row.names = FALSE)