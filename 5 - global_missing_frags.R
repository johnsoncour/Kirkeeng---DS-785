library(dplyr)
library(tidyverse)
library(tidyr)
library(readxl)
library(caret)
library(smotefamily)

###################################################################
df <- read_excel('global_TEST.xlsx')
df <- df %>% 
  select(-c('SMILES_final', 'App_Group', 'App_Name', 'Tmort', 'Tsick', 'Bmort', 
            'Bsick', 'SLmort', 'SLsick', 'Tsc', 'Tmc', 'Bsc', 'Bmc', 'SLmc', 
            'SLsc', 'Courtney', 'Schenck', 'SmilesRan'))

MACCS <- read.csv('MACCS_fingerprints.csv')
MACCS <- MACCS %>% 
  select(-c('SmilesRan', 'selective', 'Predicted.MOA'))

df <- merge(df, MACCS, by = 'Rep_No')

############################################################################
######### Finding molecular fragments that were not tested in Applegate #########

# Getting just the fragment descriptors and then finding fragments that only have all 0's

df_fragments <- na.omit(df[, which(colnames(df) == 'As [+5 valence, one double bond]') : which(colnames(df) == '-N=S=O')])

df_fragments_missing <- na.omit(df_fragments) %>% 
  select(where(~n_distinct(.) == 1))

df_MACCS <- na.omit(df[, which(colnames(df) == 'MACCS_1') : which(colnames(df) == 'MACCS_166')])

df_MACCS_missing <- na.omit(df_MACCS) %>% 
  select(where(~n_distinct(.) == 1))

# Making a dataframe with missing fragments

fragments <- c(as.vector(colnames(df_fragments_missing)), as.vector(colnames(df_MACCS_missing)))
number <- seq(1, ncol(df_fragments_missing) + ncol(df_MACCS_missing), 1)

missing_frag <- data.frame(number, fragments)

writexl::write_xlsx(missing_frag, 'global_missing_fragments.xlsx')

########## Removing all unnecessary variables ##########

df2 <- na.omit(df) %>% 
  select(where(~n_distinct(.) > 1))

write.csv(df2, 'global_total.csv')