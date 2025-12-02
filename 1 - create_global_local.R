library(dplyr)
library(tidyverse)
library(tidyr)
library(readxl)
library(writexl)

###################################################################
df <- read_excel('Applegate_original.xlsx')
str(df)

# Preparing the main Applegate df
df[4:9] <- sapply(df[4:9], as.character)
df[,4:9] <- lapply(df[,4:9], function(x) {
  ifelse(is.na(x), '100', x)
})
df[,4:9] <- lapply(df[,4:9], function(x) {
  ifelse(x == '--', NA, x)
})
df[4:9] <- sapply(df[4:9], as.numeric)

# Reading in and preparing the SMILES document
smiles_df <- read_excel('finding_SMILES.xlsx')

smiles_df <- smiles_df %>% 
  dplyr::select(c('Rep_No', 'SMILES_final', 'Courtney', 'Schenck'))

########## Preparing the data variables and observations ##########

# Only keeping the observations that have all six endpoints accounted for
df <- drop_na(df, c('Tmort', 'Bmort', 'SLmort', 'Tsick', 'Bsick', 'SLsick'))

# Creating binary variables for mortalities and sick
df$Tsc <- ifelse(df$Tsick < 99, 1, 0)
df$Bsc <- ifelse(df$Bsick < 99, 1, 0)
df$SLsc <- ifelse(df$SLsick < 99, 1, 0)

df$Tmc <- ifelse(df$Tmort < 99, 1, 0)
df$Bmc <- ifelse(df$Bmort < 99, 1, 0)
df$SLmc <- ifelse(df$SLmort < 99, 1, 0)

# Getting rid of chemicals that I know won't have SMILES
keywords <- c('x-', 'x,', 'isomer', 'derivative', 'mixture', 'compound', 'compd', 'complex', 'zzz')
keywords <- paste(keywords, collapse = '|')

df$has_word_name <- grepl(keywords, df$App_Name, ignore.case = TRUE)
df$has_word_group <- grepl(keywords, df$App_Group, ignore.case = TRUE)

table(df$has_word_name)
table(df$has_word_group)

df <- df[df$has_word_name == FALSE,]
df <- df[df$has_word_group == FALSE,]

########## Creating the Global data frame ##########

# Global QSAR data frame
global_df <- df[1:15]
global_df$selective <- NA

### Chemicals that killed sea lamprey but didn't kill any nontargets
# AND chemicals that killed sea lamprey but sickened one or both targets
# AND chemicals that killed sea lamprey faster than BOTH nontargets
global_df$selective <- ifelse(global_df$SLmc == 1 & global_df$Bmc == 0 & global_df$Tmc == 0, 1, 
                       ifelse((global_df$SLmort < global_df$Bmort) & (global_df$SLmort < global_df$Tmort), 1, global_df$selective))

# Chemicals that sickened sea lamprey but did not affect either nontarget at all
global_df$selective <- ifelse(global_df$SLsc == 1 & global_df$Bsc == 0 & global_df$Tsc == 0 & global_df$Bmc == 0 & global_df$Tmc == 0, 1, 
                              global_df$selective)

# Chemicals that sickened sea lamprey faster than BOTH nontargets --> there are none that meet this criteria. That's why it errors.
global_df$selective <- ifelse(global_df$SLsc == 1 & global_df$Bmc == 0 & global_df$Tmc == 0, 
                       ifelse(global_df$Bsc == 0 & global_df$Tsc == 0, 1, 
                              ifelse((global_df$SLsick < global_df$Bsick) & global_df$SLsick < global_df$Tsick), 1, global_df$selective), global_df$selective)

# Changing nonselective chemicals into 0
global_df$selective <- ifelse(is.na(global_df$selective), 0, global_df$selective)

### Merging SMILES with global data frame
global_df2 <- unique(merge(global_df, smiles_df, by = 'Rep_No', all.x = TRUE))

global_df2 <- global_df2[!is.na(global_df2$SMILES_final), ]

global_df2$has_period <- grepl('\\.', global_df2$SMILES_final)

global_df2 <- global_df2[global_df2$has_period == FALSE,]

writexl::write_xlsx(global_df2[1:19], 'global_chemical_list.xlsx')


########## Creating the Local data frame ##########

# Reducing the data frame to only chemicals that ended in sea lamprey death or sickness 
selective_df <- global_df2[global_df2$selective == 1, ]

# Getting report numbers that were selective so I can designate selective classes on the original data frame
report_no <- as.vector(selective_df$Rep_No)

groups <- as.vector(selective_df$App_Group)
groups_2 <- c('benzoxazine', 'cresol', 'naphthal', 'naphth', 'oxam', 'phenethylamine', 'toluenesulfonic', 'triaza')
groups <- paste(append(groups, groups_2), collapse = "|")

local_df <- global_df2
local_df$selective <- ifelse(local_df$Rep_No %in% report_no, 1, 0)

local_df$has_group <- grepl(groups, local_df$App_Group, ignore.case = TRUE)
local_df$has_name <- grepl(groups, local_df$App_Name, ignore.case = TRUE)

local_df <- local_df[local_df$has_group == TRUE | local_df$has_name == TRUE, ]

#local_df <- local_df[local_df$has_group == TRUE | local_df$has_word == TRUE, ]
writexl::write_xlsx(local_df[,1:19], 'local_chemical_list.xlsx')
