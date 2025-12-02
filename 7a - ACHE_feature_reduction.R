library(dplyr)
library(tidyverse)
library(tidyr)
library(readxl)
library(corrplot)
library(RColorBrewer)
library(car)
library(caret)
library(glmnet)

###################################################################
df <- read.csv('global_total.csv')

########## Limiting dataframe using local df and MOA is AChE inhibition ##########

# Only using chemicals that shared similar group names in Applegate
local_df <- read_excel('local_chemical_list.xlsx')
local_rep <- local_df$Rep_No

df <- df[df$Rep_No %in% local_rep & df$selective != '' & df$Predicted.MOA == 'AChE inhibition',]
rm(local_df)

ACHE_df <- na.omit(df) %>% 
  select(-c('Rep_No', 'X')) %>% 
  select(where(~n_distinct(.) > 1))

########## Finding variables with high correlation to selectivity using global df ##########
# Preparing the data
set.seed(53)
trainIndex <- createDataPartition(ACHE_df$selective, p = 0.8, list = FALSE)
trainData <- ACHE_df[trainIndex,]
testData <- ACHE_df[-trainIndex,]

trainData_SMOTE <- SMOTE(trainData[,-1], trainData[,1], K = 3)
trainData <- trainData_SMOTE$data
colnames(trainData)[ncol(trainData)] <- 'selective'

###############################################
trainData <- trainData %>% 
  select(where(~n_distinct(.) > 1))
trainData <- trainData[, c("selective", setdiff(names(trainData), "selective"))]

trainData$selective <- ifelse(trainData$selective == '1', 1, 0)
aaa <- trainData

trainData_scale <- data.frame(scale(trainData, center = TRUE, scale = TRUE))

########## AChE inhibition parameter correlations cutoff at 0.1 ##########

# Initial parameter search for AChE inhibition chemicals

ACHE_corr <- data.frame(cor(trainData_scale, use = 'pairwise.complete.obs'))

ACHE_corr$descriptor <- rownames(ACHE_corr)
ACHE_corr$selective <- abs(ACHE_corr$selective)

# Extracting variables that have a correlation of greater than 0.3
ACHE_corr <- ACHE_corr[ACHE_corr$selective > 0.3,]

# Getting top 20 variables
ACHE_corr <- ACHE_corr[order(-ACHE_corr$selective), ]
ACHE_corr <- ACHE_corr[1:31,]

ACHE_descriptors <- ACHE_corr$descriptor

ACHE_df <- data.frame(trainData_scale[, ACHE_descriptors])

################################################################################
########## Variance Inflation Factor ##########
model_vif <- lm(selective ~ . , data = ACHE_df) #Had aliases. Needed to delete those with a correlation = 1.
alias(model_vif)

ACHE_df_noalias <- ACHE_df %>% 
  select(-c('SaaO_acnt', 'AO', 'MACCS_57', 'nR05', 'SRW05', 'MACCS_83', 'MACCS_96',
            'ssi', 'MACCS_147')) ## Getting rid of the "alias"

ACHE_corr_noalias <- cor(ACHE_df_noalias, use = 'pairwise.complete.obs')
corrplot(ACHE_corr_noalias, method = "square", type = "upper", col=rev(brewer.pal(n=8, name="RdYlBu")))

model_vif <- lm(selective ~ . , data = ACHE_df_noalias)

vif_values <- sort(vif(model_vif))
vif_values

# Reducing variables to get all VIF values < 5 
zzz <- ACHE_df_noalias %>% 
  select(-c('xch5', 'MACCS_133', 'MACCS_155', 'icycem', 'xvch5', 'MACCS_109', 
            'GATS2e', 'MATS6e'))

ACHE_corr_vif <- cor(zzz, use = 'pairwise.complete.obs')
corrplot(ACHE_corr_vif, method = "square", type = "upper", col=rev(brewer.pal(n=8, name="RdYlBu")))

model_vif2 <- lm(selective ~ . , data = zzz)

vif_values2 <- sort(vif(model_vif2))
vif_values2

###
final_colnames <- colnames(zzz)

yyy <- aaa[,final_colnames]
testData <- testData[,final_colnames]

write.csv(yyy, 'ACHE_trainData_variable_reduction.csv')
write.csv(testData, 'ACHE_testData.csv')
