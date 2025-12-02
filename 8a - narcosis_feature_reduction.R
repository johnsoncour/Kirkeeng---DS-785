library(dplyr)
library(tidyverse)
library(tidyr)
library(readxl)
library(corrplot)
library(RColorBrewer)
library(car)
library(caret)
library(glmnet)
library(smotefamily)

###################################################################
df <- read.csv('global_total.csv')

########## Limiting dataframe using local df and MOA is Narcosis ##########

# Only using chemicals that shared similar group names in Applegate
local_df <- read_excel('local_chemical_list.xlsx')
local_rep <- local_df$Rep_No

df <- df[df$Rep_No %in% local_rep & df$selective != '' & df$Predicted.MOA == 'Narcosis',]
rm(local_df)

narcosis_df <- na.omit(df) %>% 
  select(-c('Rep_No', 'X')) %>% 
  select(where(~n_distinct(.) > 1))

########## Finding variables with high correlation to selectivity using global df ##########
# Preparing the data
set.seed(53)
trainIndex <- createDataPartition(narcosis_df$selective, p = 0.8, list = FALSE)
trainData <- narcosis_df[trainIndex,]
testData <- narcosis_df[-trainIndex,]

trainData_SMOTE <- SMOTE(trainData[,-1], trainData[,1], K = 3)
trainData <- trainData_SMOTE$data
colnames(trainData)[ncol(trainData)] <- 'selective'

###############################################
trainData <- trainData %>% 
  select(where(~n_distinct(.) > 1))
trainData <- trainData[, c("selective", setdiff(names(trainData), "selective"))]

trainData$selective <- ifelse(trainData$selective == '1', 1, 0)
yyy <- trainData
trainData_scale <- data.frame(scale(trainData, center = TRUE, scale = TRUE))

########## Narcosis parameter correlations cutoff at 0.1 ##########

# Initial parameter search for Narcosis chemicals

narcosis_corr <- data.frame(cor(trainData_scale, use = 'pairwise.complete.obs'))

narcosis_corr$descriptor <- rownames(narcosis_corr)
narcosis_corr$selective <- abs(narcosis_corr$selective)

# Extracting variables that have a correlation of greater than 0.3
narcosis_corr <- narcosis_corr[narcosis_corr$selective > 0.3,]

# Getting top 30 variables
narcosis_corr <- narcosis_corr[order(-narcosis_corr$selective), ]
narcosis_corr <- narcosis_corr[1:31,]

narcosis_descriptors <- narcosis_corr$descriptor

narcosis_df <- data.frame(trainData_scale[, narcosis_descriptors])

################################################################################
########## Variance Inflation Factor ##########
model_vif <- lm(selective ~ . , data = narcosis_df) #Had aliases. Needed to delete those with a correlation = 1.
alias(model_vif)

narcosis_df_noalias <- narcosis_df %>% 
  select(-c('MACCS_143', 'ACH')) ## Getting rid of the "alias"

narcosis_corr_noalias <- cor(narcosis_df_noalias, use = 'pairwise.complete.obs')
corrplot(narcosis_corr_noalias, method = "square", type = "upper", col=rev(brewer.pal(n=8, name="RdYlBu")))

model_vif <- lm(selective ~ . , data = narcosis_df_noalias)

vif_values <- sort(vif(model_vif))
vif_values

# Reducing variables to get all VIF values < 5 
zzz <- narcosis_df_noalias %>% 
  select(-c('SaaCH_acnt', 'nAB', 'Mv', 'SHHBd', 'nBM', 'ATS2m', 'Hy', 'nBnz', 
            'X.CH...aliphatic.attach.', 'MACCS_113', 'Ui', 'MACCS_152', 'numHBd'))

zzz_corr <- cor(zzz, use = 'pairwise.complete.obs')
corrplot(zzz_corr, method = "square", type = "upper", col=rev(brewer.pal(n=8, name="RdYlBu")))

model_vif2 <- lm(selective ~ . , data = zzz)

vif_values2 <- sort(vif(model_vif2))
vif_values2

###

columnnames <- colnames(zzz)

www <- yyy[,columnnames]


write.csv(www, 'narcosis_trainData_variable_reduction.csv')
write.csv(testData, 'narcosis_testData.csv')
