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

df <- df %>% select(-c('Predicted.MOA', 'X', 'Rep_No'))
df$selective <- as.numeric(as.character(df$selective))

########## Finding variables with high correlation to selectivity using global df ##########
# Preparing the data
set.seed(53)
trainIndex <- createDataPartition(df$selective, p = 0.8, list = FALSE)
trainData <- df[trainIndex,]
testData <- df[-trainIndex,]

trainData_SMOTE <- SMOTE(trainData[,-1], trainData[,1], K = 5)
trainData <- trainData_SMOTE$data
colnames(trainData)[ncol(trainData)] <- 'selective'

###############################################
trainData <- trainData %>% 
  select(where(~n_distinct(.) > 1))
trainData <- trainData[, c("selective", setdiff(names(trainData), "selective"))]

trainData$selective <- ifelse(trainData$selective == '1', 1, 0)

trainData_scale <- data.frame(scale(trainData, center = TRUE, scale = TRUE))

# Running cor on the variables
corr_all <- data.frame(cor(trainData_scale, use = 'pairwise.complete.obs'))

# Investigating the highest positive and the highest negative correlations
selective_correlations <- sort(corr_all$selective)

###############
corr_all$descriptor <- rownames(corr_all)
corr_all$selective <- abs(corr_all$selective)

# Extracting variables that have a correlation of greater than 0.30
corr_all <- corr_all[corr_all$selective > 0.3,]
global_descriptors <- corr_all$descriptor

df2 <- data.frame(trainData[, global_descriptors])


final_corr <- cor(df2, use = 'pairwise.complete.obs')
corrplot(final_corr, method = "square", type = "upper", col=rev(brewer.pal(n=8, name="RdYlBu")))

################################################################################
########## Variance Inflation Factor ##########
model_vif <- lm(selective ~ . , data = df2)

vif_values <- sort(vif(model_vif))
vif_values

write.csv(df2, 'global_trainData_variable_reduction.csv')
write.csv(testData, 'global_testData.csv')