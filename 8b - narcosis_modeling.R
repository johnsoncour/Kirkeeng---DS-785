library(dplyr)
library(tidyverse)
library(RColorBrewer)
library(tidyr)
library(readxl)
library(caret)
library(smotefamily)
library(mda)

###################################################################
## Setting up data for cross validation

df <- read.csv('narcosis_trainData_variable_reduction.csv')
  ## Not scaled or centered
  ## SMOTE-ed
df <- df %>% select(-c('X'))
df$selective <- as.factor(df$selective)

testData <- read.csv('narcosis_testData.csv')
testData$selective <- as.factor(testData$selective)
col <- colnames(df)
testData <- testData[,col]

#######
trainControl <- trainControl(method = 'cv', number = 10)
truth <- testData$selective

# Checking parameters for normal distribution -- All MACCS are all binary
hist(df$GATS5e)
hist(df$MATS5e)
hist(df$MATS5m)
hist(df$Mp)
hist(df$SdssC)
hist(df$GATS3e)
hist(df$SaaCH)
hist(df$SsssCH)
hist(df$ATS3m)

########## Creating a function to extract TN, FN, TP, FP from models created ##########

model_measures_df <- data.frame(method = c('row1'), variables = c('row1'), 
                                accuracy = c(0), TN = c(0), FN = c(0), TP = c(0), 
                                FP = c(0))

measures <- function(model_name, var){
  con_matrix <- confusionMatrix(table(predict(model_name, testData), truth))
  temp_df <- data.frame(method = model_name$method, 
                        variables = var,
                        accuracy = max(model_name$results$Accuracy, na.rm = TRUE),
                        TN = con_matrix$table[1,1], 
                        FN = con_matrix$table[1,2], 
                        TP = con_matrix$table[2,2],
                        FP = con_matrix$table[2,1])
  model_measures_df <- rbind(model_measures_df, temp_df)
  return(model_measures_df)
}

###############################################################################
############### Cross Validation Modeling ###############
set.seed(53)
###### Random Forest
random_model <- train(selective ~ ., 
                      data = df,
                      method = 'rf',
                      trControl = trainControl,
                      tuneGrid = expand.grid(mtry=seq(1,12, 1)),
                      preProcess = c("center", "scale"))
random_model$bestTune
model_measures_df <- measures(random_model, var = 'all')

###### Generalized Linear Model
glmnettuneGrid <- expand.grid(
  alpha = seq(0, 1, 0.1),
  lambda = seq(0.00000001, 0.001, length = 100)
)

glmnet_model <- train(selective ~ ., 
                      data = df,
                      method = "glmnet", 
                      trControl = trainControl,
                      tuneGrid = glmnettuneGrid,
                      preProcess = c('center', 'scale'))
glmnet_model$bestTune
glmnet_model$results$Accuracy[1029]
model_measures_df <- measures(glmnet_model, 'all')

###### Classification and Regression Trees

CARTGrid <- expand.grid(cp = seq(0, 0.2, 0.005))
CART_model <- train(selective ~ ., 
                    data = df,
                    method = "rpart", 
                    trControl = trainControl,
                    tuneGrid = CARTGrid,
                    preProcess = c("center", "scale"))

CART_model$bestTune
CART_model$results$Accuracy
model_measures_df <- measures(CART_model, 'all')

###### Bagged Classification and Regression Trees
treebag_model <- train(selective ~ ., 
                       data = df,
                       method = "treebag", 
                       trControl = trainControl,
                       preProcess = c("center", "scale"))

model_measures_df <- measures(treebag_model, 'all')

##### Neural network
nnet_model <- train(selective ~ ., 
                    data = df,
                    method = "nnet",
                    trControl = trainControl,
                    tuneGrid = expand.grid(size = c(5, 10, 15, 20, 25, 30), 
                                           decay = c(0.2, 0.01, 0.001, 0.0001)),
                    preProcess = c("center", 'scale'),
                    trace = FALSE)

nnet_model$bestTune
nnet_model$results$Accuracy
model_measures_df <- measures(nnet_model, 'all')

################################################################################

#### Generalized linear model was the best model. Wanted to check if decreasing parameters would make it better.
# Finding most important parameters for random forest

imp <- varImp(glmnet_model, scale = FALSE)
plot(imp)

glmnet_variables <- rownames(imp$importance)[order(imp$importance$Overall, decreasing = TRUE)][1:12]
glmnet_train <- df[,glmnet_variables]
glmnet_train$selective <- df$selective

glmnet_model2 <- train(selective ~ ., 
                       data = glmnet_train,
                       method = 'glmnet',
                       trControl = trainControl,
                       tuneGrid = glmnettuneGrid,
                       preProcess = c("center", "scale"))
glmnet_model2$bestTune
model_measures_df <- measures(glmnet_model2, var = 'glmnet_variables12')

################################################################################
################################################################################

model_measures_df <- model_measures_df[-1,]
model_measures_df$accuracy_calc <- (model_measures_df$TP + model_measures_df$TN) / 
  (model_measures_df$TN + model_measures_df$FN + model_measures_df$TP + model_measures_df$FP)
model_measures_df$sensitivity <- model_measures_df$TP / (model_measures_df$TP + model_measures_df$FN)
model_measures_df$specificity <- model_measures_df$TN / (model_measures_df$TN + model_measures_df$FP)

write.csv(model_measures_df, 'narcosis_model_measures.csv')

###############################################################################

final_rf_model <- glmnet_model2$finalModel

saveRDS(final_rf_model, file = "narcosis_final_glm.rds")
#########################################################

glmnet_variables <- rownames(imp$importance)[order(imp$importance$Overall, decreasing = TRUE)][1:11]
glmnet_train <- df[,glmnet_variables]
glmnet_train$selective <- df$selective

glmnet_model2 <- train(selective ~ ., 
                       data = glmnet_train,
                       method = 'glmnet',
                       trControl = trainControl,
                       tuneGrid = glmnettuneGrid,
                       preProcess = c("center", "scale"))
glmnet_model2$bestTune
confusionMatrix(table(predict(glmnet_model2, testData), truth))
