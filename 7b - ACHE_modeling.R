library(dplyr)
library(tidyverse)
library(RColorBrewer)
library(tidyr)
library(readxl)
library(caret)
library(smotefamily)

###################################################################
## Setting up data for cross validation
df <- read.csv('ACHE_trainData_variable_reduction.csv')
  ## Not scaled or centered
  ## SMOTE-ed

df <- df %>% select(-c('X'))
df$selective <- as.factor(df$selective)

testData <- read.csv('ACHE_testData.csv')

trainControl <- trainControl(method = 'cv', number = 10)
truth <- testData$selective

########## Preparing the data frame for modeling ##########

# Checking parameters for normal distribution -- All MACCS are all binary
hist(df$MATS2p)
hist(df$SaaO)
hist(df$MATS6m)
hist(df$GATS4e)
hist(df$nDB)

## Setting up training and test data for cross validation
trainControl <- trainControl(method = 'cv', number = 10)
truth <- testData$selective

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

# Finding most important parameters for random forest
imp <- varImp(random_model, scale = FALSE)
plot(imp)

rf_variables <- rownames(imp$importance)[order(imp$importance$Overall, decreasing = TRUE)][1:8]
rf_train <- df[,rf_variables]
rf_train$selective <- df$selective

random_model2 <- train(selective ~ ., 
                      data = rf_train,
                      method = 'rf',
                      trControl = trainControl,
                      tuneGrid = expand.grid(mtry=seq(1,12, 1)),
                      preProcess = c("center", "scale"))
random_model$bestTune
model_measures_df <- measures(random_model2, var = 'rf_variables8')

###### Generalized Linear Model
glmnettuneGrid <- expand.grid(
  alpha = seq(0, 1, 0.1),
  lambda = seq(0.0001, 0.1, length = 100)
)

glmnet_model <- train(selective ~ ., 
                      data = df,
                      method = "glmnet", 
                      trControl = trainControl,
                      tuneGrid = glmnettuneGrid,
                      preProcess = c('center', 'scale'))
glmnet_model$bestTune
glmnet_model$results$Accuracy
model_measures_df <- measures(glmnet_model, 'all')

# Finding most important parameters for generalized linear model
imp <- varImp(glmnet_model, scale = FALSE)
plot(imp)

glmnet_variables <- rownames(imp$importance)[order(imp$importance$Overall, decreasing = TRUE)][1:8]
glmnet_train <- df[,glmnet_variables]
glmnet_train$selective <- df$selective

glmnet_model2 <- train(selective ~ ., 
                       data = glmnet_train,
                       method = 'glmnet',
                       trControl = trainControl,
                       tuneGrid = glmnettuneGrid,
                       preProcess = c("center", "scale"))
glmnet_model2$bestTune
model_measures_df <- measures(glmnet_model2, var = 'glmnet_variables8')

###### Classification and Regression Trees

CARTGrid <- expand.grid(cp = seq(0, 0.2, 0.005))
CART_model <- train(selective ~ ., 
                    data = df,
                    method = "rpart", 
                    trControl = trainControl,
                    tuneGrid = CARTGrid,
                    preProcess = c("center", "scale"))

CART_model$bestTune
model_measures_df <- measures(CART_model, 'all')

# Finding most important parameters for classification and Regression Trees
imp <- varImp(CART_model, scale = FALSE)
plot(imp)

CART_variables <- rownames(imp$importance)[order(imp$importance$Overall, decreasing = TRUE)][1:7]
CART_train <- df[,CART_variables]
CART_train$selective <- df$selective

CART2_model <- train(selective ~ ., 
                     data = CART_train,
                     method = "rpart", trControl = trainControl,
                     tuneGrid = CARTGrid,
                     preProcess = c("center", "scale"))

CART2_model$bestTune
model_measures_df <- measures(CART2_model, 'CART_variables7')

###### Bagged Classification and Regression Trees
treebag_model <- train(selective ~ ., 
                       data = df,
                       method = "treebag", 
                       trControl = trainControl,
                       preProcess = c("center", "scale"))

model_measures_df <- measures(treebag_model, 'all')

# Finding most important parameters for Bagged Classification and Regression Trees
imp <- varImp(treebag_model, scale = FALSE)
plot(imp)

treebag_variables <- rownames(imp$importance)[order(imp$importance$Overall, decreasing = TRUE)][1:8]
treebag_train <- df[,treebag_variables]
treebag_train$selective <- df$selective

treebag2_model <- train(selective ~ ., 
                        data = treebag_train,
                        method = "treebag", 
                        trControl = trainControl,
                        preProcess = c("center", "scale"))

model_measures_df <- measures(treebag2_model, 'treebag_variables8')

##### Neural network
nnet_model <- train(selective ~ ., 
                    data = df,
                    method = "nnet",
                    trControl = trainControl,
                    tuneGrid = expand.grid(size = c(5, 10, 15, 20), decay = c(0.2, 0.01, 0.001)),
                    preProcess = c("center", 'scale'),
                    trace = FALSE)

nnet_model$bestTune
nnet_model$results$Accuracy
model_measures_df <- measures(nnet_model, 'all')

# Finding most important parameters for Neural Network
imp <- varImp(nnet_model, scale = FALSE)
plot(imp)

nnet_variables <- rownames(imp$importance)[order(imp$importance$Overall, decreasing = TRUE)][1:8]
nnet_train <- df[,nnet_variables]
nnet_train$selective <- df$selective

nnet_model2 <- train(selective ~ ., 
                    data = nnet_train,
                    method = "nnet",
                    trControl = trainControl,
                    tuneGrid = expand.grid(size = c(5, 10, 15, 20), decay = c(0.2, 0.01, 0.001)),
                    preProcess = c("center", 'scale'),
                    trace = FALSE)

nnet_model2$bestTune
nnet_model2$results$Accuracy
model_measures_df <- measures(nnet_model2, 'nnet_variables8')

################################################################################

model_measures_df <- model_measures_df[-1,]
model_measures_df$accuracy_calc <- (model_measures_df$TP + model_measures_df$TN) / 
  (model_measures_df$TN + model_measures_df$FN + model_measures_df$TP + model_measures_df$FP)
model_measures_df$sensitivity <- model_measures_df$TP / (model_measures_df$TP + model_measures_df$FN)
model_measures_df$specificity <- model_measures_df$TN / (model_measures_df$TN + model_measures_df$FP)

write.csv(model_measures_df, 'ACHE_model_measures.csv')

################################################################################

# Because the random forest model was the only one that did not have false positives,
## I wanted to see if changing the probability of the predicted factor would give 
### true positives. However, all it did was increase the false positives.

predicted_random <- predict(random_model, testData, type = 'prob')
predicted_class_random <- ifelse(predicted_random$`1` < 0.3, 0, 1)

confusionMatrix(table(predicted_class_random, truth))

### No modeling correctly predicted the one selective chemical. 
