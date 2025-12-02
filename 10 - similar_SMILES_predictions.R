library(dplyr)
library(tidyverse)


###################################################################
## Retrieving TEST descriptors of the similar compounds' SMILES

descriptors <- read.csv('similar_SMILES_Batch_Descriptors.csv')
descriptors <- descriptors %>% 
  select(-c('ID', 'Query', 'Error'))

descriptors <- descriptors[!is.na(descriptors$x0),]

## Retrieving MOA and MACCS keys/FP of the similar compounds' SMILES
MOA_FP <- read.csv('similar_SMILES_MOA_MACCS_FP.csv')
MOA_FP <- MOA_FP %>% 
  select(-c('ID', 'Query', 'Error', 'Exp_Value._.Log10.mol.L.', 
            'Pred_Value._.Log10.mol.L.', 'Exp_Value._mg.L', 'Pred_Value._mg.L',
            'Experimental.MOA'))
MOA_FP[MOA_FP == ''] <- NA
MOA_FP <- MOA_FP[!is.na(MOA_FP$Predicted.MOA),]

## Merging dfs and cleaning it up
df <- merge(descriptors, MOA_FP, by = 'Index', all.y = TRUE)

df <- df %>% 
   select(c('SmilesRan.x' , 'MATS5e', 'SsssCH', 'MACCS_154', 'MACCS_126', 'MACCS_127',
            'SaaCH', 'Mp', 'GATS3e', 'MACCS_54', 'SdssC', 'MACCS_131', 'MACCS_104'))

df <- df[!duplicated(df), ]

###################################################################
### Predicting using model
model_object <- readRDS("narcosis_final_glm.rds")

pred_results <- predict(model_object, df)
table(pred_results)


### Too many predicted as "selective"
#### Tried using probability instead 
sim_SMILES_pred <- predict(model_object, df, type = 'prob')

sim_SMILES_pred$SMILES <- df$SmilesRan.x 

# Took top 30 probabilities
final_SMILES <- sim_SMILES_pred[order(sim_SMILES_pred$`0`),]
final_SMILES <- final_SMILES[1:30,]

write.csv(final_SMILES, 'final_SMILES.csv')
