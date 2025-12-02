# Kirkeeng---DS-785
Facilitating Lampricide Discovery through Computational Chemical Screening

This is my final code submission for my capstone project. 

Table of Contents
1 - create_global_local : This was R code where I investigated the toxicology data. I created the selectivity classification factor. I also divided the data into a global data frame and my first local data frame with the selective chemicals and chemicals in the same 'group'.

2 - prepping_SMILES_TEST : This was a small bit of R code that I had to use because the TEST program could only handle so many inputs. Therefore, I had to make multiple csvs with smaller amounts of SMILES.

3 - combine_TEST_SMILES_FP : R code that combined all of the data from multiple sources (toxicology data, molecular descriptors from TEST, molecular fingerprint/MACCS keys from rdkit in python).

4 - MACCS_FP : Python code that retrieved molecular fingerprints from inputted SMILES.

5 - global_missing_frags : R code that investigated missing molecular fragments and keys from the global data frame.

6a - global_feature_reduction : R code that used correlation coefficients and variance inflation factors to narrow down the features for the global modeling.

6b - global_modeling : R code where I tested different modeling types on the global dataframe.

7a - ACHE_feature_reduction : R code that used correlation coefficients and variance inflation factors to narrow down the features for the local data frame with a mode of action of AChE inhibition.

7b - ACHE_modeling : R code where I tested different modeling types on the local dataframe with a mode of action of AChE inhibition.

8a - narcosis_feature_reduction : R code that used correlation coefficients and variance inflation factors to narrow down the features for the local data frame with a mode of action of narcosis.

8b - narcosis_modeling : R code where I tested different modeling types on the local dataframe with a mode of action of narcosis.

9 - getting_similar_SMILES_and_FP : I needed some python code to get the similar chemicals from PubChem. After that, I also got the molecular fingerprints from the SMILES.

10 - similar_SMILES_predictions : R code that applies the narcotic model to the similar SMILES fingerprints and descriptors to predict if the chemical was selective or not. 
