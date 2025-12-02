import pandas as pd
from rdkit import Chem
from rdkit.Chem import MACCSkeys
from rdkit import DataStructs
import numpy as np


#%%
# Read in csv
df = pd.read_csv('SMILES_for_FP.csv')
df = df.dropna(subset=['selective'])

# Creating a column of MACCS fingerprints
def smiles_to_maccs(smiles):
    mol = Chem.MolFromSmiles(smiles)
    if mol is not None:
        return list(MACCSkeys.GenMACCSKeys(mol))
    else:
        print(f"Invalid SMILES: {smiles}")
        return None


df['maccs_keys'] = df['SmilesRan'].apply(smiles_to_maccs)

df = df[df['maccs_keys'].notnull()]


# Making a df where each MACCS bit is its own column
maccs_df = pd.DataFrame(df['maccs_keys'].tolist())

maccs_df.columns = [f'MACCS_{i}' for i in range(maccs_df.shape[1])]

# Combining the two df and creating a csv
df = pd.concat([df, maccs_df], axis=1)

df.drop(['maccs_keys'], axis=1, inplace=True)
df.to_csv('MACCS_fingerprints.csv', index=False)
