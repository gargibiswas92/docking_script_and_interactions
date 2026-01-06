#!/bin/bash
import sys
import pandas as pd

smile_raw_file = sys.argv[0]
smile_out_file = sys.argv[1]

# data = pd.read_csv('all_smiles.csv', on_bad_lines='skip', delimiter=';')
data = pd.read_csv(smile_raw_file, error_bad_lines=False, delimiter=';')
# print(data.columns)
smiles_data = data[['ChEMBL ID', 'Smiles']]
smiles_data = smiles_data.rename(columns={'ChEMBL ID': 'ID'})

smiles_data.to_csv(smile_out_file, index=False)