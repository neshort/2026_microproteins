#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Mon Sep 16 13:47:22 2024

@author: nes115
"""

#%% Import requirements
import pandas as pd
from pathlib import Path, PurePath

#%% Function to retrieve all significant features for a given list of strains
def get_feats(pvals, l_peptide_shortlist, save_dir):
    ### this function returns  .csv files containing the significant features for a given list of peptides ###

    for strain in l_peptide_shortlist:
        filtered_df = pd.DataFrame(pvals[pvals[strain] <= 0.05])
        features = filtered_df[['Unnamed: 0', strain]]
        features = features.rename(columns={'Unnamed: 0':'feature', strain:'pvalue'})
        features = features.sort_values(by=['pvalue'], ascending=True)
        saveto = PurePath(Path(save_dir), Path(str(strain) + '_feat.csv'))
        features.to_csv(saveto, index=False)
        
        # pvals = df of pvals; NOT A PATH!! Note that feature must be index.
        # l_peptide_shortlist = the list of peptides; must be a list of strings
        # save_dir = the directory to which you want to save the .csv file)
        
    return

