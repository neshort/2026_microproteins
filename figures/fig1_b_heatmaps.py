#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Fri May  2 14:13:23 2025

@author: nes115
"""

#%% Set working directory

import os

# Get the directory in which the script is located
home = os.path.dirname(os.path.abspath(__file__))

# Set the working directory to the script's directory
os.chdir(home)

#%% Import requirements

import pandas as pd
from heatmaps import cluster_map_leaf
from matplotlib.colors import to_rgba

#%% Import tierpsy feature lists

t48 = pd.read_csv(f'{home}/../../2026_microproteins_zenodo/figures/auxiliary_files/tierpsy_48.csv')
l_t48 = list(t48)

t256 = pd.read_csv(f'{home}/../../2026_microproteins_zenodo/figures/auxiliary_files/tierpsy_256_all_stim.csv')
l_t256 = list(t256)

#%% Import data and strain lists

be002 = pd.read_csv(f'{home}/../../2026_microproteins_zenodo/figures/auxiliary_files/n104_id.csv')
be002_strains = list(be002['well_code'])

well_code_df = pd.read_csv(f'{home}/../../2026_microproteins_zenodo/figures/auxiliary_files/well_codes.csv')
strains = list(well_code_df['well_code'])

be002_feat2 = pd.read_csv(f'{home}/../../2026_microproteins_zenodo/behavioural_screens/analysed_data/1_processing_and_qc/screen2/camera_qc/screen2_2std_clean_feat2.csv')
be002_meta2 = pd.read_csv(f'{home}/../../2026_microproteins_zenodo/behavioural_screens/analysed_data/1_processing_and_qc/screen2/camera_qc/screen2_2std_clean_meta2.csv')

be007_feat2 = pd.read_csv(f'{home}/../../2026_microproteins_zenodo/behavioural_screens/analysed_data/1_processing_and_qc/screen3/camera_qc/screen3_2std_clean_feat2.csv')
be007_meta2 = pd.read_csv(f'{home}/../../2026_microproteins_zenodo/behavioural_screens/analysed_data/1_processing_and_qc/screen3/camera_qc/screen3_2std_clean_meta2.csv')

#%% Check feature count

suffixes = ["_prestim", "_bluelight", "_poststim"]

for suffix in suffixes:
    count = sum(col.endswith(suffix) for col in be002_feat2.columns)
    print(f"Columns ending with '{suffix}': {count}")

for suffix in suffixes:
    count = sum(col.endswith(suffix) for col in be007_feat2.columns)
    print(f"Columns ending with '{suffix}': {count}")
    
#%% Subset on toxin data

# Make a copy to avoid changing original data
be002_meta2 = be002_meta2.copy()
be007_meta2 = be007_meta2.copy()
be002_feat2 = be002_feat2.copy()
be007_feat2 = be007_feat2.copy()

# Suffix well_code for origin tracking
be002_meta2['well_code'] = be002_meta2['well_code'].astype(str) + '_be002'
be007_meta2['well_code'] = be007_meta2['well_code'].astype(str) + '_be007'

# Prefix index to make them unique and preserve matching
be002_meta2.index = 'be002_' + be002_meta2.index.astype(str)
be007_meta2.index = 'be007_' + be007_meta2.index.astype(str)

be002_feat2.index = 'be002_' + be002_feat2.index.astype(str)
be007_feat2.index = 'be007_' + be007_feat2.index.astype(str)

# Concatenate
meta2_combined = pd.concat([be002_meta2, be007_meta2], axis=0)
feat2_combined = pd.concat([be002_feat2,be007_feat2], axis=0)

# Confirm matching indexes
assert all(meta2_combined.index == feat2_combined.index)

meta2_combined.to_csv(f'{home}/../../2026_microproteins_zenodo/figures/fig1_b/be002_be007_meta2_combined.csv', index = False)
feat2_combined.to_csv(f'{home}/../../2026_microproteins_zenodo/figures/fig1_b/be002_be007_feat2_combined.csv', index = False)

# Count occurrences of each unique value in 'well_code'
well_code_counts = meta2_combined['well_code'].value_counts()
print(well_code_counts)

#%% Set plot parameters

l_strains = ['1000_be002','2000_be002','3000_be002','35_be004','36_be004','37_be004', '6_be007', '7_be007', '13_be007']

fam_id_colors = {'Control_A (n=47)': (0.7, 0.7, 0.7), 'Cry6A_A (n=43)' : (0.8, 0.2, 0.2), 'Cry6Am_A (n=49)' : (0.25, 0.30, 0.55),'Control_B (n=264)': (0.7, 0.7, 0.7), 'Cry6A_B (n=159)' : (0.8, 0.2, 0.2), 'Cry6Am_B (n=104)' : (0.25, 0.30, 0.55)}


pos_row_colour = [0.01, 0.05, 0.008, 0.45]
pos_cbar = [0.365, 0.05, 0.005, 0.2]
pos_y_dendrogram = [0.0, 0.05, 0.008, 0.45]

def rgb(r, g, b):
    return to_rgba((r/255, g/255, b/255))

color_list = {
    'width': rgb(0,0,0),
    'length': rgb(230,159,0),
    'velocity': rgb(86,180,233),
    'speed':rgb(0,158,115),
    'area': rgb(240,228,66),
    'motion': rgb(0,114,178),
    'curvature': rgb(213,94,0),
    'other': rgb(204,121,167)
    }

#%% Plot heatmap of tierpsy 256 features

save_dir = f'{home}/../../2026_microproteins_zenodo/figures/fig1_b/'

cluster_map_leaf(meta2_combined, feat2_combined, well_code_df, l_strains, l_t256, fam_id_colors, 
            pos_y_dendrogram, pos_cbar, pos_row_colour, save_dir, figure_size=(19.5, 3), font_scale=1, show_xticklabels=False, keyword_colors = color_list,
            keyword_legend_loc='lower left', keyword_legend_bbox=(1, 0))


