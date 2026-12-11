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

be008 = pd.read_csv(f'{home}/../../2026_microproteins_zenodo/figures/auxiliary_files/well_codes_be008.csv')
be008_strains = list(be008['well_code'])

be008_feat2 = pd.read_csv(f'{home}/../../2026_microproteins_zenodo/behavioural_screens/analysed_data/1_processing_and_qc/screen4/camera_qc/screen4_2std_clean_feat2.csv')
be008_meta2 = pd.read_csv(f'{home}/../../2026_microproteins_zenodo/behavioural_screens/analysed_data/1_processing_and_qc/screen4/camera_qc/screen4_2std_clean_meta2.csv')

#%% Check feature count

suffixes = ["_prestim", "_bluelight", "_poststim"]

for suffix in suffixes:
    count = sum(col.endswith(suffix) for col in be008_feat2.columns)
    print(f"Columns ending with '{suffix}': {count}")

for suffix in suffixes:
    count = sum(col.endswith(suffix) for col in be008_feat2.columns)
    print(f"Columns ending with '{suffix}': {count}")
    
#%% Subset on toxin data

# Make a copy to avoid changing original data
be008_meta2 = be008_meta2.copy()
be008_feat2 = be008_feat2.copy()

# Count occurrences of each unique value in 'well_code'
well_code_counts = be008_meta2['well_code'].value_counts()
print(well_code_counts)

#%% Set plot parameters

l_strains = [8000,4000,8001,4001]

fam_id_colors = {'Control_wt (n=73)': (0.7, 0.7, 0.7),'Control_kd (n=87)': (0.7, 0.7, 0.7),
                 '332690_wt (n=66)': (0.4, 0.1, 0.2),'332690_kd (n=100)': (0.4, 0.1, 0.2)}


pos_row_colour = [0.01, 0.05, 0.008, 0.45]
pos_cbar = [0.365, 0.05, 0.005, 0.2]
pos_y_dendrogram = [0.0, 0.04, 0.008, 0.45]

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

#%% Plot heatmap of tierpsy 48 features

save_dir = f'{home}/../../2026_microproteins_zenodo/figures/fig5_g/be008_t48/'

cluster_map_leaf(be008_meta2, be008_feat2, be008, l_strains, l_t48, fam_id_colors, 
            pos_y_dendrogram, pos_cbar, pos_row_colour, save_dir, figure_size=(20, 3), font_scale=1, show_xticklabels=False, keyword_colors = color_list,
            keyword_legend_loc='lower left', keyword_legend_bbox=(1, 0))

#%% Plot heatmap of tierpsy 256 features

save_dir = f'{home}/../../2026_microproteins_zenodo/figures/fig5_g/be008_t256/'

cluster_map_leaf(be008_meta2, be008_feat2, be008, l_strains, l_t256, fam_id_colors, 
            pos_y_dendrogram, pos_cbar, pos_row_colour, save_dir, figure_size=(19.7, 3), font_scale=1, show_xticklabels=False, keyword_colors = color_list,
            keyword_legend_loc='lower left', keyword_legend_bbox=(1, 0))

