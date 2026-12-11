#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Mon Aug  3 13:51:32 2026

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

well_code_df = pd.read_csv(f'{home}/../../2026_microproteins_zenodo/figures/auxiliary_files/well_codes_be007.csv')
strains = list(well_code_df['well_code'])

be007_feat2 = pd.read_csv(f'{home}/../../2026_microproteins_zenodo/behavioural_screens/analysed_data/1_processing_and_qc/screen3/camera_qc/screen3_2std_clean_feat2.csv')
be007_meta2 = pd.read_csv(f'{home}/../../2026_microproteins_zenodo/behavioural_screens/analysed_data/1_processing_and_qc/screen3/camera_qc/screen3_2std_clean_meta2.csv')

#%% Subset strains of interest

# Your list of strains
l_strains = [1,2,23,24,9,19,50,13,6,7]
# remove 8

# Filter meta_df based on 'well_code' values in l_strains
filtered_meta = be007_meta2[be007_meta2['well_code'].isin(l_strains)]

# Subset feat_df using the filtered index from meta_df
filtered_feat = be007_feat2.loc[filtered_meta.index]

#%% Set plot parameters

fam_id_colors = {'Control (n=264)': (0.7, 0.7, 0.7), 
                 'Cry6A (n=159)' : (0.8, 0.2, 0.2), 
                 'Cry6Am (n=104)' : (0.25, 0.30, 0.55),
                 'Control': (0.7, 0.7, 0.7), 
                 '290634_A (n=72)' : (0.890, 0.467, 0.761),
                 '290634_B (n=63)' : (0.890, 0.467, 0.761),
                 '347417_A (n=68)' : (1.0, 0.706, 0.502),
                 '347417_B (n=58)' : (1.0, 0.706, 0.502),
                 '332690_A (n=66)' : (0.659, 0.902, 0.812),
                 '332690_B (n=32)' : (0.659, 0.902, 0.812),
                 '156126_A (n=132)' : (0.769, 0.612, 0.580),
                 '357344_A (n=138)' : (1.0, 0.82, 0.86)}

#pos_y_dendrogram = [0.1, 0.05, 0.07, 0.9]
#pos_cbar = [1.05, 0.05, 0.02, 0.4]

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

pos_col_dendrogram = [0.084, 0.67, 0.225, 0.1]
pos_col_colours = [0.084, 0.62, 0.225, 0.04]
pos_heatmap = [0.084, 0.0, 0.225, 0.6]

pos_cbar = [0.367, 0.05, 0.005, 0.2]
pos_y_dendrogram = [0.0, 0.0, 0.012, 0.6]
pos_row_colour = [0.014, 0.0, 0.008, 0.6]


#%% Plot heatmap of tierpsy 48 features

save_dir = f'{home}/heatmaps/be007_t48/'

cluster_map_leaf(filtered_meta, filtered_feat, well_code_df, l_strains, l_t48, fam_id_colors,
            pos_col_dendrogram, pos_col_colours, pos_heatmap,
            pos_y_dendrogram, pos_cbar, pos_row_colour, save_dir, figure_size=(20, 3), font_scale=1, show_xticklabels=False, keyword_colors = color_list,
            keyword_legend_loc='lower left', keyword_legend_bbox=(1, 0))

#%% Plot heatmap of tierpsy 48 features, labelled

save_dir = f'{home}/heatmaps/be007_t48_labelled/'

cluster_map_leaf(filtered_meta, filtered_feat, well_code_df, l_strains, l_t48, fam_id_colors,
            pos_col_dendrogram, pos_col_colours, pos_heatmap,
            pos_y_dendrogram, pos_cbar, pos_row_colour, save_dir, figure_size=(20, 3), font_scale=1, show_xticklabels=True, keyword_colors = color_list,
            keyword_legend_loc='lower left', keyword_legend_bbox=(1, 0))

#%% Plot heatmap of tierpsy 256 features

save_dir = f'{home}/heatmaps/be007_t256/'

cluster_map_leaf(filtered_meta, filtered_feat, well_code_df, l_strains, l_t256, fam_id_colors,
            pos_col_dendrogram, pos_col_colours, pos_heatmap,
            pos_y_dendrogram, pos_cbar, pos_row_colour, save_dir, figure_size=(19.5, 3), font_scale=1, show_xticklabels=False, keyword_colors = color_list,
            keyword_legend_loc='lower left', keyword_legend_bbox=(1, 0))

#%% Plot heatmap of tierpsy 256 features, labelled

save_dir = f'{home}/heatmaps/be007_t256_labelled/'

cluster_map_leaf(filtered_meta, filtered_feat, well_code_df, l_strains, l_t256, fam_id_colors, 
            pos_y_dendrogram, pos_cbar, pos_row_colour, save_dir, figure_size=(20, 3), font_scale=0.3, show_xticklabels=True, keyword_colors = color_list,
            keyword_legend_loc='lower left', keyword_legend_bbox=(1, 0))

#%% Plot heatmap of tierpsy 4548 features

save_dir = f'{home}/heatmaps/be007_t4548/'

l_t8769 = list(filtered_feat.columns)

cluster_map_leaf(filtered_meta, filtered_feat, well_code_df, l_strains, l_t8769, fam_id_colors, 
            pos_y_dendrogram, pos_cbar, pos_row_colour, save_dir, figure_size=(20, 3), font_scale=1, show_xticklabels=False, keyword_colors = color_list,
            keyword_legend_loc='lower left', keyword_legend_bbox=(1, 0))
