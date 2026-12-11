#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Wed Aug 28 14:19:43 2024

Script for creating heatmaps WITH COLUMN COLOUR BAR CORRESPONDING TO FEATS KEYWORDS
@author: nes115
"""

import seaborn as sns
import pandas as pd
import matplotlib.pyplot as plt
from scipy import stats
import numpy as np
import os
from scipy.cluster.hierarchy import optimal_leaf_ordering, linkage
from matplotlib.colors import to_rgba
from matplotlib.patches import Patch

#%%

def get_feature_color(feature_name, keyword_colors):
    """
    Assign a colour to a feature based on keyword match.
    Skips 'other' during matching — used only as fallback.
    Returns the 'other' colour (black) if no keyword matches.
    """
    for keyword, color in keyword_colors.items():
        if keyword == 'other':
            continue  # skip 'other' as a match keyword — it's a fallback only
        if keyword.lower() in feature_name.lower():
            return color
    return keyword_colors.get('other', to_rgba('#000000'))  # fallback to black


def cluster_map_leaf(meta2, feat2, well_id, l_strains, feature_list, fam_id_colors, pos_col_dendrogram, pos_col_colours, pos_heatmap,
                     pos_y_dendrogram, pos_cbar, pos_row_colour, save_dir, figure_size=(20, 30), font_scale=1, 
                     show_xticklabels=True, keyword_colors=None,
                     keyword_legend_loc='lower center', keyword_legend_bbox=(1.2, 0.65)):
    
    if keyword_colors is None:
        keyword_colors = {
            'motion': to_rgba('#40E0D0'),  # turquoise
            'path':   to_rgba('#FFA07A'),  # light salmon
            'speed':  to_rgba('#9370DB'),  # medium purple
            'other':  to_rgba('#000000')   # black fallback
        }

    # Define stimuli order and color palette
    STIMULI_ORDER = {'prestim': 1, 'bluelight': 2, 'poststim': 3}
    stim_cmap = sns.color_palette('Pastel1', 3)
    stim_lut = dict(zip(STIMULI_ORDER.keys(), stim_cmap))
    stim_lut = {k: to_rgba(c) for k, c in stim_lut.items()}
    
    # Create feature sets
    featsets = {stim: [f for f in feature_list if stim in f] for stim in STIMULI_ORDER.keys()}
    featsets['all'] = feature_list
    feat_lut = {f: stim_lut[k] for f in featsets['all'] for k in STIMULI_ORDER.keys() if k in f}

    # --- Updated keyword_lut: uses get_feature_color for fallback support ---
    keyword_lut = {
        f: get_feature_color(f, keyword_colors)
        for f in featsets['all']
    }
    
    # Calculate Z-score of features
    featZ = pd.DataFrame(stats.zscore(feat2[featsets['all']], axis=0), 
                         columns=featsets['all'], 
                         index=feat2.index)
    assert featZ.isna().sum().sum() == 0  # Ensure no NaNs

    # Group features by well_code
    meta_strains = meta2[meta2['well_code'].isin(l_strains)]
    featZ_grouped = featZ.loc[meta_strains.index].groupby(meta_strains['well_code']).mean().reset_index()

    # Map well_code to fam_id for labeling and coloring
    well_code_to_fam_id = well_id.set_index('well_code')['fam_id']
    featZ_grouped['fam_id'] = featZ_grouped['well_code'].map(well_code_to_fam_id)

    # Set figure parameters
    plt.rcParams['figure.dpi'] = 300
    plt.rcParams['savefig.dpi'] = 300
    plt.rcParams['font.family'] = 'Arial'
    plt.rcParams['font.weight'] = 'normal'

    sns.set(font_scale=font_scale)
    
    # Ensure the save directory exists
    if not os.path.exists(save_dir):
        os.makedirs(save_dir)
        
    # Assign colors based on fam_id_colors dictionary
    row_colors = featZ_grouped['fam_id'].apply(
        lambda x: fam_id_colors.get(x, (1, 1, 1, 0))  # Default to transparent if fam_id not in dict
    )

    # Generate clustermaps
    for stim, fset in featsets.items():
        # Perform clustering
        linkage_matrix = linkage(featZ_grouped[fset], method='average', metric='euclidean')

        # Apply optimal leaf ordering
        ordered_linkage = optimal_leaf_ordering(linkage_matrix, featZ_grouped[fset].values)

        # --- Updated: uses keyword_lut which now includes 'other' fallback (black) ---
        keyword_col_colors = [
            keyword_lut.get(f, to_rgba('#000000'))  # black if somehow missing
            for f in featZ_grouped[fset].columns
        ]
        
        cg = sns.clustermap(featZ_grouped[fset], 
                            row_colors=row_colors, 
                            col_colors=keyword_col_colors, 
                            vmin=-1, vmax=1, 
                            cmap="vlag",
                            yticklabels=featZ_grouped['fam_id'],
                            figsize=figure_size,
                            row_linkage=ordered_linkage)
        
        # Get the correct order of rows after clustering
        correct_order = cg.dendrogram_row.reordered_ind
        
        # Reorder row colors and labels according to clustering
        cg.ax_heatmap.set_yticklabels(featZ_grouped['fam_id'].iloc[correct_order])
        cg.ax_row_colors.set_yticks(np.arange(len(correct_order)) + 0.5)
        
        plt.setp(cg.ax_heatmap.yaxis.get_majorticklabels(), rotation=0)
        
        # --- NEW: Add row labels to the LEFT, just right of the row colour bar ---
        cg.ax_heatmap.yaxis.set_visible(False)  # Hide default right-side y labels

        ordered_labels = featZ_grouped['fam_id'].iloc[correct_order].tolist()
        n_rows = len(ordered_labels)

        for i, label in enumerate(ordered_labels):
            # y position: cells are evenly spaced, centred at i + 0.5
            y_pos = (n_rows - i - 0.5) / n_rows  # normalised figure coords (top to bottom)
            cg.ax_row_colors.text(
                x=1.07,           # just to the right of the row colour bar
                y=(n_rows - i - 0.5) / n_rows,
                s=label,
                ha='left',
                va='center',
                fontsize=10,       # adjust to taste
                transform=cg.ax_row_colors.transAxes
            )
        
        # Axis position adjustments
        cg.ax_col_dendrogram.set_position(pos_col_dendrogram)
        cg.ax_col_colors.set_position(pos_col_colours)
        cg.ax_heatmap.set_position(pos_heatmap)
        cg.ax_row_dendrogram.set_position(pos_y_dendrogram)
        cg.ax_row_colors.set_position(pos_row_colour)  # keep as-is
        cg.ax_row_colors.set_ylabel(
            "Bacterial isolate",
            fontsize=10,
            fontweight="bold",
            labelpad=10
        )
        cg.ax_row_colors.set_xticklabels([])
        cg.ax_row_colors.set_xlabel('')
        cg.cax.set_position(pos_cbar)
        
        # Optionally hide x-tick labels
        if not show_xticklabels:
            plt.setp(cg.ax_heatmap.get_xticklabels(), visible=False)

        # --- Updated legend: includes 'other' only if at least one feature uses it ---
        legend_handles = []
        used_keywords = set()

        for keyword, color in keyword_colors.items():
            if keyword == 'other':
                # Only add 'other' to legend if at least one feature falls into it
                if any(get_feature_color(f, keyword_colors) == color for f in featsets['all']):
                    patch = Patch(facecolor=color, edgecolor='black', label='other')
                    legend_handles.append(patch)
            else:
                for f in featsets['all']:
                    if keyword in f.lower():
                        if keyword not in used_keywords:
                            patch = Patch(facecolor=color, edgecolor='black', label=keyword)
                            legend_handles.append(patch)
                            used_keywords.add(keyword)
                        break  # Only add each keyword once

        # Add the legend to the figure
        cg.ax_heatmap.legend(
            handles=legend_handles,
            title="Feature Keyword",
            loc=keyword_legend_loc,
            bbox_to_anchor=keyword_legend_bbox,
            ncol=1,
            frameon=False,
            labelspacing=0.05,    # ← reduce vertical space between entries (default is 0.5)
            handlelength=1.0,    # ← reduce length of the colour patch (default is 2.0)
            handleheight=0.3,    # ← reduce height of the colour patch (default is 0.7)
            borderpad=0.1,       # ← reduce padding inside legend border (default is 0.4)
            title_fontproperties={"size": 10, "weight": "bold"},
            prop={'size': 10, 'weight': 'normal'}
        )
                
        # Save as PDF
        pdf_path = os.path.join(save_dir, f'clustermap_{stim}.pdf')
        plt.savefig(pdf_path, bbox_inches='tight')

        # Save as high-res PNG
        png_path = os.path.join(save_dir, f'clustermap_{stim}.png')
        plt.savefig(png_path, bbox_inches='tight', dpi=1200)

        plt.close()

    print(f"Clustermaps saved to {save_dir}")