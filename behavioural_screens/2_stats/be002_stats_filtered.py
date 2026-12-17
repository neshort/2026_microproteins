#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Tue Aug 20 10:21:05 2024

Script to identify well codes generating 1+ significant feature change in Screen 2 (BE002).
Subset BE002 results only on well codes that had 1+ significant feature impacted in Screen 1 (BE001).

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
from tierpsytools.analysis.statistical_tests import univariate_tests

#%% Import data

meta2 = pd.read_csv(f'{home}/../../../2026_microproteins_zenodo/behavioural_screens/analysed_data/1_processing_and_qc/screen2/camera_qc/screen2_2std_clean_meta2.csv') # 1377, 60
feat2 = pd.read_csv(f'{home}/../../../2026_microproteins_zenodo/behavioural_screens/analysed_data/1_processing_and_qc/screen2/camera_qc/screen2_2std_clean_feat2.csv') # 1377, 8769

#%% Tierpsy 48 feature set

tierpsy_48 = list(pd.read_csv(f'{home}/../../../2026_microproteins_zenodo/figures/auxiliary_files/tierpsy_48.csv'))

#%% Selecting significant results from Screen 1 (BE001)

be001_results = pd.read_csv(f'{home}/../../../2026_microproteins_zenodo/behavioural_screens/analysed_data/2_stats/screen1/method2/be001_stats_summary_m2.csv')
be001_well_codes = list(be001_results['well_code'])
l_well_codes = be001_well_codes + [1000,2000,3000,4000] # add controls from Screen 2

#%% Selecting subset of BE002 data (to account for new BE001 filtering)

meta2_filtered_in = meta2[meta2['well_code'].isin(l_well_codes)]
meta2_filtered_out = meta2[~meta2['well_code'].isin(l_well_codes)]

meta2_filtered_in_well_codes = meta2_filtered_in[['well_code']]
meta2_filtered_out_well_codes = meta2_filtered_out[['well_code']]

meta2_filtered_in_well_codes_unique = meta2_filtered_in[['well_code']].drop_duplicates()
meta2_filtered_out_well_codes_unique = meta2_filtered_out[['well_code']].drop_duplicates()

meta2_filtered_in.to_csv(f'{home}/../../../2026_microproteins_zenodo/behavioural_screens/analysed_data/2_stats/screen2_filtered/be002_2std_clean_meta2_filtered_in.csv', index = False)
meta2_filtered_out.to_csv(f'{home}/../../../2026_microproteins_zenodo/behavioural_screens/analysed_data/2_stats/screen2_filtered/be002_2std_clean_meta2_filtered_out.csv', index = False)

# Match feat2 rows to filtered meta2 using shared index
feat2_filtered_in  = feat2.loc[meta2_filtered_in.index]
feat2_filtered_out = feat2.loc[meta2_filtered_out.index]

feat2_filtered_in.to_csv(f'{home}/../../../2026_microproteins_zenodo/behavioural_screens/analysed_data/2_stats/screen2_filtered/be002_2std_clean_feat2_filtered_in.csv', index=False)
feat2_filtered_out.to_csv(f'{home}/../../../2026_microproteins_zenodo/behavioural_screens/analysed_data/2_stats/screen2_filtered/be002_2std_clean_feat2_filtered_out.csv', index=False)

#%% Statistics prep

# Select well_codes with >=3 repeats
grouped = pd.DataFrame(meta2_filtered_in.groupby(['well_code']).size())
grouped = grouped.reset_index()
bacteria_strain = grouped[grouped[0]>=3]
# 117/172 have 3 or more reps

#%% Statistics method 1 - which features from Tierpsy 48 feature set are significantly impacted?

# Drop Lemo21 and create list of remaining strains
bacteria_strain_ctrl_rm = bacteria_strain[~bacteria_strain['well_code'].isin([3000])]
bacteria_strain_ctrl_rm = list(bacteria_strain_ctrl_rm['well_code'])

li = []
for bacteria in bacteria_strain_ctrl_rm:
    _ids = meta2_filtered_in[meta2_filtered_in['well_code'].isin([bacteria,3000])].index
    # Creates empty data frame for output of univariate_tests
    df = pd.DataFrame(index = tierpsy_48, columns = ['bacterial_strain','F','pvals','reject'])
    # Run test
    F, pvals, reject = \
        univariate_tests(X=feat2.loc[_ids],
                                y= meta2_filtered_in.loc[_ids, 'well_code'].values,
                                control = 3000,
                                test = 't-test',
                                n_jobs=-1,
                                multitest_correction='fdr_by',
                                comparison_type= 'binary_each_dose')

    # Fill data frame
    df['bacterial_strain'] = bacteria
    df['F'] = F
    df['pvals'] = pvals
    df['reject'] = reject
    df = df.reset_index()
    df = df.rename(columns={"index": "feature"})
    li.append(df)
statistics = pd.concat(li, axis=0)
statistics = statistics.sort_values(by='pvals')

# Count number of significant & non-significant features
statistics['reject'].value_counts() # 39 significant, 5529 non-significant
statistics_true = statistics[statistics['reject'].isin([True])]
print(statistics_true.nunique()) # 13 unique well codes have significant features

# Get well_code + n_feats
wells_true = (statistics_true['bacterial_strain'].value_counts())
wells_true = wells_true.reset_index()
wells_true = wells_true.rename(columns = {'index':'well_code', 'bacterial_strain':'n_feats'})

# Save method 1 results
wells_true.to_csv(f'{home}/../../../2026_microproteins_zenodo/behavioural_screens/analysed_data/2_stats/screen2_filtered/method1/wells_true.csv', index=False)
statistics.to_csv(f'{home}/../../../2026_microproteins_zenodo/behavioural_screens/analysed_data/2_stats/screen2_filtered/method1/statistics_method1.csv', index=False)

#%% Statistics method 2 - which features from total feature set are significantly impacted?

# Select well_codes with >= 3 repeats
bacteria_strain = grouped[grouped[0]>=3]
bacteria_strain = list(bacteria_strain['well_code'])

# Subset metadata and feature df on selected strains
meta3 = meta2_filtered_in[meta2_filtered_in['well_code'].isin(bacteria_strain)]
feat3 = feat2.loc[meta3.index]

F, pvals, reject = \
        univariate_tests(X=feat3,
                                y= meta3['well_code'].values,
                                control = 3000,
                                test = 't-test',
                                n_jobs=-1,
                                multitest_correction='fdr_by',
                                comparison_type= 'binary_each_dose')

pvals.to_csv(f'{home}/../../../2026_microproteins_zenodo/behavioural_screens/analysed_data/2_stats/screen2_filtered/method2/pvals_raw.csv') # REQUIRES index
pd.to_pickle(pvals, f'{home}/../../../2026_microproteins_zenodo/behavioural_screens/analysed_data/2_stats/screen2_filtered/method2/pvals.pkl')

pvals_df_false = pd.DataFrame(pvals[pvals > 0.05].count())
pvals_df_false = pvals_df_false.sort_values(by=0,ascending=True)
pvals_df_false = pvals_df_false.reset_index()
pvals_df_false['index'] = pvals_df_false['index'].astype(str) 

pvals_df = pd.DataFrame(pvals[pvals <= 0.05].count())
pvals_df = pvals_df.sort_values(by=0,ascending=False)
pvals_df = pvals_df[pvals_df[0] >= 1]
pvals_df = pvals_df.reset_index()
pvals_df = pvals_df.rename(columns = {'index':'well_code',0:'n_feats'})
pvals_df.to_csv(f'{home}/../../../2026_microproteins_zenodo/behavioural_screens/analysed_data/2_stats/screen2_filtered/method2/pvals_df.csv', index=False)
# 63 unique well codes had at least 1 significantly impacted feature

#%% Get well IDs and merge results

# Retrieve fam_id corresponding to each well_code
well_id = pd.read_csv(f'{home}/../../../2026_microproteins_zenodo/figures/auxiliary_files/n104_id.csv')

be002_stats_summary_m1 = wells_true.merge(well_id, on = ['well_code'], how = 'left')
print(be002_stats_summary_m1['fam_id'].nunique())
# 10 unique fam_id had at least 1 significantly impacted feature (from Tierpsy 48 feature set)

be002_stats_summary_m2 = pvals_df.merge(well_id, on = ['well_code'], how = 'left')
print(be002_stats_summary_m2['fam_id'].nunique())
# 44 unique fam_id had at least 1 significantly impacted feature (from all features)

be002_stats_summary_m1.to_csv(f'{home}/../../../2026_microproteins_zenodo/behavioural_screens/analysed_data/2_stats/screen2_filtered/method1/be002_stats_summary_m1.csv', index = False)
be002_stats_summary_m2.to_csv(f'{home}/../../../2026_microproteins_zenodo/behavioural_screens/analysed_data/2_stats/screen2_filtered/method2/be002_stats_summary_m2.csv', index = False)

be002_stats_summary_m1_short = be002_stats_summary_m1[['well_code','n_feats','fam_id','shorthand']]
be002_stats_summary_m2_short = be002_stats_summary_m2[['well_code','n_feats','fam_id','shorthand']]

#%% Save count of unique well codes and fam ids (method1)

# Count unique well codes and fam ids
unique_wellcode_m1 = be002_stats_summary_m1_short['well_code'].nunique()
unique_fam_id_m1 = be002_stats_summary_m1_short['fam_id'].nunique()

# Prepare the text output
output_text = f"Count of unique values in column 'well_code': {unique_wellcode_m1}\n"
output_text = output_text + f"Count of unique values in column 'fam_id': {unique_fam_id_m1}\n"

# Save the result to a text file
with open(f'{home}/../../../2026_microproteins_zenodo/behavioural_screens/analysed_data/2_stats/screen2_filtered/method1/unique_counts_m1.txt', 'w') as file:
    file.write(output_text)

print("Counts have been saved to 'unique_counts_m1.txt'.")

#%% Save count of unique well codes and fam ids (method2)

# Count unique well codes and fam ids
unique_wellcode_m2 = be002_stats_summary_m2_short['well_code'].nunique()
unique_fam_id_m2 = be002_stats_summary_m2_short['fam_id'].nunique()

# Prepare the text output
output_text = f"Count of unique values in column 'well_code': {unique_wellcode_m2}\n"
output_text = output_text + f"Count of unique values in column 'fam_id': {unique_fam_id_m2}\n"

# Save the result to a text file
with open(f'{home}/../../../2026_microproteins_zenodo/behavioural_screens/analysed_data/2_stats/screen2_filtered/method2/unique_counts_m2.txt', 'w') as file:
    file.write(output_text)

print("Counts have been saved to 'unique_counts_m2.txt'.")

#%% Create summary dataframe with single row per unique peptide (method1)

# Group by 'fam_id'
grouped = be002_stats_summary_m1_short.groupby('fam_id').agg({
    'well_code': lambda x: sorted(x),
    'n_feats': lambda x: sorted(x),
    'shorthand': 'first'  # Choose any one value from shorthand, assuming they are same for a given fam_id
}).reset_index()

# Create new columns for each entry in 'well_code' and 'n_feats'
# Calculate the maximum number of well_codes and n_feats to create that many columns
max_well_codes = grouped['well_code'].apply(len).max()
max_n_feats = grouped['n_feats'].apply(len).max()

# Create new columns dynamically
for i in range(max_well_codes):
    grouped[f'm1_well_code_{i+1}'] = grouped['well_code'].apply(lambda x: x[i] if i < len(x) else None)
    grouped[f'm1_n_feats_{i+1}'] = grouped['n_feats'].apply(lambda x: x[i] if i < len(x) else None)

# Drop the original 'well_code' and 'n_feats' columns
grouped.drop(columns=['well_code', 'n_feats'], inplace=True)

# Re-order columns: all 'well_code' columns first, then 'n_feats' columns
well_code_columns = [f'm1_well_code_{i+1}' for i in range(max_well_codes)]
n_feats_columns = [f'm1_n_feats_{i+1}' for i in range(max_n_feats)]

# Reorder columns by fam_id, shorthand, well_code columns, and n_feats columns
ordered_columns = ['fam_id', 'shorthand'] + well_code_columns + n_feats_columns
grouped = grouped[ordered_columns]

grouped.to_csv(f'{home}/../../../2026_microproteins_zenodo/behavioural_screens/analysed_data/2_stats/screen2_filtered/method1/be002_stats_summary_m1_short.csv', index = False)

print(grouped)

#%% Create summary dataframe with single row per unique peptide (method2)

# Group by 'fam_id' and aggregate
grouped2 = be002_stats_summary_m2_short.groupby('fam_id').agg({
    'well_code': lambda x: sorted(x),  # Sort well_code values
    'n_feats': lambda x: sorted(x),    # Sort n_feats values (if needed)
    'shorthand': 'first'  # Choose any one value from shorthand, assuming they are same for a given fam_id
}).reset_index()

# Calculate the maximum number of well_codes and n_feats to create that many columns
max_well_codes = grouped2['well_code'].apply(len).max()
max_n_feats = grouped2['n_feats'].apply(len).max()

# Create new columns dynamically for well_code and n_feats
for i in range(max_well_codes):
    grouped2[f'm2_well_code_{i+1}'] = grouped2['well_code'].apply(lambda x: x[i] if i < len(x) else None)
for i in range(max_n_feats):
    grouped2[f'm2_n_feats_{i+1}'] = grouped2['n_feats'].apply(lambda x: x[i] if i < len(x) else None)

# Drop the original 'well_code' and 'n_feats' columns
grouped2.drop(columns=['well_code', 'n_feats'], inplace=True)

# Re-order columns: all 'well_code' columns first, then 'n_feats' columns
well_code_columns = [f'm2_well_code_{i+1}' for i in range(max_well_codes)]
n_feats_columns = [f'm2_n_feats_{i+1}' for i in range(max_n_feats)]

# Reorder columns by fam_id, shorthand, well_code columns, and n_feats columns
ordered_columns = ['fam_id', 'shorthand'] + well_code_columns + n_feats_columns
grouped2 = grouped2[ordered_columns]

grouped2.to_csv(f'{home}/../../../2026_microproteins_zenodo/behavioural_screens/analysed_data/2_stats/screen2_filtered/method2/be002_stats_summary_m2_short.csv', index = False)

print(grouped2)

#%% Merge summary dataframes

be002_stats_plate2_wc3000_summary = grouped.merge(grouped2, on = 'fam_id', how = 'outer')
be002_stats_plate2_wc3000_summary.to_csv(f'{home}/../../../2026_microproteins_zenodo/behavioural_screens/analysed_data/2_stats/screen2_filtered/be002_stats_wc3000_filtered_summary.csv', index = False)
