#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Mon Aug 19 12:39:54 2024

Script to identify well codes generating 1+ significant feature change in Screen 1 (BE001).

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
from auxiliary_functions import get_feats

#%% Import data
meta2 = pd.read_csv(f'{home}/../../../2026_microproteins_zenodo/behavioural_screens/analysed_data/1_processing_and_qc/screen4/camera_qc/screen4_2std_clean_meta2.csv')
feat2 = pd.read_csv(f'{home}/../../../2026_microproteins_zenodo/behavioural_screens/analysed_data/1_processing_and_qc/screen4/camera_qc/screen4_2std_clean_feat2.csv')

#%% For selecting features
tierpsy_48 = list(pd.read_csv(f'{home}/../../../2026_microproteins_zenodo/figures/auxiliary_files/tierpsy_48.csv'))

#%% Statistics prep

# Select well_codes with > 3 repeats
grouped = pd.DataFrame(meta2.groupby(['well_code']).size())
grouped = grouped.reset_index()
bacteria_strain = grouped[grouped[0]>=3]
# 8/8 have 3 or more reps

#%% Statistics method 1

# Drop Lemo21 and empty and create list of remaining strains
bacteria_strain_ctrl_rm = [1000,2000,8000]

li = []
for bacteria in bacteria_strain_ctrl_rm:
    _ids = meta2[meta2['well_code'].isin([bacteria,4000])].index
    # Creates empty data frame for output of univariate_tests
    df = pd.DataFrame(index = tierpsy_48, columns = ['bacterial_strain','F','pvals','reject'])
    # Run test
    F, pvals, reject = \
        univariate_tests(X=feat2.loc[_ids],
                                y= meta2.loc[_ids, 'well_code'].values,
                                control = 4000,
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
statistics['reject'].value_counts() # 14 significant, 13186 non-significant
statistics_true = statistics[statistics['reject'].isin([True])]
print(statistics_true.nunique()) # 7 unique well codes have significant features

# Get well_code + n_feats
wells_true = (statistics_true['bacterial_strain'].value_counts())
wells_true = wells_true.reset_index()
wells_true = wells_true.rename(columns = {'index':'well_code', 'bacterial_strain':'n_feats'})

# Save method 1 results
wells_true.to_csv(f'{home}/../../../2026_microproteins_zenodo/behavioural_screens/analysed_data/2_stats/screen4/method1/wc4000_wells_true.csv', index=False)
statistics.to_csv(f'{home}/../../../2026_microproteins_zenodo/behavioural_screens/analysed_data/2_stats/screen4/method1/wc4000_statistics_method1.csv', index=False)

#%% Statistics method 2

bacteria_strain = grouped[grouped[0]>=3]
bacteria_strain = [1000,2000,4000,8000]

meta3 = meta2[meta2['well_code'].isin(bacteria_strain)]
feat3 = feat2.loc[meta3.index]

F, pvals, reject = \
        univariate_tests(X=feat3,
                                y= meta3['well_code'].values,
                                control = 4000,
                                test = 't-test',
                                n_jobs=-1,
                                multitest_correction='fdr_by',
                                comparison_type= 'binary_each_dose')

pvals.to_csv(f'{home}/../../../2026_microproteins_zenodo/behavioural_screens/analysed_data/2_stats/screen4/method2/wc4000_pvals_raw.csv') # REQUIRES index
pd.to_pickle(pvals, f'{home}/../../../2026_microproteins_zenodo/behavioural_screens/analysed_data/2_stats/screen4/method2/wc4000_pvals.pkl')

pvals_df_false = pd.DataFrame(pvals[pvals >= 0.05].count())
pvals_df_false = pvals_df_false.sort_values(by=0,ascending=True)
pvals_df_false = pvals_df_false.reset_index()
pvals_df_false['index'] = pvals_df_false['index'].astype(str) 

pvals_df = pd.DataFrame(pvals[pvals <= 0.05].count())
pvals_df = pvals_df.sort_values(by=0,ascending=False)
pvals_df = pvals_df[pvals_df[0] >= 1]
pvals_df = pvals_df.reset_index()
pvals_df = pvals_df.rename(columns = {'index':'well_code',0:'n_feats'})
pvals_df.to_csv(f'{home}/../../../2026_microproteins_zenodo/behavioural_screens/analysed_data/2_stats/screen4/method2/wc4000_pvals_df.csv', index=False)

#%% Get well IDs and merge resuls
well_id = pd.read_csv(f'{home}/../../../2026_microproteins_zenodo/figures/auxiliary_files/well_codes_be008.csv')
#be008_stats_summary_m1 = wells_true.merge(well_id, on = ['well_code'], how = 'left')
#print(be001_stats_summary_m1['fam_id'].nunique())
be008_stats_summary_m2 = pvals_df.merge(well_id, on = ['well_code'], how = 'left')
print(be008_stats_summary_m2['fam_id'].nunique())

#be001_stats_summary_m1.to_csv(f'{home}/be001/wc3000/method1/be001_stats_summary_m1.csv', index = False)
be008_stats_summary_m2.to_csv(f'{home}/../../../2026_microproteins_zenodo/behavioural_screens/analysed_data/2_stats/screen4/method2/wc4000_stats_summary_m2.csv', index = False)


#be001_stats_summary_m1_short = be001_stats_summary_m1[['well_code','n_feats','fam_id','shorthand']]
be008_stats_summary_m2_short = be008_stats_summary_m2[['well_code','n_feats','fam_id','shorthand']]

#%% Statistics method 1

# Drop Lemo21 and empty and create list of remaining strains
bacteria_strain_ctrl_rm = [1001,2001,8001]

li = []
for bacteria in bacteria_strain_ctrl_rm:
    _ids = meta2[meta2['well_code'].isin([bacteria,4001])].index
    # Creates empty data frame for output of univariate_tests
    df = pd.DataFrame(index = tierpsy_48, columns = ['bacterial_strain','F','pvals','reject'])
    # Run test
    F, pvals, reject = \
        univariate_tests(X=feat2.loc[_ids],
                                y= meta2.loc[_ids, 'well_code'].values,
                                control = 4001,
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
statistics['reject'].value_counts() # 14 significant, 13186 non-significant
statistics_true = statistics[statistics['reject'].isin([True])]
print(statistics_true.nunique()) # 7 unique well codes have significant features

# Get well_code + n_feats
wells_true = (statistics_true['bacterial_strain'].value_counts())
wells_true = wells_true.reset_index()
wells_true = wells_true.rename(columns = {'index':'well_code', 'bacterial_strain':'n_feats'})

# Save method 1 results
wells_true.to_csv(f'{home}/../../../2026_microproteins_zenodo/behavioural_screens/analysed_data/2_stats/screen4/method1/wc4001_wells_true.csv', index=False)
statistics.to_csv(f'{home}/../../../2026_microproteins_zenodo/behavioural_screens/analysed_data/2_stats/screen4/method1/wc4001_statistics_method1.csv', index=False)

#%% Statistics method 2

bacteria_strain = grouped[grouped[0]>=3]
bacteria_strain = [1001,2001,4001,8001]

meta3 = meta2[meta2['well_code'].isin(bacteria_strain)]
feat3 = feat2.loc[meta3.index]

F, pvals, reject = \
        univariate_tests(X=feat3,
                                y= meta3['well_code'].values,
                                control = 4001,
                                test = 't-test',
                                n_jobs=-1,
                                multitest_correction='fdr_by',
                                comparison_type= 'binary_each_dose')

pvals.to_csv(f'{home}/../../../2026_microproteins_zenodo/behavioural_screens/analysed_data/2_stats/screen4/method2/wc4001_pvals_raw.csv') # REQUIRES index
pd.to_pickle(pvals, f'{home}/../../../2026_microproteins_zenodo/behavioural_screens/analysed_data/2_stats/screen4/method2/wc4001_pvals.pkl')

pvals_df_false = pd.DataFrame(pvals[pvals >= 0.05].count())
pvals_df_false = pvals_df_false.sort_values(by=0,ascending=True)
pvals_df_false = pvals_df_false.reset_index()
pvals_df_false['index'] = pvals_df_false['index'].astype(str) 

pvals_df = pd.DataFrame(pvals[pvals <= 0.05].count())
pvals_df = pvals_df.sort_values(by=0,ascending=False)
pvals_df = pvals_df[pvals_df[0] >= 1]
pvals_df = pvals_df.reset_index()
pvals_df = pvals_df.rename(columns = {'index':'well_code',0:'n_feats'})
pvals_df.to_csv(f'{home}/../../../2026_microproteins_zenodo/behavioural_screens/analysed_data/2_stats/screen4/method2/wc4001_pvals_df.csv', index=False)

#%% Get well IDs and merge resuls
#be008_stats_summary_m1 = wells_true.merge(well_id, on = ['well_code'], how = 'left')
#print(be001_stats_summary_m1['fam_id'].nunique())
be008_stats_summary_m2 = pvals_df.merge(well_id, on = ['well_code'], how = 'left')
print(be008_stats_summary_m2['fam_id'].nunique())

#be001_stats_summary_m1.to_csv(f'{home}/be001/wc3000/method1/be001_stats_summary_m1.csv', index = False)
be008_stats_summary_m2.to_csv(f'{home}/../../../2026_microproteins_zenodo/behavioural_screens/analysed_data/2_stats/screen4/method2/wc4001_stats_summary_m2.csv', index = False)


#be001_stats_summary_m1_short = be001_stats_summary_m1[['well_code','n_feats','fam_id','shorthand']]
be008_stats_summary_m2_short = be008_stats_summary_m2[['well_code','n_feats','fam_id','shorthand']]

#%% Get significant features

pvals_wc4000 = pd.read_csv(f'{home}/../../../2026_microproteins_zenodo/behavioural_screens/analysed_data/2_stats/screen4/method2/wc4000_pvals_raw.csv')
save = f'{home}/../../../2026_microproteins_zenodo/behavioural_screens/analysed_data/2_stats/screen4/method2/feats_wc4000'
strain_list = ['1000', '2000', '8000']
get_feats(pvals_wc4000, strain_list, save)

#%% Get significant features

pvals_wc4001 = pd.read_csv(f'{home}/../../../2026_microproteins_zenodo/behavioural_screens/analysed_data/2_stats/screen4/method2/wc4001_pvals_raw.csv')
save = f'{home}/../../../2026_microproteins_zenodo/behavioural_screens/analysed_data/2_stats/screen4/method2/feats_wc4001'
strain_list = ['1001', '2001', '8001']
get_feats(pvals_wc4001, strain_list, save)