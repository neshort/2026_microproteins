## Purpose of script:
Generate behavioural fingerprint heatmaps from processed Tierpsy behavioural-screen data for Cry6A analyses.

The script combines processed feature and metadata files from multiple behavioural screens, applies the selected camera-QC threshold, and generates clustered heatmaps using Tierpsy 48-feature and Tierpsy 256-feature sets.

`screen2` and `screen3` are the processed directory names. For biological labelling, they correspond to `be002` and `be007`, respectively.

## How to run:

Run the script from the directory containing `heatmaps_cry6a.py` and `heatmaps_helper.py`:

```bash
python heatmaps_cry6a.py \\
    --behavioural-screens-root /path/to/behavioural_screens
```

The default screens are `screen2` and `screen3`, and the default camera-QC threshold is `2std`.

To specify the screens explicitly:

```bash
python heatmaps_cry6a.py \\
    --behavioural-screens-root /path/to/behavioural_screens \\
    --screens screen2 screen3
```

To use a different camera-QC threshold:

```bash
python heatmaps_cry6a.py \\
    --behavioural-screens-root /path/to/behavioural_screens \\
    --screens screen2 screen3 \\
    --camera-qc-threshold 3std
```

## Explanation of input & output files:

### Input directory structure

The script expects the following layout:

```text
behavioural_screens/
├── analysed_data/
│   ├── 1_processing_and_qc/
│   │   ├── screen2/
│   │   │   └── camera_qc/
│   │   │       ├── screen2_2std_clean_feat2.csv
│   │   │       └── screen2_2std_clean_meta2.csv
│   │   └── screen3/
│   │       └── camera_qc/
│   │           ├── screen3_2std_clean_feat2.csv
│   │           └── screen3_2std_clean_meta2.csv
│   └── 2_heatmaps/
│       └── auxiliary_files/
│           ├── n104_id.csv
│           ├── tierpsy_48.csv
│           ├── tierpsy_256_all_stim.csv
│           └── well_codes.csv
└── ...
```

### Input files

- `screen2_*_clean_feat2.csv` — clean processed Tierpsy features for `screen2`.
- `screen2_*_clean_meta2.csv` — clean processed metadata for `screen2`.
- `screen3_*_clean_feat2.csv` — clean processed Tierpsy features for `screen3`.
- `screen3_*_clean_meta2.csv` — clean processed metadata for `screen3`.
- `n104_id.csv` — auxiliary strain or well-code information.
- `tierpsy_48.csv` — list of Tierpsy 48 features to plot.
- `tierpsy_256_all_stim.csv` — list of Tierpsy 256 features to plot.
- `well_codes.csv` — well-code information used for heatmap annotations and strain labels.

The metadata files must contain a `well_code` column. Feature and metadata files must have the same number of rows for each screen.

The script adds screen-specific suffixes to the well codes for origin tracking:

```text
screen2 → be002
screen3 → be007
```

For example, a well code may be labelled as `1000_be002` or `6_be007` in the combined data.

### Output files

Combined feature and metadata tables are saved to:

```text
behavioural_screens/analysed_data/2_heatmaps/heatmaps/
```

For the default screens, the combined tables are:

```text
screen2_screen3_meta2_combined.csv
screen2_screen3_feat2_combined.csv
```

Heatmaps are saved in screen-specific directories:

```text
behavioural_screens/analysed_data/2_heatmaps/heatmaps/
├── screen2_screen3_t48/
├── screen2_screen3_t48_labelled/
├── screen2_screen3_t256/
└── screen2_screen3_t256_labelled/
```

- `screen2_screen3_t48/` — clustered heatmap using the Tierpsy 48-feature set without x-axis feature labels.
- `screen2_screen3_t48_labelled/` — clustered heatmap using the Tierpsy 48-feature set with x-axis feature labels.
- `screen2_screen3_t256/` — clustered heatmap using the Tierpsy 256-feature set without x-axis feature labels.
- `screen2_screen3_t256_labelled/` — clustered heatmap using the Tierpsy 256-feature set with x-axis feature labels.

The output directory can be overridden with:

```bash
python heatmaps_cry6a.py \\
    --behavioural-screens-root /path/to/behavioural_screens \\
    --output-dir analysed_data/2_heatmaps/custom_heatmaps
```

## Next step:
Use the heatmaps to compare behavioural fingerprints across strains, screens, and Cry6A treatment groups, and identify biologically relevant feature patterns for downstream statistical analysis.
