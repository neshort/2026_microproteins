## Purpose of script:

Run processing and QC steps on Tierpsy output of behavioural screens.

The script:

1. Processes Tierpsy feature, filename, and metadata files for one or more screens.
2. Aligns bluelight conditions and filters low-skeleton wells.
3. Removes annotated bad wells and samples/features with excessive missing values.
4. Imputes remaining missing or infinite feature values.
5. Saves processed metadata, features, combined data, replicate counts, and well annotations.
6. Merges annotation and replicate-count summaries across screens.
7. Detects potentially faulty cameras and exports clean/problem datasets.

## Data availability:
The behavioural screen input data are archived in the associated Zenodo project.
Download the Zenodo archive and extract the `behavioural_screens/` directory. This directory should contain the raw input data used by the script.

After downloading the data, provide the path to this `behavioural_screens/` directory with `--behavioural-screens-root` (see below).

## How to run:

Run the script from the directory containing `process_and_qc.py`, or provide its path.

All commands require the behavioural-screen root to be supplied before the subcommand. This is the directory containing `raw_data/` and `analysed_data/`.

### Process one or more screens

```bash
python process_and_qc.py \
    --behavioural-screens-root "/path/to/behavioural_screens" \
    process \
    --screens screen1
```

For multiple screens:

```bash
python process_and_qc.py \
    --behavioural-screens-root "/path/to/behavioural_screens" \
    process \
    --screens screen1 screen2
```

### Merge QC summaries across screens

Run this after processing the screens:

```bash
python process_and_qc.py \
    --behavioural-screens-root "/path/to/behavioural_screens" \
    merge \
    --screens screen1 screen2
```

### Run camera QC

```bash
python process_and_qc.py \
    --behavioural-screens-root "/path/to/behavioural_screens" \
    camera-qc \
    --screens screen1
```

Use custom camera thresholds if required:

```bash
python process_and_qc.py \
    --behavioural-screens-root "/path/to/behavioural_screens" \
    camera-qc \
    --screens screen1 \
    --thresholds 2 3
```

Use a different feature for camera detection:

```bash
python process_and_qc.py \
    --behavioural-screens-root "/path/to/behavioural_screens" \
    camera-qc \
    --screens screen1 \
    --feature width_midbody_norm_10th_bluelight
```

### Process and merge in one command

```bash
python process_and_qc.py \
    --behavioural-screens-root "/path/to/behavioural_screens" \
    all \
    --screens screen1 screen2
```

### Optional processing arguments

The default feature and filename patterns are:

```text
features_summary_tierpsy_plate_*.csv
filenames_summary_tierpsy_plate_*.csv
```

They can be overridden from the command line:

```bash
python process_and_qc.py \
    --behavioural-screens-root "/path/to/behavioural_screens" \
    process \
    --screens screen1 \
    --features-pattern "features_summary_tierpsy_plate_*.csv" \
    --filenames-pattern "filenames_summary_tierpsy_plate_*.csv"
```

Other processing options include:

```text
--metadata-file
--min-nskel-per-video
--max-missing-sample-frac
--max-missing-feature-frac
```

## Explanation of input & output files:

### Expected input structure

The behavioural-screen root should contain one raw-data directory per screen:

```text
behavioural_screens/
├── raw_data/
│   ├── screen1/
│   │   ├── features_summary_tierpsy_plate_*.csv
│   │   ├── filenames_summary_tierpsy_plate_*.csv
│   │   └── wells_updated_metadata.csv
│   └── screen2/
│       ├── features_summary_tierpsy_plate_*.csv
│       ├── filenames_summary_tierpsy_plate_*.csv
│       └── wells_updated_metadata.csv
└── analysed_data/
    └── 1_processing_and_qc/
```

For each screen, the script expects exactly one file matching the feature pattern and exactly one file matching the filename pattern.

#### Input files

- `features_summary_tierpsy_plate_*.csv` — Tierpsy feature summary file.
- `filenames_summary_tierpsy_plate_*.csv` — Tierpsy filename summary file used to associate feature data with wells and videos.
- `wells_updated_metadata.csv` — well-level metadata and annotations, including fields such as `well_code`, `well_label`, `n_skeletons`, and bad-well flags when available.

### Processing outputs

For each screen, processing outputs are saved to:

```text
behavioural_screens/analysed_data/1_processing_and_qc/<SCREEN>/
```

The main outputs are:

- `<SCREEN>_processing_log.txt` — processing messages and errors captured during the run.
- `meta.csv` — metadata returned by `read_hydra_metadata()` before alignment and processing.
- `meta2_preprocess.csv` — aligned metadata after low-skeleton filtering and before later filtering steps.
- `meta2.csv` — final processed metadata, including `Day` labels when `date_yyyymmdd` is available.
- `feat2.csv` — final filtered and imputed feature table.
- `data.pkl` — combined final metadata and feature table in pandas pickle format.
- `data.csv` — combined final metadata and feature table in CSV format.
- `well_code_counts.csv` — number of retained samples for each `well_code` after skeleton filtering.
- `replicate_counts.csv` — distribution of the number of replicates per `well_code`.
- `well_annotation_counts.csv` — counts of well annotations such as `good`, `misaligned`, `contamination`, and `bad worms`.

### Merge outputs

The merge command reads these files from each screen directory:

```text
analysed_data/1_processing_and_qc/<SCREEN>/well_annotation_counts.csv
analysed_data/1_processing_and_qc/<SCREEN>/replicate_counts.csv
```

It writes the merged outputs to:

```text
behavioural_screens/analysed_data/1_processing_and_qc/
├── merged_well_annotations.csv
├── merged_rep_counts.csv
└── merge_behavioural_screen_counts_log.txt
```

- `merged_well_annotations.csv` — annotation percentages for each screen.
- `merged_rep_counts.csv` — replicate-count distributions merged across screens.
- `merge_behavioural_screen_counts_log.txt` — merge log.

### Camera-QC outputs

Camera-QC files are saved separately for each screen:

```text
behavioural_screens/analysed_data/1_processing_and_qc/<SCREEN>/camera_qc/
```

The camera-QC command reads:

```text
<SCREEN>/data.pkl
<SCREEN>/meta2.csv
<SCREEN>/feat2.csv
```

The default camera-QC feature is:

```text
width_midbody_norm_10th_bluelight
```

The default camera-QC thresholds are `2` and `3` standard-deviation units. They are calculated from the median absolute deviation, scaled to be comparable
to a standard deviation, and identify cameras whose per-camera median feature lies more than the selected threshold from the overall median.

Example outputs include:

- `camera_qc_log.txt` — screen-specific camera-QC log.
- `<screen>_2std_faulty_cameras.csv` — cameras exceeding the threshold and their robust z-scores.
- `<screen>_3std_faulty_cameras.csv` — faulty-camera table for the 3-standard-deviation threshold.
- `<screen>_2std_problem_data.pkl` — data from samples assigned to faulty cameras.
- `<screen>_2std_clean_data.pkl` — data after excluding faulty-camera samples.
- `<screen>_2std_clean_meta2.csv` — clean metadata.
- `<screen>_2std_clean_feat2.csv` — clean features.
- `<screen>_2std_problem_subset.csv` — selected identifying columns for problematic samples.

Clean/problem dataset exports are only produced when at least one faulty camera is detected at that threshold. The faulty-camera CSV is still written when no faulty cameras are detected.

### Default filtering settings

```text
Minimum skeletons per video: 100
Maximum missing sample fraction: 40%
Maximum missing feature fraction: 20%
```

## Next step:

Visualise behavioural fingerprints as heatmaps.
