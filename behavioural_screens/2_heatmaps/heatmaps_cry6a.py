#!/usr/bin/env python3
"""Generate Cry6A behavioural fingerprint heatmaps.

The script reads processed data from screen2 and screen3, which correspond to
be002 and be007, respectively. The directory names are used to locate files;
the biological labels be002 and be007 are used in well_code labels and output
file names.

Expected layout:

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

Example:

    python heatmaps_cry6a.py \\
        --behavioural-screens-root /path/to/behavioural_screens
"""

from __future__ import annotations

from argparse import ArgumentParser
from pathlib import Path

import pandas as pd
from matplotlib.colors import to_rgba

from heatmaps_helper import cluster_map_leaf


DEFAULT_SCREENS = ["screen2", "screen3"]
DEFAULT_CAMERA_QC_THRESHOLD = "2std"
DEFAULT_PROCESSING_DIR = "1_processing_and_qc"
DEFAULT_HEATMAPS_DIR = "2_heatmaps"
DEFAULT_AUXILIARY_DIR = "auxiliary_files"
DEFAULT_OUTPUT_DIR = "heatmaps"

DEFAULT_N104_FILENAME = "n104_id.csv"
DEFAULT_T48_FILENAME = "tierpsy_48.csv"
DEFAULT_T256_FILENAME = "tierpsy_256_all_stim.csv"
DEFAULT_WELL_CODES_FILENAME = "well_codes.csv"

# The folder names identify the processed datasets, while these labels preserve
# the original biological dataset names used by the heatmap annotations.
SCREEN_LABELS = {
    "screen2": "be002",
    "screen3": "be007",
}

DEFAULT_FAMILY_STRAINS = [
    "1000_be002",
    "2000_be002",
    "3000_be002",
    "6_be007",
    "7_be007",
    "13_be007",
]

FAM_ID_COLORS = {
    "Control_A (n=47)": (0.7, 0.7, 0.7),
    "Cry6A_A (n=43)": (0.8, 0.2, 0.2),
    "Cry6Am_A (n=49)": (0.25, 0.30, 0.55),
    "Control_B (n=264)": (0.7, 0.7, 0.7),
    "Cry6A_B (n=159)": (0.8, 0.2, 0.2),
    "Cry6Am_B (n=104)": (0.25, 0.30, 0.55),
}

POS_ROW_COLOUR = [0.01, 0.05, 0.008, 0.45]
POS_CBAR = [0.365, 0.05, 0.005, 0.2]
POS_Y_DENDROGRAM = [0.0, 0.05, 0.008, 0.45]


def rgb(r: int, g: int, b: int):
    return to_rgba((r / 255, g / 255, b / 255))


COLOR_LIST = {
    "width": rgb(0, 0, 0),
    "length": rgb(230, 159, 0),
    "velocity": rgb(86, 180, 233),
    "speed": rgb(0, 158, 115),
    "area": rgb(240, 228, 66),
    "motion": rgb(0, 114, 178),
    "curvature": rgb(213, 94, 0),
    "other": rgb(204, 121, 167),
}


def parse_args():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument(
        "--behavioural-screens-root",
        type=Path,
        required=True,
        help="Directory containing analysed_data and raw_data.",
    )
    parser.add_argument(
        "--screens",
        nargs="+",
        default=DEFAULT_SCREENS,
        help=(
            "Processed screen directory names, for example screen2 screen3. "
            "screen2 is labelled be002 and screen3 is labelled be007."
        ),
    )
    parser.add_argument(
        "--camera-qc-threshold",
        default=DEFAULT_CAMERA_QC_THRESHOLD,
        help="Camera-QC filename tag, for example 2std or 3std.",
    )
    parser.add_argument(
        "--output-dir",
        type=Path,
        default=None,
        help=(
            "Optional absolute or behavioural-screens-relative heatmap "
            "output directory."
        ),
    )
    return parser.parse_args()


def resolve_output_dir(output_dir: Path | None, behavioural_root: Path) -> Path:
    if output_dir is None:
        return (
            behavioural_root
            / "analysed_data"
            / DEFAULT_HEATMAPS_DIR
            / DEFAULT_OUTPUT_DIR
        )
    if output_dir.is_absolute():
        return output_dir
    return behavioural_root / output_dir


def screen_label(screen: str) -> str:
    screen_key = screen.strip().casefold()
    return SCREEN_LABELS.get(screen_key, screen_key)


def read_auxiliary_files(auxiliary_dir: Path):
    n104_path = auxiliary_dir / DEFAULT_N104_FILENAME
    t48_path = auxiliary_dir / DEFAULT_T48_FILENAME
    t256_path = auxiliary_dir / DEFAULT_T256_FILENAME
    well_codes_path = auxiliary_dir / DEFAULT_WELL_CODES_FILENAME

    required_paths = [n104_path, t48_path, t256_path, well_codes_path]
    missing = [path for path in required_paths if not path.is_file()]
    if missing:
        details = "\n".join(f"  - {path}" for path in missing)
        raise FileNotFoundError(f"Missing heatmap auxiliary files:\n{details}")

    n104 = pd.read_csv(n104_path)
    t48 = pd.read_csv(t48_path)
    t256 = pd.read_csv(t256_path)
    well_code_df = pd.read_csv(well_codes_path)

    if "well_code" not in n104.columns:
        raise ValueError(f"{n104_path} must contain a 'well_code' column.")
    if "well_code" not in well_code_df.columns:
        raise ValueError(f"{well_codes_path} must contain a 'well_code' column.")

    return n104, list(t48), list(t256), well_code_df


def load_screen_data(
    behavioural_root: Path,
    screen: str,
    threshold: str,
):
    processing_screen_dir = (
        behavioural_root
        / "analysed_data"
        / DEFAULT_PROCESSING_DIR
        / screen
    )
    camera_qc_dir = processing_screen_dir / "camera_qc"
    prefix = f"{screen.lower()}_{threshold}"

    feat_path = camera_qc_dir / f"{prefix}_clean_feat2.csv"
    meta_path = camera_qc_dir / f"{prefix}_clean_meta2.csv"

    missing = [path for path in (feat_path, meta_path) if not path.is_file()]
    if missing:
        details = "\n".join(f"  - {path}" for path in missing)
        raise FileNotFoundError(
            f"Missing processed input files for {screen} at threshold "
            f"{threshold}:\n{details}"
        )

    print(f"Reading {screen} features: {feat_path}")
    print(f"Reading {screen} metadata: {meta_path}")

    feat = pd.read_csv(feat_path)
    meta = pd.read_csv(meta_path)

    if len(feat) != len(meta):
        raise ValueError(
            f"Row counts differ for {screen}: "
            f"features={len(feat)}, metadata={len(meta)}"
        )

    return meta, feat


def combine_screen_data(
    behavioural_root: Path,
    screens: list[str],
    threshold: str,
    output_dir: Path,
):
    metadata_tables = []
    feature_tables = []

    for screen in screens:
        meta, feat = load_screen_data(behavioural_root, screen, threshold)

        meta = meta.copy()
        feat = feat.copy()

        if "well_code" not in meta.columns:
            raise ValueError(f"Metadata for {screen} does not contain 'well_code'.")

        label = screen_label(screen)
        meta["well_code"] = meta["well_code"].astype(str) + f"_{label}"

        # Keep row identifiers unique while preserving the original biological
        # labels in well_code.
        prefix = f"{label}_"
        meta.index = prefix + meta.index.astype(str)
        feat.index = prefix + feat.index.astype(str)

        metadata_tables.append(meta)
        feature_tables.append(feat)

    meta_combined = pd.concat(metadata_tables, axis=0)
    feat_combined = pd.concat(feature_tables, axis=0)

    if not meta_combined.index.equals(feat_combined.index):
        raise ValueError("Combined metadata and feature indices do not match.")

    output_dir.mkdir(parents=True, exist_ok=True)
    label_tag = "_".join(screen_label(screen) for screen in screens)
    meta_output = output_dir / f"{label_tag}_meta2_combined.csv"
    feat_output = output_dir / f"{label_tag}_feat2_combined.csv"
    meta_combined.to_csv(meta_output, index=False)
    feat_combined.to_csv(feat_output, index=False)

    print(f"Saved combined metadata: {meta_output}")
    print(f"Saved combined features: {feat_output}")
    print("Well-code counts:")
    print(meta_combined["well_code"].value_counts())

    return meta_combined, feat_combined


def plot_heatmaps(
    meta_combined: pd.DataFrame,
    feat_combined: pd.DataFrame,
    well_code_df: pd.DataFrame,
    strains: list[str],
    t48_features: list[str],
    t256_features: list[str],
    output_dir: Path,
    screen_tag: str,
):
    output_dir.mkdir(parents=True, exist_ok=True)

    # Keep the processed directory names in plot-folder names, e.g.
    # screen2_screen3_t48, while biological labels remain be002/be007.
    t48_output_dir = output_dir / f"{screen_tag}_t48"
    t48_labelled_output_dir = output_dir / f"{screen_tag}_t48_labelled"
    t256_output_dir = output_dir / f"{screen_tag}_t256"
    t256_labelled_output_dir = output_dir / f"{screen_tag}_t256_labelled"

    cluster_map_leaf(
        meta_combined,
        feat_combined,
        well_code_df,
        strains,
        t48_features,
        FAM_ID_COLORS,
        POS_Y_DENDROGRAM,
        POS_CBAR,
        POS_ROW_COLOUR,
        t48_output_dir,
        figure_size=(20, 3),
        font_scale=1,
        show_xticklabels=False,
        keyword_colors=COLOR_LIST,
        keyword_legend_loc="lower left",
        keyword_legend_bbox=(1, 0),
    )

    cluster_map_leaf(
        meta_combined,
        feat_combined,
        well_code_df,
        strains,
        t48_features,
        FAM_ID_COLORS,
        POS_Y_DENDROGRAM,
        POS_CBAR,
        POS_ROW_COLOUR,
        t48_labelled_output_dir,
        figure_size=(20, 3),
        font_scale=1,
        show_xticklabels=True,
        keyword_colors=COLOR_LIST,
        keyword_legend_loc="lower left",
        keyword_legend_bbox=(1, 0),
    )

    cluster_map_leaf(
        meta_combined,
        feat_combined,
        well_code_df,
        strains,
        t256_features,
        FAM_ID_COLORS,
        POS_Y_DENDROGRAM,
        POS_CBAR,
        POS_ROW_COLOUR,
        t256_output_dir,
        figure_size=(19.5, 3),
        font_scale=1,
        show_xticklabels=False,
        keyword_colors=COLOR_LIST,
        keyword_legend_loc="lower left",
        keyword_legend_bbox=(1, 0),
    )

    cluster_map_leaf(
        meta_combined,
        feat_combined,
        well_code_df,
        strains,
        t256_features,
        FAM_ID_COLORS,
        POS_Y_DENDROGRAM,
        POS_CBAR,
        POS_ROW_COLOUR,
        t256_labelled_output_dir,
        figure_size=(20, 3),
        font_scale=0.3,
        show_xticklabels=True,
        keyword_colors=COLOR_LIST,
        keyword_legend_loc="lower left",
        keyword_legend_bbox=(1, 0),
    )


def main():
    args = parse_args()
    behavioural_root = args.behavioural_screens_root.expanduser().resolve()

    auxiliary_dir = (
        behavioural_root
        / "analysed_data"
        / DEFAULT_HEATMAPS_DIR
        / DEFAULT_AUXILIARY_DIR
    )
    output_dir = resolve_output_dir(args.output_dir, behavioural_root).resolve()
    screens = [str(screen).strip() for screen in args.screens]

    unknown_screens = [
        screen for screen in screens if screen.casefold() not in SCREEN_LABELS
    ]
    if unknown_screens:
        raise ValueError(
            "Unknown screen directory name(s): "
            f"{unknown_screens}. Expected screen2 and/or screen3."
        )

    _, t48_features, t256_features, well_code_df = read_auxiliary_files(
        auxiliary_dir
    )
    meta_combined, feat_combined = combine_screen_data(
        behavioural_root,
        screens,
        args.camera_qc_threshold,
        output_dir,
    )

    # Preserve the original strain order, but only retain strains present in
    # the combined metadata.
    strains = [
        strain
        for strain in DEFAULT_FAMILY_STRAINS
        if strain in meta_combined["well_code"].values
    ]
    if not strains:
        strains = meta_combined["well_code"].drop_duplicates().tolist()

    print(f"Using strain labels: {strains}")

    screen_tag = "_".join(screen.casefold() for screen in screens)

    plot_heatmaps(
        meta_combined,
        feat_combined,
        well_code_df,
        strains,
        t48_features,
        t256_features,
        output_dir,
        screen_tag,
    )


if __name__ == "__main__":
    main()
