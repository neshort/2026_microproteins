#!/usr/bin/env python3
"""Generate BE007 behavioural fingerprint heatmaps.

The directory layout follows the multi-screen heatmap script. The processed
input files use the processed directory name, ``screen3``, while the
well-code file is ``well_codes_be007.csv``.

Expected layout:

    behavioural_screens/
    ├── analysed_data/
    │   ├── 1_processing_and_qc/
    │   │   └── screen3/
    │   │       └── camera_qc/
    │   │           ├── screen3_2std_clean_feat2.csv
    │   │           └── screen3_2std_clean_meta2.csv
    │   └── 2_heatmaps/
    │       └── auxiliary_files/
    │           ├── tierpsy_48.csv
    │           ├── tierpsy_256_all_stim.csv
    │           └── well_codes_be007.csv
    └── ...

Example:

    python heatmaps_screen3.py \\
        --behavioural-screens-root /path/to/behavioural_screens
"""

from __future__ import annotations

from argparse import ArgumentParser
from pathlib import Path

import pandas as pd
from matplotlib.colors import to_rgba

from heatmaps_helper import cluster_map_leaf


DEFAULT_SCREENS = ["screen3"]
DEFAULT_CAMERA_QC_THRESHOLD = "2std"
DEFAULT_PROCESSING_DIR = "1_processing_and_qc"
DEFAULT_HEATMAPS_DIR = "2_heatmaps"
DEFAULT_AUXILIARY_DIR = "auxiliary_files"
DEFAULT_OUTPUT_DIR = "heatmaps"

DEFAULT_T48_FILENAME = "tierpsy_48.csv"
DEFAULT_T256_FILENAME = "tierpsy_256_all_stim.csv"
DEFAULT_WELL_CODES_FILENAME = "well_codes_be007.csv"

# Directory names identify processed datasets; biological labels are used for
# output naming and annotations where required.
SCREEN_LABELS = {
    "screen3": "be007",
}

DEFAULT_STRAINS = [1, 2, 23, 24, 8, 9, 19, 50, 13, 6, 7]

FAM_ID_COLORS = {
    "Control (n=264)": (0.7, 0.7, 0.7),
    "Cry6A (n=159)": (0.8, 0.2, 0.2),
    "Cry6Am (n=104)": (0.25, 0.30, 0.55),
    "Control": (0.7, 0.7, 0.7),
    "290634_A (n=72)": (0.890, 0.467, 0.761),
    "290634_B (n=63)": (0.890, 0.467, 0.761),
    "347417_A (n=68)": (1.0, 0.706, 0.502),
    "347417_B (n=58)": (1.0, 0.706, 0.502),
    "332690_A (n=66)": (0.659, 0.902, 0.812),
    "332690_B (n=32)": (0.659, 0.902, 0.812),
    "156126_A (n=132)": (0.769, 0.612, 0.580),
    "357344_A (n=138)": (1.0, 0.82, 0.86),
}

POS_Y_DENDROGRAM = [0.0, 0.05, 0.008, 0.45]
POS_CBAR = [0.367, 0.05, 0.005, 0.2]
POS_ROW_COLOUR = [0.01, 0.05, 0.008, 0.45]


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
        help="Processed screen directory names. Defaults to screen3.",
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
        help="Optional absolute or behavioural-screens-relative output directory.",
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
    return SCREEN_LABELS[screen_key]


def read_auxiliary_files(auxiliary_dir: Path):
    t48_path = auxiliary_dir / DEFAULT_T48_FILENAME
    t256_path = auxiliary_dir / DEFAULT_T256_FILENAME
    well_codes_path = auxiliary_dir / DEFAULT_WELL_CODES_FILENAME

    required_paths = [t48_path, t256_path, well_codes_path]
    missing = [path for path in required_paths if not path.is_file()]
    if missing:
        details = "\n".join(f"  - {path}" for path in missing)
        raise FileNotFoundError(f"Missing heatmap auxiliary files:\n{details}")

    t48 = pd.read_csv(t48_path)
    t256 = pd.read_csv(t256_path)
    well_code_df = pd.read_csv(well_codes_path)

    if "well_code" not in well_code_df.columns:
        raise ValueError(f"{well_codes_path} must contain a 'well_code' column.")

    return list(t48), list(t256), well_code_df


def load_screen_data(
    behavioural_root: Path,
    screen: str,
    threshold: str,
):
    camera_qc_dir = (
        behavioural_root
        / "analysed_data"
        / DEFAULT_PROCESSING_DIR
        / screen
        / "camera_qc"
    )

    # Input filenames use the processed directory name: screen3_2std_..., not
    # the biological label be007_2std_....
    prefix = f"{screen.casefold()}_{threshold}"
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

    if "well_code" not in meta.columns:
        raise ValueError(f"Metadata for {screen} does not contain 'well_code'.")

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

        label = screen_label(screen)

        # Keep row identifiers unique while preserving the original numeric
        # well_code values for matching against well_codes_be007.csv.
        meta.index = f"{label}_" + meta.index.astype(str)
        feat.index = f"{label}_" + feat.index.astype(str)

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


def plot_heatmap(
    meta: pd.DataFrame,
    feat: pd.DataFrame,
    well_code_df: pd.DataFrame,
    strains: list[int],
    features: list[str],
    output_dir: Path,
    figure_size: tuple[float, float],
    font_scale: float,
    show_xticklabels: bool,
):
    output_dir.mkdir(parents=True, exist_ok=True)

    cluster_map_leaf(
        meta,
        feat,
        well_code_df,
        strains,
        features,
        FAM_ID_COLORS,
        POS_Y_DENDROGRAM,
        POS_CBAR,
        POS_ROW_COLOUR,
        output_dir,
        figure_size=figure_size,
        font_scale=font_scale,
        show_xticklabels=show_xticklabels,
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
            f"Unknown screen directory name(s): {unknown_screens}. "
            "Expected screen3."
        )

    t48_features, t256_features, well_code_df = read_auxiliary_files(
        auxiliary_dir
    )
    meta_combined, feat_combined = combine_screen_data(
        behavioural_root,
        screens,
        args.camera_qc_threshold,
        output_dir,
    )

    numeric_codes = pd.to_numeric(meta_combined["well_code"], errors="coerce")
    strains = [
        strain for strain in DEFAULT_STRAINS if strain in numeric_codes.values
    ]
    if not strains:
        raise ValueError("None of the default BE007 strain IDs were found in metadata.")

    keep = numeric_codes.isin(strains)
    meta_combined = meta_combined.loc[keep]
    feat_combined = feat_combined.loc[meta_combined.index]

    print(f"Using strain IDs: {strains}")
    print("Filtered well-code counts:")
    print(meta_combined["well_code"].value_counts())

    screen_tag = "_".join(screen.casefold() for screen in screens)

    plot_heatmap(
        meta_combined,
        feat_combined,
        well_code_df,
        strains,
        t48_features,
        output_dir / f"{screen_tag}_t48",
        figure_size=(20, 3),
        font_scale=1,
        show_xticklabels=False,
    )

    plot_heatmap(
        meta_combined,
        feat_combined,
        well_code_df,
        strains,
        t48_features,
        output_dir / f"{screen_tag}_t48_labelled",
        figure_size=(20, 3),
        font_scale=1,
        show_xticklabels=True,
    )

    plot_heatmap(
        meta_combined,
        feat_combined,
        well_code_df,
        strains,
        t256_features,
        output_dir / f"{screen_tag}_t256",
        figure_size=(19.5, 3),
        font_scale=1,
        show_xticklabels=False,
    )

    plot_heatmap(
        meta_combined,
        feat_combined,
        well_code_df,
        strains,
        t256_features,
        output_dir / f"{screen_tag}_t256_labelled",
        figure_size=(20, 3),
        font_scale=0.3,
        show_xticklabels=True,
    )


if __name__ == "__main__":
    main()
