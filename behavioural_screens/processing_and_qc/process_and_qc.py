#!/usr/bin/env python3
"""Process Tierpsy behavioural-screen data and run QC summaries.

This consolidates multiple steps into one script:
1) Per-screen processing/QC (features + metadata preprocessing)
2) Cross-screen merge of annotation percentages and replicate counts
3) Faulty-camera detection and clean/problem dataset export

Expected layout (default):

    <repo>/
    └── behavioural_screens/
        ├── scripts/
        │   └── 2_processing_and_qc/
        │       ├── process_and_qc.py
        │       └── processing_qc.toml
        ├── raw_data/
        │   └── <SCREEN>/
        │       ├── AuxiliaryFiles/
        │       └── Results/
        └── analysed_data/

Examples:

    # Process two screens
    python process_and_qc.py process --screens BE001 BE002

    # Merge QC outputs for two screens
    python process_and_qc.py merge --screens BE001 BE002

    # Find faulty cameras and export clean/problem datasets
    python process_and_qc.py camera-qc --screens BE001 BE002 BE004 BE007

    # Process then merge in one run
    python process_and_qc.py all --screens BE001 BE002
"""

from __future__ import annotations

from argparse import ArgumentParser
from contextlib import redirect_stderr, redirect_stdout
from dataclasses import dataclass
from pathlib import Path
import sys

import pandas as pd
from scipy.special import ndtri
from tierpsytools.preprocessing.filter_data import filter_nan_inf, filter_n_skeletons
from tierpsytools.preprocessing.preprocess_features import impute_nan_inf
from tierpsytools.read_data.hydra_metadata import (
    align_bluelight_conditions,
    read_hydra_metadata,
)

try:
    import tomllib  # Python 3.11+
except ModuleNotFoundError:
    try:
        import tomli as tomllib  # Python <= 3.10
    except ModuleNotFoundError as exc:
        raise SystemExit(
            "TOML support is unavailable. Install it with:\n"
            "  python -m pip install tomli"
        ) from exc


DEFAULT_FEATURES_PATTERN = "features_summary_tierpsy_plate_*.csv"
DEFAULT_FILENAMES_PATTERN = "filenames_summary_tierpsy_plate_*.csv"
DEFAULT_METADATA_FILE = "wells_updated_metadata.csv"

DEFAULT_ANNOTATION_FILENAME = "well_annotation_counts.csv"
DEFAULT_REPLICATE_FILENAME = "replicate_counts.csv"
DEFAULT_ANNOTATION_OUTPUT = "merged_well_annotations.csv"
DEFAULT_REPLICATE_OUTPUT = "merged_rep_counts.csv"
DEFAULT_MERGE_LOG_FILENAME = "merge_behavioural_screen_counts_log.txt"

DEFAULT_MIN_NSKEL_PER_VIDEO = 100
DEFAULT_MAX_MISSING_SAMPLE_FRAC = 0.4
DEFAULT_MAX_MISSING_FEATURE_FRAC = 0.2

DEFAULT_CAMERA_FEATURE = "width_midbody_norm_10th_bluelight"
DEFAULT_CAMERA_THRESHOLDS = [2.0, 3.0]
DEFAULT_CAMERA_QC_DIR = "analysed_data/1_processing_and_qc"
DEFAULT_CAMERA_QC_LOG_FILENAME = "camera_qc_log.txt"
DEFAULT_INPUT_DATA_FILENAME = "data.pkl"
DEFAULT_INPUT_META_FILENAME = "meta2.csv"
DEFAULT_INPUT_FEAT_FILENAME = "feat2.csv"
DEFAULT_SAVE_CLEAN_META_FEAT = True
DEFAULT_SAVE_PROBLEM_SUBSET_CSV = True
DEFAULT_PROBLEM_SUBSET_COLUMNS = [
    "camera_serial",
    "well_code",
    "well_name",
    "imgstore_name_prestim",
    "imgstore_name_bluelight",
    "imgstore_name_poststim",
    "imaging_plate_id",
    "source_plate_id",
]

WELL_LABELS = {
    1: "good",
    2: "misaligned",
    3: "precipitation",
    4: "contamination",
    5: "wet",
    6: "bad agar",
    7: "other bad",
    8: "bad lawn",
    9: "bad worms",
}

SCRIPT_DIR = Path(__file__).resolve().parent
BEHAVIOURAL_SCREENS_ROOT_DEFAULT = SCRIPT_DIR.parents[1]
REPO_ROOT_DEFAULT = SCRIPT_DIR.parents[2]
DEFAULT_CONFIG = SCRIPT_DIR / "processing_qc.toml"


class Tee:
    """Write output to terminal and log file simultaneously."""

    def __init__(self, *streams):
        self.streams = streams

    def write(self, text):
        for stream in self.streams:
            stream.write(text)
            stream.flush()
        return len(text)

    def flush(self):
        for stream in self.streams:
            stream.flush()

    def isatty(self):
        return any(getattr(stream, "isatty", lambda: False)() for stream in self.streams)


@dataclass(frozen=True)
class ScreenPaths:
    screen: str
    aux_root: Path
    results_root: Path
    output_root: Path


def parse_args():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument(
        "--config",
        type=Path,
        default=DEFAULT_CONFIG,
        help="TOML config file (default: next to this script).",
    )
    parser.add_argument(
        "--behavioural-screens-root",
        dest="behavioural_screens_root",
        type=Path,
        default=None,
        help=(
            "Root directory containing raw_data and analysed_data. "
            "Relative paths are resolved from the repository root."
        ),
    )

    subparsers = parser.add_subparsers(dest="command", required=True)

    process_parser = subparsers.add_parser("process", help="Process one or more screens.")
    add_process_args(process_parser)

    merge_parser = subparsers.add_parser("merge", help="Merge QC summaries across screens.")
    add_merge_args(merge_parser, include_screens=True)

    camera_parser = subparsers.add_parser(
        "camera-qc",
        help="Detect faulty cameras and save clean/problem datasets.",
    )
    add_camera_qc_args(camera_parser)

    all_parser = subparsers.add_parser(
        "all", help="Run processing first, then merge QC summaries."
    )
    add_process_args(all_parser)
    add_merge_args(all_parser, include_screens=False)

    return parser.parse_args()


def add_process_args(parser):
    parser.add_argument(
        "--screens",
        nargs="+",
        required=True,
        help="Screens to process, e.g. BE001 BE002.",
    )
    parser.add_argument(
        "--features-pattern",
        default=None,
        help="Override features CSV glob pattern.",
    )
    parser.add_argument(
        "--filenames-pattern",
        default=None,
        help="Override filenames CSV glob pattern.",
    )
    parser.add_argument(
        "--metadata-file",
        default=None,
        help="Override metadata filename inside AuxiliaryFiles.",
    )
    parser.add_argument(
        "--min-nskel-per-video",
        type=int,
        default=None,
        help="Minimum skeleton count per video.",
    )
    parser.add_argument(
        "--max-missing-sample-frac",
        type=float,
        default=None,
        help="Drop samples above this missing-value fraction.",
    )
    parser.add_argument(
        "--max-missing-feature-frac",
        type=float,
        default=None,
        help="Drop features above this missing-value fraction.",
    )


def add_merge_args(parser, include_screens: bool):
    if include_screens:
        parser.add_argument(
            "--screens",
            nargs="+",
            required=True,
            help="Screens to merge, e.g. BE001 BE002.",
        )
    parser.add_argument(
        "--annotation-filename",
        default=None,
        help="Well-annotation filename within each analysed_data/<SCREEN> directory.",
    )
    parser.add_argument(
        "--replicate-filename",
        default=None,
        help="Replicate-count filename within each analysed_data/<SCREEN> directory.",
    )
    parser.add_argument(
        "--annotation-output",
        default=None,
        help="Merged annotation output filename in analysed_data.",
    )
    parser.add_argument(
        "--replicate-output",
        default=None,
        help="Merged replicate output filename in analysed_data.",
    )


def add_camera_qc_args(parser):
    parser.add_argument(
        "--screens",
        nargs="+",
        required=True,
        help="Screens for camera QC, e.g. BE001 BE002 BE004 BE007.",
    )
    parser.add_argument(
        "--feature",
        default=None,
        help="Feature used to detect faulty cameras.",
    )
    parser.add_argument(
        "--thresholds",
        nargs="+",
        type=float,
        default=None,
        help="Z-score thresholds, e.g. 2 3.",
    )
    parser.add_argument(
        "--camera-qc-output-dir",
        type=Path,
        default=None,
        help="Output directory for camera QC exports (repo-relative or absolute).",
    )
    parser.add_argument(
        "--data-filename",
        default=None,
        help="Input filename in analysed_data/<SCREEN> for combined data pickle.",
    )
    parser.add_argument(
        "--meta-filename",
        default=None,
        help="Input filename in analysed_data/<SCREEN> for metadata CSV.",
    )
    parser.add_argument(
        "--feat-filename",
        default=None,
        help="Input filename in analysed_data/<SCREEN> for features CSV.",
    )


def resolve_repo_path(path: Path, repo_root: Path) -> Path:
    path = path.expanduser()
    return path if path.is_absolute() else repo_root / path


def resolve_roots(args):
    repo_root = REPO_ROOT_DEFAULT.resolve()
    if args.behavioural_screens_root is None:
        behavioural_root = BEHAVIOURAL_SCREENS_ROOT_DEFAULT.resolve()
    else:
        behavioural_root = resolve_repo_path(args.behavioural_screens_root, repo_root).resolve()
    return repo_root, behavioural_root


def load_config(config_path: Path):
    try:
        with config_path.open("rb") as fh:
            return tomllib.load(fh)
    except FileNotFoundError:
        return {}
    except tomllib.TOMLDecodeError as error:
        raise SystemExit(f"Invalid TOML in {config_path}: {error}")


def normalize_screens(screens):
    ordered_unique = []
    seen = set()
    for screen in screens:
        screen = str(screen).strip()
        key = screen.casefold()
        if key not in seen:
            ordered_unique.append(screen)
            seen.add(key)
    return ordered_unique


def _defaults_from_config(config):
    section = config.get("defaults", {})
    return {
        "features_pattern": section.get("features_pattern", DEFAULT_FEATURES_PATTERN),
        "filenames_pattern": section.get("filenames_pattern", DEFAULT_FILENAMES_PATTERN),
        "metadata_file": section.get("metadata_file", DEFAULT_METADATA_FILE),
        "annotation_filename": section.get("annotation_filename", DEFAULT_ANNOTATION_FILENAME),
        "replicate_filename": section.get("replicate_filename", DEFAULT_REPLICATE_FILENAME),
        "annotation_output": section.get("annotation_output", DEFAULT_ANNOTATION_OUTPUT),
        "replicate_output": section.get("replicate_output", DEFAULT_REPLICATE_OUTPUT),
        "merge_log_filename": section.get("merge_log_filename", DEFAULT_MERGE_LOG_FILENAME),
        "min_nskel_per_video": int(section.get("min_nskel_per_video", DEFAULT_MIN_NSKEL_PER_VIDEO)),
        "max_missing_sample_frac": float(section.get("max_missing_sample_frac", DEFAULT_MAX_MISSING_SAMPLE_FRAC)),
        "max_missing_feature_frac": float(section.get("max_missing_feature_frac", DEFAULT_MAX_MISSING_FEATURE_FRAC)),
        "camera_feature": section.get("camera_feature", DEFAULT_CAMERA_FEATURE),
        "camera_thresholds": [float(x) for x in section.get("camera_thresholds", DEFAULT_CAMERA_THRESHOLDS)],
        "camera_qc_output_dir": section.get("camera_qc_output_dir", DEFAULT_CAMERA_QC_DIR),
        "camera_qc_log_filename": section.get("camera_qc_log_filename", DEFAULT_CAMERA_QC_LOG_FILENAME),
        "camera_data_filename": section.get("camera_data_filename", DEFAULT_INPUT_DATA_FILENAME),
        "camera_meta_filename": section.get("camera_meta_filename", DEFAULT_INPUT_META_FILENAME),
        "camera_feat_filename": section.get("camera_feat_filename", DEFAULT_INPUT_FEAT_FILENAME),
        "save_clean_meta_feat": bool(section.get("save_clean_meta_feat", DEFAULT_SAVE_CLEAN_META_FEAT)),
        "save_problem_subset_csv": bool(section.get("save_problem_subset_csv", DEFAULT_SAVE_PROBLEM_SUBSET_CSV)),
        "problem_subset_columns": list(section.get("problem_subset_columns", DEFAULT_PROBLEM_SUBSET_COLUMNS)),
    }


def _screen_overrides(config, screen):
    return config.get("screens", {}).get(screen, {})


def _effective_value(cli_value, key, screen_overrides, defaults):
    if cli_value is not None:
        return cli_value
    if key in screen_overrides:
        return screen_overrides[key]
    return defaults[key]


def get_screen_paths(screen, behavioural_root: Path, repo_root: Path, screen_overrides):
    default_screen_root = behavioural_root / "raw_data" / screen

    aux_root = screen_overrides.get("aux_root")
    if aux_root is None:
        aux_root = default_screen_root
    else:
        aux_root = resolve_repo_path(Path(aux_root), repo_root)

    results_root = screen_overrides.get("results_root")
    if results_root is None:
        results_root = default_screen_root
    else:
        results_root = resolve_repo_path(Path(results_root), repo_root)

    output_root = screen_overrides.get("output_root")
    if output_root is None:
        output_root = behavioural_root / "analysed_data" / "1_processing_and_qc" / screen
    else:
        output_root = resolve_repo_path(Path(output_root), repo_root)

    return ScreenPaths(
        screen=screen,
        aux_root=Path(aux_root).resolve(),
        results_root=Path(results_root).resolve(),
        output_root=Path(output_root).resolve(),
    )


def find_unique_file(directory: Path, pattern: str, description: str) -> Path:
    matches = sorted(directory.glob(pattern))
    if not matches:
        raise FileNotFoundError(
            f"No {description} found in {directory} matching {pattern!r}."
        )
    if len(matches) > 1:
        names = "\n".join(f"  - {path.name}" for path in matches)
        raise RuntimeError(
            f"Multiple {description} files found in {directory}:\n{names}\n"
            "Remove old files or provide a more specific pattern."
        )
    return matches[0]


def check_inputs(aux_root: Path, results_root: Path, metadata_file: str):
    paths = {
        "AuxiliaryFiles directory": aux_root,
        "Results directory": results_root,
        "metadata file": aux_root / metadata_file,
    }
    missing = [f"{label}: {path}" for label, path in paths.items() if not path.exists()]
    if missing:
        raise FileNotFoundError(
            "Required input files or directories are missing:\n"
            + "\n".join(f"  - {item}" for item in missing)
        )


def as_true_mask(series: pd.Series):
    if pd.api.types.is_bool_dtype(series):
        return series.fillna(False)
    return series.astype(str).str.strip().str.lower().isin({"true", "1", "yes", "y", "t"})


def save_replicate_counts(meta: pd.DataFrame, output_root: Path):
    if "well_code" not in meta.columns:
        print("Skipping replicate counts: 'well_code' is not present.")
        return

    well_code_counts = (
        meta["well_code"].value_counts(ascending=True).rename_axis("well_code").reset_index(name="reps")
    )
    well_code_counts.to_csv(output_root / "well_code_counts.csv", index=False)

    replicate_counts = (
        well_code_counts["reps"].value_counts().rename_axis("reps").reset_index(name="count")
    )
    replicate_counts.to_csv(output_root / "replicate_counts.csv", index=False)


def save_well_annotation_counts(meta: pd.DataFrame, output_root: Path):
    if "well_label" not in meta.columns:
        print("Skipping well annotation counts: 'well_label' is not present.")
        return

    numeric_labels = pd.to_numeric(meta["well_label"], errors="coerce")
    unknown_labels = set(numeric_labels.dropna().unique()) - set(WELL_LABELS)
    if unknown_labels:
        raise ValueError(f"Unknown well labels found: {sorted(unknown_labels)}")

    counts = (
        numeric_labels.map(WELL_LABELS)
        .value_counts()
        .rename_axis("annotation")
        .reset_index(name="count")
    )
    counts.to_csv(output_root / "well_annotation_counts.csv", index=False)


def add_day_labels(meta: pd.DataFrame):
    if "date_yyyymmdd" not in meta.columns:
        print("Skipping day labels: 'date_yyyymmdd' is not present.")
        return meta

    meta = meta.copy()
    dates = pd.to_numeric(meta["date_yyyymmdd"], errors="coerce")
    unique_dates = sorted(dates.dropna().unique())
    day_numbers = {date: f"Day {number}" for number, date in enumerate(unique_dates, 1)}
    meta["Day"] = dates.map(day_numbers).fillna("")
    return meta


def _process_screen(paths: ScreenPaths, settings):
    check_inputs(paths.aux_root, paths.results_root, settings["metadata_file"])

    features_path = find_unique_file(
        paths.results_root, settings["features_pattern"], "features file"
    )
    filenames_path = find_unique_file(
        paths.results_root, settings["filenames_pattern"], "filenames file"
    )
    metadata_path = paths.aux_root / settings["metadata_file"]

    print(f"Auxiliary directory: {paths.aux_root}")
    print(f"Results directory: {paths.results_root}")
    print(f"Output directory: {paths.output_root}")
    print(f"Features file: {features_path}")
    print(f"Filenames file: {filenames_path}")
    print(f"Metadata file: {metadata_path}")

    print("Reading Tierpsy metadata and features...")
    feat, meta = read_hydra_metadata(features_path, filenames_path, metadata_path)
    print(f"Initial feature shape: {feat.shape}")
    print(f"Initial metadata shape: {meta.shape}")

    print("Aligning bluelight conditions...")
    feat2, meta2 = align_bluelight_conditions(feat, meta, how="outer")
    if "Unnamed: 0" in meta2.columns:
        meta2 = meta2.drop(columns=["Unnamed: 0"])
    print(f"Aligned feature shape: {feat2.shape}")
    print(f"Aligned metadata shape: {meta2.shape}")

    print(
        f"Removing wells with fewer than {settings['min_nskel_per_video']} skeletons..."
    )
    before = feat2.shape[0]
    feat2, meta2 = filter_n_skeletons(
        feat2,
        meta2,
        min_nskel_per_video=settings["min_nskel_per_video"],
    )
    print(f"{before - feat2.shape[0]} samples dropped based on n_skeletons.")
    print(f"Shape after n_skeleton filtering: feat={feat2.shape}, meta={meta2.shape}")

    if "well_code" in meta2.columns:
        meta2["well_code"] = _as_int_well_code(meta2["well_code"])

    save_replicate_counts(meta2, paths.output_root)
    meta2.to_csv(paths.output_root / "meta2_preprocess.csv", index=False)
    meta.to_csv(paths.output_root / "meta.csv", index=False)
    save_well_annotation_counts(meta2, paths.output_root)

    if "is_bad_well_y" in meta2.columns:
        bad_y = meta2.index[as_true_mask(meta2["is_bad_well_y"])]
        print(f"Removing {len(bad_y)} wells annotated as bad (is_bad_well_y).")
        meta2 = meta2.drop(index=bad_y)
        feat2 = feat2.drop(index=bad_y)

    if "is_bad_well_x" in meta2.columns:
        bad_x = meta2.index[as_true_mask(meta2["is_bad_well_x"])]
        print(f"Removing {len(bad_x)} wells annotated as bad (is_bad_well_x).")
        meta2 = meta2.drop(index=bad_x)
        feat2 = feat2.drop(index=bad_x)

    if feat2.shape[0] == 0:
        raise ValueError(f"{paths.screen}: no samples remain before missing-value filtering.")

    print(f"Data shape before missing-value filtering: feat={feat2.shape}, meta={meta2.shape}")

    print(
        f"Filtering samples with more than {settings['max_missing_sample_frac']:.0%} missing values..."
    )
    before = feat2.shape[0]
    feat2_filter = filter_nan_inf(
        feat2,
        settings["max_missing_sample_frac"],
        axis=1,
        verbose=True,
    )
    filtered_samples = pd.concat([feat2, feat2_filter]).drop_duplicates(keep=False)
    feat2 = feat2.drop(index=filtered_samples.index)
    meta2 = meta2.loc[feat2.index]
    print(f"{before - feat2.shape[0]} samples dropped based on missing values.")
    print(f"Shape after sample filtering: feat={feat2.shape}, meta={meta2.shape}")

    print(
        f"Filtering features with more than {settings['max_missing_feature_frac']:.0%} missing values..."
    )
    before = feat2.shape[1]
    feat_filter = filter_nan_inf(
        feat2,
        settings["max_missing_feature_frac"],
        axis=0,
        verbose=True,
    )
    dropped_features = feat2.columns.difference(feat_filter.columns)
    feat2 = feat2.loc[:, feat_filter.columns]
    print(f"{before - feat2.shape[1]} features dropped.")
    print(f"{len(dropped_features)} feature names recorded for diagnostics.")
    print(f"Shape after feature filtering: feat={feat2.shape}, meta={meta2.shape}")

    feat2 = impute_nan_inf(feat2)
    meta2 = add_day_labels(meta2)

    if "well_code" in meta2.columns:
        meta2["well_code"] = _as_int_well_code(meta2["well_code"])

    data = pd.concat([meta2, feat2], axis=1)

    feat2.to_csv(paths.output_root / "feat2.csv", index=False)
    meta2.to_csv(paths.output_root / "meta2.csv", index=False)
    data.to_pickle(paths.output_root / "data.pkl")
    data.to_csv(paths.output_root / "data.csv", index=False)

    print(f"Final feature shape: {feat2.shape}")
    print(f"Final metadata shape: {meta2.shape}")
    print(f"Final combined data shape: {data.shape}")
    print(f"{paths.screen} data preparation completed successfully.")
    print(f"Outputs saved to: {paths.output_root}")


def process_screen(paths: ScreenPaths, settings):
    paths.output_root.mkdir(parents=True, exist_ok=True)
    log_path = paths.output_root / f"{paths.screen}_processing_log.txt"

    with log_path.open("w", encoding="utf-8") as log_handle:
        tee = Tee(sys.stdout, log_handle)
        tee_err = Tee(sys.stderr, log_handle)
        with redirect_stdout(tee), redirect_stderr(tee_err):
            print(f"===== Processing {paths.screen} =====")
            _process_screen(paths, settings)

    print(f"Processing log saved to: {log_path}")


def find_input_files(analysed_root: Path, screens, annotation_filename: str, replicate_filename: str):
    paths = {}
    missing = []

    for screen in screens:
        screen_root = analysed_root / screen
        annotation_path = screen_root / annotation_filename
        replicate_path = screen_root / replicate_filename
        paths[screen] = (annotation_path, replicate_path)

        for description, path in (
            ("well-annotation file", annotation_path),
            ("replicate-count file", replicate_path),
        ):
            if not path.is_file():
                missing.append(f"{description}: {path}")

    if missing:
        raise FileNotFoundError(
            "Required input files are missing:\n"
            + "\n".join(f"  - {item}" for item in missing)
        )

    return paths


def read_annotation_counts(input_paths):
    annotation_tables = []

    for screen, (annotation_path, _) in input_paths.items():
        print(f"Reading {screen} well annotations: {annotation_path}")
        table = pd.read_csv(annotation_path)
        required = {"annotation", "count"}
        missing = required.difference(table.columns)
        if missing:
            raise ValueError(
                f"{annotation_path} is missing required columns: {sorted(missing)}"
            )

        count_column = f"count_{screen.lower()}"
        table = table.rename(columns={"count": count_column})
        annotation_tables.append(table[["annotation", count_column]])

    merged = annotation_tables[0]
    for table in annotation_tables[1:]:
        merged = merged.merge(table, on="annotation", how="outer")

    count_columns = [column for column in merged.columns if column.startswith("count_")]
    merged[count_columns] = merged[count_columns].fillna(0)

    percentage_columns = []
    for screen in input_paths:
        count_column = f"count_{screen.lower()}"
        percentage_column = f"percentage_{screen.lower()}"
        total = merged[count_column].sum()
        merged[percentage_column] = 0.0 if total == 0 else merged[count_column] / total
        percentage_columns.append(percentage_column)

    return merged[["annotation", *percentage_columns]]


def read_replicate_counts(input_paths):
    replicate_tables = []

    for screen, (_, replicate_path) in input_paths.items():
        print(f"Reading {screen} replicate counts: {replicate_path}")
        table = pd.read_csv(replicate_path)
        required = {"reps", "count"}
        missing = required.difference(table.columns)
        if missing:
            raise ValueError(
                f"{replicate_path} is missing required columns: {sorted(missing)}"
            )

        table = table.rename(columns={"count": f"count_{screen.lower()}"})
        replicate_tables.append(table)

    merged = replicate_tables[0]
    for table in replicate_tables[1:]:
        merged = merged.merge(table, on="reps", how="outer")

    return merged.sort_values("reps").reset_index(drop=True)


def merge_qc(
    analysed_root: Path,
    screens,
    annotation_filename: str,
    replicate_filename: str,
    annotation_output: str,
    replicate_output: str,
):
    input_paths = find_input_files(
        analysed_root, screens, annotation_filename, replicate_filename
    )

    print(f"Analysed-data directory: {analysed_root}")
    print(f"Screens: {', '.join(input_paths)}")

    merged_annotations = read_annotation_counts(input_paths)
    annotation_output_path = analysed_root / annotation_output
    merged_annotations.to_csv(annotation_output_path, index=False)
    print(f"Merged well annotations shape: {merged_annotations.shape}")
    print(f"Saved merged well annotations to: {annotation_output_path}")

    merged_replicates = read_replicate_counts(input_paths)
    replicate_output_path = analysed_root / replicate_output
    merged_replicates.to_csv(replicate_output_path, index=False)
    print(f"Merged replicate counts shape: {merged_replicates.shape}")
    print(f"Saved merged replicate counts to: {replicate_output_path}")
    print("Behavioural-screen count merging completed successfully.")


def _threshold_tag(threshold: float) -> str:
    if float(threshold).is_integer():
        return f"{int(threshold)}std"
    return f"{str(threshold).replace('.', 'p')}std"


def _as_int_identifier(series: pd.Series, column_name: str) -> pd.Series:
    numeric = pd.to_numeric(series, errors="coerce")
    non_null_original = series.notna()
    non_numeric = non_null_original & numeric.isna()
    if non_numeric.any():
        examples = series.loc[non_numeric].astype(str).head(5).tolist()
        raise ValueError(
            f"{column_name} contains non-numeric values, for example: {examples}"
        )

    non_integer = numeric.notna() & ((numeric % 1).abs() > 0)
    if non_integer.any():
        examples = numeric.loc[non_integer].head(5).tolist()
        raise ValueError(
            f"{column_name} contains non-integer values, for example: {examples}"
        )

    return numeric.astype("Int64")


def _as_int_camera_serial(series: pd.Series, column_name: str = "camera_serial") -> pd.Series:
    return _as_int_identifier(series, column_name=column_name)


def _as_int_well_code(series: pd.Series, column_name: str = "well_code") -> pd.Series:
    return _as_int_identifier(series, column_name=column_name)


def _camera_key(series: pd.Series) -> pd.Series:
    return _as_int_camera_serial(series).astype(str)


def find_faulty_camera_serials(data: pd.DataFrame, feature: str, threshold: float) -> pd.DataFrame:
    if "camera_serial" not in data.columns:
        raise ValueError("'camera_serial' column is missing from input data.")
    if feature not in data.columns:
        raise ValueError(f"Feature '{feature}' is missing from input data.")

    df = data[["camera_serial", feature]].copy()
    df["camera_serial"] = _as_int_camera_serial(df["camera_serial"])
    feature_values = pd.to_numeric(df[feature], errors="coerce")
    df = df.loc[~feature_values.isna()].copy()
    df[feature] = feature_values.loc[df.index]

    if df.empty:
        raise ValueError(f"No numeric values available for feature '{feature}'.")

    median_per_camera = df.groupby("camera_serial", dropna=False)[feature].median()
    median_per_camera = median_per_camera.dropna()
    if median_per_camera.empty:
        raise ValueError("Unable to compute per-camera medians.")

    overall_median = median_per_camera.median()
    mad = (median_per_camera - overall_median).abs().median()
    scale = ndtri(0.75)
    stdev_mad = mad / scale

    if pd.isna(stdev_mad) or stdev_mad == 0:
        print("MAD-based standard deviation is zero; no faulty cameras detected.")
        return pd.DataFrame(columns=["camera_serial", "z_score"])

    z_score = (median_per_camera - overall_median).abs() / stdev_mad
    mask = z_score > float(threshold)

    faulty = (
        pd.DataFrame(
            {
                "camera_serial": z_score.index,
                "z_score": z_score.values,
            }
        )
        .loc[mask.values]
        .sort_values("z_score", ascending=False)
        .reset_index(drop=True)
    )
    return faulty


def split_clean_problem_datasets(
    data: pd.DataFrame,
    meta2: pd.DataFrame,
    feat2: pd.DataFrame,
    faulty_cameras: pd.Series,
):
    if len(data) != len(meta2) or len(meta2) != len(feat2):
        raise ValueError(
            "Input row counts differ between data/meta2/feat2. "
            "Run processing first so these outputs are aligned."
        )

    data = data.reset_index(drop=True)
    meta2 = meta2.reset_index(drop=True)
    feat2 = feat2.reset_index(drop=True)

    faulty_keys = set(_camera_key(faulty_cameras).tolist())
    data_keys = _camera_key(data["camera_serial"])
    problem_mask = data_keys.isin(faulty_keys)

    problem_data = data.loc[problem_mask].reset_index(drop=True)
    clean_data = data.loc[~problem_mask].reset_index(drop=True)
    clean_meta2 = meta2.loc[~problem_mask].reset_index(drop=True)
    clean_feat2 = feat2.loc[~problem_mask].reset_index(drop=True)

    if "well_code" in problem_data.columns:
        problem_data["well_code"] = _as_int_well_code(
            problem_data["well_code"], column_name="problem_data well_code"
        )
    if "well_code" in clean_data.columns:
        clean_data["well_code"] = _as_int_well_code(
            clean_data["well_code"], column_name="clean_data well_code"
        )
    if "well_code" in clean_meta2.columns:
        clean_meta2["well_code"] = _as_int_well_code(
            clean_meta2["well_code"], column_name="clean_meta2 well_code"
        )

    return problem_data, clean_data, clean_meta2, clean_feat2


def _build_process_settings(args, defaults, screen_overrides):
    return {
        "features_pattern": _effective_value(
            args.features_pattern, "features_pattern", screen_overrides, defaults
        ),
        "filenames_pattern": _effective_value(
            args.filenames_pattern, "filenames_pattern", screen_overrides, defaults
        ),
        "metadata_file": _effective_value(
            args.metadata_file, "metadata_file", screen_overrides, defaults
        ),
        "min_nskel_per_video": int(
            _effective_value(
                args.min_nskel_per_video,
                "min_nskel_per_video",
                screen_overrides,
                defaults,
            )
        ),
        "max_missing_sample_frac": float(
            _effective_value(
                args.max_missing_sample_frac,
                "max_missing_sample_frac",
                screen_overrides,
                defaults,
            )
        ),
        "max_missing_feature_frac": float(
            _effective_value(
                args.max_missing_feature_frac,
                "max_missing_feature_frac",
                screen_overrides,
                defaults,
            )
        ),
    }


def _build_merge_settings(args, defaults):
    return {
        "annotation_filename": args.annotation_filename or defaults["annotation_filename"],
        "replicate_filename": args.replicate_filename or defaults["replicate_filename"],
        "annotation_output": args.annotation_output or defaults["annotation_output"],
        "replicate_output": args.replicate_output or defaults["replicate_output"],
        "merge_log_filename": defaults["merge_log_filename"],
    }


def _build_camera_settings(args, defaults, screen_overrides):
    thresholds = args.thresholds
    if thresholds is None:
        thresholds = _effective_value(None, "camera_thresholds", screen_overrides, defaults)

    return {
        "feature": _effective_value(args.feature, "camera_feature", screen_overrides, defaults),
        "thresholds": [float(x) for x in thresholds],
        "camera_qc_output_dir": args.camera_qc_output_dir,
        "camera_qc_log_filename": defaults["camera_qc_log_filename"],
        "data_filename": args.data_filename or defaults["camera_data_filename"],
        "meta_filename": args.meta_filename or defaults["camera_meta_filename"],
        "feat_filename": args.feat_filename or defaults["camera_feat_filename"],
        "save_clean_meta_feat": bool(defaults["save_clean_meta_feat"]),
        "save_problem_subset_csv": bool(defaults["save_problem_subset_csv"]),
        "problem_subset_columns": list(defaults["problem_subset_columns"]),
    }


def run_process(args, config, behavioural_root: Path, repo_root: Path):
    screens = normalize_screens(args.screens)
    defaults = _defaults_from_config(config)

    for screen in screens:
        screen_overrides = _screen_overrides(config, screen)
        paths = get_screen_paths(screen, behavioural_root, repo_root, screen_overrides)
        settings = _build_process_settings(args, defaults, screen_overrides)
        process_screen(paths, settings)


def run_merge(args, config, behavioural_root: Path):
    screens = normalize_screens(args.screens)
    defaults = _defaults_from_config(config)
    settings = _build_merge_settings(args, defaults)

    analysed_root = (
        behavioural_root / "analysed_data" / "1_processing_and_qc"
    ).resolve()
    analysed_root.mkdir(parents=True, exist_ok=True)
    log_path = analysed_root / settings["merge_log_filename"]

    with log_path.open("w", encoding="utf-8") as log_handle:
        tee = Tee(sys.stdout, log_handle)
        tee_err = Tee(sys.stderr, log_handle)
        with redirect_stdout(tee), redirect_stderr(tee_err):
            print("===== Merging behavioural-screen QC summaries =====")
            merge_qc(
                analysed_root,
                screens,
                settings["annotation_filename"],
                settings["replicate_filename"],
                settings["annotation_output"],
                settings["replicate_output"],
            )

    print(f"Processing log saved to: {log_path}")


def run_camera_qc(args, config, behavioural_root: Path, repo_root: Path):
    screens = normalize_screens(args.screens)
    defaults = _defaults_from_config(config)

    log_path = (
        behavioural_root
        / "analysed_data"
        / "1_processing_and_qc"
        / defaults["camera_qc_log_filename"]
    )
    log_path.parent.mkdir(parents=True, exist_ok=True)

    with log_path.open("w", encoding="utf-8") as log_handle:
        tee = Tee(sys.stdout, log_handle)
        tee_err = Tee(sys.stderr, log_handle)
        
        with redirect_stdout(tee), redirect_stderr(tee_err):
            print("===== Camera QC: detect faulty cameras and export clean/problem datasets =====")

            for screen in screens:
                screen_overrides = _screen_overrides(config, screen)
                paths = get_screen_paths(
                    screen,
                    behavioural_root,
                    repo_root,
                    screen_overrides,
                )
                settings = _build_camera_settings(
                    args,
                    defaults,
                    screen_overrides,
                )

                # Save camera-QC outputs separately for each screen.
                camera_qc_output = paths.output_root / "camera_qc"
                camera_qc_output.mkdir(parents=True, exist_ok=True)

                print(f"\n----- {screen} -----")
                print(f"Input analysed-data directory: {paths.output_root}")
                print(f"Camera QC output directory: {camera_qc_output}")
                print(f"Feature for detection: {settings['feature']}")
                print(f"Thresholds: {settings['thresholds']}")

                data_path = paths.output_root / settings["data_filename"]
                meta_path = paths.output_root / settings["meta_filename"]
                feat_path = paths.output_root / settings["feat_filename"]

                missing = [
                    path for path in (data_path, meta_path, feat_path) if not path.exists()
                ]
                if missing:
                    details = "\n".join(f"  - {path}" for path in missing)
                    raise FileNotFoundError(
                        f"Missing camera-QC inputs for {screen}:\n{details}"
                    )

                data = pd.read_pickle(data_path).reset_index(drop=True)
                meta2 = pd.read_csv(meta_path).reset_index(drop=True)
                feat2 = pd.read_csv(feat_path).reset_index(drop=True)

                for threshold in settings["thresholds"]:
                    tag = _threshold_tag(threshold)
                    print(f"\n{screen} | threshold={threshold} ({tag})")

                    faulty = find_faulty_camera_serials(data, settings["feature"], threshold)
                    faulty["camera_serial"] = _as_int_camera_serial(
                        faulty["camera_serial"], column_name="faulty camera_serial"
                    )
                    faulty_csv = camera_qc_output / f"{screen.lower()}_{tag}_faulty_cameras.csv"
                    faulty.to_csv(faulty_csv, index=False)
                    print(f"Faulty cameras found: {len(faulty)}")
                    print(f"Saved faulty camera table: {faulty_csv}")

                    if faulty.empty:
                        print("No faulty cameras at this threshold; skipping clean/problem export.")
                        continue

                    problem_data, clean_data, clean_meta2, clean_feat2 = split_clean_problem_datasets(
                        data,
                        meta2,
                        feat2,
                        faulty["camera_serial"],
                    )

                    problem_data_path = camera_qc_output / f"{screen.lower()}_{tag}_problem_data.pkl"
                    clean_data_path = camera_qc_output / f"{screen.lower()}_{tag}_clean_data.pkl"
                    problem_data.to_pickle(problem_data_path)
                    clean_data.to_pickle(clean_data_path)
                    print(f"Saved problem data: {problem_data_path}")
                    print(f"Saved clean data: {clean_data_path}")
                    print(f"Problem samples: {len(problem_data)} | Clean samples: {len(clean_data)}")

                    if settings["save_clean_meta_feat"]:
                        clean_meta_path = camera_qc_output / f"{screen.lower()}_{tag}_clean_meta2.csv"
                        clean_feat_path = camera_qc_output / f"{screen.lower()}_{tag}_clean_feat2.csv"
                        clean_meta2.to_csv(clean_meta_path, index=False)
                        clean_feat2.to_csv(clean_feat_path, index=False)
                        print(f"Saved clean metadata: {clean_meta_path}")
                        print(f"Saved clean features: {clean_feat_path}")

                    if settings["save_problem_subset_csv"]:
                        subset_cols = [
                            col for col in settings["problem_subset_columns"]
                            if col in problem_data.columns
                        ]
                        if subset_cols:
                            subset_path = camera_qc_output / f"{screen.lower()}_{tag}_problem_subset.csv"
                            problem_data.loc[:, subset_cols].to_csv(subset_path, index=False)
                            print(f"Saved problem subset: {subset_path}")
                        else:
                            print("Problem-subset CSV skipped: no configured columns found in data.")

    print(f"Processing log saved to: {log_path}")


def main():
    args = parse_args()
    repo_root, behavioural_root = resolve_roots(args)
    config_path = resolve_repo_path(args.config, repo_root).resolve()
    config = load_config(config_path)

    if args.command == "process":
        run_process(args, config, behavioural_root, repo_root)
    elif args.command == "merge":
        run_merge(args, config, behavioural_root)
    elif args.command == "camera-qc":
        run_camera_qc(args, config, behavioural_root, repo_root)
    elif args.command == "all":
        run_process(args, config, behavioural_root, repo_root)
        run_merge(args, config, behavioural_root)
    else:
        raise RuntimeError(f"Unsupported command: {args.command}")


if __name__ == "__main__":
    main()
