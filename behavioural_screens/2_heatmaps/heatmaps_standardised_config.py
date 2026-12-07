#!/usr/bin/env python3
"""Generate reproducible Tierpsy behavioural-fingerprint heatmaps from TOML."""

from __future__ import annotations

import argparse
from pathlib import Path

try:
    import tomllib  # Python 3.11+
except ModuleNotFoundError:
    try:
        import tomli as tomllib  # Python 3.10 and earlier
    except ModuleNotFoundError as error:
        raise ModuleNotFoundError(
            "TOML support is required. Install it with: pip install tomli"
        ) from error

import pandas as pd
from matplotlib.colors import to_rgba

from heatmaps_helper import cluster_map_leaf


def parse_args():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--behavioural-screens-root", type=Path, required=True)
    parser.add_argument("--config", type=Path, default=Path("heatmaps_config.toml"))
    parser.add_argument("--screens", nargs="+", default=None)
    parser.add_argument("--camera-qc-threshold", default=None)
    parser.add_argument("--output-dir", type=Path, default=None)
    parser.add_argument("--well-code-style", choices=("auto", "raw", "labelled"), default=None)
    parser.add_argument(
        "--profile",
        default=None,
        help="Optional analysis profile from the TOML file, e.g. combined_cry6a.",
    )
    parser.add_argument("--no-all-features", action="store_true")
    return parser.parse_args()


def load_config(path: Path) -> dict:
    if not path.is_file():
        raise FileNotFoundError(f"Configuration file not found: {path}")
    with path.open("rb") as handle:
        return tomllib.load(handle)


def resolve_path(root: Path, value: str | Path) -> Path:
    path = Path(value).expanduser()
    return path if path.is_absolute() else root / path


def rgb(values):
    values = tuple(float(value) for value in values)
    if max(values) > 1:
        values = tuple(value / 255 for value in values)
    return to_rgba(values)


def config_colours(config: dict):
    family_colours = {
        name: rgb(values)
        for name, values in config.get("family_colours", {}).items()
    }
    feature_colours = {
        name: rgb(values)
        for name, values in config.get("feature_colours", {}).items()
    }
    return family_colours, feature_colours


def validate_screens(config: dict, screens: list[str]) -> list[str]:
    available = config.get("screen", {})
    screens = [screen.strip().casefold() for screen in screens]
    unknown = [screen for screen in screens if screen not in available]
    if unknown:
        raise ValueError(f"Screens missing from config: {unknown}")
    if not screens:
        raise ValueError("At least one screen must be selected.")
    return screens


def load_auxiliary(
    root: Path,
    config: dict,
    screens: list[str],
    profile: dict | None = None,
):
    paths_config = config["paths"]
    files_config = config["files"]
    auxiliary_dir = root / paths_config["heatmaps_dir"] / paths_config["auxiliary_dir"]

    def auxiliary_path(filename):
        return auxiliary_dir / filename

    t48_path = auxiliary_path(files_config["tierpsy_48"])
    t256_path = auxiliary_path(files_config["tierpsy_256"])

    profile = profile or {}
    if "well_codes_file" in profile:
        configured_wells = profile["well_codes_file"]
    elif len(screens) == 1:
        configured_wells = config["screen"][screens[0]].get("well_codes_file")
    else:
        configured_wells = None
    wells_filename = configured_wells or config["defaults"]["well_codes_file"]
    well_codes_path = auxiliary_path(wells_filename)

    required = [t48_path, t256_path, well_codes_path]
    n104_filename = files_config.get("n104", "")
    n104_path = auxiliary_path(n104_filename) if n104_filename else None
    if files_config.get("require_n104", False) and n104_path is not None:
        required.append(n104_path)

    missing = [path for path in required if not path.is_file()]
    if missing:
        details = "\n".join(f"  - {path}" for path in missing)
        raise FileNotFoundError(f"Missing heatmap auxiliary files:\n{details}")

    n104 = pd.read_csv(n104_path) if n104_path and n104_path.is_file() else None
    t48 = list(pd.read_csv(t48_path))
    t256 = list(pd.read_csv(t256_path))
    well_codes = pd.read_csv(well_codes_path)
    if "well_code" not in well_codes.columns:
        raise ValueError(f"{well_codes_path} must contain a 'well_code' column.")
    if n104 is not None and "well_code" not in n104.columns:
        raise ValueError(f"{n104_path} must contain a 'well_code' column.")

    print(f"Using well-code file: {well_codes_path}")
    if n104 is not None:
        print(f"Validated n104 file: {n104_path}")
    return t48, t256, well_codes


def load_screen(root: Path, config: dict, screen: str, threshold: str):
    processing_dir = root / config["paths"]["processing_dir"] / screen / "camera_qc"
    files_config = config["files"]
    feat_name = files_config["feat2_pattern"].format(
        screen=screen,
        threshold=threshold,
    )
    meta_name = files_config["meta2_pattern"].format(
        screen=screen,
        threshold=threshold,
    )
    feat_path = processing_dir / feat_name
    meta_path = processing_dir / meta_name
    missing = [path for path in (feat_path, meta_path) if not path.is_file()]
    if missing:
        details = "\n".join(f"  - {path}" for path in missing)
        raise FileNotFoundError(f"Missing processed files for {screen}:\n{details}")

    feat = pd.read_csv(feat_path)
    meta = pd.read_csv(meta_path)
    if len(feat) != len(meta):
        raise ValueError(f"Row counts differ for {screen}: features={len(feat)}, metadata={len(meta)}")
    if "well_code" not in meta.columns:
        raise ValueError(f"Metadata for {screen} does not contain 'well_code'.")
    return meta, feat


def combine_data(root, config, screens, threshold, output_dir, style):
    metas, feats = [], []
    for screen in screens:
        meta, feat = load_screen(root, config, screen, threshold)
        meta, feat = meta.copy(), feat.copy()
        label = config["screen"][screen]["label"]
        screen_style = config["screen"][screen].get("well_code_style", style)
        if style == "auto":
            screen_style = screen_style
        elif style in ("raw", "labelled"):
            screen_style = style
        if screen_style == "labelled":
            meta["well_code"] = meta["well_code"].astype(str) + f"_{label}"
        meta.index = f"{label}_" + meta.index.astype(str)
        feat.index = f"{label}_" + feat.index.astype(str)
        metas.append(meta)
        feats.append(feat)

    meta = pd.concat(metas, axis=0)
    feat = pd.concat(feats, axis=0)
    if not meta.index.equals(feat.index):
        raise ValueError("Combined metadata and feature indices do not match.")
    output_dir.mkdir(parents=True, exist_ok=True)
    tag = "_".join(screens)
    meta.to_csv(output_dir / f"{tag}_meta2_combined.csv", index=False)
    feat.to_csv(output_dir / f"{tag}_feat2_combined.csv", index=False)
    return meta, feat


def select_strains(config, screens, meta, style, profile=None):
    profile = profile or {}
    if "strains" in profile:
        configured = profile["strains"]
    elif len(screens) == 1:
        configured = config["screen"][screens[0]].get("strains", [])
    else:
        configured = []
        for screen in screens:
            configured.extend(config["screen"][screen].get("strains", []))

    if style == "labelled" or (style == "auto" and len(screens) > 1):
        present = set(meta["well_code"].astype(str))
        return [str(code) for code in configured if str(code) in present]

    present = set(pd.to_numeric(meta["well_code"], errors="coerce").dropna())
    return [code for code in configured if code in present]


def filter_data(meta, feat, strains, style):
    if style == "labelled":
        keep = meta["well_code"].astype(str).isin([str(value) for value in strains])
    else:
        keep = pd.to_numeric(meta["well_code"], errors="coerce").isin(strains)
    return meta.loc[keep], feat.loc[meta.index[keep]]


def plot_heatmap(meta, feat, wells, strains, features, output_dir, plot_config, family_colours, feature_colours, labelled):
    missing = [feature for feature in features if feature not in feat.columns]
    if missing:
        raise ValueError(f"Missing {len(missing)} requested features; first few: {missing[:5]}")
    output_dir.mkdir(parents=True, exist_ok=True)
    cluster_map_leaf(
        meta, feat, wells, strains, features, family_colours,
        plot_config["pos_y_dendrogram"], plot_config["pos_cbar"], plot_config["pos_row_colour"], output_dir,
        figure_size=tuple(plot_config["figure_size"]),
        font_scale=plot_config["font_scale"],
        show_xticklabels=labelled,
        keyword_colors=feature_colours,
        keyword_legend_loc="lower left",
        keyword_legend_bbox=(1, 0),
    )


def main():
    args = parse_args()
    root = args.behavioural_screens_root.expanduser().resolve()
    config_path = resolve_path(Path.cwd(), args.config)
    config = load_config(config_path)

    profile = {}
    if args.profile:
        profile = config.get("profiles", {}).get(args.profile)
        if profile is None:
            available = sorted(config.get("profiles", {}))
            raise ValueError(
                f"Unknown profile {args.profile!r}. Available profiles: {available}"
            )

    requested_screens = args.screens or profile.get("screens") or list(config["screen"])
    screens = validate_screens(config, requested_screens)
    threshold = (
        args.camera_qc_threshold
        or profile.get("camera_qc_threshold")
        or config["defaults"]["camera_qc_threshold"]
    )
    configured_style = (
        args.well_code_style
        or profile.get("well_code_style")
        or config["defaults"]["well_code_style"]
    )
    if configured_style == "auto":
        if len(screens) == 1:
            effective_style = config["screen"][screens[0]].get(
                "well_code_style",
                config["defaults"].get("well_code_style", "raw"),
            )
        else:
            effective_style = "labelled"
    else:
        effective_style = configured_style

    output_value = args.output_dir or profile.get("output_dir") or config["paths"]["output_dir"]
    output_dir = resolve_path(root, output_value)
    t48, t256, wells = load_auxiliary(root, config, screens, profile)
    meta, feat = combine_data(root, config, screens, threshold, output_dir, effective_style)
    strains = select_strains(config, screens, meta, effective_style, profile)
    if not strains:
        raise ValueError("None of the configured strains were found in the metadata.")
    # Filtering is profile-specific. Single-screen analyses reproduce the
    # original workflows by clustering only the configured strains. The
    # combined Cry6A profile keeps the complete tables to preserve the legacy
    # combined workflow unless its TOML profile explicitly enables filtering.
    configured_pre_filter = profile.get("pre_filter")
    if configured_pre_filter is None and len(screens) == 1:
        configured_pre_filter = config["screen"][screens[0]].get(
            "pre_filter", False
        )
    pre_filter = bool(configured_pre_filter) if configured_pre_filter is not None else False

    if pre_filter:
        meta, feat = filter_data(meta, feat, strains, effective_style)
        print("Pre-filtered metadata for clustering:")
        print(meta["well_code"].value_counts())
    else:
        print("No pre-filter applied before clustering.")

    family_colours, feature_colours = config_colours(config)
    print(f"Screens: {screens}")
    print(f"Strains: {strains}")
    print(meta["well_code"].value_counts())

    jobs = [("t48", t48), ("t256", t256)]
    if config["defaults"].get("include_all_features", True) and not args.no_all_features:
        jobs.append(("t4548", list(feat.columns)))
    plot_config = config["plots"]
    shared_plot_settings = {
        "pos_y_dendrogram": plot_config["pos_y_dendrogram"],
        "pos_cbar": plot_config["pos_cbar"],
        "pos_row_colour": plot_config["pos_row_colour"],
    }
    tag = "_".join(screens)
    for suffix, features in jobs:
        settings = {**shared_plot_settings, **plot_config[suffix]}
        plot_heatmap(meta, feat, wells, strains, features, output_dir / f"{tag}_{suffix}", settings, family_colours, feature_colours, False)
        plot_heatmap(meta, feat, wells, strains, features, output_dir / f"{tag}_{suffix}_labelled", settings, family_colours, feature_colours, True)


if __name__ == "__main__":
    main()
