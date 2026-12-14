"""Bulk-profile processing steps shared by every screen.

A screen is described once, in its `screen_config_<cell line>.yaml` (loaded by `load_config` into a `ScreenConfig`): the cell line, paths
and platemap column names. The plate layout (which columns hold the controls and the compounds) is read from the platemaps
themselves. The notebook `2.bulk_profiles_<cell line>` loads the file and calls the steps below, so a new screen needs a YAML file, not new code:

    annotate_plates(config)             annotate   per plate: platemap and QC flags attached, poor-quality cells dropped
    aggregate_plates(config)            aggregate  per plate: the median of the cells in each well
    count_cells_per_well(config)        counts     whole screen: cells per well (the cell-count covariate)
    pool_plates(config)                 pool       whole screen: all plates in one table, empty wells and bad features dropped
    correct(config, pooled)             correct    whole screen: the control columns aligned and matched, the cell-count and
                                                   position effects subtracted; writes the correction tables
    normalize(config, corrected)        normalize  whole screen: plate scaling on the corrected controls, then the inverse
                                                   normal transform; writes the plate scales
    feature_select(config, normalized)  feature_select  whole screen: feature selection; writes the bulk profiles

The per-plate steps read PLATE_ID (process one plate per run, which keeps memory down) and OVERWRITE from the environment.
"""

import csv
import gc
import json
import os
import pathlib
import time
from dataclasses import dataclass, fields
from datetime import datetime, timezone

import numpy as np
import pandas as pd
import pyarrow.parquet as pq
import yaml
from pycytominer import aggregate, annotate
from pycytominer.cyto_utils import output
from pycytominer.cyto_utils.features import infer_cp_features

from . import bulk_utils

PLATE_COLUMN = "Metadata_Plate"
WELL_COLUMN = "Metadata_Well"
PLATE_METADATA_PREFIX = "Metadata_"


@dataclass(frozen=True)
class ScreenConfig:
    """Everything that differs between screens, read from the screen's `screen_config_<cell line>.yaml` (see `load_config`).

    Every field is required: the YAML file is the one place a screen is described. Relative paths are relative to the
    screen's `3.process_features` folder, where the notebook runs.
    """

    # the screen
    cell_line: str                        # e.g. "CHP-134"
    screen_name: str                      # e.g. "CHP-134_repo1_screen"; prefixes every saved table
    # inputs
    raw_profile_dirs: tuple               # folders that may hold one profile per plate before QC; the first that exists is used
    raw_profile_suffix: str               # what follows the plate id in those file names: "_converted.parquet" or ".parquet"
    platemap_dir: pathlib.Path            # holds the barcode-to-platemap file and the platemap files
    barcode_platemap_file: str            # one row per plate: its barcode and the name of its platemap file
    platemap_columns: tuple               # the barcode_platemap_file columns: (plate barcode, platemap file name)
    platemap_rename: dict                 # renames applied to every platemap before annotation
    annotate_join_on: tuple               # (platemap column, profile column) joined by pycytominer.annotate
    nuclei_location_columns: tuple        # the two nuclei-centre columns as they are named in this screen's annotated profiles
    # outputs of the per-plate steps, and the file patterns the whole-screen steps read them back with
    qc_dir: pathlib.Path                  # read: the per-cell QC flags of 1.single_cell_qc
    annotated_dir: pathlib.Path           # written by annotate
    bulk_dir: pathlib.Path                # per-plate aggregates (written by aggregate) and every whole-screen output: counts, bulk profiles, correction tables
    single_cell_dir: pathlib.Path         # every single-cell output (see single_cell_pipeline)
    annotated_glob: str
    per_plate_glob: str                   # the per-plate aggregates that pool reads
    # the numerical settings of `correct` and `feature_select` (see PARAMETERS)
    parameters: dict
    # the cut-offs of the single-cell feature selection, independent of the bulk ones (see SINGLE_CELL_PARAMETERS)
    single_cell_parameters: dict

    @property
    def raw_profile_dir(self) -> pathlib.Path:
        """The first of `raw_profile_dirs` that exists (else the first, so the error names a real candidate)."""
        candidates = [pathlib.Path(d).expanduser() for d in self.raw_profile_dirs]
        return next((d for d in candidates if d.exists()), candidates[0])


# the keys of `parameters`, and what each one sets
PARAMETERS = {
    "min_abs_coef_var": "correct: a feature must have |MAD / median| above this in the controls of every plate",
    "cell_count_quantiles": "correct: [low, high] quantiles each plate's log cell counts are clipped to",
    "n_backfit_iterations": "correct: median backfitting iterations for the row and column levels of the position map",
    "n_bootstrap": "correct: bootstrap resamples for the standard error of each layout's amplitude",
    "freq_cut": "feature_select: pycytominer frequency_threshold",
    "unique_cut": "feature_select: pycytominer frequency_threshold",
    "correlation_threshold": "feature_select: pycytominer correlation_threshold",
}

# the keys of `single_cell_parameters`
SINGLE_CELL_PARAMETERS = {
    "freq_cut": "pycytominer frequency_threshold",
    "unique_cut": "pycytominer frequency_threshold",
    "min_variance": "pycytominer variance_threshold",
    "correlation_threshold": "pycytominer correlation_threshold",
}

_PATH_FIELDS = ("platemap_dir", "qc_dir", "annotated_dir", "bulk_dir", "single_cell_dir")
_TUPLE_FIELDS = ("raw_profile_dirs", "platemap_columns", "annotate_join_on", "nuclei_location_columns")


def config_from_dict(raw: dict) -> ScreenConfig:
    """Check a screen's configuration (every field present, none unknown) and build the `ScreenConfig`."""
    names = [f.name for f in fields(ScreenConfig)]
    missing, unknown = [n for n in names if n not in raw], [k for k in raw if k not in names]
    if missing or unknown:
        raise ValueError(f"screen configuration: missing keys {missing}, unknown keys {unknown}")
    values = dict(raw)
    for name in _PATH_FIELDS:
        values[name] = pathlib.Path(values[name])
    for name in _TUPLE_FIELDS:
        values[name] = tuple(values[name])
    values["raw_profile_dirs"] = tuple(pathlib.Path(d) for d in values["raw_profile_dirs"])
    if not values["raw_profile_dirs"]:
        raise ValueError("screen configuration: raw_profile_dirs is empty")
    for name, allowed in (("parameters", set(PARAMETERS)), ("single_cell_parameters", set(SINGLE_CELL_PARAMETERS))):
        given = set(values[name] or {})
        if given != allowed:
            raise ValueError(f"screen configuration: {name}: missing keys {sorted(allowed - given)}, unknown keys {sorted(given - allowed)}")
    return ScreenConfig(**values)


def load_config(path: str | pathlib.Path) -> ScreenConfig:
    """Read a screen's `screen_config_<cell line>.yaml`."""
    return config_from_dict(yaml.safe_load(pathlib.Path(path).read_text()))


def plate_names(config: ScreenConfig) -> list[str]:
    """The screen's plates, from the file names in the raw profile folder."""
    if not config.raw_profile_dir.exists():
        raise FileNotFoundError(f"None of the raw profile folders exists: {[str(d) for d in config.raw_profile_dirs]}")
    suffix = config.raw_profile_suffix
    return sorted(f.name.removesuffix(suffix) for f in config.raw_profile_dir.glob(f"*{suffix}"))


def _plates_to_run(config: ScreenConfig) -> tuple[list[str], bool]:
    """All plates, or only $PLATE_ID; and whether $OVERWRITE is set (1/true/yes)."""
    plates = plate_names(config)
    only = os.environ.get("PLATE_ID")
    if only:
        if only not in plates:
            raise ValueError(f"Unknown plate_id in PLATE_ID env var: {only}")
        plates = [only]
    overwrite = os.environ.get("OVERWRITE", "").strip().lower() in ("1", "true", "yes")
    return plates, overwrite


def _log_timing(path: pathlib.Path, header: list[str], row: list[str]) -> None:
    """Append one row to a per-step timing log so per-plate performance can be compared across runs."""
    write_header = not path.exists()
    with open(path, "a", newline="") as f:
        writer = csv.writer(f)
        if write_header:
            writer.writerow(header)
        writer.writerow(row)


def _platemap_path(config: ScreenConfig, barcode_platemap: pd.DataFrame, plate_id: str):
    plate_col, file_col = config.platemap_columns
    rows = barcode_platemap.loc[barcode_platemap[plate_col] == plate_id, file_col]
    return pathlib.Path(config.platemap_dir) / rows.values[0] if len(rows) else None


def _with_location_columns(df: pd.DataFrame, names: tuple) -> pd.DataFrame:
    """Give the nuclei-centre columns this screen's naming: a few plates' conversion added (or lacks) a ``Metadata_`` prefix."""
    rename = {}
    for name in names:
        other = name[len(PLATE_METADATA_PREFIX):] if name.startswith(PLATE_METADATA_PREFIX) else PLATE_METADATA_PREFIX + name
        if name not in df.columns and other in df.columns:
            rename[other] = name
    return df.rename(columns=rename)


# ---- per plate: annotate ----
def annotate_plate(config: ScreenConfig, plate_id: str, barcode_platemap: pd.DataFrame, overwrite: bool = False) -> float | None:
    """Attach the platemap, drop the poor-quality segmentations (the QC flags) and write one annotated profile for the plate.

    Poor-quality cells are dropped before annotating, which keeps the memory use down (a plate's raw profile is tens of GB).
    Returns the seconds taken, or None if the plate was skipped.
    """
    qc_path = config.qc_dir / f"{plate_id}_qc_annotations.parquet"
    if not qc_path.exists():
        print(f"Skipping {plate_id}: no QC annotations yet (run 1.single_cell_qc.ipynb for this plate first)")
        return None
    platemap_path = _platemap_path(config, barcode_platemap, plate_id)
    if platemap_path is None:
        print(f"Skipping {plate_id}: no platemap found in the barcode-to-platemap file")
        return None
    output_file = config.annotated_dir / f"{plate_id}_annotated.parquet"
    if output_file.exists() and not overwrite:
        print(f"Skipping {plate_id}: already annotated (found {output_file})")
        return None

    print(f"Annotating {plate_id}")
    start = time.time()
    profile = pd.read_parquet(config.raw_profile_dir / f"{plate_id}{config.raw_profile_suffix}")
    qc = pd.read_parquet(qc_path)
    platemap = pd.read_csv(platemap_path).rename(columns=config.platemap_rename)
    profile = _with_location_columns(profile, config.nuclei_location_columns)
    qc = _with_location_columns(qc, config.nuclei_location_columns)

    # the QC file's flag columns mark poor-quality segmentations; a cell is joined to its flags by well, site and nucleus centre
    cqc_cols = [c for c in qc.columns if c.startswith("Metadata_cqc_")]
    join_keys = ["Image_Metadata_Well", "Image_Metadata_Site", *config.nuclei_location_columns]
    assert not qc.duplicated(subset=join_keys).any(), f"{plate_id}: QC file has duplicate rows for the same cell"
    assert not profile.duplicated(subset=join_keys).any(), f"{plate_id}: profile file has duplicate rows for the same cell"
    flags = profile[join_keys].merge(qc[join_keys + cqc_cols], on=join_keys, how="left")
    assert flags[cqc_cols].isna().sum().sum() == 0, f"{plate_id}: some cells have no matching QC annotation"
    poor = flags[cqc_cols].any(axis=1)
    print(f"  Dropping {poor.sum()} / {len(profile)} poor-quality segmentations")
    profile = profile.loc[~poor].reset_index(drop=True)
    del qc, flags, poor

    annotated = annotate(profiles=profile, platemap=platemap, join_on=list(config.annotate_join_on))
    annotated.rename(columns={"Image_Metadata_Site": "Metadata_Site"}, inplace=True)   # pycytominer's own name for the site column
    assert "Metadata_Site" in annotated.columns, f"{plate_id}: Metadata_Site column missing after rename()"
    config.annotated_dir.mkdir(parents=True, exist_ok=True)
    output(df=annotated, output_filename=str(output_file), output_type="parquet")
    seconds = time.time() - start
    del profile, platemap, annotated
    gc.collect()
    print(f"Annotation completed for {plate_id}! (annotate={seconds:.1f}s)")
    return seconds


def annotate_plates(config: ScreenConfig) -> None:
    """annotate: annotate every plate (or only $PLATE_ID), one after the other."""
    plates, overwrite = _plates_to_run(config)
    barcode_platemap = pd.read_csv(pathlib.Path(config.platemap_dir) / config.barcode_platemap_file)
    barcode_platemap[config.platemap_columns[0]] = barcode_platemap[config.platemap_columns[0]].str.replace(" ", "_", regex=False)
    config.annotated_dir.mkdir(parents=True, exist_ok=True)
    for plate_id in plates:
        seconds = annotate_plate(config, plate_id, barcode_platemap, overwrite)
        if seconds is not None:
            _log_timing(config.annotated_dir / "timing_log.csv", ["plate_id", "annotate_seconds", "timestamp"],
                        [plate_id, f"{seconds:.1f}", datetime.now(timezone.utc).isoformat(timespec="seconds")])


# ---- per plate: aggregate ----
def aggregate_plate(config: ScreenConfig, plate_id: str, overwrite: bool = False) -> float | None:
    """The median of the plate's cells in every well, with the platemap metadata that is constant within a well kept."""
    annotated_path = config.annotated_dir / f"{plate_id}_annotated.parquet"
    if not annotated_path.exists():
        print(f"Skipping {plate_id}: not yet annotated (run the annotate step of the 2.bulk_profiles notebook for this plate first)")
        return None
    output_file = config.bulk_dir / f"{plate_id}_bulk_aggregated.parquet"
    if output_file.exists() and not overwrite:
        print(f"Skipping {plate_id}: already processed (found {output_file})")
        return None

    print(f"Now performing pycytominer pipeline for {plate_id}")
    start = time.time()
    annotated = pd.read_parquet(annotated_path)
    # aggregate() keeps only the `strata` columns and the aggregated features. The platemap-derived metadata columns that are
    # constant within a well are put in `strata` so they survive; the raw profile's parquet schema (names only, no data)
    # tells which Metadata_ columns were added by the platemap join.
    per_cell_cols = set(pq.ParquetFile(config.raw_profile_dir / f"{plate_id}{config.raw_profile_suffix}").schema_arrow.names)
    candidates = [c for c in annotated.columns
                  if c.startswith(PLATE_METADATA_PREFIX) and c not in (PLATE_COLUMN, WELL_COLUMN) and c not in per_cell_cols]
    strata = [PLATE_COLUMN, WELL_COLUMN] + [c for c in candidates
                                             if annotated.groupby(WELL_COLUMN)[c].nunique(dropna=False).le(1).all()]
    aggregated = aggregate(population_df=annotated, operation="median", strata=strata)
    config.bulk_dir.mkdir(parents=True, exist_ok=True)
    output(df=aggregated, output_filename=str(output_file), output_type="parquet")
    seconds = time.time() - start
    del annotated, aggregated
    gc.collect()
    print(f"Bulk aggregation completed for {plate_id}! (aggregate={seconds:.1f}s)")
    return seconds


def aggregate_plates(config: ScreenConfig) -> None:
    """aggregate: aggregate every plate (or only $PLATE_ID)."""
    plates, overwrite = _plates_to_run(config)
    config.bulk_dir.mkdir(parents=True, exist_ok=True)
    for plate_id in plates:
        seconds = aggregate_plate(config, plate_id, overwrite)
        if seconds is not None:
            _log_timing(config.bulk_dir / "timing_log.csv", ["plate_id", "aggregate_seconds", "timestamp"],
                        [plate_id, f"{seconds:.1f}", datetime.now(timezone.utc).isoformat(timespec="seconds")])


# ---- whole screen: counts ----
def count_cells_per_well(config: ScreenConfig) -> pathlib.Path:
    """Count the quality-controlled cells of every well from the annotated profiles (only the plate and well columns are read).

    Every plate with an annotated profile is recounted, so the counts always match the current cells. Counts already in the
    output are kept only for plates without an annotated profile here ($OVERWRITE=1 drops those too).
    Reads the annotated profiles from `annotated_dir` and writes the counts to `bulk_dir`.
    """
    annotated_dir = config.annotated_dir
    output_file = config.bulk_dir / f"{config.screen_name}_well_cell_counts.csv"
    overwrite = os.environ.get("OVERWRITE", "").strip().lower() in ("1", "true", "yes")
    files = sorted(annotated_dir.glob(config.annotated_glob))
    if not files:
        raise FileNotFoundError(f"no annotated profiles matching {config.annotated_glob} in {annotated_dir}")
    print(f"{len(files)} annotated profiles in {annotated_dir}")

    columns = [PLATE_COLUMN, WELL_COLUMN, "n_cells"]
    existing = pd.read_csv(output_file) if output_file.exists() and not overwrite else pd.DataFrame(columns=columns)
    parts, counted = [], set()
    for f in files:
        t0 = time.time()
        table = pq.read_table(f, columns=[PLATE_COLUMN, WELL_COLUMN]).to_pandas()
        plate = str(table[PLATE_COLUMN].iloc[0])
        counts = table.groupby([PLATE_COLUMN, WELL_COLUMN]).size().rename("n_cells").reset_index()
        parts.append(counts)
        counted.add(plate.replace(" ", "_"))
        print(f"{plate}: {int(counts['n_cells'].sum()):,} cells, {len(counts)} wells ({time.time() - t0:.0f}s)")

    kept = existing[~_plate_key(existing[PLATE_COLUMN]).isin(counted)]
    if len(kept):
        print(f"kept the earlier counts of {kept[PLATE_COLUMN].nunique()} plates without an annotated profile here")
        parts.insert(0, kept)
    out = pd.concat(parts, ignore_index=True).drop_duplicates([PLATE_COLUMN, WELL_COLUMN])
    output_file.parent.mkdir(parents=True, exist_ok=True)
    out.to_csv(output_file, index=False)
    print(f"saved {output_file}: {out[PLATE_COLUMN].nunique()} plates, {len(out)} wells")
    return output_file


# ---- whole screen: pool, correct, normalize, feature_select ----
# The four steps hand the data to each other in memory: the saved correction tables are float32, so reading them back
# would change the numbers slightly. `run_pooled_bulk_processing` runs all four.
WHOLE_SCREEN_STEPS = "pool,correct,normalize,feature_select"


@dataclass
class PooledProfiles:
    """What `pool_plates` returns: one row per well of every plate, before any correction."""

    profiles: pd.DataFrame            # metadata and feature columns
    features: list                    # the features that are finite in every well
    original: np.ndarray              # their values as aggregated (wells x features), for the per-well shift
    layout: np.ndarray                # the plate layout of every well
    layout_by_plate: pd.Series
    design: bulk_utils.PlateDesign    # control, interior and outer columns, read from the platemaps


@dataclass
class CorrectedProfiles:
    """What `correct` returns: the wells in original units after the corrections, and the provisional scale they were estimated on."""

    profiles: pd.DataFrame            # metadata and the variant features
    features: list                    # the variant features (every feature that varies in the controls of every plate)
    matched: np.ndarray               # values after the control columns were aligned and matched (steps 3-4): the base set
    corrected: np.ndarray             # values after the cell-count and position effects were subtracted (step 8)
    provisional: np.ndarray           # `matched` on the provisional plate scale
    provisional_scale: pd.DataFrame
    layout_by_plate: pd.Series


@dataclass
class NormalizedProfiles:
    """What `normalize` returns: both profile sets after plate scaling and the inverse normal transform, with all variant features."""

    corrected: pd.DataFrame           # the main set
    base: pd.DataFrame                # the set without the cell-count and position effects subtracted (no steps 7-8)
    features: list                    # the variant features
    layout_by_plate: pd.Series


def _report(step: str, profiles: pd.DataFrame, features: list) -> None:
    n_controls = int(bulk_utils.control_mask(profiles, bulk_utils.NEGATIVE_CONTROL_QUERY).sum())
    print(f"{step}: {len(profiles)} wells ({n_controls} controls) on {profiles[PLATE_COLUMN].nunique()} plates, {len(features)} features")


def _with_values(frame: pd.DataFrame, features: list, values: np.ndarray) -> pd.DataFrame:
    """The frame's metadata columns plus ``values`` (n wells x n features) as the feature columns."""
    meta = [c for c in frame.columns if c not in set(infer_cp_features(frame))]
    return pd.concat([frame[meta].reset_index(drop=True), pd.DataFrame(values, columns=features)], axis=1)


def _plate_key(plates: pd.Series) -> pd.Series:
    """Plate names with spaces replaced by underscores (the pooled table does the same to the per-plate files' names)."""
    return plates.astype(str).str.replace(" ", "_")


def pool_plates(config: ScreenConfig) -> PooledProfiles:
    """Step 1-2: pool the per-plate aggregates, drop empty wells and the features that are missing or infinite anywhere.

    Reads the per-plate aggregates from `bulk_dir`. Stops if a plate listed in the screen's barcode-to-platemap file has no
    per-plate file, unless `ALLOW_PARTIAL` is set. The plate design (which columns hold the controls and the compounds) is
    read from the platemaps.
    """
    platemap_dir = pathlib.Path(config.platemap_dir)
    barcode_platemap_file = platemap_dir / config.barcode_platemap_file
    aggregate_dir = config.bulk_dir
    plate_files = sorted(aggregate_dir.glob(config.per_plate_glob))
    if not plate_files:
        raise FileNotFoundError(f"no per-plate profile files matching {config.per_plate_glob} in {aggregate_dir}")
    print(f"{config.cell_line}: reading {len(plate_files)} per-plate profiles from {plate_files[0].parent}")

    layout_by_plate = bulk_utils.layouts_from_platemaps(barcode_platemap_file, platemap_dir)
    design = bulk_utils.design_from_platemaps(barcode_platemap_file, platemap_dir)
    print(f"plate design from the platemaps: {design}")
    pooled = bulk_utils.pool_plate_profiles(plate_files, PLATE_COLUMN)
    # every plate the platemap file lists must be here (ALLOW_PARTIAL=1 overrides, for a deliberate run on some plates)
    bulk_utils.check_plate_set(pooled[PLATE_COLUMN].unique(), layout_by_plate.index, allow_partial=bool(os.environ.get("ALLOW_PARTIAL")))
    pooled, n_empty = bulk_utils.drop_wells(pooled, bulk_utils.EMPTY_WELL_QUERY)
    print(f"dropped {n_empty} empty wells (no compound, no solvent)")
    assert not pooled.duplicated([PLATE_COLUMN, WELL_COLUMN]).any(), "a plate/well appears more than once"
    features = infer_cp_features(pooled)
    _report("1 pooled", pooled, features)

    missing_plates = sorted(set(pooled[PLATE_COLUMN]) - set(layout_by_plate.index))
    assert not missing_plates, f"plates without a platemap file in {barcode_platemap_file}: {missing_plates}"
    layout = pooled[PLATE_COLUMN].map(layout_by_plate).to_numpy()
    print(f"{pd.Series(layout).nunique()} layouts; plates per layout: {sorted(layout_by_plate.value_counts().tolist(), reverse=True)}")

    pooled, features, nonfinite = bulk_utils.drop_nonfinite_features(pooled, features)
    print(f"dropped {len(nonfinite)} features with NaN/inf values; examples: {nonfinite[:5]}")
    _report("2 finite features", pooled, features)
    original = pooled[features].to_numpy(dtype=float).copy()   # values before any correction (for the per-well shift)
    return PooledProfiles(pooled, features, original, layout, layout_by_plate, design)


def correct(config: ScreenConfig, pooled: PooledProfiles | None) -> CorrectedProfiles:
    """Steps 3-8: line up and match the control columns, keep the variant features, and subtract the cell-count and position effects.

    Writes the per-well shift (steps 3-4) and effects (step 8) and the layout amplitudes to the output folder (the
    correction tables that the single-cell steps apply to every cell). Reads the cell counts from there too.
    """
    if pooled is None:
        raise ValueError(f"`correct` needs the result of `pool_plates`: run the pool step in the same process (STEPS={WHOLE_SCREEN_STEPS})")
    out_dir = config.bulk_dir
    out_dir.mkdir(parents=True, exist_ok=True)
    screen_name, design = config.screen_name, pooled.design
    query = bulk_utils.NEGATIVE_CONTROL_QUERY
    profiles, features, original, layout = pooled.profiles, list(pooled.features), pooled.original, pooled.layout

    # steps 3-4: line up the control columns (E3a), then match them to the interior compound wells (E3)
    profiles = bulk_utils.align_control_columns(profiles, features, query, PLATE_COLUMN, WELL_COLUMN, columns=design.control_columns)
    _report("3 control columns aligned", profiles, features)
    profiles = bulk_utils.match_outer_columns(profiles, features, PLATE_COLUMN, WELL_COLUMN, layout=layout,
                                              interior_columns=design.interior_columns, outer_columns=design.outer_columns)
    shift = profiles[features].to_numpy(dtype=float) - original   # what steps 3-4 added to each well's median
    _report("4 matched to interior", profiles, features)
    print(f"wells changed by steps 3-4: {int((np.abs(shift).sum(axis=1) > 0).sum())}")

    # step 5: variant filter
    is_control = bulk_utils.control_mask(profiles, query)
    stats = bulk_utils.plate_control_stats(profiles, features, is_control, PLATE_COLUMN)
    features_kept, features_dropped = bulk_utils.variant_features(stats, config.parameters["min_abs_coef_var"])
    print(f"dropped {len(features_dropped)} of {len(features)} features that do not vary in the DMSO wells of every plate")
    keep = [features.index(f) for f in features_kept]
    profiles = profiles.drop(columns=features_dropped)
    shift = shift[:, keep]
    features = features_kept
    _report("5 variant features", profiles, features)

    # step 6: provisional scaling (to estimate the effects on a common scale)
    matched = profiles[features].to_numpy(dtype=float)
    provisional_scale = bulk_utils.plate_scale(profiles, features, query, PLATE_COLUMN)
    provisional = bulk_utils.apply_plate_scale(matched, profiles[PLATE_COLUMN].to_numpy(), provisional_scale, features, PLATE_COLUMN)
    assert np.isfinite(provisional).all(), "non-finite values after provisional scaling"

    # step 7: the cell-count effect and the position map (one amplitude per layout)
    counts = pd.read_csv(out_dir / f"{screen_name}_well_cell_counts.csv")   # from the counts step
    counts[PLATE_COLUMN] = _plate_key(counts[PLATE_COLUMN])
    counts = counts.drop_duplicates([PLATE_COLUMN, WELL_COLUMN]).set_index([PLATE_COLUMN, WELL_COLUMN])["n_cells"]
    idx = pd.MultiIndex.from_arrays([_plate_key(profiles[PLATE_COLUMN]), profiles[WELL_COLUMN]])
    n_cells = counts.reindex(idx).to_numpy(dtype=float)
    print(f"wells with a cell count: {int(np.isfinite(n_cells).sum())} of {len(n_cells)}")
    assert np.isfinite(n_cells).mean() > 0.99, "cell counts missing for more than 1% of wells"
    log_n = np.log(np.where(n_cells > 0, n_cells, np.nan))
    density, position, layout_labels, amplitudes = bulk_utils.estimate_effects(
        _with_values(profiles, features, provisional), features, log_n, query, PLATE_COLUMN, WELL_COLUMN, layout=layout,
        compound_columns=(min(design.interior_columns), max(design.interior_columns)), control_columns=design.control_columns,
        n_rows=design.n_rows, winsor=tuple(config.parameters["cell_count_quantiles"]),
        n_backfit_iter=config.parameters["n_backfit_iterations"], n_boot=config.parameters["n_bootstrap"],
    )
    print(amplitudes.round(3).to_string(index=False))
    print(f"layouts: {layout_labels.nunique()}; wells with a density effect: {int((np.abs(density).sum(axis=1) > 0).sum())}; "
          f"with a position effect: {int((np.abs(position).sum(axis=1) > 0).sum())}")

    # step 8: subtract the effects, in original units
    scale_rows = (provisional_scale[provisional_scale["statistic"] == "scale"].set_index(PLATE_COLUMN)[features]
                  .reindex(profiles[PLATE_COLUMN].to_numpy()).to_numpy())
    effects = (density + position) * scale_rows
    corrected = matched - effects
    print(f"median |effect| / plate scale: {np.median(np.abs(density + position)):.4f}")

    # the per-well shifts and effects, so the same constants can be applied to every cell
    keys = profiles[[PLATE_COLUMN, WELL_COLUMN]].reset_index(drop=True)
    pd.concat([keys, pd.DataFrame(shift.astype(np.float32), columns=features)], axis=1).to_parquet(
        out_dir / f"{screen_name}_correction_well_shift.parquet", index=False)
    pd.concat([keys, pd.DataFrame(effects.astype(np.float32), columns=features)], axis=1).to_parquet(
        out_dir / f"{screen_name}_correction_well_effects.parquet", index=False)
    amplitudes.to_csv(out_dir / f"{screen_name}_correction_layout_amplitudes.csv", index=False)
    print(f"saved the correction tables (shift, effects, amplitudes) to {out_dir}")
    return CorrectedProfiles(profiles, features, matched, corrected, provisional, provisional_scale, pooled.layout_by_plate)


def normalize(config: ScreenConfig, corrected: CorrectedProfiles | None) -> NormalizedProfiles:
    """Steps 9-10: normalize each plate on its corrected controls, then rank-transform every feature over the whole screen.

    Two profile sets are made: the corrected set (the main output) and a base set that skips the cell-count and position
    effects. Writes the per-plate centre and scale of both (the constants for single cells). No feature is removed here.
    """
    if corrected is None:
        raise ValueError(f"`normalize` needs the result of `correct`: run the correct step in the same process (STEPS={WHOLE_SCREEN_STEPS})")
    out_dir = config.bulk_dir
    out_dir.mkdir(parents=True, exist_ok=True)
    profiles, features = corrected.profiles, corrected.features

    # step 9: normalize each plate on its (corrected) DMSO wells
    final_scale = bulk_utils.plate_scale(_with_values(profiles, features, corrected.corrected), features,
                                         bulk_utils.NEGATIVE_CONTROL_QUERY, PLATE_COLUMN)
    plates = profiles[PLATE_COLUMN].to_numpy()
    normalized = bulk_utils.apply_plate_scale(corrected.corrected, plates, final_scale, features, PLATE_COLUMN)
    assert np.isfinite(normalized).all(), "non-finite values after normalization"
    final_scale.to_parquet(out_dir / f"{config.screen_name}_correction_plate_scale_corrected.parquet", index=False)
    corrected.provisional_scale.to_parquet(out_dir / f"{config.screen_name}_correction_plate_scale_base.parquet", index=False)
    print(f"saved the plate scales to {out_dir}")

    # step 10: inverse normal transform (the base set is the matched values on the provisional scale)
    transformed = bulk_utils.inverse_normal_transform(_with_values(profiles, features, normalized), features)
    base_transformed = bulk_utils.inverse_normal_transform(_with_values(profiles, features, corrected.provisional), features)
    _report("10 inverse normal", transformed, features)
    return NormalizedProfiles(transformed, base_transformed, features, corrected.layout_by_plate)


def feature_select(config: ScreenConfig, normalized: NormalizedProfiles | None) -> None:
    """Step 11: select features over the whole screen, separately for the corrected and base sets, and write the bulk profiles.

    The feature lists, the plate layouts and the control query are written beside them.
    """
    if normalized is None:
        raise ValueError(f"`feature_select` needs the result of `normalize`: run the normalize step in the same process (STEPS={WHOLE_SCREEN_STEPS})")
    out_dir, screen_name = config.bulk_dir, config.screen_name
    out_dir.mkdir(parents=True, exist_ok=True)
    cutoffs = {name: config.parameters[name] for name in ("correlation_threshold", "freq_cut", "unique_cut")}
    selected_features = {}
    for name, profiles in (("corrected", normalized.corrected), ("base", normalized.base)):
        selected = bulk_utils.select_features(profiles, normalized.features, **cutoffs)
        selected_features[name] = infer_cp_features(selected)
        _report(f"11 feature selected ({name})", selected, selected_features[name])
        output_file = out_dir / f"{screen_name}_pooled_bulk_{name}_feature_selected.parquet"
        selected.to_parquet(output_file, index=False)
        print(f"saved {output_file}")
    (out_dir / f"{screen_name}_correction_features.json").write_text(json.dumps({
        "variant_features": normalized.features,
        "selected_bulk_corrected": selected_features["corrected"],
        "selected_bulk_base": selected_features["base"],
        "plate_layout": normalized.layout_by_plate.to_dict(),
        "control_query": bulk_utils.NEGATIVE_CONTROL_QUERY,
    }, indent=1))
    print(f"saved the feature lists to {out_dir}")


def run_pooled_bulk_processing(config: ScreenConfig) -> None:
    """Run the four whole-screen steps in one go: `pool_plates`, `correct`, `normalize` and `feature_select`."""
    feature_select(config, normalize(config, correct(config, pool_plates(config))))
