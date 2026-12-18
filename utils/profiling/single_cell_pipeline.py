"""Single-cell processing steps shared by every screen.

They run after the bulk steps (see bulk_pipeline) and apply the same corrections and plate normalization to every
quality-controlled cell. The notebook `3.single_cell_profiles_<cell line>` loads the screen's configuration and calls:

    summarize_cells(config, operations)  per plate: run the operations on every cell, keep only summary statistics of them
    feature_select(config)               whole screen: select features from all plates' statistics
    write_cells(config, operations)      per plate: run the operations on every cell again, write the selected features

The operations are `correct_cells` and then `normalize_cells` (see single_cell_utils); the notebook lists them.

The cells are processed twice because features are selected over every cell of the screen, which needs all plates first.
Keeping statistics in between avoids storing every cell with every feature.

The per-plate steps read PLATE_ID (process one plate per run), OVERWRITE and SCRATCH_DIR from the environment.
VARIANT is "corrected" (default) or "base" (without the cell-count and position effects removed).
"""

import gc
import json
import os
import pathlib
import pickle
import time
from datetime import datetime, timezone

import pyarrow.parquet as pq

from . import single_cell_utils
from .bulk_pipeline import ScreenConfig, _log_timing


def _variant() -> str:
    variant = os.environ.get("VARIANT", "corrected")
    if variant not in ("corrected", "base"):
        raise ValueError(f"VARIANT must be corrected or base, got {variant}")
    return variant


def _selected_features_file(config: ScreenConfig, variant: str) -> pathlib.Path:
    return config.bulk_dir / f"{config.screen_name}_sc_selected_features_{variant}.json"


def _screen_plates(tables: dict) -> list[str]:
    """The plates in the correction tables."""
    return sorted(tables["offsets"].index.get_level_values(0).unique())


def _run_per_plate(config: ScreenConfig, step: str, variant: str, tables: dict, features: list, operations: list,
                   suffix: str, process, is_current=None) -> None:
    """Call ``process(annotated file, output file) -> number of cells`` for every plate (or only $PLATE_ID) without output yet.

    A plate's existing output is reused unless $OVERWRITE is set. If ``is_current(output file)`` says it was made with other
    settings, the step stops for that plate instead of reusing it.
    """
    plates = _screen_plates(tables)
    only = os.environ.get("PLATE_ID", "").replace(" ", "_")
    if only:
        if only not in plates:   # e.g. a plate that a run with ALLOW_PARTIAL=1 left out of the bulk profiles
            print(f"Skipping {only}: it is not in the correction tables of {config.screen_name}")
        plates = [only] if only in plates else []
    overwrite = os.environ.get("OVERWRITE", "").strip().lower() in ("1", "true", "yes")
    config.single_cell_dir.mkdir(parents=True, exist_ok=True)
    done = ", ".join(operation.__name__ for operation in operations)
    print(f"{step}: {variant} set, {len(plates)} plates, {len(features)} features; on every cell: {done}")
    for plate in plates:
        output_path = config.single_cell_dir / f"{plate}_sc_{variant}_{suffix}"
        if output_path.exists() and not overwrite:
            if is_current is not None and not is_current(output_path):
                raise ValueError(f"{output_path} was made with other settings (e.g. another feature selection); "
                                 f"rerun {step} with OVERWRITE=1")
            print(f"Skipping {plate}: already processed (found {output_path})")
            continue
        start = time.time()
        n_cells = process(config.annotated_dir / f"{plate}_annotated.parquet", output_path)
        gc.collect()
        seconds = time.time() - start
        print(f"Done {plate}: {done} on {n_cells:,} cells, saved {output_path.name} ({seconds:.0f}s)")
        _log_timing(config.single_cell_dir / f"timing_log_sc_{variant}_{step}.csv", ["plate_id", "cells", "features", "seconds", "timestamp"],
                    [plate, n_cells, len(features), f"{seconds:.1f}", datetime.now(timezone.utc).isoformat(timespec="seconds")])


def summarize_cells(config: ScreenConfig, operations: list) -> None:
    """Per plate: run ``operations`` on every cell, for all variant features, and save statistics of the cells (no cells)."""
    variant = _variant()
    tables = single_cell_utils.load_tables(config.bulk_dir, config.screen_name, variant)
    features = tables["features"]

    def process(annotated_path, output_path):
        stats = single_cell_utils.summarize_plate(annotated_path, tables, features, operations,
                                                  config.single_cell_parameters["cells_sampled_per_plate"],
                                                  scratch_dir=os.environ.get("SCRATCH_DIR"))
        partial = output_path.with_name(output_path.name + ".partial")
        partial.write_bytes(pickle.dumps(stats))
        partial.replace(output_path)
        return stats["n_cells"]

    _run_per_plate(config, "correct_normalize_summarize", variant, tables, features, operations, "stats.pkl", process)


def feature_select(config: ScreenConfig) -> pathlib.Path:
    """Whole screen: add up the plates' statistics, run pycytominer's filters on them, and save the selected features."""
    variant = _variant()
    tables = single_cell_utils.load_tables(config.bulk_dir, config.screen_name, variant)
    files = {plate: config.single_cell_dir / f"{plate}_sc_{variant}_stats.pkl" for plate in _screen_plates(tables)}
    missing = [plate for plate, f in files.items() if not f.exists()]
    if missing:
        raise FileNotFoundError(f"no statistics for {len(missing)} of {len(files)} plates: {missing[:5]}; run the correct_normalize_summarize step first")
    plates = [pickle.loads(f.read_bytes()) for f in files.values()]
    n_sample = config.single_cell_parameters["cells_sampled_per_plate"]
    other = [plate for plate, stats in zip(files, plates) if stats.get("n_sample") != n_sample]
    if other:
        raise ValueError(f"the statistics of {len(other)} plates were not made with cells_sampled_per_plate = {n_sample}: "
                         f"{other[:5]}; rerun correct_normalize_summarize with OVERWRITE=1")
    stats = single_cell_utils.combine_statistics(plates)
    print(f"{stats['n_cells']:,} cells x {len(stats['features'])} features from {len(files)} plates")
    settings = dict(config.single_cell_parameters)
    result = single_cell_utils.select_features(stats, **{k: v for k, v in settings.items() if k != "cells_sampled_per_plate"})
    print(f"selected {len(result['selected'])} of {len(stats['features'])} features; dropped by step: {result['dropped']}")
    output_file = _selected_features_file(config, variant)
    output_file.write_text(json.dumps({"selected": result["selected"], "dropped_by_step": result["dropped"],
                                       "parameters": settings,
                                       "n_cells": stats["n_cells"], "plates": list(files)}, indent=1))
    print(f"saved {output_file}")
    return output_file


def write_cells(config: ScreenConfig, operations: list) -> None:
    """Per plate: run ``operations`` on every cell and write it with the selected features."""
    variant = _variant()
    selected_file = _selected_features_file(config, variant)
    if not selected_file.exists():
        raise FileNotFoundError(f"{selected_file} not found; run the feature_select step first")
    features = json.loads(selected_file.read_text())["selected"]
    tables = single_cell_utils.load_tables(config.bulk_dir, config.screen_name, variant)

    def process(annotated_path, output_path):
        return single_cell_utils.write_plate(annotated_path, tables, features, operations, output_path,
                                             scratch_dir=os.environ.get("SCRATCH_DIR"))

    def is_current(output_path):
        """Whether an existing file has exactly the selected features."""
        names = pq.read_schema(output_path).names
        return [name for name in names if name.startswith(("Cells_", "Cytoplasm_", "Nuclei_"))] == features

    _run_per_plate(config, "correct_normalize_write", variant, tables, features, operations, "feature_selected.parquet", process,
                   is_current)
