"""Correct and normalize single cells, and select features over every cell of a screen.

For a cell in well w of plate p, with value x in the annotated (quality-controlled) profile:

    corrected  = x + shift[p, w] - effects[p, w]          `correct_cells`
    normalized = (corrected - median[p]) / scale[p]       `normalize_cells`

The bulk steps computed these constants (see `load_tables`), and the bulk profiles use the same ones.

A screen has too many cells to load at once, so feature selection works in three parts: `summarize_cells` reduces each
plate to a few statistics, `combine_statistics` adds the plates up, and `select_features` runs pycytominer's filters.
"""
import json
import pathlib
import tempfile

import numpy as np
import pandas as pd
import pyarrow as pa
import pyarrow.parquet as pq
from pycytominer import feature_select
from pycytominer.operations.transform import RobustMAD

from .bulk_utils import PLATE_COLUMN, WELL_COLUMN, plate_key

FEATURES_PER_READ = 50       # features read and processed at a time
CELLS_PER_WRITE = 100_000    # cells written at a time (one parquet row group)


# ---- correct and normalize ----

def load_tables(tables_dir: pathlib.Path, screen_name: str, variant: str = "corrected") -> dict:
    """Read the correction and normalization constants that the bulk steps saved.

    Parameters
    ----------
    tables_dir : pathlib.Path
        The folder with the ``<screen_name>_correction_*`` files (`bulk_dir` in the configuration).
    screen_name : str
        The start of those files' names.
    variant : str
        "corrected" for the main set, "base" to leave the cell-count and position effects in.

    Returns
    -------
    dict
        ``features``: the features that vary in the controls of every plate.
        ``offsets``: the amount to add to a cell's value, one row per (plate, well), one column per feature.
        ``scale``: each plate's DMSO median and scale (1.4826 x MAD), one row per (plate, "median" or "scale").
    """
    start = f"{tables_dir}/{screen_name}_correction"
    well = [PLATE_COLUMN, WELL_COLUMN]
    offsets = pd.read_parquet(f"{start}_well_shift.parquet").set_index(well)
    if variant == "corrected":
        offsets = offsets - pd.read_parquet(f"{start}_well_effects.parquet").set_index(well)
    scale = pd.read_parquet(f"{start}_plate_scale_{variant}.parquet").set_index([PLATE_COLUMN, "statistic"])
    features = json.loads(pathlib.Path(f"{start}_features.json").read_text())["variant_features"]
    return {"features": features, "offsets": offsets, "scale": scale}


def correct_cells(values: pd.DataFrame, constants: dict) -> pd.DataFrame:
    """Add the shift of each cell's well and subtract the well's cell-count and position effects.

    Parameters
    ----------
    values : pd.DataFrame
        Cells x features.
    constants : dict
        ``offsets``: the amount to add (shift - effects), an array of the same shape as ``values``.

    Returns
    -------
    pd.DataFrame
        The corrected values.
    """
    return values + constants["offsets"]


def normalize_cells(values: pd.DataFrame, constants: dict) -> pd.DataFrame:
    """Subtract the plate's DMSO median and divide by the plate's DMSO scale, with pycytominer's ``RobustMAD``.

    ``pycytominer.normalize`` would compute the median and scale from the cells it is given. Here they are the ones of the
    plate's DMSO wells in the bulk profiles, so they are handed to the transform that ``normalize`` uses.

    Parameters
    ----------
    values : pd.DataFrame
        Cells x features, all from one plate.
    constants : dict
        ``median`` and ``scale``: one value per feature.

    Returns
    -------
    pd.DataFrame
        The normalized values.
    """
    transform = RobustMAD()
    transform.median, transform.mad = constants["median"], constants["scale"]
    return transform.transform(values)


def process_plate(annotated_path, tables: dict, features: list, operations: list, matrix_path) -> tuple[np.ndarray, np.ndarray]:
    """Run the operations on every cell of one plate, a few features at a time.

    The largest plate is about 20 GB, so the result is an array stored in a file (a numpy memory map), not in memory.

    Parameters
    ----------
    annotated_path : pathlib.Path
        The plate's annotated single-cell profile.
    tables : dict
        From `load_tables`.
    features : list of str
        The features to process.
    operations : list of functions
        `correct_cells` and `normalize_cells`, in the order to run them.
    matrix_path : pathlib.Path
        Where to store the array.

    Returns
    -------
    matrix : np.ndarray
        Cells x features, float32.
    kept : np.ndarray
        The row numbers of those cells in the annotated profile. Cells in wells without constants (the empty wells that
        the bulk profiles dropped) are left out.
    """
    annotated = pq.ParquetFile(annotated_path)
    cells = annotated.read(columns=[PLATE_COLUMN, WELL_COLUMN]).to_pandas()
    cells[PLATE_COLUMN] = plate_key(cells[PLATE_COLUMN])
    plate = cells[PLATE_COLUMN].iloc[0]

    offsets_row = tables["offsets"].index.get_indexer(pd.MultiIndex.from_frame(cells[[PLATE_COLUMN, WELL_COLUMN]]))   # -1: not there
    kept = np.flatnonzero(offsets_row >= 0)
    offsets = tables["offsets"][features].to_numpy(dtype=np.float32)
    median = tables["scale"].loc[(plate, "median"), features]
    scale = tables["scale"].loc[(plate, "scale"), features]

    matrix = np.memmap(matrix_path, dtype=np.float32, mode="w+", shape=(len(kept), len(features)), order="F")
    for start in range(0, len(features), FEATURES_PER_READ):
        some = slice(start, start + FEATURES_PER_READ)
        names = features[some]
        values = annotated.read(columns=names).select(names).to_pandas().iloc[kept].astype(np.float64)
        constants = {"offsets": offsets[offsets_row[kept], some], "median": median[names], "scale": scale[names]}
        for operation in operations:
            values = operation(values, constants)
        matrix[:, some] = values
    return matrix, kept


def write_plate(annotated_path, tables: dict, features: list, operations: list, output_path: pathlib.Path, scratch_dir=None) -> int:
    """Run the operations on every cell of one plate and write the cells, with their metadata, to a parquet file.

    Parameters
    ----------
    annotated_path, tables, features, operations
        See `process_plate`.
    output_path : pathlib.Path
        The parquet file to write. It gets this name only when it is complete, so an interrupted run leaves no partial
        file that looks finished.
    scratch_dir : path, optional
        Where the temporary array goes (default: the system's temporary folder).

    Returns
    -------
    int
        The number of cells written.
    """
    schema = pq.read_schema(annotated_path)
    metadata_columns = [name for name in schema.names if not name.startswith(("Cells_", "Cytoplasm_", "Nuclei_"))]
    text_columns = [name for name in metadata_columns if pa.types.is_string(schema.field(name).type)]
    partial_path = output_path.with_name(output_path.name + ".partial")

    with tempfile.TemporaryDirectory(dir=scratch_dir) as folder:
        matrix, kept = process_plate(annotated_path, tables, features, operations, pathlib.Path(folder) / "matrix")
        # repeated text (plate, well, compound) is kept as categories, which takes far less memory
        metadata = pq.read_table(annotated_path, columns=metadata_columns, read_dictionary=text_columns).take(kept)
        output_schema = pa.schema([*metadata.schema, *(pa.field(name, pa.float32()) for name in features)])
        with pq.ParquetWriter(partial_path, output_schema) as writer:
            for start in range(0, len(kept), CELLS_PER_WRITE):
                some = slice(start, start + CELLS_PER_WRITE)
                columns = [*metadata.slice(start, CELLS_PER_WRITE).columns, *(pa.array(column) for column in matrix[some].T)]
                writer.write_table(pa.table(columns, schema=output_schema))
        del matrix
    partial_path.replace(output_path)
    return len(kept)


# ---- feature selection over every cell ----

def summarize_plate(annotated_path, tables: dict, features: list, operations: list, scratch_dir=None) -> dict:
    """Run the operations on every cell of one plate and return statistics of the cells (see `summarize_cells`).

    Parameters
    ----------
    annotated_path, tables, features, operations
        See `process_plate`.
    scratch_dir : path, optional
        Where the temporary array goes (default: the system's temporary folder).

    Returns
    -------
    dict
        The plate's statistics.
    """
    with tempfile.TemporaryDirectory(dir=scratch_dir) as folder:
        matrix, _ = process_plate(annotated_path, tables, features, operations, pathlib.Path(folder) / "matrix")
        statistics = summarize_cells(matrix, features)
        del matrix
    return statistics


def summarize_cells(matrix: np.ndarray, features: list, cells_per_read: int = 50_000) -> dict:
    """The statistics of a plate's cells that feature selection needs. Those of several plates can be added up.

    Parameters
    ----------
    matrix : np.ndarray
        Cells x features.
    features : list of str
        The names of the columns.
    cells_per_read : int
        How many cells to load at a time.

    Returns
    -------
    dict
        ``features``, ``n_cells``, and per feature ``n_missing`` and ``sum``.
        ``products``: features x features, the sum over cells of one feature times the other. With the sums and the number
        of cells, it gives every variance and correlation.
        ``value_counts``: see `count_values`.
    """
    n_features = len(features)
    n_missing, total, products = np.zeros(n_features, dtype=int), np.zeros(n_features), np.zeros((n_features, n_features))
    for start in range(0, len(matrix), cells_per_read):
        cells = np.asarray(matrix[start:start + cells_per_read])
        n_missing += np.isnan(cells).sum(axis=0)
        cells = np.nan_to_num(cells, nan=0.0)   # a feature with a missing value is dropped later, so its sums do not matter
        total += cells.sum(axis=0, dtype=np.float64)
        products += cells.T @ cells
    return {"features": list(features), "n_cells": len(matrix), "n_missing": n_missing, "sum": total, "products": products,
            "value_counts": count_values(matrix, features)}


def count_values(matrix: np.ndarray, features: list, max_distinct: int = 20_000, n_common: int = 50) -> dict:
    """Count how often each value occurs in each feature, for the frequency filter.

    Every feature is counted over every cell. Keeping every count of a continuous feature would take too much space, so
    a feature with more than ``max_distinct`` distinct values keeps only its ``n_common`` most common values.

    Parameters
    ----------
    matrix : np.ndarray
        Cells x features.
    features : list of str
        The names of the columns.
    max_distinct, n_common : int
        See above.

    Returns
    -------
    dict
        Feature -> {``counts``: value -> number of cells (pd.Series), ``n_distinct``: number of distinct values,
        ``complete``: whether ``counts`` has every value}.
    """
    out = {}
    for j, feature in enumerate(features):
        counts = pd.Series(np.asarray(matrix[:, j])).value_counts()
        complete = len(counts) <= max_distinct
        out[feature] = {"counts": counts if complete else counts.head(n_common), "n_distinct": len(counts), "complete": complete}
    return out


def combine_statistics(plates: list) -> dict:
    """Add up the statistics of all plates.

    Parameters
    ----------
    plates : list of dict
        From `summarize_cells`, one per plate, for the same features.

    Returns
    -------
    dict
        The same statistics, for all cells. When every plate has all of a feature's value counts, they are exact. Otherwise
        the counts are the sum of each plate's most common values, and the number of distinct values is only known to be
        between ``n_distinct_low`` (the most on one plate) and ``n_distinct`` (the sum over plates).
    """
    features = plates[0]["features"]
    if any(plate["features"] != features for plate in plates):
        raise ValueError("the plates' statistics are for different features; rerun correct_normalize_summarize with OVERWRITE=1")
    combined = {key: sum(plate[key] for plate in plates) for key in ("n_cells", "n_missing", "sum", "products")}

    value_counts = {}
    for feature in features:
        parts = [plate["value_counts"][feature] for plate in plates]
        counts = pd.concat([part["counts"] for part in parts]).groupby(level=0).sum()
        if all(part["complete"] for part in parts):
            value_counts[feature] = {"counts": counts, "n_distinct": len(counts), "n_distinct_low": len(counts)}
        else:
            value_counts[feature] = {"counts": counts, "n_distinct": sum(part["n_distinct"] for part in parts),
                                     "n_distinct_low": max(part["n_distinct"] for part in parts)}
    return {"features": features, **combined, "value_counts": value_counts}


def has_frequent_value(value_counts: dict, n_cells: int, freq_cut: float, unique_cut: float) -> bool:
    """pycytominer's ``frequency_threshold`` for one feature, from its value counts instead of its values.

    Parameters
    ----------
    value_counts : dict
        One feature's entry from `combine_statistics`.
    n_cells : int
        The number of cells.
    freq_cut : float
        Drop the feature if the second most common value / the most common value is below this.
    unique_cut : float
        Drop the feature if distinct values / cells is below this.

    Returns
    -------
    bool
        Whether to drop the feature.
    """
    most_common = value_counts["counts"].nlargest(2)
    frequency_ratio = most_common.iloc[1] / most_common.iloc[0] if len(most_common) == 2 else 0
    return frequency_ratio < freq_cut or value_counts["n_distinct"] / n_cells < unique_cut


def table_with_same_correlations(statistics: dict) -> pd.DataFrame:
    """A small table whose features have the same variances and correlations as they have over all cells.

    pycytominer's variance and correlation filters take a table of profiles, but depend only on the variances and
    correlations. So they give the same answer on this table as on a table of all cells, which would be too large.

    Parameters
    ----------
    statistics : dict
        From `combine_statistics`.

    Returns
    -------
    pd.DataFrame
        Two rows per feature, one column per feature.
    """
    n_features = len(statistics["features"])
    mean = statistics["sum"] / statistics["n_cells"]
    covariance = statistics["products"] / statistics["n_cells"] - np.outer(mean, mean)
    sd = np.sqrt(np.diag(covariance).clip(min=0))
    divisor = np.where(sd > 0, sd, 1)   # a constant feature stays constant
    correlation = covariance / np.outer(divisor, divisor)
    np.fill_diagonal(correlation, 1)

    # half.T @ half = n_features * correlation; adding the same rows with the opposite sign makes every mean 0
    eigenvalues, eigenvectors = np.linalg.eigh(correlation)
    half = np.sqrt(n_features * eigenvalues.clip(min=0))[:, None] * eigenvectors.T
    return pd.DataFrame(np.vstack([half, -half]) * sd, columns=statistics["features"])


def select_features(statistics: dict, freq_cut: float, unique_cut: float, min_variance: float, correlation_threshold: float) -> dict:
    """Select features as ``pycytominer.feature_select`` would on a table of all cells.

    It can differ in three ways, all rare:

    - Of two features that are exact copies of each other, either one may be kept.
    - For a feature with more than 20,000 distinct values on a plate, only the 50 most common values of that plate are
      counted, so the frequency ratio may be off when a value is common on some plates but not among the 50 on others.
    - For such a feature, the number of distinct values over all cells is not known exactly (see `combine_statistics`).
      If the cut-off falls within its bounds, the feature is kept and listed in ``unique_ratio_inconclusive``.

    Parameters
    ----------
    statistics : dict
        From `combine_statistics`.
    freq_cut, unique_cut, min_variance, correlation_threshold : float
        pycytominer's cut-offs (`single_cell_parameters` in the configuration).

    Returns
    -------
    dict
        ``selected``: the features to keep. ``dropped``: how many features each filter dropped, in the order they ran.
        ``unique_ratio_inconclusive``: the features kept because their number of distinct values is uncertain (see above).
    """
    n_cells, value_counts = statistics["n_cells"], statistics["value_counts"]
    missing = [feature for feature, n in zip(statistics["features"], statistics["n_missing"]) if n > 0]
    frequent = [feature for feature in statistics["features"]
                if feature not in missing and has_frequent_value(value_counts[feature], n_cells, freq_cut, unique_cut)]
    dropped = {"drop_na_columns": len(missing), "frequency_threshold": len(frequent)}
    inconclusive = [feature for feature in statistics["features"]
                    if feature not in missing + frequent
                    and value_counts[feature]["n_distinct_low"] / n_cells < unique_cut <= value_counts[feature]["n_distinct"] / n_cells]

    table = table_with_same_correlations(statistics).drop(columns=missing + frequent)
    for operation in ("blocklist", "variance_threshold", "correlation_threshold"):
        n_before = table.shape[1]
        table = feature_select(table, features=list(table), operation=operation,
                               min_variance=min_variance, corr_threshold=correlation_threshold)
        dropped[operation] = n_before - table.shape[1]
    return {"selected": list(table), "dropped": dropped, "unique_ratio_inconclusive": inconclusive}
