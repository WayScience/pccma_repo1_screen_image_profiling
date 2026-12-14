"""Apply the well-level corrections and plate normalization to single cells.

The tables are written by the bulk steps `correct`, `normalize` and `feature_select` (see bulk_pipeline) to `data/bulk_profiles/`:

    <screen>_correction_well_shift.parquet            per (plate, well): shift added by the DMSO alignment + match
    <screen>_correction_well_effects.parquet          per (plate, well): cell-count + position effect to subtract
    <screen>_correction_plate_scale_corrected.parquet per plate: median and scale (1.4826 x MAD) of corrected DMSO wells
    <screen>_correction_plate_scale_base.parquet      same, for the base set (no cell-count / position effects)
    <screen>_correction_features.json                 variant features (those that vary in every plate's controls), layouts

For a cell in well w of plate p, with x its value in the annotated (QC-passed) single-cell profile:

    corrected  = x + shift[p, w] - effects[p, w]
    normalized = (corrected - median[p]) / (scale[p] + 1e-18)

`correct_cells` does the first line and `normalize_cells` the second.

These are the same constants the bulk profiles use, so the median of a well's normalized cells equals that well's
bulk profile before the inverse normal transform. Single cells get no inverse normal transform.

Feature selection for single cells is independent of the bulk profiles and uses EVERY cell without pooling them:
while each plate's cells are corrected and normalized (`plate_statistics`), exact sufficient statistics are
accumulated (cell count, per-feature sum, the cross-product matrix, NaN counts, value counts of the discrete-looking
features), the plates' statistics are added up, and pycytominer's own filters are then run on
them (`select_from_statistics`). The cells are then corrected and normalized again, and written with the selected
features (`write_plate`).
"""
from __future__ import annotations

import json
import pathlib
import tempfile
import time
from typing import Sequence

import numpy as np
import pandas as pd
import pyarrow as pa
import pyarrow.parquet as pq
from pycytominer.cyto_utils import get_blocklist_features
from pycytominer.operations import correlation_threshold as correlation_filter
from pycytominer.operations.transform import RobustMAD

PLATE = "Metadata_Plate"
WELL = "Metadata_Well"
FEATURE_PREFIXES = ("Cells_", "Cytoplasm_", "Nuclei_")


def load_tables(tables_dir: pathlib.Path, screen_name: str, variant: str = "corrected") -> dict:
    """Read the correction tables. ``variant`` is "corrected" (main set) or "base" (no cell-count/position effects)."""
    tables_dir = pathlib.Path(tables_dir)
    features = json.loads((tables_dir / f"{screen_name}_correction_features.json").read_text())
    shift = pd.read_parquet(tables_dir / f"{screen_name}_correction_well_shift.parquet")
    offsets = shift.set_index([PLATE, WELL])
    if variant == "corrected":
        effects = pd.read_parquet(tables_dir / f"{screen_name}_correction_well_effects.parquet").set_index([PLATE, WELL])
        offsets = offsets - effects   # the amount added to a cell's value
    scale = pd.read_parquet(tables_dir / f"{screen_name}_correction_plate_scale_{variant}.parquet")
    return {"features": features, "offsets": offsets, "scale": scale.set_index([PLATE, "statistic"])}


def plate_key(plates: pd.Series) -> pd.Series:
    """Plate names the way the pooled bulk table has them (spaces replaced by underscores)."""
    return plates.astype(str).str.replace(" ", "_")


def correct_cells(values: pd.DataFrame, constants: dict) -> pd.DataFrame:
    """Correct: add each cell's well shift and subtract its well's cell-count and position effects."""
    return values + constants["offsets"]


def normalize_cells(values: pd.DataFrame, constants: dict) -> pd.DataFrame:
    """Normalize: subtract the plate's DMSO median and divide by its scale (1.4826 x MAD), with pycytominer's ``RobustMAD``."""
    scaler = RobustMAD()
    scaler.median, scaler.mad = constants["median"], constants["scale"]
    return scaler.transform(values)


def _process_plate(annotated_path, tables, features, operations, block_size, log, with_metadata=True):
    """Return (metadata Arrow table or None, plate name, kept row indices, generator of processed blocks).

    Reads the plate and well columns, and optionally all non-feature columns, once, and the requested features a block at
    a time (the annotated file has one row group per plate, so rows cannot be streamed; columns can). Each block goes through
    ``operations`` (`correct_cells`, `normalize_cells`) in the order given. Cells in wells absent from the tables (the empty wells dropped from the bulk profiles) are dropped.
    """
    t0 = time.time()
    pf = pq.ParquetFile(annotated_path)
    names = pf.schema_arrow.names
    meta_cols = [n for n in names if not n.startswith(FEATURE_PREFIXES)]
    missing = [f for f in features if f not in set(names)]
    if missing:
        raise KeyError(f"{len(missing)} requested features absent from {annotated_path.name}: {missing[:3]}")
    features = list(features)
    ids = pf.read(columns=[PLATE, WELL]).to_pandas()
    plate_name = str(ids[PLATE].iloc[0])
    pkey = plate_key(ids[PLATE]).iloc[0]
    rows = tables["offsets"].index.get_indexer(pd.MultiIndex.from_arrays([plate_key(ids[PLATE]), ids[WELL]]))
    keep = np.where(rows >= 0)[0]
    row_of = rows[keep]
    n_all = len(ids)
    del ids
    meta = None
    if with_metadata:
        string_cols = [c for c in meta_cols if pa.types.is_string(pf.schema_arrow.field(c).type)]
        pf_meta = pq.ParquetFile(annotated_path, read_dictionary=string_cols)
        meta = pf_meta.read(columns=meta_cols).take(pa.array(keep))
    off = tables["offsets"][features].to_numpy(dtype=np.float32)
    med = tables["scale"].loc[(pkey, "median"), features]
    sca = tables["scale"].loc[(pkey, "scale"), features]
    log(f"  {plate_name}: {n_all:,} cells; {n_all - len(keep):,} in untabled wells dropped; {len(keep):,} kept; "
        f"{len(features)} features")

    def blocks():
        for start in range(0, len(features), block_size):
            cols = features[start:start + block_size]
            block = pf.read(columns=cols)
            x = np.column_stack([block.column(c).to_numpy(zero_copy_only=False) for c in cols])
            del block
            x = x[keep].astype(np.float64)
            values = pd.DataFrame(x, columns=cols)
            constants = {"offsets": off[row_of, start:start + len(cols)], "median": med[cols], "scale": sca[cols]}
            for operation in operations:
                values = operation(values, constants)
            z = values.to_numpy().astype(np.float32)
            del x, values, constants
            log(f"    features {start}-{start + len(cols)} done ({time.time() - t0:.0f}s)")
            yield start, cols, z

    return meta, plate_name, keep, blocks()


ROW_GROUP_ROWS = 100_000   # rows per parquet row group written by write_plate


def write_plate(
    annotated_path: pathlib.Path,
    tables: dict,
    features: Sequence[str],
    output_path: pathlib.Path,
    operations: Sequence,
    block_size: int = 50,
    scratch_dir=None,
    log=print,
) -> int:
    """Run ``operations`` on one plate's single cells, write them (metadata + float32 ``features``) and return their number.

    A plate can be ~10 GB (SK-N-AS: ~1.9M cells x ~1,400 float32 features), so the matrix lives in a column-major memory map
    on ``scratch_dir`` (feature blocks are contiguous writes) and the parquet is written in row groups: memory stays bounded.
    The file gets its final name only once it is complete, so an interrupted run never leaves a partial file that looks finished.
    """
    meta, _, keep, blocks = _process_plate(annotated_path, tables, features, operations, block_size, log)
    features = list(features)
    n, p = len(keep), len(features)
    output_path = pathlib.Path(output_path)
    partial = output_path.with_name(output_path.name + ".partial")
    with tempfile.TemporaryDirectory(dir=scratch_dir) as tmpdir:
        out = np.memmap(pathlib.Path(tmpdir) / "matrix.f32", dtype=np.float32, mode="w+", shape=(n, p), order="F")
        for start, cols, z in blocks:
            out[:, start:start + len(cols)] = z
        out.flush()
        schema = pa.schema(list(meta.schema) + [pa.field(f, pa.float32()) for f in features])
        with pq.ParquetWriter(partial, schema) as writer:
            for r0 in range(0, n, ROW_GROUP_ROWS):
                r1 = min(r0 + ROW_GROUP_ROWS, n)
                chunk = np.asfortranarray(out[r0:r1])          # (rows, features), each column contiguous
                arrays = [pa.chunked_array([pa.array(chunk[:, j])]) for j in range(p)]
                writer.write_table(pa.Table.from_arrays(list(meta.slice(r0, r1 - r0).columns) + arrays, schema=schema))
        del out
    partial.replace(output_path)
    return n


# ------------------------------------------------------------------------------------------------------------------
# Feature selection on every cell, without pooling the cells
# ------------------------------------------------------------------------------------------------------------------

TOP_VALUES = 50          # most common values kept for a high-cardinality feature (the frequency filter needs the top two)
FULL_COUNT_LIMIT = 20_000   # features with at most this many distinct values in a plate keep the exact count of every value


def accumulate_statistics(matrix: np.ndarray, features: Sequence[str], chunk_rows: int = 50_000,
                          probe_rows: int = 20_000, column_block: int = 64) -> dict:
    """Exact sufficient statistics of one plate's (cells x features) matrix, for `select_from_statistics`.

    The cell count n; per-feature NaN count, sum and the cross-product matrix X'X (NaN treated as 0, those features are dropped by the
    NaN filter anyway); and, for features that look discrete or zero-inflated (few distinct values, or a value covering
    more than 1% of a probe of the first rows): the exact count of every value when there are at most FULL_COUNT_LIMIT
    distinct values, otherwise the number of distinct values and the TOP_VALUES most common values.

    ``matrix`` may be a memory map. Rows are read in chunks, and the discrete-looking columns are copied out
    ``column_block`` at a time, so a column is never gathered one by one from a row-major file.
    """
    features = list(features)
    n, p = matrix.shape
    nan_count = np.zeros(p, dtype=np.int64)
    total = np.zeros(p)
    cross = np.zeros((p, p))
    for start in range(0, n, chunk_rows):
        raw = np.asarray(matrix[start:start + chunk_rows], dtype=np.float32)
        nan_count += np.isnan(raw).sum(axis=0)
        chunk = np.nan_to_num(raw, nan=0.0)
        total += chunk.sum(axis=0, dtype=np.float64)
        cross += (chunk.T @ chunk).astype(np.float64)
    probe = np.asarray(matrix[: min(n, probe_rows)], dtype=np.float32)
    candidates = []
    for j in range(p):
        col = probe[:, j]
        col = col[~np.isnan(col)]
        if len(col) == 0:
            continue
        values, c = np.unique(col, return_counts=True)
        if len(values) / len(col) < 0.5 or c.max() / len(col) > 0.01:
            candidates.append(j)
    exact, top, nunique = {}, {}, {}
    for b in range(0, len(candidates), column_block):
        js = candidates[b:b + column_block]
        block = np.asarray(matrix[:, js], dtype=np.float32)
        for k, j in enumerate(js):
            col = block[:, k]
            values, c = np.unique(col[~np.isnan(col)], return_counts=True)
            f = features[j]
            if len(values) <= FULL_COUNT_LIMIT:
                exact[f] = dict(zip(values.tolist(), c.tolist()))
            else:
                order = np.argsort(-c, kind="stable")[:TOP_VALUES]
                top[f] = dict(zip(values[order].tolist(), c[order].tolist()))
                nunique[f] = int(len(values))
    return {"features": features, "n": int(n), "nan_count": nan_count, "sum": total, "cross": cross,
            "exact_counts": exact, "top_counts": top, "nunique": nunique}


def plate_statistics(annotated_path, tables, features, operations, block_size: int = 50, scratch_dir=None, log=print) -> dict:
    """Run ``operations`` on one plate's single cells and summarize them: exact statistics of all its cells, per feature.

    The plate's processed matrix is held in a float32 column-major memory map on ``scratch_dir`` (a temporary
    file, deleted afterwards; about 21 GB for the largest SK-N-AS plate), so memory use stays bounded.
    """
    _, plate_name, keep, blocks = _process_plate(annotated_path, tables, features, operations, block_size, log, with_metadata=False)
    features = list(features)
    with tempfile.TemporaryDirectory(dir=scratch_dir) as tmpdir:
        matrix = np.memmap(pathlib.Path(tmpdir) / "matrix.f32", dtype=np.float32, mode="w+", shape=(len(keep), len(features)), order="F")
        for start, cols, z in blocks:
            matrix[:, start:start + len(cols)] = z
        matrix.flush()
        stats = accumulate_statistics(matrix, features)
        del matrix
    stats["plate"] = plate_name
    return stats


def combine_statistics(parts: Sequence[dict]) -> dict:
    """Add up the plates' statistics (exact for n, sums, cross-products and NaN counts).

    Value counts: a feature that is low-cardinality on every plate it was flagged on keeps exact merged counts; a
    high-cardinality feature keeps merged top-value counts and the largest / summed per-plate distinct-value counts.
    """
    out = {"features": parts[0]["features"], "n": 0, "nan_count": 0, "sum": 0, "cross": 0,
           "exact_counts": {}, "top_counts": {}, "nunique_max": {}, "nunique_sum": {}}
    flagged, high = {}, set()
    merged_exact, merged_top = {}, {}
    for part in parts:
        for key in ("n", "nan_count", "sum", "cross"):
            out[key] = out[key] + part[key]
        if part["features"] != out["features"]:
            raise ValueError(f"the statistics of plate {part.get('plate')} cover other features than those of "
                             f"{parts[0].get('plate')}; rerun the correct_normalize_summarize step with OVERWRITE=1")
        exact, top, uniq = part["exact_counts"], part["top_counts"], part["nunique"]
        for f, d in exact.items():
            m = merged_exact.setdefault(f, {})
            for v, c in d.items():
                m[v] = m.get(v, 0) + c
            flagged[f] = flagged.get(f, 0) + 1
        for f, d in top.items():
            high.add(f)
            m = merged_top.setdefault(f, {})
            for v, c in d.items():
                m[v] = m.get(v, 0) + c
            flagged[f] = flagged.get(f, 0) + 1
            out["nunique_max"][f] = max(out["nunique_max"].get(f, 0), uniq[f])
            out["nunique_sum"][f] = out["nunique_sum"].get(f, 0) + uniq[f]
    for f, m in merged_exact.items():
        if f in high:                       # high-cardinality on some plate: use the top counts of that plate's values
            top = merged_top.setdefault(f, {})
            for v, c in m.items():
                top[v] = top.get(v, 0) + c
            out["nunique_max"][f] = max(out["nunique_max"].get(f, 0), len(m))
            out["nunique_sum"][f] = out["nunique_sum"].get(f, 0) + len(m)
        else:
            out["exact_counts"][f] = m
    for f, m in merged_top.items():
        out["top_counts"][f] = dict(sorted(m.items(), key=lambda kv: -kv[1])[:TOP_VALUES * 4])
    out["inconsistent_discrete"] = sorted(f for f, k in flagged.items() if k != len(parts))
    out["plates"] = [part.get("plate") for part in parts]
    return out


def _surrogate_with_correlation(corr: np.ndarray, columns: Sequence[str], seed: int = 0) -> pd.DataFrame:
    """A small data frame whose columns have exactly the correlation matrix ``corr`` (p + 2 rows, zero column means).

    pycytominer's correlation filter only needs the correlation matrix of the features; this lets it run on the
    statistics of all cells, using its own code, instead of on a pooled copy of the cells.
    """
    p = corr.shape[0]
    evals, evecs = np.linalg.eigh((corr + corr.T) / 2)
    evals = np.clip(evals, 0, None)
    rng = np.random.default_rng(seed)
    g = rng.standard_normal((p + 2, p))
    g = g - g.mean(axis=0)          # orthogonal to the all-ones vector
    q, _ = np.linalg.qr(g)
    return pd.DataFrame(q @ (np.sqrt(evals)[:, None] * evecs.T), columns=list(columns))


def select_from_statistics(stats: dict, freq_cut: float = 0.05, unique_cut: float = 0.01, min_variance: float = 1e-6,
                           correlation_threshold: float = 0.90) -> dict:
    """pycytominer's feature_select operations on the statistics of all cells, in the single-cell step's order.

    drop_na_columns -> blocklist -> frequency_threshold -> variance_threshold -> correlation_threshold, each run on the
    features that survived the previous ones, with pycytominer's own definitions (see the unit test that compares this
    with ``feature_select`` on a pooled matrix). Returns the surviving features and the number dropped by each step.
    """
    features = list(stats["features"])
    n = stats["n"]
    report = {}
    # 1 drop_na_columns: a feature with a missing value in any cell
    na = {f for f, c in zip(features, stats["nan_count"]) if c > 0}
    features = [f for f in features if f not in na]
    report["drop_na_columns"] = len(na)
    # 2 blocklist (pycytominer's default list, matched on feature names)
    block = set(get_blocklist_features(population_df=pd.DataFrame(columns=features)))
    features = [f for f in features if f not in block]
    report["blocklist"] = len(block)
    # 3 frequency_threshold: second / most common value count below freq_cut, or unique values / cells below unique_cut
    freq = set()
    ambiguous = []
    for f in features:
        d = stats["exact_counts"].get(f)
        if d is not None:                   # low-cardinality feature: exact counts of every value
            c = sorted(d.values(), reverse=True)
            ratio = 0.0 if len(c) < 2 else c[1] / c[0]
            if ratio < freq_cut or len(c) / n < unique_cut:
                freq.add(f)
            continue
        d = stats["top_counts"].get(f)
        if d is None:
            continue
        c = sorted(d.values(), reverse=True)  # high-cardinality feature: top counts and distinct-value bounds
        ratio = 0.0 if len(c) < 2 else c[1] / c[0]
        too_few = stats["nunique_sum"][f] / n < unique_cut
        if not too_few and stats["nunique_max"][f] / n < unique_cut:
            ambiguous.append(f)
        if ratio < freq_cut or too_few:
            freq.add(f)
    features = [f for f in features if f not in freq]
    report["frequency_threshold"] = len(freq)
    if ambiguous:
        report["unique_ratio_ambiguous"] = len(ambiguous)
    # 4 variance_threshold (sklearn VarianceThreshold: keeps variance > min_variance; population variance)
    idx = {f: i for i, f in enumerate(stats["features"])}
    sel = np.array([idx[f] for f in features])
    mean = stats["sum"][sel] / n
    var = np.diag(stats["cross"])[sel] / n - mean ** 2
    low = {f for f, v in zip(features, var) if not v > min_variance}
    features = [f for f in features if f not in low]
    report["variance_threshold"] = len(low)
    # 5 correlation_threshold on the Pearson correlation of all cells
    sel = np.array([idx[f] for f in features])
    mean = stats["sum"][sel] / n
    cov = stats["cross"][np.ix_(sel, sel)] / n - np.outer(mean, mean)
    sd = np.sqrt(np.diag(cov))
    corr = cov / np.outer(sd, sd)
    np.fill_diagonal(corr, 1.0)
    surrogate = _surrogate_with_correlation(corr, features)
    drop = set(correlation_filter(population_df=surrogate, features=features, threshold=correlation_threshold))
    features = [f for f in features if f not in drop]
    report["correlation_threshold"] = len(drop)
    return {"selected": features, "dropped": report, "n_cells": int(n)}
