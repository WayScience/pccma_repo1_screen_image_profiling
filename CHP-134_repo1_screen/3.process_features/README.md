# Process features: CHP-134

This folder turns the CHP-134 CellProfiler measurements into image-based profiles: one profile per well (bulk) and one per cell (single-cell).
It covers 27 plates of 384 wells, with DMSO controls in columns 2 and 24 and compounds in columns 3 to 22.
Plates with the same compounds in the same wells form a *layout* (9 layouts in CHP-134).

The steps below are run in order by `run_pipeline.sh`, which also explains each step in comments.
[`PROFILING_PIPELINE.md`](../../PROFILING_PIPELINE.md) at the root of the repository has the full methods and every numerical setting.

## The steps at a glance

| Step | Notebook | Runs per | Reads | Writes (under `data/`) |
| --- | --- | --- | --- | --- |
| 0 | `0.convert_cytotable` | plate | CellProfiler SQLite files | converted profiles |
| 0b | `0b.merge_profiles` | plate | the 16 converted row-batch files of each plate | `merged_profiles/<plate>.parquet` |
| 1 | `1.single_cell_qc` | plate | raw profile | `qc_results/<plate>_qc_annotations.parquet` |
| 2 | `2.bulk_profiles_CHP134` `STEPS=annotate` | plate | raw profile, QC flags, platemap | `annotated_profiles/<plate>_annotated.parquet` |
| 2a | `2.bulk_profiles_CHP134` `STEPS=aggregate` | plate | annotated cells | `bulk_profiles/<plate>_bulk_aggregated.parquet` |
| 2b | `2.bulk_profiles_CHP134` `STEPS=counts` | screen | annotated cells | `bulk_profiles/<screen>_well_cell_counts.csv` |
| 2c | `2.bulk_profiles_CHP134` `STEPS=pool,correct,normalize,feature_select` | screen | every plate's aggregated profile, cell counts, platemaps | bulk profiles and correction tables in `bulk_profiles/` |
| 3a | `3.single_cell_profiles_CHP134` `STEPS=correct_normalize_summarize` | plate | annotated cells, correction tables | `single_cell_profiles/<plate>_sc_corrected_stats.pkl` |
| 3b | `3.single_cell_profiles_CHP134` `STEPS=feature_select` | screen | every plate's statistics | `bulk_profiles/<screen>_sc_selected_features_corrected.json` |
| 3c | `3.single_cell_profiles_CHP134` `STEPS=correct_normalize_write` | plate | annotated cells, correction tables, selected features | `single_cell_profiles/<plate>_sc_corrected_feature_selected.parquet` |

`<screen>` is `CHP-134_repo1_screen`.
The two main outputs are the bulk profiles, `bulk_profiles/<screen>_pooled_bulk_corrected_feature_selected.parquet`, and the single-cell profiles, `single_cell_profiles/<plate>_sc_corrected_feature_selected.parquet`.

## How to run

Create the profiling environment once, from the root of the repository, with `uv sync --locked`.
Then, from this folder:

```bash
./run_pipeline.sh
```

Step 0 is run before, on its own: `convert_cytotable_local.sh` runs it one plate at a time.
Everything is written to `data/` in this folder; nothing is copied to the bandicoot mount unless you do it (see `PROFILING_PIPELINE.md`).

| Setting | Effect |
| --- | --- |
| `OVERWRITE=1` | Redo plates that already have output. By default every per-plate step skips them. |
| `ALLOW_PARTIAL=1` | Run the whole-screen steps even if some plates failed or are missing, for a deliberate run on some plates. |
| `SCRATCH_DIR=<folder>` | Where the single-cell steps put a temporary file (about 21 GB for the largest SK-N-AS plate). |

Each plate runs in its own Python process, so its memory is released before the next plate starts.
A step that fails is listed at the end of the run, and the steps that need its output are skipped.
If QC or aggregation fails for any plate, or the cell counts fail, steps 2c and 3 are skipped, unless `ALLOW_PARTIAL=1`.

The per-plate steps reuse a plate's existing output, so rerun with `OVERWRITE=1` after changing what they depend on:

- after the bulk correction tables change (step 2c reran with other data or settings), for every later per-plate step;
- after changing `cells_sampled_per_plate`, for step 3a (step 3b stops until then);
- after any change to the selected single-cell features, for step 3c (it stops for a plate whose file has other features).
The notebooks can also be run on their own: `STEPS` picks the steps, and `PLATE_ID` limits a per-plate step to one plate.

## The steps in detail

### 0. Convert to parquet (`0.convert_cytotable`)

CytoTable joins CellProfiler's per-compartment tables (cells, cytoplasm, nuclei) into one row per cell and writes them as parquet.

### 0b. Merge the row batches (`0b.merge_profiles`)

CHP-134 was imaged and analyzed in 16 row batches per plate (rows A to P), so `0.convert_cytotable` writes one file per plate and row batch (432 files).
This step joins each plate's 16 files into one raw profile per plate, `data/merged_profiles/<plate>.parquet`, which the later steps read.
The pipeline stops here if a plate cannot be merged completely, so that no later step runs on part of a plate.

### 1. Single-cell quality control (`1.single_cell_qc`)

coSMicQC flags cells whose segmentation is likely wrong.
For each plate, it converts the features below to z-scores over all of the plate's cells.
A cell is flagged for a condition when it passes every cut-off of that condition: above a positive cut-off, or below a negative one.

| Condition | Cut-offs (z-scores) | What it catches |
| --- | --- | --- |
| `nuclei_clustered` | `Nuclei_Intensity_MassDisplacement_DNA` > 0.7 and `Nuclei_Intensity_IntegratedIntensity_DNA` > 1.5 | two or more nuclei segmented as one |
| `missegmented_nuclei` | `Nuclei_AreaShape_Solidity` < -2.5 | nuclei with irregular outlines |
| `background_segmentation` | `Nuclei_Intensity_IntegratedIntensity_DNA` < -1.8 | background segmented as a nucleus |
| `cell_outliers` | `Cells_Intensity_IntegratedIntensity_DNA` > 2 | cells with abnormally bright DNA staining |

The output has one row per cell, with its identifiers and one flag per condition.
No cell is removed here; step 2 removes every cell with any flag.

### 2. Annotate (`STEPS=annotate`)

For each plate, this reads the raw profile and the QC flags, and removes every flagged cell (cells are matched by well, site and nucleus centre).
It then adds the platemap's columns to every cell with pycytominer's `annotate`: the compound's batch ID, concentration and solvent.
The annotated profile is where every later step starts, for both the bulk and the single-cell profiles.

### 2a. Aggregate (`STEPS=aggregate`)

For each plate, the bulk profile of a well is the median of each feature over the well's cells (pycytominer's `aggregate`).
These profiles are not corrected or normalized yet.

### 2b. Count cells per well (`STEPS=counts`)

Counts the quality-controlled cells in every well, which step 2c needs for the cell-count effect.
Only the plate and well columns of the annotated profiles are read, and every plate is recounted each time.

### 2c. Bulk profiles (`STEPS=pool,correct,normalize,feature_select`)

The whole screen is processed together, in four steps that always recompute their output.

1. **Pool.**
   Every plate's aggregated profiles are stacked into one table.
   Empty wells are dropped, and so are features with a missing or infinite value in any well.
   The step stops if a plate listed in `../0.download_data/metadata/barcode_platemap.csv` has no aggregated profile, unless `ALLOW_PARTIAL=1`.
2. **Correct.**
   These corrections remove technical differences between wells, in the profiles' original units:
   - In each plate, the DMSO wells of columns 2 and 24 are mapped onto one shared distribution, because the two columns differ by an offset that changes from plate to plate.
   - The outer columns (1, 2, 23, 24) are mapped onto the distribution of the compound wells in columns 3 to 22 of the plates with the same layout.
   - Only the features that vary in the DMSO wells of every plate are kept.
   - The effect of the number of cells in a well, and the effect of a well's row and column on the plate, are estimated over the whole screen and subtracted.
3. **Normalize.**
   Each plate is centred on its DMSO wells' median and divided by 1.4826 times their median absolute deviation (pycytominer's `RobustMAD`).
   Each feature is then rank-transformed to a normal distribution across all wells (pycytominer's inverse normal transform).
4. **Select features.**
   pycytominer's `feature_select` drops features with values that are nearly all the same, one of every pair correlated above 0.9, features on its blocklist, and features with missing values.

This writes two sets of bulk profiles: *corrected* (the main set) and *base* (without the cell-count and position effects removed).
It also writes the correction tables that the single-cell steps apply: each well's shift and effects (`<screen>_correction_well_*`), each plate's median and scale (`<screen>_correction_plate_scale_*`), and the features kept (`<screen>_correction_features.json`).

### 3. Single-cell profiles (`3.single_cell_profiles_CHP134`)

Every cell gets the same corrections and normalization as its well's bulk profile, from the tables of step 2c.
The notebook shows the two operations, which run in this order:

1. `correct_cells` adds the well's shift and subtracts the well's cell-count and position effects.
2. `normalize_cells` subtracts the plate's DMSO median and divides by the plate's scale.

So the median of a well's cells equals its bulk profile before the rank transform.
Single cells are not rank-transformed.

Features are selected over all cells of the screen (12.7 million cells in the October 2026 run), which do not fit in memory together.
So the cells are processed twice:

- **3a. `correct_normalize_summarize`**, per plate, corrects and normalizes every cell and keeps only what feature selection needs: sums and cross-products of the features (for the variance and correlation filters), and a fixed random sample of 10,000 cells (for the frequency filter).
- **3b. `feature_select`**, for the whole screen, adds up the plates' statistics and runs pycytominer's filters: missing or infinite values, frequency, blocklist, variance and correlation above 0.9.
  The variance and correlation filters give the same result as on all cells together, except that of two features that are exact copies, either one may be kept.
- **3c. `correct_normalize_write`**, per plate, corrects and normalizes every cell again and writes the selected features, with every metadata column.

## Configuration

What differs between screens is in `screen_config_CHP134.yaml`: where the inputs are, the platemap columns, the output folders, and the numerical settings of the bulk (`parameters`) and single-cell (`single_cell_parameters`) steps.
The notebooks `2.bulk_profiles_CHP134` and `3.single_cell_profiles_CHP134` are the same for every screen except for the cell line, and the code they call is in `utils/profiling/`.
The plate layout (which columns hold controls and compounds) is read from the platemaps, not configured.
