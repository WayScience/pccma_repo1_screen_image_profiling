# Image-based profiling pipeline (CHP-134 and SK-N-AS), as implemented

Starts from single cells that passed cell-level QC (coSMicQC).
No plate filtering.
Written from the code in `utils/profiling/bulk_pipeline.py`, `utils/profiling/bulk_utils.py`, `utils/profiling/single_cell_pipeline.py`, `utils/profiling/single_cell_utils.py` and the notebooks `2.bulk_profiles_<cell line>` and `3.single_cell_profiles_<cell line>`; each has a `nbconverted/*.py` twin that `run_pipeline.sh` calls (made by `jupyter nbconvert`).
The bulk steps (numbered 2, 3, 3a and 3b below) are the steps `annotate`, `aggregate`, `counts`, and `pool`, `correct`, `normalize`, `feature_select` of the one notebook `2.bulk_profiles_<cell line>`, which is the same for every screen except for the cell line (its title and the configuration file it loads): the code is in `bulk_pipeline.py` and what differs between screens is in each screen's `screen_config_<cell line>.yaml` (next section).

## Configuration: `screen_config_<cell line>.yaml`

One file per screen, in its `3.process_features` folder, holds what differs between screens; `bulk_pipeline.load_config` reads it and rejects missing or unknown keys.
It has five groups of keys:

| Group | Keys |
|---|---|
| the screen | `cell_line`, `screen_name` (prefixes every saved table) |
| inputs | `raw_profile_dirs` (candidate folders; the first that exists is used), `raw_profile_suffix`, `platemap_dir`, `barcode_platemap_file`, `platemap_columns`, `platemap_rename`, `annotate_join_on`, `nuclei_location_columns` |
| where things are written | `qc_dir`, `annotated_dir`, `bulk_dir`, `single_cell_dir`, `annotated_glob`, `per_plate_glob` (all local folders under `data/`) |
| numerical settings | `parameters`: `min_abs_coef_var`, `cell_count_quantiles`, `n_backfit_iterations`, `n_bootstrap`, `freq_cut`, `unique_cut`, `correlation_threshold` |
| single-cell numerical settings | `single_cell_parameters`: `freq_cut`, `unique_cut`, `min_variance`, `correlation_threshold` |

A new screen needs a new `screen_config_<cell line>.yaml` and a copy of the two notebooks for its cell line, not new code.
(In file names the cell line has no dash: `CHP134`, `SKNAS`.)

**The plate layout is not configured; it is read from the platemaps** (`bulk_utils.design_from_platemaps`).
A well with a batch ID is a compound well; a well with no batch ID but a solvent is a control well; a well with neither is empty.
The interior columns are the columns that have compound wells, the control columns are the ones that have control wells, every other column is an outer column, and the number of rows comes from the well names.
The step stops if the platemaps disagree about the control columns, if a control column also holds compounds, or if the compound columns are not consecutive (the column-wise corrections below need controls kept apart from compounds).
For both screens this gives 16 rows, control columns 2 and 24, interior columns 3-22, outer columns 1, 2, 23, 24.

**The numerical settings are configurable per screen**, under `parameters` (bulk) and `single_cell_parameters` in the same file.
Every key must be given.
Both screens currently use the same values, which are the ones listed in the tables below.
They have not been tuned for either screen.
A group of wells too small to define a distribution (fewer than `MIN_WELLS` = 2) is an error, not a silent skip.

## Facts about the plates (after empty wells are dropped)

Each plate has DMSO-only wells in columns 2 and 24 and compound-only wells in columns 3-22.
Columns 1 and 23 are empty.
A *layout* is a set of plates with the same compound in the same wells (CHP-134: 9, SK-N-AS: 11; SK-N-AS has one platemap file per plate, so layouts are read from the files' contents).
Layouts come from `0.download_data/metadata/barcode_platemap.csv`.

## Environment

uv, Python 3.12, `pyproject.toml` / `uv.lock` (pycytominer 1.7.1, pandas 2.3.3, numpy 2.3.5, scipy 1.18.1, scikit-learn 1.7.2, pyarrow 22).
Create it with `uv sync`; `run_pipeline.sh` uses `.venv`.
Run the tests with `uv run pytest` (they are in `tests/`).

## Where things are written: locally, under `data/`

Everything the pipeline writes goes to the screen's `3.process_features/data/` folder, and the steps read their inputs from there too; nothing reads or writes the bandicoot mount (only the raw profile folders in `raw_profile_dirs` can be elsewhere, and the earlier QC steps read images from it).

| Folder (under `data/`) | Files |
|---|---|
| `annotated_profiles/` | `<plate>_annotated.parquet` |
| `bulk_profiles/` | `<plate>_bulk_aggregated.parquet` per plate; and for the screen `<screen>_well_cell_counts.csv`; `<screen>_pooled_bulk_corrected_feature_selected.parquet` (main); `<screen>_pooled_bulk_base_feature_selected.parquet`; `<screen>_correction_well_shift.parquet`, `_correction_well_effects.parquet`, `_correction_plate_scale_corrected.parquet`, `_correction_plate_scale_base.parquet`, `_correction_features.json`, `_correction_layout_amplitudes.csv` |
| `single_cell_profiles/` | `<plate>_sc_corrected_feature_selected.parquet` (main); `<plate>_sc_corrected_stats.pkl`; timing logs. The selected features are in `bulk_profiles/<screen>_sc_selected_features_corrected.json` |

The per-plate steps skip plates that already have output (`OVERWRITE=1` redoes them); the counts step recounts every plate that has an annotated profile; the pooled steps always recompute and overwrite their output.
After the bulk correction tables change, rerun the single-cell steps with `OVERWRITE=1`, since they skip finished plates.

### Syncing to the mount (only when asked)

The pipeline never copies to the mount by itself.
When the outputs should be kept there, copy them (from `3.process_features/`):

```bash
# CHP-134
rsync -av data/bulk_profiles/ ~/mnt/bandicoot/PCCMA_data/CHP-134_repo1_profiles/profiles/bulk_profiles/
# SK-N-AS
rsync -av data/bulk_profiles/ ~/mnt/bandicoot/PCCMA_data/SK-N-AS_repo1_profiles/bulk_profiles/
```

Check that `~/mnt/bandicoot` is mounted first (`df ~/mnt/bandicoot` should show the network share; otherwise it is an ordinary local folder and the copy would land on the laptop).

## Run order (`run_pipeline.sh` in each screen's `3.process_features`)

Conversion with CytoTable comes before this.
`0.convert_cytotable` is run on its own, with the `convert_cytotable_*.sh` scripts in each screen's `3.process_features` folder, and `run_pipeline.sh` does not call it.
For CHP-134, `0b.merge_profiles` then joins the converted pieces into one file per plate.

The single-cell notebook processes the cells twice.
Features are selected over every cell of the screen, so each plate is first corrected and normalized only to collect statistics (`correct_normalize_summarize`), and then again to write the selected features (`correct_normalize_write`).
This avoids storing every cell with every feature.

| Order | Step | Per | Reads | Writes |
|---|---|---|---|---|
| 1 | `1.single_cell_qc` | plate | cells | QC flags |
| 2 | `2.bulk_profiles_<cell line>` `STEPS=annotate` | plate | profiles, QC flags, platemap | `<plate>_annotated.parquet` (poor-quality cells dropped) |
| 3 | `2.bulk_profiles_<cell line>` `STEPS=aggregate` | plate | annotated cells | `<plate>_bulk_aggregated.parquet` |
| 3a | `2.bulk_profiles_<cell line>` `STEPS=counts` | screen | annotated cells (plate, well columns) | counts csv |
| 3b | `2.bulk_profiles_<cell line>` `STEPS=pool,correct,normalize,feature_select` | screen | per-plate aggregates, counts, platemap files | bulk profiles (corrected, base), correction tables |
| 4a | `3.single_cell_profiles_<cell line>` `STEPS=correct_normalize_summarize` | plate | annotated cells (all variant features), correction tables | statistics of the cells (no cells) |
| 4b | `3.single_cell_profiles_<cell line>` `STEPS=feature_select` | screen | all plates' statistics | selected-features JSON |
| 4c | `3.single_cell_profiles_<cell line>` `STEPS=correct_normalize_write` | plate | annotated cells (selected features), correction tables, selected features | corrected single cells |

Single cells are never rank-transformed and never sphered.
pycytominer is used for plate scaling (`RobustMAD`), the inverse normal transform and every feature-selection filter; the corrections and the control-based variant filter have no pycytominer equivalent and are in `utils/profiling/bulk_utils.py`.

## 3b: bulk profiles and tables

The notebook runs this as four steps that hand the data to each other in memory: `pool` (steps 1-2), `correct` (steps 3-8; writes the shift, effect and amplitude tables), `normalize` (steps 9-10; writes the plate scales) and `feature_select` (step 11; writes the bulk profiles and feature lists).

| # | Step (function) | Parameters | Hands on |
|---|---|---|---|
| 1 | Pool; drop empty wells; read layouts (`pool_plate_profiles`, `drop_wells`, `layouts_from_platemaps`) | empty = no compound and no solvent | wells x features; layout per plate |
| 2 | Drop non-finite features | NaN/inf in any well | `original` values kept |
| 3 | E3a align DMSO columns (`align_control_columns`) | the control columns (2, 24); at least 2 controls per column per plate; rank-preserving map onto the plate's pooled controls | aligned values |
| 4 | E3 match to interior (`match_outer_columns`) | per layout; baseline = layout's compound wells in the interior columns (3-22); outer columns 1, 2, 23, 24 (columns with no wells are skipped) | matched values; `shift = matched - original` |
| 5 | Variant filter (`plate_control_stats`, `variant_features`) | control MAD not 0 and abs(MAD/median) > `min_abs_coef_var` (0.001) on every plate | variant features |
| 6 | Provisional scale (`plate_scale`, `apply_plate_scale`) | per plate: (x - control median) / (1.4826 x control MAD) | values for step 7 only |
| 7 | Effects (`estimate_effects`) | below | `density`, `position`, amplitudes |
| 8 | Subtract effects, original units | `effects = (density + position) x provisional plate scale` | corrected values |
| 9 | Normalize | per plate: (x - median) / (1.4826 x MAD) of the **corrected** controls | normalized wells; final plate scale |
| 10 | Inverse normal transform (`inverse_normal_transform`) | pycytominer `inverse_normal`, all wells, seed 0 | transformed wells |
| 11 | Feature selection (`select_features`) | frequency (`freq_cut` 0.05, `unique_cut` 0.01), `correlation_threshold` 0.9, blocklist, drop NaN | bulk profiles |

The base set skips steps 7-8.

3b stops if a plate listed in the screen's `barcode_platemap.csv` has no per-plate file, and `run_pipeline.sh` skips 3b when a plate's aggregation or the cell counts failed.
`ALLOW_PARTIAL=1` overrides both, for a deliberate run on some plates (3b then warns).
`run_pipeline.sh` takes its plate list from `raw_profile_dirs` and aborts if it finds none, so that no step runs on earlier outputs.
It skips the single-cell steps if 3b did not succeed.

### Step 7: the cell-count and position effects

Each effect is one model shared by all plates of the screen.
The position effect also gets one amplitude per layout, because the same row and column pattern is stronger on some layouts than on others.

| Piece | Definition |
|---|---|
| Cell-count covariate | log cells per well from the counts file; wells without a count get no density effect |
| Compound wells | columns 3-22; covariate centred on the plate's compound mean, clipped to the plate's `cell_count_quantiles` (5th-95th percentile) |
| Control wells | columns 2 and 24; covariate centred within plate x column, clipped to the plate's `cell_count_quantiles` (5th-95th percentile) |
| Density slope | one per feature, from all control wells' within-(plate, column) variation |
| Position map | one per feature, from all compound wells after the density term and the plate mean; averaged per (compound, row, column); row (16) and column (20) levels by backfitting, each level the **median**, `n_backfit_iterations` (6) |
| Amplitude per layout | per feature, the least-squares slope of the layout's compound profiles on the map; the amplitude is the median of those slopes weighted by each feature's map energy; `n_bootstrap` (200) resamples for the standard error; shrunk toward the other layouts' amplitudes, more so when a layout's own estimate is uncertain (empirical Bayes) |
| Position effect | compound wells: `amplitude x map(row, column)`; DMSO wells in columns 2/24: `amplitude x row level` only |
| Exclusions | none |

**What remains of the checkerboard.**
Odd and even rows of DMSO column 2 differ consistently across plates, and column 24 does not show this.
There is no correction aimed at it.
The cell-count and row effects remove part of it: the typical odd-even difference falls from 1.01 to 0.23 in SK-N-AS, but only from 0.43 to 0.36 in CHP-134 (base against corrected bulk profiles, in standard deviations of the transformed features).

## 4: single cells

Two operations run on every cell, in this order, for a cell in well w of plate p:

1. `correct_cells`: `x' = x + shift[p, w] - effects[p, w]`.
2. `normalize_cells`: `z = RobustMAD.transform(x')` with the plate's stored median and scale (pycytominer's definition: `(x' - median) / (scale + 1e-18)`, scale = 1.4826 x MAD, the same constants as the bulk profiles).
The median of a well's cells therefore equals its bulk profile before the inverse normal transform.

Feature selection uses every cell without pooling them:

| Stage | What happens | Output |
|---|---|---|
| `correct_normalize_summarize` (per plate) | Correct and normalize all cells for every variant feature (a block of features at a time; the plate's matrix is held in a temporary memory map in `SCRATCH_DIR`), then accumulate statistics: cell count, per-feature sum and NaN count, the cross-product matrix, and every feature's value counts | one `.pkl` per plate |
| `feature_select` (screen) | Add up the plates' statistics, then run in order: `drop_na_columns` (any missing value), `frequency_threshold` (`freq_cut` 0.05, `unique_cut` 0.01), the default `blocklist`, `variance_threshold` (`min_variance` 1e-6), `correlation_threshold` (0.9). The first two are computed from the statistics; the last three are `pycytominer.feature_select`, run on a small table whose features have the same variances and correlations as over all cells | selected-features JSON |
| `correct_normalize_write` (per plate) | Read only the selected features, correct and normalize the cells the same way, write float32 (metadata columns kept) | one parquet per plate |

This selects the same features as `pycytominer.feature_select` on a table of all cells, with three rare exceptions (see `select_features` in `single_cell_utils.py`).
Of two features that are exact copies of each other, either one may be kept.
A feature with more than 20,000 distinct values on a plate keeps only that plate's 50 most common values, so its frequency ratio can be off.
For such a feature the number of distinct values over all cells is only known within bounds; if the `unique_cut` falls within them, the feature is kept and listed under `unique_ratio_inconclusive` in the selected-features JSON.
It was checked on made-up cells (`tests/test_single_cell.py`) and, using the wells of the bulk profiles in place of cells, on all ~2,580 features of both screens.

## Checks

- `tests/test_bulk_utils.py`: on small tables with answers worked out by hand, the control-column alignment, the outer-column matching, the cell-count and row effects, the plate scaling and the feature filters; the plate design of both screens; a missing plate and platemaps that cannot be described are errors.
- `tests/test_bulk_pipeline.py`: the screen configurations load and bad ones are rejected; cells are counted per well, and recounted when they change.
- `tests/test_single_cell.py`: cells are corrected and then normalized as worked out by hand; the three steps run in order; the feature selection from statistics equals `pycytominer.feature_select` on all cells.
- 2026-10-23: CHP-134 annotate, aggregate, 3a and 3b rerun through `bulk_pipeline.py` reproduce the existing per-plate profiles, the corrected and base bulk profiles (9,400 wells) and the shift and effect tables exactly (maximum difference 0).
- 2026-10-21: an earlier version of the single-cell steps, with the same arithmetic and filters, finished for every plate of both screens (CHP-134: 27 plates, 12,679,483 cells, 1,605 features; SK-N-AS: 29 plates, 52,723,107 cells, 1,433 features); per-well medians of the corrected single cells equal the bulk profile by Spearman 1.000 on one plate per screen (80 features).
