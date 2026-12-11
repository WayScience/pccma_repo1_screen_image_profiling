# Segmentation and feature extraction for ONS76 REPO1 screen

This module corrects the images with the IC functions from the [illumination correction module](../1.illumination_correction/README.md), segments nuclei and cells, and extracts morphology features with CellProfiler.
Each plate is split into 16 jobs, one per well row (A–P), and each job writes its own SQLite file.

## Pipeline

[`pipeline/analysis_ONS76.cppipe`](./pipeline/analysis_ONS76.cppipe):

1. **Image quality:** measures blur and saturation on every channel.
2. **Saturation flag:** an image set is skipped if any Cell Painting channel has more than 1% of its pixels at the maximum value.
   Skipped image sets are not written to the SQLite file at all, so they get no row in `Per_Image`.
   Blur is not flagged here; it is filtered downstream.
3. **Illumination correction:** applies the 6 IC functions.
4. **Segmentation:**
   - **Nuclei:** from DNA, diameter 10–65 pixels, global Otsu threshold.
   - **Cells:** watershed from the nuclei on RNA, which covers the cells in this dataset better than AGP (the Atlas ONS-76 pipeline used AGP).

     In this test-mode comparison of the same image set, RNA covers 65.4% of the image with cells (median diameter 70.3 pixels), compared with 48.7% (59.4 pixels) for AGP:

     ![RNA vs AGP cell segmentation for ONS76](./media/ons76_rna_vs_agp_cell_segmentation.png)

   - **Cytoplasm:** cells minus nuclei.
5. **Features:** colocalization, granularity, intensity, radial distribution, neighbors, size/shape and texture.
6. **Outputs:**
   - Nuclei and cell outline images for every image set.
   - All measurements, exported to SQLite.

## Data

- **Raw images on Alpine:** `/pl/active/koala/ALSF_screen_data/ONS76_repo1_screen` (27 plates).
- **IC functions:** each plate's 6 `.npy` files are looked up in two places, and the first with all 6 is used:
  1. this repo's [`../1.illumination_correction/illum_directory/<plate>/`](../1.illumination_correction/)
  2. the backup on koala, `ONS76_repo1_illum_directory/<plate>/`, which is `/pl/active/koala/ALSF_screen_data/...` on Alpine and `~/mnt/koala/ALSF_screen_data/...` locally.

  If neither has all 6, LoadData CSV creation stops with an error naming both paths.
- All 27 plates are complete (3,456 image sets each), giving 432 row batches.

## Files

| File | Purpose |
| --- | --- |
| `0.create_loaddata_csvs.ipynb` | Creates one LoadData CSV per plate with IC function columns (`loaddata_csvs/<plate>_loaddata_with_illum.csv`) and the row batch manifest (`row_batch_manifest.csv`), reading images from koala with `--HPC` or from the local bandicoot mount without it. |
| `1.cp_analysis_hpc.ipynb` | Runs the pipeline on one plate's LoadData CSV, or one row batch of it, with [CP_Parallel](https://github.com/WayScience/CP_Parallel). |
| `cp_analysis_hpc_parent.sh` | Creates the LoadData CSVs and the manifest, then submits one child job per `ready` row batch. |
| `cp_analysis_hpc_child.sh` | Runs one row batch of 24 wells and 216 image sets (1 CPU, 4G, 9 hours). |
| `cp_analysis_hpc_parent_test.sh` | Temporary: runs one row batch (`BR00152035` `row_A` by default) to measure time and memory. |

The notebooks are executed locally up to the CellProfiler call so their outputs show the expected run; CellProfiler itself is run through the SLURM scripts.

Outputs go to `sqlite_outputs/<plate>/row_<A–P>/`:

- `alsf_morphology_features.sqlite`
- `NucleiOutlines_*.tiff` and `CellsOutlines_*.tiff`

CellProfiler logs are in `logs/`, one per row batch (`<plate>_analysis_<row batch>_run.log`).

The manifest gives each row batch a status:

- `ready`: submitted.
- `missing_row` or `skip_noncontiguous`: skipped, with the reason in its `message` column.

## Test segmentation locally

1. Mount bandicoot (`~/mnt/bandicoot`) and koala (`~/mnt/koala`), then create the CSVs in `pccma_repo1_cp_env`:

   ```bash
   python nbconverted/0.create_loaddata_csvs.py
   ```

2. Open `pipeline/analysis_ONS76.cppipe` in the CellProfiler GUI, point `LoadData` at a `loaddata_csvs/*_loaddata_with_illum.csv`, and step through a few sites in Test Mode.

Running locally rewrites `row_batch_manifest.csv` with local paths.
Don't commit it; the HPC parent script regenerates it on Alpine.

## Run on Alpine

1. **Environment (once):** pip install CP_Parallel into `pccma_repo1_cp_env` from an `acompile` session, the same as for the IC module (see the [IC README](../1.illumination_correction/README.md#run-on-alpine)).

2. **Test one row batch** to check the time and memory request:

   ```bash
   sbatch cp_analysis_hpc_parent_test.sh                  # or pass a plate and row batch, e.g. BR00152060 row_H
   ```

   When the child job ends, a follow-up job writes its `sacct`/`seff` results to `fe_resource_test_<plate>_<row batch>.txt`.
   Use it to adjust `--mem`/`--time` in `cp_analysis_hpc_child.sh`.

3. **Run all plates:**

   ```bash
   sbatch cp_analysis_hpc_parent.sh
   ```

   This submits 432 jobs.
   The parent script waits whenever you have more than 990 jobs in the queue.

The parent script stops without submitting anything if notebook conversion, LoadData CSV creation or the manifest fails.
A child job is marked `FAILED` in `sacct` if CellProfiler exits with an error, if no SQLite file was written, or if the SQLite file has no image rows.
CellProfiler can exit without an error when part of a run fails (see [CellProfiler issue #5310](https://github.com/CellProfiler/CellProfiler/issues/5310)).
See `logs/` for the CellProfiler output.
