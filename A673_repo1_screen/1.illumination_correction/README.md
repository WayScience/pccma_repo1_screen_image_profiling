# Illumination correction (IC) for A673 REPO1 screen

This module calculates one illumination correction function per channel per plate with CellProfiler, which the feature extraction module later uses to correct the images.

## Pipeline

This module uses the shared [`illum_single_brightfield.cppipe`](../../shared_ic_pipeline/illum_single_brightfield.cppipe) pipeline (5 Cell Painting channels plus one brightfield).
See the [shared pipeline README](../../shared_ic_pipeline/README.md) for what it does, its quality control, and its limitations.

This screen images three brightfield planes (`Brightfield high`, `+5 z-stack`, `-5 z-stack`).
Only the middle plane (`Brightfield high`) is used, set in [`load_data_config/config.yml`](./load_data_config/config.yml).

## Data

- **Raw images on Alpine:** `/pl/active/koala/ALSF_screen_data/A673_repo1_screen` (27 plates).
  Each plate folder holds an `Images/` folder with its `Index.xml`.
- `BR00152208` is missing raw images for some sites (3,176 of 3,456 image sets), so its LoadData CSV is flagged with a warning.
  IC still runs on the sites it has.

## Files

| File | Purpose |
| --- | --- |
| `0.create_loaddata_csvs.ipynb` | Creates one LoadData CSV per plate in `loaddata_csvs/` (with `--HPC`, reads the images from koala). |
| `1.cp_illum_correction_hpc.ipynb` | Runs the IC pipeline on one plate's LoadData CSV with [CP_Parallel](https://github.com/WayScience/CP_Parallel). |
| `cp_illum_correction_hpc_parent.sh` | Creates the LoadData CSVs, then submits one child job per plate. |
| `cp_illum_correction_hpc_child.sh` | Runs IC for one plate (1 CPU, 10G, 8 hours). |
| `cp_illum_correction_hpc_parent_test.sh` | Temporary: runs IC on one plate (`BR00152194` by default) to measure time and memory. |

Outputs go to `illum_directory/<plate>/` (`<plate>_Illum<Channel>.npy` per channel), with CellProfiler logs in `logs/`.

## Run on Alpine

1. **Environment (once):** the CellProfiler environment (`pccma_repo1_cp_env`) needs CP_Parallel.
   It is listed in `environments/cellprofiler_env.yml`, but on Alpine `mamba env update` did not install it, so pip install it into the environment from an `acompile` session (internet is needed for the GitHub install):

   ```bash
   module load miniforge
   conda activate pccma_repo1_cp_env
   pip install "cp_parallel @ git+https://github.com/WayScience/CP_Parallel.git@v0.1.0"
   python -c "import cp_parallel"   # no error means it is installed
   ```

2. **Test one plate** to check the time and memory request:

   ```bash
   sbatch cp_illum_correction_hpc_parent_test.sh            # or pass a plate, e.g. BR00152060
   ```

   When the child job ends, a follow-up job writes its `sacct`/`seff` results to `ic_resource_test_<plate>.txt`.
   Use it to adjust `--mem`/`--time` in `cp_illum_correction_hpc_child.sh`.

3. **Run all plates:**

   ```bash
   sbatch cp_illum_correction_hpc_parent.sh
   ```

If CellProfiler fails for a plate, or any of its 6 IC functions are missing afterwards (CellProfiler can exit without an error when saving fails), its child job exits with an error, so it shows as `FAILED` in `sacct`.
See `logs/` for the CellProfiler output.
