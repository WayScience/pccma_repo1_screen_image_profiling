# Pediatric Cancer Cell Morphology Atlas REPO1 Drug Screens

This repository holds all of the pipelines and workflows for image analysis and image-based profiling for REPO1 drug screen for specific pediatric cancer cell lines.

## Environments

The environments are in the [environments](./environments/) folder.

- **Preprocessing (uv):** used for profile processing (`3.process_features`) of new screens.
  Install [uv](https://docs.astral.sh/uv/getting-started/installation/), then create or update it from the lock file and activate it:

  ```bash
  uv sync --locked --project environments/preprocessing
  source environments/preprocessing/.venv/bin/activate
  ```

- **Preprocessing (conda, `preprocessing_env.yml`):** the original environment (`pccma_repo1_preprocessing_env`) that CHP-134 and SK-N-AS were processed with.
  Their `3.process_features` scripts still activate it and are kept as they were run.

  How it differs from the uv environment:

  | | conda (`preprocessing_env.yml`) | uv (`environments/preprocessing/`) |
  | --- | --- | --- |
  | Used for | CHP-134, SK-N-AS | New screens |
  | Versions | Only some packages pinned; the rest resolve at install time | Every package pinned in `uv.lock` |
  | pandas / numpy / scipy | yml pins `1.4.4` / `1.22` / `1.10.0`, but pip upgrades them when installing pycytominer 1.7.1 | `2.2.3` / `2.4.6` / `1.17.1` (what was actually installed in the conda env) |
  | Other | Includes `nb_conda_kernels` | Adds `parsl`, `openpyxl`, `mmh3` (present in the conda env, not listed in the yml) |

  The uv environment reproduces the CHP-134 outputs bit-for-bit (QC, bulk, and sphering were checked).
- **CellProfiler (`cellprofiler_env.yml`) and platemaps (`platemaps_env.yml`, used for `0.download_data`) (conda):** create these from their `.yml` files with `mamba env create -f <file>.yml`.

On Alpine, run `bash environments/hpc_create_envs.sh` from an `acompile` session to create or update every environment (conda and uv).
