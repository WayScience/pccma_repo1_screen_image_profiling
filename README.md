# Pediatric Cancer Cell Morphology Atlas REPO1 Drug Screens

This repository holds all of the pipelines and workflows for image analysis and image-based profiling for REPO1 drug screen for specific pediatric cancer cell lines.

## Profiling pipeline

Each screen's `3.process_features` folder turns the CellProfiler measurements into bulk and single-cell profiles, and its README describes every step: [CHP-134](./CHP-134_repo1_screen/3.process_features/README.md), [SK-N-AS](./SK-N-AS_repo1_screen/3.process_features/README.md).
[PROFILING_PIPELINE.md](./PROFILING_PIPELINE.md) has the full methods and settings.

## Environments

The environments are in the [environments](./environments/) folder.

- **Profiling (uv, repository root):** the profiling environment (`pyproject.toml`, `uv.lock`).
  Install [uv](https://docs.astral.sh/uv/getting-started/installation/), then from the repository root:

  ```bash
  uv sync --locked
  uv run pytest
  ```

  The shared bulk-profile pipeline runs in it: `run_pipeline.sh` for CHP-134 and SK-N-AS (see [PROFILING_PIPELINE.md](./PROFILING_PIPELINE.md)), and the tests.
  In it, the pooled bulk steps reproduce the existing CHP-134 and SK-N-AS bulk profiles exactly.
  `hpc_create_envs.sh` does not create it, so on Alpine also run `uv sync --locked` at the repository root.
  The pipeline has not yet been run on Alpine in this environment.

- **Preprocessing (uv, `environments/preprocessing/`):** records the package versions of the original conda environment.
  It is kept for now; whether it is retired or aligned with the root environment is still to be decided.

  ```bash
  uv sync --locked --project environments/preprocessing
  source environments/preprocessing/.venv/bin/activate
  ```

- **Preprocessing (conda, `preprocessing_env.yml`):** the original environment (`pccma_repo1_preprocessing_env`) that CHP-134 and SK-N-AS were first processed with.
  Their conversion scripts and the SK-N-AS HPC wrapper scripts still activate it.

  How it differs from `environments/preprocessing/`:

  | | conda (`preprocessing_env.yml`) | uv (`environments/preprocessing/`) |
  | --- | --- | --- |
  | Used for | CHP-134, SK-N-AS conversion and HPC runs | A uv record of those versions |
  | Versions | Only some packages pinned; the rest resolve at install time | Every package pinned in `uv.lock` |
  | pandas / numpy / scipy | yml pins `1.4.4` / `1.22` / `1.10.0`, but pip upgrades them when installing pycytominer 1.7.1 | `2.2.3` / `2.4.6` / `1.17.1` (what was actually installed in the conda env) |
  | Other | Includes `nb_conda_kernels` | Adds `parsl`, `openpyxl`, `mmh3` (present in the conda env, not listed in the yml) |

  `environments/preprocessing/` reproduces the CHP-134 outputs of the conda environment bit-for-bit (QC, bulk, and sphering were checked).
- **CellProfiler (`cellprofiler_env.yml`) and platemaps (`platemaps_env.yml`, used for `0.download_data`) (conda):** create these from their `.yml` files with `mamba env create -f <file>.yml`.

On Alpine, run `bash environments/hpc_create_envs.sh` from an `acompile` session to create or update every environment in `environments/` (conda and uv).
The root profiling environment needs `uv sync --locked` at the repository root as well.
