#!/bin/bash
#SBATCH --nodes=1
#SBATCH --ntasks=8
#SBATCH --partition=acpu
#SBATCH --qos=cpu-normal
#SBATCH --account=amc-general
#SBATCH --time=2:00:00
#SBATCH --output=envs-%j.out

# Adapted from Mike Lippincott's script in NF1_3D_organoid_profiling_pipeline repository on GitHub

# Run this on an acompile node (internet access is needed for pip/git installs):
#   acompile
#   bash hpc_create_envs.sh
# Existing environments are updated in place (mamba env update); missing ones are created.
# The conda environments come from the *.yml files, and the uv environments from every
# subfolder with a pyproject.toml (e.g., preprocessing/), synced exactly to their uv.lock.
# preprocessing_env.yml is the original conda environment CHP-134 and SK-N-AS were first processed with (kept as is).
# The profiling environment is the uv project at the repository root, which this script does not create: also run
# `uv sync --locked` there.

# run from the directory this script lives in so the *.yml files are found
cd "$(dirname "${BASH_SOURCE[0]}")" || exit 1

# git is required to pip install packages from GitHub (e.g., cp_parallel in the CellProfiler env)
if ! command -v git > /dev/null 2>&1; then
    echo "ERROR: git was not found on PATH; it is required to install packages from GitHub." >&2
    exit 1
fi

# uv is required for the uv environments (install it once with:
#   curl -LsSf https://astral.sh/uv/install.sh | sh)
# without it, only the conda environments are created
if command -v uv > /dev/null 2>&1; then
    have_uv=true
else
    have_uv=false
    echo "WARNING: uv was not found on PATH; skipping the uv environments." >&2
fi

module load miniforge

yaml_files=$(ls *.yml)

# read the first line of the yaml file
for yaml_file in $yaml_files; do
    # read the first line of the yaml file
    first_line=$(head -n 1 $yaml_file)
    # parse the first line to get the environment name
    environment_name=$(echo $first_line | cut -d ' ' -f 2)
    # check if the environment exists
    if conda env list | grep -q $environment_name; then
        mamba env update -f $yaml_file
    else
        mamba env create -f $yaml_file
    fi
done

if [ "$have_uv" = true ]; then
    # keep the uv download cache on scratch instead of the small home directory quota
    # (copy mode since the cache and the environments are on different filesystems)
    export UV_CACHE_DIR="${UV_CACHE_DIR:-/scratch/alpine/$USER/.uv_cache}"
    export UV_LINK_MODE=copy

    # create or update the uv environments (any subfolder containing a pyproject.toml)
    for project_dir in */; do
        if [ -f "${project_dir}pyproject.toml" ]; then
            if ! uv sync --locked --project "$project_dir"; then
                echo "ERROR: uv sync failed for ${project_dir}" >&2
                exit 1
            fi
        fi
    done
fi

echo "Environments created"
