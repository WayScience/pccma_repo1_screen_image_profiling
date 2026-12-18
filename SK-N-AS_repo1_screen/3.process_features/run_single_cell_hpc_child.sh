#!/bin/bash
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --partition=acpu
#SBATCH --qos=cpu-normal
#SBATCH --account=amc-general
#SBATCH --mem=256G
#SBATCH --time=06:00:00
#SBATCH --output=run_single_cell_child-%j.out

# One step of 3.single_cell_profiles_SKNAS for one plate. Usage:
#   STEPS=correct_normalize_summarize  sbatch run_single_cell_hpc_child.sh <plate_id>   # statistics of the plate's cells
#   (then once, when every plate has statistics: STEPS=feature_select python nbconverted/3.single_cell_profiles_SKNAS.py)
#   STEPS=correct_normalize_write          sbatch run_single_cell_hpc_child.sh <plate_id>   # corrected cells, selected features only
# Needs the whole-screen bulk outputs (data/bulk_profiles). Optional: OVERWRITE=1, SCRATCH_DIR (needs about 21 GB for the
# largest plate). Not yet run on Alpine.

module load miniforge
conda init bash
conda activate pccma_repo1_preprocessing_env
export LD_LIBRARY_PATH="$CONDA_PREFIX/lib:$LD_LIBRARY_PATH"

plate_id=${1:?usage: STEPS=<step> sbatch run_single_cell_hpc_child.sh <plate_id>}
: "${STEPS:?set STEPS=correct_normalize_summarize or STEPS=correct_normalize_write}"

PLATE_ID="$plate_id" STEPS="$STEPS" OVERWRITE="${OVERWRITE:-}" python nbconverted/3.single_cell_profiles_SKNAS.py
exit_code=$?

conda deactivate
exit $exit_code
