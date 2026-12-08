#!/bin/bash
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --mem=10G
#SBATCH --partition=amilan
#SBATCH --qos=normal
#SBATCH --account=amc-general
#SBATCH --time=08:00:00
#SBATCH --output=run_CP_child-%j.out

# 1 task at 10GB RAM for the core for 8 hours (same as CHP-134 and SK-N-AS; right-size after the one-plate test)

# activate cellprofiler environment
module load miniforge
conda init bash
conda activate pccma_repo1_cp_env

# input csv  passed as first argument
csv=$1

# run your python illumination correction script with the input csv
python nbconverted/1.cp_illum_correction_hpc.py --input_csv "$csv"
# keep the exit code so a failed CellProfiler run marks this SLURM job as FAILED
status=$?

# deactivate conda environment
conda deactivate

if [ "$status" -ne 0 ]; then
    echo "CellProfiler illumination correction FAILED for: $csv (exit code $status; see ./logs)"
    exit "$status"
fi

echo "CellProfiler illumination correction done for directory: $csv"
