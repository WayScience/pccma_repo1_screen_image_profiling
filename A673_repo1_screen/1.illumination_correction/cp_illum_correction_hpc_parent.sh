#!/bin/bash
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --partition=acpu
#SBATCH --qos=cpu-normal
#SBATCH --account=amc-general
#SBATCH --time=15:00
#SBATCH --output=cp_parent-%j.out

# activate cellprofiler environment
module load miniforge
conda init bash
conda activate pccma_repo1_cp_env

# convert all notebooks to python scripts (stop if this fails so stale scripts are not run)
jupyter nbconvert --to=script --FilesWriter.build_directory=nbconverted/ *.ipynb || { echo "nbconvert failed; no jobs submitted"; exit 1; }

# run the LoadData CSV creation script once before submitting jobs (stop if it fails so stale/partial CSVs are not submitted)
python nbconverted/0.create_loaddata_csvs.py --HPC || { echo "LoadData CSV creation failed; no jobs submitted"; exit 1; }

# get all LoadData CSV files
mapfile -t loaddata_csvs < <(find ./loaddata_csvs -type f -name "*_loaddata.csv" | sed "s|^|$(pwd)/|")

echo "Number of LoadData CSV files: ${#loaddata_csvs[@]}"

for file in "${loaddata_csvs[@]}"; do
    echo "Found: $file"
done

# loop over each CSV and submit child jobs
for loaddata_file in "${loaddata_csvs[@]}"; do
    # skip plates that already have all 6 IC functions (e.g., the one-plate test or a rerun after
    # some plates failed), since the IC pipeline does not overwrite existing files and would fail
    plate_name="$(basename "$loaddata_file" _loaddata.csv)"
    illum_count=$(find "./illum_directory/${plate_name}" -maxdepth 1 -name "${plate_name}_Illum*.npy" 2>/dev/null | wc -l)
    if [ "$illum_count" -ge 6 ]; then
        echo "Skipping ${plate_name} (IC outputs already exist)"
        continue
    fi

    # check job count for this user
    number_of_jobs=$(squeue -u "$USER" | wc -l)
    while [ "$number_of_jobs" -gt 990 ]; do
        sleep 1s
        number_of_jobs=$(squeue -u "$USER" | wc -l)
    done
    sbatch cp_illum_correction_hpc_child.sh "$loaddata_file"
done

conda deactivate

echo "All CellProfiler jobs submitted!"
