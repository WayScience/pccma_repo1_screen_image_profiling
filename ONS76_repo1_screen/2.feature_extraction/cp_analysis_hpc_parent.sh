#!/bin/bash
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --partition=acpu
#SBATCH --qos=cpu-normal
#SBATCH --account=amc-general
#SBATCH --time=15:00
#SBATCH --output=cp_parent-%j.out

# Submits one child job per ready row batch.
# Safe to rerun: batches that already finished (batch_complete.txt in their output folder) or that
# are still queued/running are skipped, so a rerun only submits batches that failed or never ran.
# Run ./check_batch_status.sh first to see which batches those are.

# job names start with the screen so batches from screens with the same plate names
# (e.g., Assay_Plate_1_1) are not mistaken for each other in the queue
job_prefix="ONS76_fe"

# activate cellprofiler environment
module load miniforge
conda init bash
conda activate pccma_repo1_cp_env

# convert all notebooks to python scripts (stop if this fails so stale scripts are not run)
jupyter nbconvert --to=script --FilesWriter.build_directory=nbconverted/ *.ipynb || { echo "nbconvert failed; no jobs submitted"; exit 1; }

# run the LoadData CSV creation script once before submitting jobs (stop if it fails so stale/partial CSVs are not submitted)
python nbconverted/0.create_loaddata_csvs.py --HPC || { echo "LoadData CSV creation failed; no jobs submitted"; exit 1; }

# use row batch ranges created with the LoadData CSVs
row_batch_manifest="./row_batch_manifest.csv"
if [ ! -f "$row_batch_manifest" ]; then
    echo "Row batch manifest not found: ${row_batch_manifest}; no jobs submitted"
    exit 1
fi

# job names already in the queue (pending or running), to avoid submitting a batch twice
queued_jobs=$(squeue -u "$USER" -h -o "%j")

submitted=0
already_complete=0
already_queued=0
not_ready=0
failed_submissions=()

# loop over each row batch and submit child jobs
# (process substitution keeps the counters in this shell, unlike piping into the loop)
while IFS=, read -r plate row batch_label loaddata_file first_image_set last_image_set image_set_count well_count is_contiguous status message; do
    if [ "$status" != "ready" ]; then
        echo "Skipping ${plate} ${batch_label}: ${status} ${message}"
        not_ready=$((not_ready + 1))
        continue
    fi

    if [ -f "sqlite_outputs/${plate}/${batch_label}/batch_complete.txt" ]; then
        already_complete=$((already_complete + 1))
        continue
    fi

    job_name="${job_prefix}_${plate}_${batch_label}"
    if grep -Fxq "$job_name" <<< "$queued_jobs"; then
        echo "Skipping ${plate} ${batch_label}: already queued or running"
        already_queued=$((already_queued + 1))
        continue
    fi

    # check job count for this user
    number_of_jobs=$(squeue -u "$USER" | wc -l)
    while [ "$number_of_jobs" -gt 990 ]; do
        sleep 1s
        number_of_jobs=$(squeue -u "$USER" | wc -l)
    done

    echo "Submitting ${plate} ${batch_label}: image sets ${first_image_set}-${last_image_set} (${image_set_count} image sets, ${well_count} wells)"
    if sbatch --job-name="$job_name" cp_analysis_hpc_child.sh "$loaddata_file" "$first_image_set" "$last_image_set" "$batch_label"; then
        submitted=$((submitted + 1))
    else
        echo "ERROR: sbatch failed for ${plate} ${batch_label}"
        failed_submissions+=("${plate} ${batch_label}")
    fi
done < <(tail -n +2 "$row_batch_manifest")

conda deactivate

echo "Submitted: ${submitted}"
echo "Already complete (skipped): ${already_complete}"
echo "Already queued or running (skipped): ${already_queued}"
echo "Not ready in manifest (skipped): ${not_ready}"

if [ "${#failed_submissions[@]}" -gt 0 ]; then
    echo "FAILED to submit ${#failed_submissions[@]} batch(es); rerun this script to submit them:"
    printf '  %s\n' "${failed_submissions[@]}"
    exit 1
fi

echo "All CellProfiler jobs submitted!"
