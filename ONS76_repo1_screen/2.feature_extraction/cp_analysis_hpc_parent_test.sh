#!/bin/bash
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --partition=acpu
#SBATCH --qos=cpu-normal
#SBATCH --account=amc-general
#SBATCH --time=15:00
#SBATCH --output=cp_parent_test-%j.out

# TEMPORARY test script -- submits segmentation and feature extraction for ONE row batch
# (instead of every row batch of every plate like cp_analysis_hpc_parent.sh) to check that
# the resources requested in cp_analysis_hpc_child.sh (4G / 12 hours) are enough.
#
# A small follow-up job runs after the child finishes and writes the measured time and memory
# to fe_resource_test_<plate>_<row batch>.txt.
# Use that to right-size --mem/--time in cp_analysis_hpc_child.sh, then delete this script.
# If the test batch finishes, it is marked complete, so the full run (cp_analysis_hpc_parent.sh) skips it.
#
# Run from this folder: sbatch cp_analysis_hpc_parent_test.sh [plate] [row batch]

# plate and row batch to test (default is a full plate; a full row is 24 wells, 216 image sets)
test_plate="${1:-BR00152035}"
test_batch="${2:-row_A}"

# same job name format as cp_analysis_hpc_parent.sh, so the full run sees this job in the queue
job_prefix="ONS76_fe"

# activate cellprofiler environment
module load miniforge
conda init bash
conda activate pccma_repo1_cp_env

# convert all notebooks to python scripts (stop if this fails so stale scripts are not run)
jupyter nbconvert --to=script --FilesWriter.build_directory=nbconverted/ *.ipynb || { echo "nbconvert failed; no jobs submitted"; exit 1; }

# create the LoadData CSVs and row batch manifest (same as the full run) before submitting the test job
# (stop if it fails so stale/partial CSVs are not submitted)
python nbconverted/0.create_loaddata_csvs.py --HPC || { echo "LoadData CSV creation failed; no jobs submitted"; exit 1; }

row_batch_manifest="./row_batch_manifest.csv"
if [ ! -f "$row_batch_manifest" ]; then
    echo "Row batch manifest not found: ${row_batch_manifest}; no jobs submitted"
    exit 1
fi

# find the test row batch in the manifest
batch_line=$(awk -F, -v plate="$test_plate" -v batch="$test_batch" 'NR > 1 && $1 == plate && $3 == batch' "$row_batch_manifest")
if [ -z "$batch_line" ]; then
    echo "Row batch ${test_batch} for plate ${test_plate} not found in ${row_batch_manifest}; no jobs submitted"
    exit 1
fi
IFS=, read -r plate row batch_label loaddata_file first_image_set last_image_set image_set_count well_count is_contiguous status message <<< "$batch_line"
if [ "$status" != "ready" ]; then
    echo "Row batch ${test_batch} for plate ${test_plate} is not ready (${status} ${message}); no jobs submitted"
    exit 1
fi
# a finished batch would be skipped by the child job, so it cannot be used to measure resources
if [ -f "sqlite_outputs/${plate}/${batch_label}/batch_complete.txt" ]; then
    echo "Row batch ${test_batch} for plate ${test_plate} is already complete; pass another plate/row batch to test; no jobs submitted"
    exit 1
fi
job_name="${job_prefix}_${plate}_${batch_label}"
if squeue -u "$USER" -h -o "%j" | grep -Fxq "$job_name"; then
    echo "Row batch ${test_batch} for plate ${test_plate} is already queued or running; no jobs submitted"
    exit 1
fi
echo "Test batch: ${plate} ${batch_label}: image sets ${first_image_set}-${last_image_set} (${image_set_count} image sets, ${well_count} wells)"

# submit the child job for one row batch (uses the resources set in the child script)
child_job_id=$(sbatch --parsable --job-name="$job_name" cp_analysis_hpc_child.sh "$loaddata_file" "$first_image_set" "$last_image_set" "$batch_label") \
    || { echo "ERROR: sbatch failed for the test job; no jobs submitted"; exit 1; }
echo "Submitted feature extraction test job ${child_job_id} for ${plate} ${batch_label}"

# after the child job ends (success or not), record its wall time and peak memory
report="$(pwd)/fe_resource_test_${plate}_${batch_label}.txt"
report_job_id=$(sbatch --parsable --dependency=afterany:"${child_job_id}" \
    --partition=acpu --qos=cpu-normal --account=amc-general \
    --ntasks=1 --mem=1G --time=05:00 --output=/dev/null \
    --wrap="{ echo 'Feature extraction resource test: ${plate} ${batch_label} (job ${child_job_id})'; \
        sacct -j ${child_job_id} --format=JobID,State,ExitCode,Elapsed,MaxRSS,ReqMem,Timelimit -P; \
        echo; seff ${child_job_id}; } > '${report}' 2>&1") \
    || { echo "ERROR: sbatch failed for the report job; the test job ${child_job_id} is still running, check it with: seff ${child_job_id}"; exit 1; }
echo "Submitted report job ${report_job_id}; results will be written to ${report}"

conda deactivate
