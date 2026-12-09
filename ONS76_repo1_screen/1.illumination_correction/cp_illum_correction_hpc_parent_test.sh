#!/bin/bash
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --partition=acpu
#SBATCH --qos=cpu-normal
#SBATCH --account=amc-general
#SBATCH --time=30:00
#SBATCH --output=cp_parent_test-%j.out

# TEMPORARY test script -- submits illumination correction (IC) for ONE plate (instead of
# looping over all plates like cp_illum_correction_hpc_parent.sh) to measure the real wall
# time and peak memory now that blur is no longer calculated in the IC pipeline.
#
# The child job uses the resources in cp_illum_correction_hpc_child.sh (10G / 8 hours, the same as
# CHP-134 and SK-N-AS). A small follow-up job runs after the child finishes and writes the measured
# time and memory to ic_resource_test_<plate>.txt.
# Use that to right-size --mem/--time in cp_illum_correction_hpc_child.sh, then delete this script.
#
# Run from this folder: sbatch cp_illum_correction_hpc_parent_test.sh [plate]

# plate to test (default is a full plate with all 3456 image sets)
test_plate="${1:-BR00152035}"

# activate cellprofiler environment
module load miniforge
conda init bash
conda activate pccma_repo1_cp_env

# convert all notebooks to python scripts (stop if this fails so stale scripts are not run)
jupyter nbconvert --to=script --FilesWriter.build_directory=nbconverted/ *.ipynb || { echo "nbconvert failed; no jobs submitted"; exit 1; }

# create the LoadData CSVs (all plates, same as the full run) before submitting the test job (stop if it fails so stale/partial CSVs are not submitted)
python nbconverted/0.create_loaddata_csvs.py --HPC || { echo "LoadData CSV creation failed; no jobs submitted"; exit 1; }

loaddata_file="$(pwd)/loaddata_csvs/${test_plate}_loaddata.csv"
if [ ! -f "$loaddata_file" ]; then
    echo "LoadData CSV not found for test plate ${test_plate}: ${loaddata_file}"
    exit 1
fi
echo "Test plate: ${test_plate} ($(($(wc -l < "$loaddata_file") - 1)) image sets)"

# submit the IC child job for one plate (uses the resources set in the child script)
child_job_id=$(sbatch --parsable cp_illum_correction_hpc_child.sh "$loaddata_file")
echo "Submitted IC test job ${child_job_id} for ${test_plate}"

# after the child job ends (success or not), record its wall time and peak memory
report="$(pwd)/ic_resource_test_${test_plate}.txt"
report_job_id=$(sbatch --parsable --dependency=afterany:"${child_job_id}" \
    --partition=acpu --qos=cpu-normal --account=amc-general \
    --ntasks=1 --mem=1G --time=05:00 --output=/dev/null \
    --wrap="{ echo 'IC resource test: ${test_plate} (job ${child_job_id})'; \
        sacct -j ${child_job_id} --format=JobID,State,ExitCode,Elapsed,MaxRSS,ReqMem,Timelimit -P; \
        echo; seff ${child_job_id}; } > '${report}' 2>&1")
echo "Submitted report job ${report_job_id}; results will be written to ${report}"

conda deactivate
