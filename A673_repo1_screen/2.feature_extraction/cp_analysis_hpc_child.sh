#!/bin/bash
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --mem=4G
#SBATCH --partition=acpu
#SBATCH --qos=cpu-normal
#SBATCH --account=amc-general
#SBATCH --time=16:00:00
#SBATCH --output=run_CP_child-%j.out

# 1 task at 4 GB RAM to run row-level batches on HPC.

# Each row batch has 24 wells with 216 image sets (9 FOVs per well).
# Resource test (BR00152194 row_A, job 37592982): TIMEOUT at 9 hours after 179 of 216 image sets
# (about 3 minutes per image set, so about 11 hours per row) at 4G with no OOM, so 4G is enough;
# 16 hours leaves about 45% headroom for denser rows.
# sacct/seff report memory at the 4G limit because file cache is counted, so the real peak of
# CellProfiler is logged below with /usr/bin/time -v ("Maximum resident set size" in run_CP_child-<jobid>.out).

# activate cellprofiler environment
module load miniforge
conda init bash
conda activate pccma_repo1_cp_env

# input csv and optional row batch range passed as arguments
csv=$1
first_image_set=$2
last_image_set=$3
batch_label=$4

# run your python analysis script with the input csv
# (wrapped in /usr/bin/time -v when available to log the real peak memory)
command=(python nbconverted/1.cp_analysis_hpc.py --input_csv "$csv")
if [ -x /usr/bin/time ]; then
    command=(/usr/bin/time -v "${command[@]}")
fi

if [ -n "$first_image_set" ]; then
    command+=(--first_image_set "$first_image_set")
fi
if [ -n "$last_image_set" ]; then
    command+=(--last_image_set "$last_image_set")
fi
if [ -n "$batch_label" ]; then
    command+=(--batch_label "$batch_label")
fi

# output folder for this batch (same as the notebook: sqlite_outputs/<plate>/<row batch>)
plate=$(basename "$csv" .csv)
plate=${plate%_loaddata_with_illum}
batch_output_dir="sqlite_outputs/${plate}/${batch_label}"

"${command[@]}" &
cp_pid=$!

# log memory and progress every 10 minutes so memory growth over the run (a leak) and the time
# per image set can be checked in run_CP_child-<jobid>.out (grep MEMLOG); rss_mb is the summed
# resident memory of CellProfiler and its child processes, without file cache
echo -e "MEMLOG\ttime\telapsed_min\trss_mb\toutline_images"
start_seconds=$(date +%s)
checks=0
while kill -0 "$cp_pid" 2>/dev/null; do
    # check every 10 seconds (so the job ends soon after CellProfiler), log every 60 checks (10 minutes)
    if [ $(( checks % 60 )) -eq 0 ]; then
        rss_mb=$(ps -eo pid=,ppid=,rss= | awk -v root="$cp_pid" '{parent[$1]=$2; rss[$1]=$3}
            END {total=0; for (pid in parent) {p=pid; while (p != "" && p != 0) {if (p == root) {total += rss[pid]; break}; p=parent[p]}}; printf "%.0f", total/1024}')
        outline_images=$(find "$batch_output_dir" -type f ! -name "*.sqlite" ! -name "*.txt" 2>/dev/null | wc -l)
        echo -e "MEMLOG\t$(date +%T)\t$(( ($(date +%s) - start_seconds) / 60 ))\t${rss_mb}\t${outline_images}"
    fi
    checks=$(( checks + 1 ))
    sleep 10
done

wait "$cp_pid"
# keep the exit code so a failed CellProfiler run marks this SLURM job as FAILED
status=$?

# deactivate conda environment
conda deactivate

if [ "$status" -ne 0 ]; then
    echo "CellProfiler analysis FAILED for: $csv ($batch_label) (exit code $status; see ./logs)"
    exit "$status"
fi

echo "CellProfiler analysis done for directory: $csv ($batch_label)"
