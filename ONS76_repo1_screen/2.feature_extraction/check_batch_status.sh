#!/bin/bash
# Reports the status of every row batch in row_batch_manifest.csv (does not submit anything):
#   complete         batch_complete.txt exists (CellProfiler finished and the SQLite checks passed)
#   queued/running   a job with this batch's name is in the queue
#   failed/partial   the output folder exists without batch_complete.txt (failed, timed out, or was cancelled)
#   not started      no output folder and not in the queue (e.g., never submitted)
# Failed/partial and not started batches are the ones to rerun: run cp_analysis_hpc_parent.sh again,
# which only submits those (leftover files from a failed run are removed by the child job before rerunning).
#
# Run from this folder (login node is fine): ./check_batch_status.sh

# must match job_prefix in cp_analysis_hpc_parent.sh
job_prefix="ONS76_fe"
row_batch_manifest="./row_batch_manifest.csv"

if [ ! -f "$row_batch_manifest" ]; then
    echo "Row batch manifest not found: ${row_batch_manifest}"
    exit 1
fi

# job names in the queue (empty if squeue is not available, e.g., off the cluster)
queued_jobs=$(squeue -u "$USER" -h -o "%j" 2>/dev/null)

complete=0
queued=0
failed=()
not_started=()
not_ready=0

while IFS=, read -r plate row batch_label loaddata_file first_image_set last_image_set image_set_count well_count is_contiguous status message; do
    if [ "$status" != "ready" ]; then
        not_ready=$((not_ready + 1))
        continue
    fi

    batch_dir="sqlite_outputs/${plate}/${batch_label}"
    if [ -f "${batch_dir}/batch_complete.txt" ]; then
        complete=$((complete + 1))
    elif grep -Fxq "${job_prefix}_${plate}_${batch_label}" <<< "$queued_jobs"; then
        queued=$((queued + 1))
    elif [ -d "$batch_dir" ]; then
        log_file="logs/${plate}_analysis_${batch_label}_run.log"
        if [ -f "$log_file" ]; then
            failed+=("${plate} ${batch_label} (log: ${log_file})")
        else
            failed+=("${plate} ${batch_label} (no CellProfiler log; check the run_CP_child-<job id>.out files)")
        fi
    else
        not_started+=("${plate} ${batch_label}")
    fi
done < <(tail -n +2 "$row_batch_manifest")

echo "Complete: ${complete}"
echo "Queued or running: ${queued}"
echo "Failed or partial: ${#failed[@]}"
echo "Not started: ${#not_started[@]}"
echo "Not ready in manifest (never submitted): ${not_ready}"

if [ "${#failed[@]}" -gt 0 ]; then
    echo
    echo "Failed or partial batches:"
    printf '  %s\n' "${failed[@]}"
fi
if [ "${#not_started[@]}" -gt 0 ]; then
    echo
    echo "Not started batches:"
    printf '  %s\n' "${not_started[@]}"
fi
if [ "${#failed[@]}" -gt 0 ] || [ "${#not_started[@]}" -gt 0 ]; then
    echo
    echo "To rerun only these batches: sbatch cp_analysis_hpc_parent.sh"
fi
