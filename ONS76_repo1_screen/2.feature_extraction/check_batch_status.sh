#!/bin/bash
# Reports the status of every row batch in row_batch_manifest.csv (does not submit anything):
#   complete         batch_complete.txt exists (CellProfiler finished and the SQLite checks passed)
#   queued/running   a job with this batch's name is in the queue
#   failed/partial   the output folder exists without batch_complete.txt (failed, timed out, or was cancelled)
#   not started      no output folder and not in the queue (e.g., never submitted)
# For failed/partial batches, the reason comes from the latest SLURM job for that batch (sacct), e.g.,
# timed out, out of memory, or failed with an exit code, with the files to look at.
# sacct looks back 30 days by default; to change it: SACCT_START=now-60days ./check_batch_status.sh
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

# latest SLURM job per batch job name: "<state>|<elapsed>|<job id>|<exit code>|<submit time>"
# (sacct's output order is not documented, so the most recent job is picked by submit time)
declare -A last_job
sacct_output=$(sacct -u "$USER" -X -n -P -S "${SACCT_START:-now-30days}" \
    -o JobName,JobID,State,Elapsed,ExitCode,Submit 2>&1)
sacct_status=$?
if [ "$sacct_status" -eq 0 ]; then
    accounting_available=true
    while IFS='|' read -r job_name job_id job_state elapsed exit_code submit_time; do
        [[ "$job_name" == "${job_prefix}_"* ]] || continue
        # submit times are ISO 8601 (YYYY-MM-DDTHH:MM:SS), so a string comparison orders them
        previous_submit_time=${last_job[$job_name]##*|}
        if [ -z "${last_job[$job_name]}" ] || [[ "$submit_time" > "$previous_submit_time" ]]; then
            last_job["$job_name"]="${job_state%% *}|${elapsed}|${job_id}|${exit_code}|${submit_time}"
        fi
    done <<< "$sacct_output"
else
    # e.g., sacct not available (off the cluster) or the accounting database is down:
    # do not report batches as having no SLURM record when the lookup itself failed
    accounting_available=false
    echo "Warning: SLURM accounting lookup failed (sacct exit code ${sacct_status}), so failure reasons are unavailable:"
    echo "  ${sacct_output}" | head -n 3
    echo
fi

# turn the latest SLURM job of a batch into a reason and what to check
failure_reason() {
    local job_name=$1 log_file=$2
    if [ "$accounting_available" != true ]; then
        echo "reason unavailable (SLURM accounting lookup failed); check ${log_file} and the run_CP_child-<job id>.out files"
        return
    fi
    if [ -z "${last_job[$job_name]}" ]; then
        echo "no SLURM record since ${SACCT_START:-now-30days}; check ${log_file} and the run_CP_child-<job id>.out files"
        return
    fi
    local job_state elapsed job_id exit_code submit_time
    IFS='|' read -r job_state elapsed job_id exit_code submit_time <<< "${last_job[$job_name]}"
    local out_file="run_CP_child-${job_id}.out"
    case "$job_state" in
        TIMEOUT) echo "TIMEOUT after ${elapsed} (job ${job_id}); raise --time in cp_analysis_hpc_child.sh if this repeats; progress: grep MEMLOG ${out_file}" ;;
        OUT_OF_MEMORY) echo "OUT_OF_MEMORY after ${elapsed} (job ${job_id}); raise --mem in cp_analysis_hpc_child.sh; memory: grep MEMLOG ${out_file}" ;;
        FAILED) echo "FAILED with exit code ${exit_code} after ${elapsed} (job ${job_id}); see ${out_file} and ${log_file}" ;;
        CANCELLED) echo "CANCELLED after ${elapsed} (job ${job_id}; by a user or the system, e.g., maintenance); rerun" ;;
        NODE_FAIL|PREEMPTED|BOOT_FAIL|DEADLINE) echo "${job_state} after ${elapsed} (job ${job_id}; cluster problem, not the pipeline); rerun" ;;
        COMPLETED) echo "job ${job_id} COMPLETED but batch_complete.txt is missing; see ${out_file}" ;;
        *) echo "${job_state} after ${elapsed} (job ${job_id}); see ${out_file} and ${log_file}" ;;
    esac
}

complete=0
queued=0
failed=()
failed_states=()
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
        reason=$(failure_reason "${job_prefix}_${plate}_${batch_label}" "$log_file")
        failed+=("${plate} ${batch_label}: ${reason}")
        job_state=${last_job["${job_prefix}_${plate}_${batch_label}"]%%|*}
        if [ "$accounting_available" != true ]; then
            failed_states+=("ACCOUNTING_UNAVAILABLE")
        else
            failed_states+=("${job_state:-NO_SLURM_RECORD}")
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
    echo "Failed or partial batches by reason:"
    printf '%s\n' "${failed_states[@]}" | sort | uniq -c | sed 's/^ */  /'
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
