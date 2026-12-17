#!/bin/bash
#
# Run the CHP-134 feature-processing pipeline, from the converted CellProfiler profiles to bulk and single-cell profiles.
# Each step is described in the comment above it, and in more detail in README.md next to this script.
#
# Usage (from this folder):  ./run_pipeline.sh
#   OVERWRITE=1      redo plates that already have output (by default every per-plate step skips them)
#   ALLOW_PARTIAL=1  run the whole-screen steps even if some plates failed (a deliberate run on some plates)
#   SCRATCH_DIR=...  where the single-cell steps put a temporary file (about 21 GB for the largest SK-N-AS plate)
#
# Steps (0.convert_cytotable is run before, on its own, with the convert_cytotable_*.sh scripts):
#   0b  0b.merge_profiles: join each plate's 16 row-batch files into one profile per plate
#   1   1.single_cell_qc (per plate): flag poor-quality cells with coSMicQC
#   2   2.bulk_profiles_CHP134 STEPS=annotate (per plate): drop the flagged cells, attach the platemap
#   2a  2.bulk_profiles_CHP134 STEPS=aggregate (per plate): median of each well's cells
#   2b  2.bulk_profiles_CHP134 STEPS=counts (screen): cells per well
#   2c  2.bulk_profiles_CHP134 STEPS=pool,correct,normalize,feature_select (screen): bulk profiles and the correction tables
#   3a  3.single_cell_profiles_CHP134 STEPS=correct_normalize_summarize (per plate): statistics of the corrected, normalized cells
#   3b  3.single_cell_profiles_CHP134 STEPS=feature_select (screen): select the single-cell features
#   3c  3.single_cell_profiles_CHP134 STEPS=correct_normalize_write (per plate): write the corrected, normalized cells
#
# CHP-134 was converted in 16 row batches per plate, so step 0b first joins each plate's pieces into one file.
# Each plate runs in its own python process, so its memory is released before the next plate starts.
# A step that fails is listed at the end, and the steps that need its output are skipped (a failed QC, aggregation or cell
# count skips steps 2c and 3, unless ALLOW_PARTIAL=1).
# Timing logs go to the output folders (timing_log*.csv).
#
# What differs between screens (folders, platemap columns, numerical settings) is in screen_config_CHP134.yaml.

set -uo pipefail

overwrite="${OVERWRITE:-}"

# -----------------------------
# Total runtime tracking (printed on exit, success or failure, via trap)
# -----------------------------
pipeline_start_time=$(date +%s)

print_total_time() {
    local elapsed=$(( $(date +%s) - pipeline_start_time ))
    echo "======================================"
    printf 'Total pipeline time: %dh %dm %ds\n' \
        $((elapsed / 3600)) $(((elapsed % 3600) / 60)) $((elapsed % 60))
    echo "======================================"
}
trap print_total_time EXIT

# -----------------------------
# Initialize environment
# -----------------------------
repo_root="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
if [ ! -x "$repo_root/.venv/bin/python" ]; then
    echo "uv environment not found at $repo_root/.venv; run 'uv sync' in $repo_root first; aborting."
    exit 1
fi
source "$repo_root/.venv/bin/activate"

failed_plates=()

# convert notebooks to scripts
jupyter nbconvert --to script --output-dir=nbconverted/ *.ipynb
if [ $? -ne 0 ]; then
    echo "jupyter nbconvert FAILED; aborting pipeline before QC."
    exit 1
fi

# -----------------------------
# Step 0b: merge the row batches (0b.merge_profiles).
# CHP-134 was processed in 16 row batches per plate (rows A to P), and 0.convert_cytotable wrote one parquet per batch
# (432 files). This joins each plate's 16 files into data/merged_profiles/<plate>.parquet, the raw profile the next steps
# read. The pipeline stops here if any plate cannot be merged, so no later step runs on part of a plate.
# -----------------------------
echo "======================================"
echo "Step 0b: 0b.merge_profiles.ipynb"
echo "======================================"
OVERWRITE="$overwrite" python nbconverted/0b.merge_profiles.py
if [ $? -ne 0 ]; then
    echo "0b.merge_profiles.py FAILED (incomplete merge); aborting pipeline before QC."
    exit 1
fi

# -----------------------------
# Step 1: single-cell quality control (1.single_cell_qc, run once per plate with papermill).
# coSMicQC flags poorly segmented cells. Each condition compares a cell's feature values with the rest of the plate as
# z-scores; a cell is flagged when it passes every cut-off of the condition (above a positive cut-off, below a negative one):
#   nuclei_clustered:        Nuclei_Intensity_MassDisplacement_DNA > 0.7 and Nuclei_Intensity_IntegratedIntensity_DNA > 1.5
#                            (two or more nuclei segmented as one)
#   missegmented_nuclei:     Nuclei_AreaShape_Solidity < -2.5 (irregular nucleus outlines)
#   background_segmentation: Nuclei_Intensity_IntegratedIntensity_DNA < -1.8 (background segmented as a nucleus)
#   cell_outliers:           Cells_Intensity_IntegratedIntensity_DNA > 2 (cells with abnormally bright DNA)
# Writes data/qc_results/<plate>_qc_annotations.parquet: one row per cell, its identifiers and one flag per condition.
# Cells are not removed here; step 2 drops every cell with any flag.
# -----------------------------
echo "======================================"
echo "Step 1: 1.single_cell_qc.ipynb (papermill, per plate)"
echo "======================================"

qc_notebook_dir="./executed_notebooks/1.single_cell_qc"
mkdir -p "$qc_notebook_dir"

# The plates come from raw_profile_dirs in the screen's configuration, the same place the notebook reads them from.
mapfile -t plate_ids < <(python -c 'import sys; sys.path.insert(0, "../../utils"); from profiling import bulk_pipeline as bp
for plate in bp.plate_names(bp.load_config("screen_config_CHP134.yaml")): print(plate)')

echo "Number of plates found: ${#plate_ids[@]}"
if [ ${#plate_ids[@]} -eq 0 ]; then
    echo "No raw profiles found (see raw_profile_dirs in screen_config_CHP134.yaml); aborting, so that no step runs on earlier outputs."
    exit 1
fi

for plate_id in "${plate_ids[@]}"; do
    qc_output="./data/qc_results/${plate_id}_qc_annotations.parquet"
    executed_notebook="${qc_notebook_dir}/${plate_id}.ipynb"

    if [ -f "$qc_output" ] && [ -z "$overwrite" ]; then
        echo "✅ ${plate_id} already QC'd (found ${qc_output})"
        continue
    fi

    echo ">>> Running QC for ${plate_id}"
    # render_diagnostics=False skips the per-condition CytoDataFrame image
    # previews, which pull crops off the bandicoot network mount and are only
    # useful for interactive review -- the QC annotations export at the
    # bottom of the notebook doesn't depend on them. Leaving this on for a
    # batch run across many plates is what causes each plate to take a very
    # long time (or effectively hang) here.
    papermill 1.single_cell_qc.ipynb "$executed_notebook" \
        -p plate_id "$plate_id" \
        -p render_diagnostics False
    exit_code=$?

    if [ "$exit_code" -ne 0 ]; then
        echo "QC FAILED for plate: ${plate_id} (exit code $exit_code)"
        failed_plates+=("qc:${plate_id}")
    else
        echo "QC done for plate: ${plate_id}"
    fi
done

# -----------------------------
# Step 2: annotate (2.bulk_profiles STEPS=annotate, one plate per process).
# Reads the plate's raw profile and its QC flags, drops every flagged cell (matched by well, site and nucleus centre),
# and attaches the platemap (compound batch ID and solvent per well) with pycytominer's annotate.
# Writes data/annotated_profiles/<plate>_annotated.parquet: the quality-controlled cells that every later step starts from.
# Skips plates without QC flags.
# -----------------------------
echo "======================================"
echo "Step 2: 2.bulk_profiles_CHP134.ipynb STEPS=annotate (one plate at a time)"
echo "======================================"

for plate_id in "${plate_ids[@]}"; do
    annotated_output="./data/annotated_profiles/${plate_id}_annotated.parquet"

    if [ -f "$annotated_output" ] && [ -z "$overwrite" ]; then
        echo "✅ ${plate_id} already annotated (found ${annotated_output})"
        continue
    fi

    echo ">>> Annotating ${plate_id}"
    STEPS=annotate PLATE_ID="$plate_id" OVERWRITE="$overwrite" python nbconverted/2.bulk_profiles_CHP134.py
    exit_code=$?

    if [ "$exit_code" -ne 0 ]; then
        echo "Annotation FAILED for plate: ${plate_id} (exit code $exit_code)"
        failed_plates+=("annotate:${plate_id}")
    else
        echo "Annotation done for plate: ${plate_id}"
    fi
done

# -----------------------------
# Step 2a: aggregate (2.bulk_profiles STEPS=aggregate, one plate per process).
# The median of every feature over the cells of each well (pycytominer's aggregate), keeping the platemap columns.
# Writes data/bulk_profiles/<plate>_bulk_aggregated.parquet: one row per well, not yet corrected or normalized.
# Skips plates that are not annotated.
# -----------------------------
echo "======================================"
echo "Step 2a: 2.bulk_profiles_CHP134.ipynb STEPS=aggregate (one plate at a time)"
echo "======================================"

for plate_id in "${plate_ids[@]}"; do
    bulk_output="./data/bulk_profiles/${plate_id}_bulk_aggregated.parquet"

    if [ -f "$bulk_output" ] && [ -z "$overwrite" ]; then
        echo "✅ ${plate_id} already aggregated (found ${bulk_output})"
        continue
    fi

    echo ">>> Running aggregation for ${plate_id}"
    STEPS=aggregate PLATE_ID="$plate_id" OVERWRITE="$overwrite" python nbconverted/2.bulk_profiles_CHP134.py
    exit_code=$?

    if [ "$exit_code" -ne 0 ]; then
        echo "Aggregation FAILED for plate: ${plate_id} (exit code $exit_code)"
        failed_plates+=("aggregate:${plate_id}")
    else
        echo "Aggregation done for plate: ${plate_id}"
    fi
done

# -----------------------------
# Step 2b: count cells per well (2.bulk_profiles STEPS=counts, whole screen).
# Counts the quality-controlled cells in every well from the annotated profiles (only the plate and well columns are read),
# for the cell-count effect in step 2c. Every plate with an annotated profile is recounted.
# Writes data/bulk_profiles/<screen>_well_cell_counts.csv.
# -----------------------------
echo "======================================"
echo "Step 2b: 2.bulk_profiles_CHP134.ipynb STEPS=counts (whole screen)"
echo "======================================"

echo ">>> Counting cells per well for the whole screen"
STEPS=counts OVERWRITE="$overwrite" python nbconverted/2.bulk_profiles_CHP134.py
exit_code=$?

if [ "$exit_code" -ne 0 ]; then
    echo "Cell counting FAILED (exit code $exit_code)"
    failed_plates+=("well_cell_counts:whole_screen")
else
    echo "Cell counting done for whole screen"
fi

# -----------------------------
# Step 2c: bulk profiles (2.bulk_profiles STEPS=pool,correct,normalize,feature_select, whole screen).
# Four steps that pass the data to each other in memory and always recompute:
#   pool:           stack every plate's wells; drop empty wells and features missing or infinite in any well.
#                   Stops if a plate in the barcode-to-platemap file has no aggregated profile (unless ALLOW_PARTIAL=1).
#   correct:        1. in each plate, map the DMSO wells of columns 2 and 24 onto one shared distribution (the two
#                      columns differ by a plate-specific offset);
#                   2. map every outer column (1, 2, 23, 24) onto the distribution of the compound wells in columns 3-22
#                      of plates with the same layout;
#                   3. keep only the features that vary in the DMSO wells of every plate;
#                   4. estimate and subtract the cell-count effect and the row and column (plate position) effect.
#   normalize:      per plate, subtract the DMSO median and divide by 1.4826 x the DMSO MAD (pycytominer's RobustMAD),
#                   then rank-transform every feature to a normal distribution (pycytominer's inverse normal transform).
#   feature_select: pycytominer's frequency, correlation (0.9), blocklist and missing-value filters.
# Writes to data/bulk_profiles: the bulk profiles (<screen>_pooled_bulk_corrected_feature_selected.parquet, and _base_
# without part 4 of correct), and the correction tables the single-cell steps apply (<screen>_correction_*).
# Skipped if a plate's QC or aggregation, or the cell counts, failed (unless ALLOW_PARTIAL=1): otherwise it could use
# a partial screen, or cells annotated from an earlier QC run.
# -----------------------------
echo "======================================"
echo "Step 2c: 2.bulk_profiles_CHP134.ipynb STEPS=pool,correct,normalize,feature_select (whole screen)"
echo "======================================"

# A failed aggregation or cell count would make 2c process a partial screen (or stale counts) without saying so, and
# overwrite the earlier whole-screen files with it. Skip 2c unless ALLOW_PARTIAL is set (a deliberate partial run).
blocking_failures=()
for failure in ${failed_plates[@]+"${failed_plates[@]}"}; do
    case "$failure" in
        qc:*|aggregate:*|well_cell_counts:*) blocking_failures+=("$failure") ;;
    esac
done

if [ ${#blocking_failures[@]} -gt 0 ] && [ -z "${ALLOW_PARTIAL:-}" ]; then
    echo "Skipping pooled bulk processing: earlier steps failed for ${blocking_failures[*]}"
    echo "(fix them and rerun, or set ALLOW_PARTIAL=1 to process the plates that finished)"
    failed_plates+=("pooled_bulk_processing:skipped")
else
    echo ">>> Running pooled bulk processing for the whole screen"
    STEPS=pool,correct,normalize,feature_select python nbconverted/2.bulk_profiles_CHP134.py
    exit_code=$?

    if [ "$exit_code" -ne 0 ]; then
        echo "Pooled bulk processing FAILED (exit code $exit_code)"
        failed_plates+=("pooled_bulk_processing:whole_screen")
    else
        echo "Pooled bulk processing done for whole screen"
    fi
fi

# -----------------------------
# Step 3: single-cell profiles (3.single_cell_profiles, after step 2c).
# Every cell gets the same corrections and normalization as its well's bulk profile, from the tables of step 2c:
#   correct_cells:   add the well's shift (parts 1-2 of correct) and subtract its cell-count and position effects (part 4);
#   normalize_cells: subtract the plate's DMSO median and divide by its scale.
# So the median of a well's cells equals its bulk profile before the rank transform. Cells get no rank transform.
# Features are selected over all cells of the screen, which do not fit in memory, so the cells are processed twice:
#   3a correct_normalize_summarize (per plate): correct and normalize every cell; keep statistics of them (sums and
#      cross-products, for the variance and correlation filters) and a fixed random sample of 10,000 cells (for the
#      frequency filter). Writes data/single_cell_profiles/<plate>_sc_corrected_stats.pkl.
#   3b feature_select (screen): add up the plates' statistics and run pycytominer's missing-value, frequency, blocklist,
#      variance and correlation (0.9) filters. Writes data/bulk_profiles/<screen>_sc_selected_features_corrected.json.
#   3c correct_normalize_write (per plate): correct and normalize every cell again and write the selected features.
#      Writes data/single_cell_profiles/<plate>_sc_corrected_feature_selected.parquet.
# Skipped if step 2c failed (the tables would be from an earlier run); 3b is skipped if any plate has no statistics, and 3c
# if 3b failed.
# -----------------------------
single_cell_per_plate() {   # run one per-plate step for every plate; returns 1 if any failed
    local step="$1" plate_id any_failed=0
    for plate_id in "${plate_ids[@]}"; do
        echo ">>> Single-cell ${step} for ${plate_id}"
        if STEPS="$step" PLATE_ID="$plate_id" OVERWRITE="$overwrite" python nbconverted/3.single_cell_profiles_CHP134.py; then
            echo "Single-cell ${step} done for plate: ${plate_id}"
        else
            echo "Single-cell ${step} FAILED for plate: ${plate_id}"
            failed_plates+=("single_cell_${step}:${plate_id}")
            any_failed=1
        fi
    done
    return "$any_failed"
}

run_single_cell=1
for failure in ${failed_plates[@]+"${failed_plates[@]}"}; do
    case "$failure" in
        pooled_bulk_processing:*) run_single_cell="" ;;
    esac
done

echo "======================================"
echo "Step 3: 3.single_cell_profiles_CHP134.ipynb (correct_normalize_summarize per plate, feature_select, correct_normalize_write per plate)"
echo "======================================"
if [ -z "$run_single_cell" ]; then
    echo "Skipping the single-cell steps: pooled bulk processing did not succeed."
    failed_plates+=("single_cell:skipped")
elif ! single_cell_per_plate correct_normalize_summarize; then
    echo "Skipping single-cell feature selection and writing the cells: some plates have no statistics."
elif ! STEPS=feature_select python nbconverted/3.single_cell_profiles_CHP134.py; then
    echo "Single-cell feature selection FAILED; not writing the cells."
    failed_plates+=("single_cell_feature_select:whole_screen")
else
    single_cell_per_plate correct_normalize_write
fi

deactivate

echo "======================================"
echo "Pipeline finished."
if [ ${#failed_plates[@]} -gt 0 ]; then
    echo "Failures:"
    printf '  %s\n' "${failed_plates[@]}"
    exit 1
fi

echo "✅ All steps completed successfully."
