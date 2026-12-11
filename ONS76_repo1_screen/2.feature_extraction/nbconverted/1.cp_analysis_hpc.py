#!/usr/bin/env python
# coding: utf-8

# # Perform segmentation and feature extraction using CellProfiler
# 
# NOTE: Plates with IDs that have spaces will still have spaces in the paths but the respective LoadData CSV with illum function paths will not have spaces due to `pe2loaddata` bug. This means that the LoadData from the previous IC module will be different (includes space).

# ## Import libraries

# In[1]:


import argparse
import pathlib
import pprint
import sqlite3

import cp_parallel

# check if in a jupyter notebook
try:
    cfg = get_ipython().config
    in_notebook = True
except NameError:
    in_notebook = False


# ## Set paths and variables

# In[2]:


#  directory where loaddata CSVs are located within the folder
loaddata_dir = pathlib.Path("./loaddata_csvs/").resolve(strict=True)

if not in_notebook:
    print("Running as script")

    parser = argparse.ArgumentParser(
        description="CellProfiler segmentation and feature extraction"
    )

    parser.add_argument(
        "--input_csv",
        type=str,
        required=True,
        help="Path to the LoadData CSV file to process images",
    )
    parser.add_argument(
        "--first_image_set",
        type=int,
        required=False,
        help="First CellProfiler image set to process",
    )
    parser.add_argument(
        "--last_image_set",
        type=int,
        required=False,
        help="Last CellProfiler image set to process",
    )
    parser.add_argument(
        "--batch_label",
        type=str,
        required=False,
        help="Label for a row batch, e.g. row_A",
    )

    args = parser.parse_args()

    loaddata_csv = pathlib.Path(args.input_csv).resolve(strict=True)
    first_image_set = args.first_image_set
    last_image_set = args.last_image_set
    batch_label = args.batch_label

else:
    print("Running in a notebook")

    loaddata_csv = pathlib.Path(
        f"{loaddata_dir}/BR00152035_loaddata_with_illum.csv"
    ).resolve(strict=True)
    first_image_set = None
    last_image_set = None
    batch_label = None

# set the run type for the parallelization; include the row batch so each row job
# writes its own CellProfiler log (cp_parallel names logs <plate>_<run_name>_run.log
# and overwrites them, so row jobs for the same plate would replace each other's logs)
run_name = f"analysis_{batch_label}" if batch_label else "analysis"

# set path for CellProfiler pipeline
path_to_pipeline = pathlib.Path("./pipeline/analysis_ONS76.cppipe").resolve(
    strict=True
)

# set main output dir for all plates if it doesn't exist
output_dir = pathlib.Path("./sqlite_outputs")
output_dir.mkdir(exist_ok=True)


# ## Create dictionary to process data

# In[3]:


# Extract name from LoadData CSV path (drop loaddata suffix to avoid issues getting plate name)
name = loaddata_csv.stem
if name.endswith("_loaddata_with_illum"):
    name = name[: -len("_loaddata_with_illum")]

path_to_output = output_dir / name
if batch_label:
    # if batch label is provided, add it to the output path to keep batches separate per plate
    path_to_output = path_to_output / batch_label

# create plate info dictionary with all parts of the CellProfiler CLI command to run in parallel
plate_info_dictionary = {
    name: {
        "path_to_loaddata": loaddata_csv,
        "path_to_output": path_to_output,
        "path_to_pipeline": path_to_pipeline,
    }
}

if first_image_set is not None:
    plate_info_dictionary[name]["first_image_set"] = first_image_set
if last_image_set is not None:
    plate_info_dictionary[name]["last_image_set"] = last_image_set

# view the dictionary to assess that all info is added correctly
pprint.pprint(plate_info_dictionary, indent=4)


# ## Perform segmentation and feature extraction (analysis)
# 
# Note: This code cell was not ran as we prefer to perform CellProfiler processing tasks via `sh` file (bash script) which is more stable.

# In[ ]:


# skip this batch if an earlier run already finished it (the marker file is only written
# after every check below passes), so rerunning the parent script only redoes unfinished batches
complete_marker = path_to_output / "batch_complete.txt"
if complete_marker.exists():
    print(
        f"Batch already complete, skipping: {path_to_output} "
        f"({complete_marker.read_text().strip()})"
    )
    raise SystemExit(0)

# remove files left by an earlier run that failed or timed out (e.g., a partial SQLite file),
# because the pipeline never overwrites existing outputs, so a rerun would fail on them
# (only files directly in this batch's folder are removed, never other batches' folders)
leftover_files = (
    [file for file in path_to_output.iterdir() if file.is_file()]
    if path_to_output.exists()
    else []
)
if leftover_files:
    print(
        f"Removing {len(leftover_files)} file(s) from an earlier unfinished run in {path_to_output}"
    )
    for leftover_file in leftover_files:
        leftover_file.unlink()

results = cp_parallel.run_parallel(
    plate_info_dictionary=plate_info_dictionary,
    run_name=run_name,
    conserve_memory=True,
)

# cp_parallel only logs CellProfiler failures, so exit with an error here so the
# SLURM job is marked as FAILED instead of COMPLETED (see ./logs for details)
failed_runs = [result for result in results if result.returncode != 0]
if failed_runs:
    raise SystemExit(
        f"CellProfiler failed for {len(failed_runs)} of {len(results)} run(s); see ./logs"
    )

# CellProfiler can still exit 0 when part of a run fails (see the IC module and
# https://github.com/CellProfiler/CellProfiler/issues/5310), so also check that the
# SQLite file for this plate/batch was written and has image rows
# (CellProfiler creates the file at the start of the run, so existing alone is not enough)
sqlite_file = path_to_output / "alsf_morphology_features.sqlite"
if not sqlite_file.exists():
    raise SystemExit(f"SQLite file was not created: {sqlite_file}; see ./logs")
with sqlite3.connect(sqlite_file) as connection:
    image_rows = connection.execute("SELECT COUNT(*) FROM Per_Image").fetchone()[0]
if image_rows == 0:
    raise SystemExit(f"SQLite file has no image rows: {sqlite_file}; see ./logs")
print(f"SQLite file saved with {image_rows} image sets: {sqlite_file}")

# mark the batch as complete so reruns skip it and check_batch_status.sh reports it as done
complete_marker.write_text(f"{image_rows} image sets\n")

