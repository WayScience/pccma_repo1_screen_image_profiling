#!/usr/bin/env python
# coding: utf-8

# # Perform illumination correction using CellProfiler via HPC

# ## Import libraries

# In[ ]:


import argparse
import pathlib
import pprint

import cp_parallel

# check if in a jupyter notebook
try:
    cfg = get_ipython().config
    in_notebook = True
except NameError:
    in_notebook = False


# ## Set paths and variables

# In[ ]:


# directory where loaddata CSVs are located within the folder
loaddata_dir = pathlib.Path("./loaddata_csvs").resolve(strict=True)

if not in_notebook:
    print("Running as script")
    # set up arg parser
    parser = argparse.ArgumentParser(
        description="CellProfiler illumination correction for ONS76 REPO1 screen"
    )

    parser.add_argument(
        "--input_csv",
        type=str,
        help="Path to the LoadData CSV file to process images",
    )

    args = parser.parse_args()
    loaddata_csv = pathlib.Path(args.input_csv).resolve(strict=True)
else:
    print("Running in a notebook")
    loaddata_csv = pathlib.Path(f"{loaddata_dir}/BR00152035_loaddata.csv").resolve(
        strict=True
    )

# set the run type for the parallelization
run_name = "illumination_correction"

# set path for the shared CellProfiler IC pipeline (5 Cell Painting channels + 1 brightfield)
path_to_pipeline = pathlib.Path("../../shared_ic_pipeline/illum_single_brightfield.cppipe").resolve(strict=True)

# set main output dir for all plates if it doesn't exist
output_dir = pathlib.Path("./illum_directory")
output_dir.mkdir(exist_ok=True)


# ## Create dictionary to process data

# In[ ]:


# Extract name from LoadData CSV path (drop loaddata suffix to avoid issues getting plate name)
name = loaddata_csv.stem
if name.endswith("_loaddata"):
    name = name[: -len("_loaddata")]

# create plate info dictionary with all parts of the CellProfiler CLI command to run in parallel
plate_info_dictionary = {
    name: {
        "path_to_loaddata": loaddata_csv,
        "path_to_output": output_dir / name,
        "path_to_pipeline": path_to_pipeline,
    }
}

# view the dictionary to assess that all info is added correctly
pprint.pprint(plate_info_dictionary, indent=4)


# ## Perform illumination correction with CellProfiler
# 
# Note: This code cell was not ran as we prefer to perform CellProfiler processing tasks via `sh` file (bash script) which is more stable.

# In[ ]:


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

# CellProfiler can still exit 0 when saving fails at the end of a run (e.g., post-group
# SaveImages errors), so also check that all 6 IC functions were saved for the plate
# (see https://github.com/CellProfiler/CellProfiler/issues/5310)
expected_channels = ["DNA", "ER", "RNA", "AGP", "Mito", "Brightfield"]
missing_files = [
    f"{name}_Illum{channel}.npy"
    for channel in expected_channels
    if not (output_dir / name / f"{name}_Illum{channel}.npy").exists()
]
if missing_files:
    raise SystemExit(
        f"Missing IC functions for {name}: {', '.join(missing_files)}; see ./logs"
    )
print(f"All {len(expected_channels)} IC functions saved for {name}")

