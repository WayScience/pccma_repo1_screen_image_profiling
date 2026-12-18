import os
import sys

sys.path.append("../../utils")

from profiling import bulk_pipeline, single_cell_pipeline   # the profiling package, shared by every screen
from profiling.single_cell_utils import correct_cells, normalize_cells

config = bulk_pipeline.load_config("screen_config_CHP134.yaml")
print(config.cell_line, config.single_cell_parameters)

# which steps to run: all of them, unless the STEPS environment variable names some (run_pipeline.sh does this)
ALL_STEPS = ["correct_normalize_summarize", "feature_select", "correct_normalize_write"]
steps = [s for s in os.environ.get("STEPS", ",".join(ALL_STEPS)).split(",") if s]
assert set(steps) <= set(ALL_STEPS), f"STEPS must be a subset of {ALL_STEPS}, got {steps}"
print("running:", steps)

if "correct_normalize_summarize" in steps:
    single_cell_pipeline.summarize_cells(config, operations=[correct_cells, normalize_cells])

if "feature_select" in steps:
    single_cell_pipeline.feature_select(config)

if "correct_normalize_write" in steps:
    single_cell_pipeline.write_cells(config, operations=[correct_cells, normalize_cells])
