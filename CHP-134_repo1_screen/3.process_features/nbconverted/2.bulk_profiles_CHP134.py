import dataclasses
import os
import pprint
import sys

sys.path.append("../../utils")

from profiling import bulk_pipeline   # the profiling package, shared by every screen

config = bulk_pipeline.load_config("screen_config_CHP134.yaml")
pprint.pprint(dataclasses.asdict(config), sort_dicts=False)

# which steps to run: all of them, unless the STEPS environment variable names some (run_pipeline.sh does this)
ALL_STEPS = ["annotate", "aggregate", "counts", "pool", "correct", "normalize", "feature_select"]
steps = [s for s in os.environ.get("STEPS", ",".join(ALL_STEPS)).split(",") if s]
assert set(steps) <= set(ALL_STEPS), f"STEPS must be a subset of {ALL_STEPS}, got {steps}"
print("running:", steps)

# Results of the whole-screen steps, filled in below as each one runs. They start as None so that running a step without
# the one before it stops with a message naming the missing step.
pooled = corrected = normalized = None

if "annotate" in steps:
    bulk_pipeline.annotate_plates(config)

if "aggregate" in steps:
    bulk_pipeline.aggregate_plates(config)

if "counts" in steps:
    bulk_pipeline.count_cells_per_well(config)

if "pool" in steps:
    pooled = bulk_pipeline.pool_plates(config)

if "correct" in steps:
    corrected = bulk_pipeline.correct(config, pooled)

if "normalize" in steps:
    normalized = bulk_pipeline.normalize(config, corrected)

if "feature_select" in steps:
    bulk_pipeline.feature_select(config, normalized)
