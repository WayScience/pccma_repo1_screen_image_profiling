# Shared illumination correction (IC) pipeline

[`illum_single_brightfield.cppipe`](./illum_single_brightfield.cppipe) is the CellProfiler pipeline every REPO1 screen uses in its `1.illumination_correction` module.

CHP-134 and SK-N-AS were processed with an earlier version that also measured blur and did not ignore flag skips on the last image set.
Measuring blur made the pipelines run unnecessarily longer as we do not export these metrics or use for flagging.
Removing the measurement improves speed significantly for further screens.
The IC functions are calculated the same way, so their outputs are equivalent.

## What it does

For each plate, it calculates one IC function per channel: the 5 Cell Painting channels (DNA, ER, RNA, AGP, Mito) plus **one** brightfield channel.
For screens that image more than one brightfield plane, only the middle plane (`Brightfield high`) is loaded, which is set in each screen's `load_data_config/config.yml`.

For each channel:

1. Downsample the images to 0.2x.
2. Calculate the IC function across all image sets in the plate (`Regular`, `All: Across cycles`, median filter of size 20).
3. Upsample the function back to full size (5x).
4. Save it on the last image set (cycle) as `<plate>_Illum<Channel>.npy`.

## Quality control

- Images are only flagged for saturation (`PercentMaximal` above 1% in any of the 5 Cell Painting channels).
  Flagged image sets are skipped, so they are not included in the IC functions, except for the last image set of the plate (see [below](#last-image-set-is-never-skipped)).

## Last image set is never skipped

FlagImage's `Ignore flag skips on last cycle?` is set to `Yes` now after processing CHP-134 and SK-N-AS screens.

**Why:** the IC functions are only saved on the last image set of the plate.
If that image set is saturated and gets skipped, the upsampled functions are never created, SaveImages fails, and no IC functions are saved for the plate.
CellProfiler can still exit without an error when this happens.
This happened for A673 plate `BR00152194`.
See [CellProfiler issue #5310](https://github.com/CellProfiler/CellProfiler/issues/5310) for details.

**Limitation:** if the last image set of a plate is saturated, it is still included in that plate's IC functions.
It is one image set out of about 3,456, so its effect on the averaged and smoothed functions should be negligible.
We cannot avoid this because of how CellProfiler restricts this part of the pipeline.
In feature extraction, the same image set is flagged and skipped again, so it has no row in the SQLite file and no features downstream.
