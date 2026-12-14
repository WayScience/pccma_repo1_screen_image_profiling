"""The screen configuration and the step functions in profiling.bulk_pipeline."""
import pathlib

import pytest
import yaml
from profiling import bulk_pipeline as bp

from conftest import REPO


def test_screen_config_loads(config_path, cell_line):
    config = bp.load_config(config_path)
    assert config.cell_line == cell_line
    assert config.screen_name == f"{cell_line}_repo1_screen"


@pytest.mark.parametrize("change, message", [
    (lambda raw: raw.pop("cell_line"), "missing keys ['cell_line']"),
    (lambda raw: raw.update(plate_colums=24), "unknown keys ['plate_colums']"),
    (lambda raw: raw.update(raw_profile_dirs=[]), "raw_profile_dirs is empty"),
    (lambda raw: raw["parameters"].pop("freq_cut"), "parameters: missing keys ['freq_cut']"),
    (lambda raw: raw["parameters"].update(corr=0.9), "unknown keys ['corr']"),
    (lambda raw: raw["single_cell_parameters"].pop("min_variance"), "single_cell_parameters: missing keys ['min_variance']"),
])
def test_config_rejects_missing_unknown_and_empty_keys(config_path, change, message):
    raw = yaml.safe_load(config_path.read_text())
    change(raw)
    with pytest.raises(ValueError, match=message.replace("[", r"\[").replace("]", r"\]")):
        bp.config_from_dict(raw)


def test_raw_profile_dir_is_the_first_candidate_that_exists(config_path, tmp_path):
    raw = yaml.safe_load(config_path.read_text())
    present = tmp_path / "present"
    present.mkdir()
    config = bp.config_from_dict({**raw, "raw_profile_dirs": [str(tmp_path / "absent"), str(present), str(REPO)]})
    assert config.raw_profile_dir == present
    config = bp.config_from_dict({**raw, "raw_profile_dirs": [str(tmp_path / "absent"), str(tmp_path / "absent2")]})
    assert config.raw_profile_dir == tmp_path / "absent"   # none exists: the first, which the error then names


def test_whole_screen_steps_say_which_step_is_missing(config_path):
    config = bp.load_config(config_path)
    with pytest.raises(ValueError, match="`correct` needs the result of `pool_plates`"):
        bp.correct(config, None)
    with pytest.raises(ValueError, match="`normalize` needs the result of `correct`"):
        bp.normalize(config, None)
    with pytest.raises(ValueError, match="`feature_select` needs the result of `normalize`"):
        bp.feature_select(config, None)


def test_feature_select_uses_the_configured_cutoffs(config_path, tmp_path):
    import dataclasses

    import numpy as np
    import pandas as pd

    rng = np.random.default_rng(0)
    x = rng.standard_normal(200)
    wells = pd.DataFrame({
        "Metadata_Plate": "P1", "Metadata_Well": [f"A{i:03d}" for i in range(200)],
        "Metadata_Batch_Id": "BRD-K1", "Metadata_Solvent": "DMSO",
        "Cells_AreaShape_A": x, "Cells_AreaShape_B": x + 0.6 * rng.standard_normal(200), "Cells_AreaShape_C": rng.standard_normal(200),
    })
    features = [c for c in wells if c.startswith("Cells_")]
    normalized = bp.NormalizedProfiles(wells, wells, features, pd.Series({"P1": "L1"}))
    config = dataclasses.replace(bp.load_config(config_path), bulk_dir=tmp_path)
    kept = {}
    for threshold in (0.9, 0.5):   # A and B correlate at about 0.85
        config = dataclasses.replace(config, parameters={**config.parameters, "correlation_threshold": threshold})
        bp.feature_select(config, normalized)
        out = pd.read_parquet(tmp_path / f"{config.screen_name}_pooled_bulk_corrected_feature_selected.parquet")
        kept[threshold] = [c for c in out if c.startswith("Cells_")]
    assert kept[0.9] == features
    assert len(kept[0.5]) == 2


def test_counts_follow_the_current_cells_and_keep_plates_without_cells_here(config_path, tmp_path, monkeypatch):
    import dataclasses

    import pandas as pd

    monkeypatch.delenv("OVERWRITE", raising=False)
    config = dataclasses.replace(bp.load_config(config_path), bulk_dir=tmp_path / "bulk", annotated_dir=tmp_path)

    def write(plate, wells):
        pd.DataFrame({"Metadata_Plate": plate, "Metadata_Well": wells}).to_parquet(tmp_path / f"{plate}_annotated.parquet")

    def counts():
        out = pd.read_csv(bp.count_cells_per_well(config))
        return {(p, w): n for p, w, n in out.itertuples(index=False)}

    write("P1", ["A01", "A01", "A02"])
    write("P 2", ["B01"])
    assert counts() == {("P1", "A01"): 2, ("P1", "A02"): 1, ("P 2", "B01"): 1}
    write("P1", ["A01"])                             # P1 reprocessed: fewer cells, one well gone
    (tmp_path / "P 2_annotated.parquet").unlink()    # P 2's cells are no longer here
    assert counts() == {("P1", "A01"): 1, ("P 2", "B01"): 1}
