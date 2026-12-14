"""The screen configuration and the bulk steps."""
import dataclasses

import pandas as pd
import pytest
import yaml
from profiling import bulk_pipeline


# ---- configuration ----

def test_both_configurations_load(config_path, cell_line):
    assert bulk_pipeline.load_config(config_path).cell_line == cell_line


def test_a_missing_key_is_an_error(config_path):
    settings = yaml.safe_load(config_path.read_text())
    del settings["cell_line"]
    with pytest.raises(ValueError, match="missing keys.*cell_line"):
        bulk_pipeline.config_from_dict(settings)


def test_a_misspelled_key_is_an_error(config_path):
    settings = yaml.safe_load(config_path.read_text())
    settings["parameters"]["freq_cutt"] = 0.05
    with pytest.raises(ValueError, match="unknown keys.*freq_cutt"):
        bulk_pipeline.config_from_dict(settings)


def test_raw_profiles_come_from_the_first_folder_that_exists(config_path, tmp_path):
    settings = yaml.safe_load(config_path.read_text())
    settings["raw_profile_dirs"] = [str(tmp_path / "not_mounted"), str(tmp_path)]
    assert bulk_pipeline.config_from_dict(settings).raw_profile_dir == tmp_path


# ---- steps ----

def test_a_step_run_too_early_names_the_step_it_needs(config_path):
    config = bulk_pipeline.load_config(config_path)
    with pytest.raises(ValueError, match="`correct` needs the result of `pool_plates`"):
        bulk_pipeline.correct(config, None)


def write_cells(folder, plate, wells):
    """An annotated profile with one cell per entry of ``wells``."""
    pd.DataFrame({"Metadata_Plate": plate, "Metadata_Well": wells}).to_parquet(folder / f"{plate}_annotated.parquet")


def test_cells_are_counted_per_well_and_recounted_when_they_change(config_path, tmp_path, monkeypatch):
    monkeypatch.delenv("OVERWRITE", raising=False)
    config = dataclasses.replace(bulk_pipeline.load_config(config_path), annotated_dir=tmp_path, bulk_dir=tmp_path)

    write_cells(tmp_path, "P1", ["A01", "A01", "A02"])
    write_cells(tmp_path, "P2", ["B01"])
    counts = pd.read_csv(bulk_pipeline.count_cells_per_well(config))
    assert counts.to_numpy().tolist() == [["P1", "A01", 2], ["P1", "A02", 1], ["P2", "B01", 1]]

    write_cells(tmp_path, "P1", ["A01"])                # P1 has new cells
    (tmp_path / "P2_annotated.parquet").unlink()        # P2's cells are no longer here, so its earlier count stays
    counts = pd.read_csv(bulk_pipeline.count_cells_per_well(config))
    assert sorted(counts.to_numpy().tolist()) == [["P1", "A01", 1], ["P2", "B01", 1]]
