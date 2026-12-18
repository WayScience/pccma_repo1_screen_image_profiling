"""The single-cell steps: correcting cells, selecting features, and running the three steps in order."""
import dataclasses
import json

import numpy as np
import pandas as pd
import pytest
from profiling import bulk_pipeline, single_cell_pipeline, single_cell_utils
from profiling.single_cell_utils import correct_cells, normalize_cells
from pycytominer import feature_select

from conftest import REPO


@pytest.fixture
def config(tmp_path, monkeypatch):
    """A screen with one plate of five cells, and the correction tables that the bulk steps would have written for it."""
    for name in ("PLATE_ID", "OVERWRITE", "VARIANT", "SCRATCH_DIR"):
        monkeypatch.delenv(name, raising=False)
    config = bulk_pipeline.load_config(REPO / "CHP-134_repo1_screen/3.process_features/screen_config_CHP134.yaml")
    config = dataclasses.replace(config, bulk_dir=tmp_path, annotated_dir=tmp_path, single_cell_dir=tmp_path)

    cells = pd.DataFrame({
        "Metadata_Plate": "P1",
        "Metadata_Well": ["A02", "A02", "A03", "A03", "H12"],   # H12 is not in the correction tables
        "Cells_A": [10.0, 12.0, 10.0, 14.0, 99.0],
        "Cells_Constant": 5.0,
    })
    wells = {"Metadata_Plate": "P1", "Metadata_Well": ["A02", "A03"]}
    shift = pd.DataFrame({**wells, "Cells_A": [1.0, 0.0], "Cells_Constant": 0.0})
    effects = pd.DataFrame({**wells, "Cells_A": [3.0, 4.0], "Cells_Constant": 0.0})
    scale = pd.DataFrame({"Metadata_Plate": "P1", "statistic": ["median", "scale"], "Cells_A": [2.0, 2.0], "Cells_Constant": [0.0, 1.0]})

    cells.to_parquet(tmp_path / "P1_annotated.parquet")
    tables = tmp_path / f"{config.screen_name}_correction"
    shift.to_parquet(f"{tables}_well_shift.parquet")
    effects.to_parquet(f"{tables}_well_effects.parquet")
    scale.to_parquet(f"{tables}_plate_scale_corrected.parquet")
    (tmp_path / f"{config.screen_name}_correction_features.json").write_text(json.dumps({"variant_features": ["Cells_A", "Cells_Constant"]}))
    return config


def test_cells_are_corrected_then_normalized(config, tmp_path):
    tables = single_cell_utils.load_tables(config.bulk_dir, config.screen_name)
    single_cell_utils.write_plate(tmp_path / "P1_annotated.parquet", tables, ["Cells_A"],
                                  [correct_cells, normalize_cells], tmp_path / "corrected.parquet")
    corrected = pd.read_parquet(tmp_path / "corrected.parquet")
    # (value + shift - effect - plate median) / plate scale
    expected = [
        (10 + 1 - 3 - 2) / 2,   # A02
        (12 + 1 - 3 - 2) / 2,   # A02
        (10 + 0 - 4 - 2) / 2,   # A03
        (14 + 0 - 4 - 2) / 2,   # A03
    ]
    assert corrected.Cells_A.tolist() == expected
    assert corrected.Metadata_Well.tolist() == ["A02", "A02", "A03", "A03"]   # the cell in H12 is gone


def test_the_three_steps_in_order(config, tmp_path):
    operations = [correct_cells, normalize_cells]
    single_cell_pipeline.summarize_cells(config, operations)
    single_cell_pipeline.feature_select(config)
    single_cell_pipeline.write_cells(config, operations)
    profiles = pd.read_parquet(tmp_path / "P1_sc_corrected_feature_selected.parquet")
    assert list(profiles) == ["Metadata_Plate", "Metadata_Well", "Cells_A"]   # the constant feature was not selected
    assert profiles.Cells_A.tolist() == [3, 4, 2, 4]


def test_writing_stops_for_a_file_with_other_features(config, tmp_path):
    operations = [correct_cells, normalize_cells]
    single_cell_pipeline.summarize_cells(config, operations)
    single_cell_pipeline.feature_select(config)
    pd.DataFrame({"Metadata_Well": ["A02"], "Cells_Old": [1.0]}).to_parquet(tmp_path / "P1_sc_corrected_feature_selected.parquet")
    with pytest.raises(ValueError, match="OVERWRITE=1"):
        single_cell_pipeline.write_cells(config, operations)


def test_feature_selection_stops_if_the_sample_size_changed(config):
    single_cell_pipeline.summarize_cells(config, [correct_cells, normalize_cells])
    settings = {**config.single_cell_parameters, "cells_sampled_per_plate": 5}
    with pytest.raises(ValueError, match="cells_sampled_per_plate = 5"):
        single_cell_pipeline.feature_select(dataclasses.replace(config, single_cell_parameters=settings))


def test_a_small_variance_survives_a_large_mean():
    rng = np.random.default_rng(0)
    cells = np.column_stack([1 + 0.001 * rng.normal(size=50_000), rng.normal(size=50_000)]).astype(np.float32)
    statistics = single_cell_utils.summarize_cells(cells, ["Cells_Small_Variance", "Cells_Other"], n_sample=1000)
    mean = statistics["sum"][0] / len(cells)
    variance = statistics["products"][0, 0] / len(cells) - mean ** 2
    assert variance == pytest.approx(cells[:, 0].astype(np.float64).var(), rel=1e-3)


def test_an_infinite_value_drops_only_its_feature():
    cells = np.array([[0, 1, 2], [1, 2, 4], [2, 4, 3], [3, 3, 1]], dtype=np.float32)
    cells[0, 0] = np.inf
    statistics = single_cell_utils.summarize_cells(cells, ["Cells_A", "Cells_B", "Cells_C"], n_sample=4)
    assert list(statistics["n_missing"]) == [1, 0, 0]
    assert np.isfinite(statistics["products"]).all()
    selected = single_cell_utils.select_features(single_cell_utils.combine_statistics([statistics]), freq_cut=0.5, unique_cut=0.01, min_variance=0,
                                                 correlation_threshold=1.0)["selected"]
    assert selected == ["Cells_B", "Cells_C"]


@pytest.mark.parametrize("correlation_threshold", [0.9, 0.5])
def test_feature_selection_equals_pycytominer_on_all_cells(correlation_threshold):
    rng = np.random.default_rng(0)
    n_cells = 3000
    signal = rng.normal(size=n_cells)
    cells = pd.DataFrame({
        "useful": rng.normal(size=n_cells),
        "signal": signal,
        "copy_of_signal": signal + 0.1 * rng.normal(size=n_cells),       # correlation 0.99
        "related_to_signal": signal + rng.normal(size=n_cells),          # correlation 0.7
        "whole_numbers": rng.integers(0, 10, size=n_cells).astype(float),
        "mostly_zero": np.where(rng.random(n_cells) < 0.99, 0, rng.normal(size=n_cells)),
        "tiny_variance": 1e-4 * rng.normal(size=n_cells),
        "has_missing": np.where(np.arange(n_cells) == 0, np.nan, rng.normal(size=n_cells)),
        "zero_or_one_on_first_plate": np.where(np.arange(n_cells) < 1000, np.arange(n_cells) % 2, rng.normal(size=n_cells)),
    }).astype(np.float32)
    features = list(cells)

    expected = feature_select(
        cells, features=features, na_cutoff=0, freq_cut=0.05, unique_cut=0.001, corr_threshold=correlation_threshold,
        operation=["drop_na_columns", "blocklist", "frequency_threshold", "variance_threshold", "correlation_threshold"],
    )
    plates = [cells[:1000], cells[1000:2000], cells[2000:]]
    statistics = [single_cell_utils.summarize_cells(plate.to_numpy(), features, n_sample=1000) for plate in plates]
    result = single_cell_utils.select_features(
        single_cell_utils.combine_statistics(statistics),
        freq_cut=0.05, unique_cut=0.001, min_variance=1e-6, correlation_threshold=correlation_threshold)

    assert result["selected"] == list(expected.columns)
    assert len(result["selected"]) == (5 if correlation_threshold == 0.9 else 4)
