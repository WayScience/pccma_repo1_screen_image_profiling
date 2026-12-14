"""The bulk calculations, on small tables whose answers can be worked out by hand."""
import numpy as np
import pandas as pd
import pytest
from profiling import bulk_utils

from conftest import REPO


def make_wells(values, plate="P1"):
    """One row per well, from {well: value}. Wells in columns 2 and 24 are DMSO controls; the others hold a compound."""
    wells = pd.DataFrame({"Metadata_Plate": plate, "Metadata_Well": list(values), "Cells_A": list(values.values())})
    is_control = wells.Metadata_Well.str[1:].isin(["02", "24"])
    wells["Metadata_Batch_Id"] = ("BRD-K" + wells.index.astype(str)).where(~is_control)
    wells["Metadata_Solvent"] = "DMSO"
    return wells


# ---- corrections ----

def test_align_control_columns_gives_both_columns_the_same_values():
    wells = make_wells({"A02": 1, "B02": 2, "C02": 3, "A24": 11, "B24": 12, "C24": 13})
    aligned = bulk_utils.align_control_columns(wells, ["Cells_A"], bulk_utils.NEGATIVE_CONTROL_QUERY)
    # the pooled values are 1, 2, 3, 11, 12, 13; each column gets their low, middle and high point
    assert aligned.Cells_A.tolist() == pytest.approx([1.5, 7, 12.5, 1.5, 7, 12.5])


def test_match_outer_columns_takes_the_values_of_the_compound_wells():
    wells = make_wells({"A03": 10, "B03": 20, "C03": 30, "A24": 2, "B24": 1, "C24": 3})
    matched = bulk_utils.match_outer_columns(wells, ["Cells_A"], layout=["layout_01"] * 6)
    assert matched.Cells_A.tolist() == pytest.approx([10, 20, 30, 20, 10, 30])   # column 24 keeps its order: B < A < C


def test_a_column_with_one_control_well_is_an_error():
    wells = make_wells({"A02": 1, "A24": 11, "B24": 12})
    with pytest.raises(ValueError, match="need at least 2"):
        bulk_utils.align_control_columns(wells, ["Cells_A"], bulk_utils.NEGATIVE_CONTROL_QUERY)


def full_plate():
    """Every well of columns 2 to 24 except 23, all with value 0, and a log cell count that differs between rows."""
    names = [f"{row}{column:02d}" for row in "ABCDEFGHIJKLMNOP" for column in [*range(2, 23), 24]]
    wells = make_wells(dict.fromkeys(names, 0.0))
    log_cell_count = wells.Metadata_Well.str[0].isin(list("ACEGIKMO")).to_numpy(dtype=float)   # 1 in every other row, else 0
    return wells, log_cell_count


def test_estimate_effects_finds_a_row_effect():
    wells, log_cell_count = full_plate()
    row = wells.Metadata_Well.str[0]
    is_compound = wells.Metadata_Batch_Id.notna()
    wells.loc[is_compound & (row == "A"), "Cells_A"] = 1
    wells.loc[is_compound & (row == "P"), "Cells_A"] = -1
    cell_count, position, _, _ = bulk_utils.estimate_effects(
        wells, ["Cells_A"], log_cell_count, bulk_utils.NEGATIVE_CONTROL_QUERY, layout=["layout_01"] * len(wells))
    # learned from the compound wells, applied to the control wells of the same row too
    np.testing.assert_allclose(position[:, 0], row.map({"A": 1, "P": -1}).fillna(0), atol=1e-9)
    np.testing.assert_allclose(cell_count, 0, atol=1e-9)


def test_estimate_effects_finds_a_cell_count_effect():
    wells, log_cell_count = full_plate()
    wells["Cells_A"] = 2 * log_cell_count
    cell_count, position, _, _ = bulk_utils.estimate_effects(
        wells, ["Cells_A"], log_cell_count, bulk_utils.NEGATIVE_CONTROL_QUERY, layout=["layout_01"] * len(wells))
    np.testing.assert_allclose(cell_count[:, 0], 2 * (log_cell_count - 0.5), atol=1e-9)   # relative to the plate's average of 0.5
    np.testing.assert_allclose(position, 0, atol=1e-9)


# ---- normalization and feature selection ----

def test_plate_scale_uses_the_median_and_mad_of_the_controls():
    wells = make_wells({"A02": 1, "B02": 2, "C02": 3, "A03": 2 + 1.4826 * 5})
    scale = bulk_utils.plate_scale(wells, ["Cells_A"], bulk_utils.NEGATIVE_CONTROL_QUERY)
    normalized = bulk_utils.apply_plate_scale(wells[["Cells_A"]].to_numpy(), wells.Metadata_Plate.to_numpy(), scale, ["Cells_A"])
    # control median 2 and MAD 1, so the compound well is 5 scaled MADs above the controls
    assert normalized[:, 0].tolist() == pytest.approx([-1 / 1.4826, 0, 1 / 1.4826, 5], abs=1e-4)


def test_select_features_drops_one_feature_per_filter():
    rng = np.random.default_rng(0)
    signal = rng.normal(size=200)
    wells = pd.DataFrame({
        "useful": rng.normal(size=200),
        "signal": signal,
        "copy_of_signal": signal + 0.01 * rng.normal(size=200),
        "mostly_zero": np.where(np.arange(200) < 2, 1.0, 0.0),
        "has_missing": np.where(np.arange(200) == 0, np.nan, rng.normal(size=200)),
    })
    selected = bulk_utils.select_features(wells, list(wells)).columns
    assert "useful" in selected
    assert ("signal" in selected) != ("copy_of_signal" in selected)   # one of the pair stays
    assert "mostly_zero" not in selected
    assert "has_missing" not in selected


# ---- which plates and wells there are ----

def test_a_missing_plate_is_an_error():
    with pytest.raises(ValueError, match="P2"):
        bulk_utils.check_plate_set(found=["P1"], expected=["P1", "P2"])


def test_a_missing_plate_only_warns_with_allow_partial():
    with pytest.warns(UserWarning, match="P2"):
        bulk_utils.check_plate_set(found=["P1"], expected=["P1", "P2"], allow_partial=True)


def test_plate_design_of_both_screens(cell_line):
    platemaps = REPO / f"{cell_line}_repo1_screen/0.download_data/metadata"
    design = bulk_utils.design_from_platemaps(platemaps / "barcode_platemap.csv", platemaps)
    assert (design.n_rows, design.n_columns) == (16, 24)
    assert design.control_columns == (2, 24)
    assert design.interior_columns == tuple(range(3, 23))
    assert design.outer_columns == (1, 2, 23, 24)


def read_design(folder, wells):
    """Write a screen with one platemap, from {well: "compound" or "control"}, and read its design."""
    pd.DataFrame({"Plate_Barcode": ["P1"], "File_Name": ["platemap.csv"]}).to_csv(folder / "barcode_platemap.csv", index=False)
    pd.DataFrame({
        "Well_Position": list(wells),
        "Batch_Id": ["BRD-K1" if kind == "compound" else None for kind in wells.values()],
        "Solvent": "DMSO",
    }).to_csv(folder / "platemap.csv", index=False)
    return bulk_utils.design_from_platemaps(folder / "barcode_platemap.csv", folder)


def test_plate_design_of_a_smaller_plate(tmp_path):
    design = read_design(tmp_path, {"A01": "control", "A02": "compound", "B03": "compound", "B04": "control"})
    assert (design.n_rows, design.n_columns) == (2, 4)
    assert design.control_columns == (1, 4)
    assert design.interior_columns == (2, 3)


def test_controls_and_compounds_in_the_same_column_are_an_error(tmp_path):
    with pytest.raises(ValueError, match="hold both controls and compounds"):
        read_design(tmp_path, {"A01": "control", "A02": "compound", "B02": "control"})


def test_a_gap_between_the_compound_columns_is_an_error(tmp_path):
    with pytest.raises(ValueError, match="must be consecutive"):
        read_design(tmp_path, {"A01": "control", "A02": "compound", "A04": "compound"})
