"""The single-cell steps: feature selection against pycytominer, and the three steps end to end on made-up plates."""
import dataclasses
import json

import numpy as np
import pandas as pd
import pytest
from profiling import bulk_pipeline as bp
from profiling import single_cell_pipeline as sc
from profiling import single_cell_utils as scu
from pycytominer import feature_select


def test_streaming_selection_equals_feature_select():
    rng = np.random.default_rng(1)
    n = 6000
    base = rng.standard_normal((n, 20))
    X = np.column_stack([base] + [base[:, [i]] * 0.97 + 0.15 * rng.standard_normal((n, 1)) for i in range(10)] +
                        [rng.standard_normal((n, 20))] +
                        [np.where(rng.random((n, 1)) < 0.99, 0.0, rng.standard_normal((n, 1))) for _ in range(5)] +
                        [np.round(rng.standard_normal((n, 1)) * 3) for _ in range(3)] +
                        [1e-4 * rng.standard_normal((n, 1)) for _ in range(2)] +
                        [np.where(rng.random((n, 1)) < 0.02, np.nan, rng.standard_normal((n, 1))) for _ in range(2)] +
                        [rng.standard_normal((n, 1)) for _ in range(8)])
    cols = [f"Cells_Feat_{i:02d}" for i in range(X.shape[1])]
    df = pd.DataFrame(X, columns=cols)
    df.insert(0, "Metadata_Plate", "p")
    ops = ["drop_na_columns", "blocklist", "frequency_threshold", "variance_threshold", "correlation_threshold"]
    ref = feature_select(profiles=df, features=cols, operation=ops, corr_threshold=0.9, freq_cut=0.05, unique_cut=0.01, na_cutoff=0)
    ref_features = [c for c in cols if c in ref.columns]
    parts = [scu.accumulate_statistics(X[i::3].astype(np.float32), cols) for i in range(3)]   # three "plates"
    got = scu.select_from_statistics(scu.combine_statistics(parts))["selected"]
    assert got == ref_features, f"streaming selection differs: only pycytominer {sorted(set(ref_features) - set(got))}, only streaming {sorted(set(got) - set(ref_features))}"


FEATURES = ["Cells_AreaShape_A", "Cells_AreaShape_B", "Nuclei_AreaShape_C", "Nuclei_AreaShape_Gap"]


@pytest.fixture
def screen(config_path, tmp_path, monkeypatch):
    """Two plates of made-up cells and the correction tables the bulk steps would have written for them."""
    for name in ("PLATE_ID", "OVERWRITE", "VARIANT", "SCRATCH_DIR"):
        monkeypatch.delenv(name, raising=False)
    config = dataclasses.replace(bp.load_config(config_path), bulk_dir=tmp_path / "bulk", annotated_dir=tmp_path / "cells",
                                 single_cell_dir=tmp_path / "sc")
    config.bulk_dir.mkdir()
    config.annotated_dir.mkdir()
    rng = np.random.default_rng(0)
    plates, wells = ["P1", "Assay_Plate_2"], ["A01", "A02", "B01"]
    keys = pd.DataFrame([(p, w) for p in plates for w in wells], columns=["Metadata_Plate", "Metadata_Well"])

    def table(values):
        return pd.concat([keys, pd.DataFrame(values.astype(np.float32), columns=FEATURES)], axis=1)

    shift, effects = table(0.3 * rng.normal(size=(6, 4))), table(0.3 * rng.normal(size=(6, 4)))
    scale = pd.DataFrame([{"Metadata_Plate": p, "statistic": s, **{f: v + i for i, f in enumerate(FEATURES)}}
                          for p in plates for s, v in (("median", 1.0), ("scale", 2.0))])
    name = f"{config.bulk_dir}/{config.screen_name}_correction_"
    shift.to_parquet(name + "well_shift.parquet")
    effects.to_parquet(name + "well_effects.parquet")
    scale.to_parquet(name + "plate_scale_corrected.parquet")
    (config.bulk_dir / f"{config.screen_name}_correction_features.json").write_text(json.dumps({"variant_features": FEATURES}))
    cells = {}
    for p in plates:
        n = 400
        a = rng.normal(size=n)
        df = pd.DataFrame({"Metadata_Plate": p.replace("_", " "), "Metadata_Well": rng.choice([*wells, "H12"], n), "Metadata_Site": 1,
                           FEATURES[0]: a, FEATURES[1]: a + 0.1 * rng.normal(size=n), FEATURES[2]: rng.normal(size=n), FEATURES[3]: rng.normal(size=n)})
        df.loc[0, FEATURES[3]] = np.nan   # one missing value: the feature must be dropped
        df.to_parquet(config.annotated_dir / f"{p}_annotated.parquet", index=False)
        cells[p] = df
    return config, cells, shift, effects, scale


def test_steps_end_to_end(screen):
    config, cells, shift, effects, scale = screen
    with pytest.raises(FileNotFoundError, match="run the feature_select step first"):
        sc.apply(config)
    with pytest.raises(FileNotFoundError, match="run the correct_stats step first"):
        sc.feature_select(config)
    sc.correct_stats(config)
    selected = json.loads(sc.feature_select(config).read_text())["selected"]
    assert FEATURES[3] not in selected and FEATURES[2] in selected
    sc.apply(config)
    for plate, raw in cells.items():
        out = pd.read_parquet(config.single_cell_dir / f"{plate}_sc_corrected_feature_selected.parquet")
        out["Metadata_Well"] = out["Metadata_Well"].astype(str)   # strings come back as categories
        raw = raw[raw.Metadata_Well != "H12"]   # a well the bulk tables do not have
        assert [c for c in out if not c.startswith("Metadata_")] == selected
        assert (out.Metadata_Well.to_numpy() == raw.Metadata_Well.to_numpy()).all()
        pick = lambda t: t[t.Metadata_Plate == plate].set_index("Metadata_Well")[selected]
        s = scale[scale.Metadata_Plate == plate].set_index("statistic")[selected]
        median = raw.groupby("Metadata_Well")[selected].median()
        expected = (median + pick(shift) - pick(effects) - s.loc["median"]) / s.loc["scale"]
        np.testing.assert_allclose(out.groupby("Metadata_Well")[selected].median(), expected.sort_index(), atol=1e-5)
    assert not list(config.single_cell_dir.glob("*.partial"))


def test_feature_selection_uses_the_configured_cutoffs(screen):
    config = screen[0]
    sc.correct_stats(config)
    n_selected = {}
    for threshold in (0.99, 0.5):
        settings = {**config.single_cell_parameters, "correlation_threshold": threshold}
        out = sc.feature_select(dataclasses.replace(config, single_cell_parameters=settings))
        n_selected[threshold] = len(json.loads(out.read_text())["selected"])
    assert n_selected == {0.99: 3, 0.5: 2}
