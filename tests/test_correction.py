from __future__ import annotations

import pickle
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import pytest

from scbrainage.constants import CANONICAL_CELL_TYPES
from scbrainage.correction import correct_batch


def _write_reference(path: Path) -> Path:
    genes = np.array(["G1", "G2"])
    metadata = pd.DataFrame(
        {
            "SampleID": ["F1", "F2", "T1", "T2"],
            "BrainDivision": ["Frontal", "Frontal", "Temporal", "Temporal"],
            "Age": [20.0, 40.0, 20.0, 40.0],
        }
    )
    payload: dict[str, object] = {"gene_name": genes, "metadata": metadata}
    values = np.array([[2.0, 4.0], [4.0, 6.0], [20.0, 30.0], [22.0, 32.0]])
    for cell_type in CANONICAL_CELL_TYPES:
        payload[cell_type] = {
            "X": values.copy(),
            "SampleID": metadata["SampleID"].to_numpy(),
        }
    with path.open("wb") as handle:
        pickle.dump(payload, handle)
    return path


def _pseudobulk(
    *,
    regions: list[str] | None = None,
    subset: list[object] | None = None,
    ages: list[float] | None = None,
) -> ad.AnnData:
    expression = np.array([[12.0, 22.0], [14.0, 24.0], [100.0, 200.0]])
    obs = pd.DataFrame(
        {
            "SampleID": ["S1", "S2", "S3"],
            "cell_type": ["Astrocyte"] * 3,
        },
        index=["S1::Astrocyte", "S2::Astrocyte", "S3::Astrocyte"],
    )
    if regions is not None:
        obs["Region"] = regions
    if subset is not None:
        obs["Control"] = subset
    if ages is not None:
        obs["Age"] = ages
    result = ad.AnnData(
        X=expression,
        obs=obs,
        var=pd.DataFrame(index=pd.Index(["G1", "G2"], name="gene")),
    )
    result.layers["counts"] = np.ones_like(expression)
    return result


def test_unknown_region_warns_and_falls_back_to_frontal(tmp_path: Path) -> None:
    reference = _write_reference(tmp_path / "reference.pkl")
    pseudobulk = _pseudobulk(
        regions=["Novel cortex"] * 3,
        subset=[True, True, False],
    )

    with pytest.warns(UserWarning, match=r"Unknown brain region.*Supported regions.*mapping"):
        corrected, offsets, summary = correct_batch(
            pseudobulk,
            reference_path=reference,
            region_column="Region",
            median_subset_column="Control",
            min_reference_samples=2,
        )

    np.testing.assert_allclose(corrected.layers["uncorrected_logcpm"], pseudobulk.X)
    np.testing.assert_allclose(corrected.X, [[2.0, 4.0], [4.0, 6.0], [90.0, 182.0]])
    assert corrected.obs["scbrainage_reference_region"].tolist() == ["Frontal"] * 3
    assert set(offsets["batch_offset"]) == {10.0, 18.0}
    assert summary.loc[0, "reference_region"] == "Frontal"
    assert not bool(summary.loc[0, "region_fallback"])


def test_region_mapping_and_inclusive_age_range(tmp_path: Path) -> None:
    reference = _write_reference(tmp_path / "reference.pkl")
    mapping = tmp_path / "regions.csv"
    pd.DataFrame(
        {"source_region": ["temporal cortex"], "target_region": ["Temporal"]}
    ).to_csv(mapping, index=False)
    pseudobulk = _pseudobulk(
        regions=["temporal cortex"] * 3,
        subset=[True, True, False],
        ages=[20.0, 40.0, 80.0],
    )

    corrected, _, summary = correct_batch(
        pseudobulk,
        reference_path=reference,
        region_column="Region",
        region_mapping_path=mapping,
        median_subset_column="Control",
        age_column="Age",
        min_reference_samples=2,
    )

    np.testing.assert_allclose(corrected.X[:2], [[20.0, 30.0], [22.0, 32.0]])
    assert summary.loc[0, "test_age_min"] == 20.0
    assert summary.loc[0, "test_age_max"] == 40.0
    assert summary.loc[0, "n_reference_used"] == 2
    assert not bool(summary.loc[0, "age_fallback"])


def test_invalid_boolean_subset_reports_raw_values(tmp_path: Path) -> None:
    reference = _write_reference(tmp_path / "reference.pkl")
    pseudobulk = _pseudobulk(subset=["yes", "no", "yes"])

    with pytest.raises(ValueError, match=r"only Boolean True/False.*yes=2.*no=1"):
        correct_batch(
            pseudobulk,
            reference_path=reference,
            median_subset_column="Control",
            min_reference_samples=2,
        )


def test_insufficient_region_and_age_references_fall_back(tmp_path: Path) -> None:
    reference = _write_reference(tmp_path / "reference.pkl")
    pseudobulk = _pseudobulk(
        regions=["Temporal"] * 3,
        subset=[True, True, False],
        ages=[20.0, 20.0, 80.0],
    )

    with pytest.warns(UserWarning) as warning_records:
        _, _, summary = correct_batch(
            pseudobulk,
            reference_path=reference,
            region_column="Region",
            median_subset_column="Control",
            age_column="Age",
            min_reference_samples=3,
        )

    messages = [str(record.message) for record in warning_records]
    assert any("falling back to Frontal" in message for message in messages)
    assert any("age-matched" in message for message in messages)
    assert summary.loc[0, "reference_region"] == "Frontal"
    assert bool(summary.loc[0, "region_fallback"])
    assert bool(summary.loc[0, "age_fallback"])


def test_dataframe_reference_aligns_columns_and_rejects_bad_labels(tmp_path: Path) -> None:
    from scbrainage.correction import _load_reference

    path = _write_reference(tmp_path / 'reference.pkl')
    expected, metadata = _load_reference(path, ['G2', 'G1'])
    with path.open('rb') as handle:
        payload = pickle.load(handle)
    for ct in CANONICAL_CELL_TYPES:
        entry = payload[ct]
        payload[ct] = pd.DataFrame(entry['X'], index=entry['SampleID'],
                                   columns=payload['gene_name']).iloc[:, ::-1]
    with path.open('wb') as handle:
        pickle.dump(payload, handle)
    actual, actual_metadata = _load_reference(path, ['G2', 'G1'])
    pd.testing.assert_frame_equal(metadata, actual_metadata)
    for ct in CANONICAL_CELL_TYPES:
        pd.testing.assert_frame_equal(expected[ct], actual[ct])
    payload['Astrocyte'].columns = ['G2', 'unexpected']
    with path.open('wb') as handle:
        pickle.dump(payload, handle)
    with pytest.raises(ValueError, match='genes do not match'):
        _load_reference(path, ['G2', 'G1'])
