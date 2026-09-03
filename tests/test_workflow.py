from __future__ import annotations

import pickle
from pathlib import Path
from types import SimpleNamespace

import anndata as ad
import numpy as np
import pandas as pd
import pytest
from sklearn.linear_model import LinearRegression

from scbrainage.annotation import (
    _prediction_series,
    _rename_celltypist_microglia_class,
    choose_celltypist_gene_names,
)
from scbrainage.cli import main
from scbrainage.constants import CANONICAL_CELL_TYPES
from scbrainage.pipeline import run_pipeline
from scbrainage.utils import canonicalize_user_labels, validate_raw_counts


def _write_models(directory: Path) -> tuple[Path, Path]:
    genes = np.array(["G1", "G2", "G3"])
    training_x = np.array(
        [
            [16.0, 17.0, 18.0],
            [17.0, 18.0, 19.0],
            [18.0, 19.0, 20.0],
            [19.0, 20.0, 21.0],
        ]
    )
    training_y = np.array([20.0, 40.0, 60.0, 80.0])
    model_payload: dict[str, object] = {"gene_name": genes}
    loess_payload: dict[str, object] = {}
    for cell_type in CANONICAL_CELL_TYPES:
        model_payload[cell_type] = LinearRegression().fit(training_x, training_y)
        loess_payload[cell_type] = {
            "Age": np.array([0.0, 100.0]),
            "Expected_AgeDiff": np.array([0.0, 0.0]),
        }

    age_model = directory / "age_model.pkl"
    loess_model = directory / "loess.pkl"
    with age_model.open("wb") as handle:
        pickle.dump(model_payload, handle)
    with loess_model.open("wb") as handle:
        pickle.dump(loess_payload, handle)
    return age_model, loess_model


def _raw_adata() -> ad.AnnData:
    rows: list[list[int]] = []
    records: list[dict[str, object]] = []
    for sample_index, (sample, age) in enumerate((("S1", 30.0), ("S2", 60.0))):
        for type_index, cell_type in enumerate(CANONICAL_CELL_TYPES):
            for replicate in range(2):
                rows.append(
                    [
                        10 + sample_index + type_index + replicate,
                        5 + sample_index + replicate,
                        100 + type_index,
                        2 + replicate,
                    ]
                )
                records.append(
                    {
                        "SampleID": sample,
                        "Age": age,
                        "BrainDivision": "Frontal",
                        "UseForMedian": sample == "S1",
                        "author_cell_type": cell_type,
                    }
                )
    obs = pd.DataFrame(records, index=[f"cell_{i}" for i in range(len(records))])
    var = pd.DataFrame(
        {"symbol": ["G1", "G2", "G1", "EXTRA"]},
        index=["feature_1", "feature_2", "feature_3", "feature_4"],
    )
    return ad.AnnData(X=np.asarray(rows, dtype=np.int64), obs=obs, var=var)


def test_unknown_labels_require_mapping(tmp_path: Path) -> None:
    labels = pd.Series(["Astrocyte", "custom_opc", "mystery", None])
    with pytest.raises(ValueError, match=r"custom_opc=1"):
        canonicalize_user_labels(labels)

    mapping = tmp_path / "mapping.csv"
    pd.DataFrame(
        {"source_label": ["custom_opc"], "target_label": ["OPC"]}
    ).to_csv(mapping, index=False)
    result = canonicalize_user_labels(labels, mapping)
    assert result.tolist() == ["Astrocyte", "OPC", "Others", "Others"]


def test_invalid_mapping_target_is_rejected(tmp_path: Path) -> None:
    mapping = tmp_path / "mapping.tsv"
    pd.DataFrame(
        {"source_label": ["astro"], "target_label": ["astrocytes"]}
    ).to_csv(mapping, sep="\t", index=False)
    with pytest.raises(ValueError, match="Invalid target_label"):
        canonicalize_user_labels(pd.Series(["astro"]), mapping)


def test_raw_count_validation() -> None:
    validate_raw_counts(ad.AnnData(X=np.array([[0, 1], [2, 3]], dtype=int)))
    with pytest.raises(ValueError, match="not integer-valued"):
        validate_raw_counts(ad.AnnData(X=np.array([[0.0, 0.5]])))


def test_celltypist_gene_choice_prefers_overlap() -> None:
    adata = ad.AnnData(
        X=np.ones((1, 2)),
        var=pd.DataFrame({"gene_name": ["G1", "G2"]}, index=["ENS1", "ENS2"]),
    )
    names, source, overlap = choose_celltypist_gene_names(
        adata, SimpleNamespace(features=["G1", "G2", "G3"])
    )
    assert names.tolist() == ["G1", "G2"]
    assert source == "var['gene_name']"
    assert overlap == 2


def test_celltypist_microglia_class_is_renamed_before_prediction() -> None:
    model = SimpleNamespace(
        classifier=SimpleNamespace(
            classes_=np.array(["Astrocyte", "Microglia_macrophage", "OPC"])
        )
    )
    assert _rename_celltypist_microglia_class(model)
    assert model.classifier.classes_.tolist() == ["Astrocyte", "Microglia", "OPC"]
    assert not _rename_celltypist_microglia_class(model)


def test_celltypist_labels_can_be_written_without_nullable_string_opt_in(
    tmp_path: Path,
) -> None:
    labels = _prediction_series(
        pd.Series(["Astrocyte", "Endothelial"]), pd.Index(["c1", "c2"])
    )
    adata = ad.AnnData(
        X=np.ones((2, 1)),
        obs=pd.DataFrame(index=["c1", "c2"]),
    )
    adata.obs["celltypist_label"] = pd.Categorical(labels.astype(object))
    adata.write_h5ad(tmp_path / "labels.h5ad")


def test_end_to_end_existing_annotations(tmp_path: Path) -> None:
    age_model, loess_model = _write_models(tmp_path)
    input_h5ad = tmp_path / "input.h5ad"
    _raw_adata().write_h5ad(input_h5ad)

    outputs = run_pipeline(
        input_h5ad=input_h5ad,
        output_dir=tmp_path / "results",
        celltypist_model=None,
        cell_type_column="author_cell_type",
        mapping_path=None,
        celltypist_gene_column=None,
        chunk_size=10,
        age_model_path=age_model,
        loess_model_path=loess_model,
        sample_column="SampleID",
        gene_column="symbol",
        min_cells=2,
        age_column="Age",
    )

    assert all(path.exists() for path in outputs.values())
    annotated = ad.read_h5ad(outputs["annotated_h5ad"])
    assert "scbrainage_cell_type" in annotated.obs

    pseudobulk = ad.read_h5ad(outputs["pseudobulk_h5ad"])
    assert pseudobulk.shape == (12, 3)
    assert pseudobulk.var_names.tolist() == ["G1", "G2", "G3"]
    assert pseudobulk.var["is_missing"].tolist() == [False, False, True]
    np.testing.assert_array_equal(pseudobulk.layers["counts"][:, 2], 0)
    assert np.isfinite(pseudobulk.X).all()

    missing = pd.read_csv(outputs["missing_genes_csv"])
    assert missing["gene"].tolist() == ["G3"]

    predictions = pd.read_csv(outputs["predictions_csv"])
    assert len(predictions) == 12
    assert set(predictions["cell_type"]) == set(CANONICAL_CELL_TYPES)
    assert {"Age_pred", "AgeDiff", "cAgeDiff", "cAge"}.issubset(predictions)

    metrics = pd.read_csv(outputs["metrics_csv"])
    assert len(metrics) == 6
    assert set(metrics["cell_type"]) == set(CANONICAL_CELL_TYPES)
    assert set(["Pearson_R", "R2", "MAE", "RMSE"]).issubset(metrics)


def test_cli_run_with_existing_annotations(tmp_path: Path) -> None:
    age_model, loess_model = _write_models(tmp_path)
    input_h5ad = tmp_path / "cli_input.h5ad"
    output_dir = tmp_path / "cli_results"
    _raw_adata().write_h5ad(input_h5ad)

    main(
        [
            "run",
            str(input_h5ad),
            "--output-dir",
            str(output_dir),
            "--cell-type-column",
            "author_cell_type",
            "--age-model",
            str(age_model),
            "--loess-model",
            str(loess_model),
            "--sample-column",
            "SampleID",
            "--gene-column",
            "symbol",
            "--min-cells",
            "2",
            "--age-column",
            "Age",
        ]
    )

    assert (output_dir / "annotated.h5ad").exists()
    assert (output_dir / "pseudobulk.h5ad").exists()
    assert (output_dir / "predictions.csv").exists()
    assert (output_dir / "metrics.csv").exists()

def test_end_to_end_with_optional_batch_correction(tmp_path: Path) -> None:
    age_model, loess_model = _write_models(tmp_path)
    input_h5ad = tmp_path / "batch_input.h5ad"
    _raw_adata().write_h5ad(input_h5ad)

    reference_metadata = pd.DataFrame(
        {
            "SampleID": ["R1", "R2"],
            "BrainDivision": ["Frontal", "Frontal"],
            "Age": [20.0, 40.0],
        }
    )
    reference_payload: dict[str, object] = {
        "gene_name": np.array(["G1", "G2", "G3"]),
        "metadata": reference_metadata,
    }
    for cell_type in CANONICAL_CELL_TYPES:
        reference_payload[cell_type] = {
            "X": np.array([[16.0, 17.0, 18.0], [18.0, 19.0, 20.0]]),
            "SampleID": np.array(["R1", "R2"]),
        }
    reference = tmp_path / "training_reference.pkl"
    with reference.open("wb") as handle:
        pickle.dump(reference_payload, handle)

    with pytest.warns(UserWarning, match="age-matched"):
        outputs = run_pipeline(
            input_h5ad=input_h5ad,
            output_dir=tmp_path / "batch_results",
            celltypist_model=None,
            cell_type_column="author_cell_type",
            mapping_path=None,
            celltypist_gene_column=None,
            chunk_size=10,
            age_model_path=age_model,
            loess_model_path=loess_model,
            sample_column="SampleID",
            gene_column="symbol",
            min_cells=2,
            age_column="Age",
            batch_reference_path=reference,
            median_subset_column="UseForMedian",
            region_column="BrainDivision",
            min_reference_samples=2,
        )

    corrected = ad.read_h5ad(outputs["corrected_h5ad"])
    assert "uncorrected_logcpm" in corrected.layers
    assert "counts" in corrected.layers
    assert corrected.obs["scbrainage_reference_region"].unique().tolist() == ["Frontal"]
    assert outputs["batch_offsets_csv"].exists()
    assert outputs["batch_correction_summary_csv"].exists()
    assert len(pd.read_csv(outputs["batch_offsets_csv"])) == 18
    assert len(pd.read_csv(outputs["predictions_csv"])) == 12
