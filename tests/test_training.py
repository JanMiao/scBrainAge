from __future__ import annotations

import json
import pickle
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import pytest

from scbrainage.cli import main
from scbrainage.constants import CANONICAL_CELL_TYPES
from scbrainage.prediction import predict_age


def _write_reference(path: Path) -> None:
    genes = np.array(["G1", "G2", "G3", "G4"])
    samples = np.array([f"S{i}" for i in range(1, 9)])
    ages = np.arange(20.0, 100.0, 10.0)
    metadata = pd.DataFrame(
        {
            "SampleID": samples,
            "Age": ages,
            "DonorID": [f"D{i}" for i in range(1, 9)],
            "Dataset": "test",
        }
    )
    payload: dict[str, object] = {"gene_name": genes, "metadata": metadata}
    for index, cell_type in enumerate(CANONICAL_CELL_TYPES):
        used_samples = samples[:2] if cell_type == "OPC" else samples
        used_ages = ages[: len(used_samples)]
        payload[cell_type] = {
            "SampleID": used_samples,
            "X": np.column_stack(
                [
                    used_ages / 10 + index,
                    np.arange(len(used_samples)) % 2,
                    used_ages / 20,
                    np.ones(len(used_samples)),
                ]
            ),
        }
    with path.open("wb") as handle:
        pickle.dump(payload, handle)


@pytest.mark.parametrize("dataframe", [False, True])
def test_train_selection_partial_model_and_prediction(
    tmp_path: Path, capsys, dataframe
) -> None:
    reference = tmp_path / "training_reference.pkl"
    _write_reference(reference)
    if dataframe:
        with reference.open('rb') as handle:
            payload = pickle.load(handle)
        for ct in CANONICAL_CELL_TYPES:
            entry = payload[ct]
            payload[ct] = pd.DataFrame(entry['X'], index=entry['SampleID'],
                                      columns=payload['gene_name']).iloc[:, ::-1]
        with reference.open('wb') as handle:
            pickle.dump(payload, handle)
    genes = tmp_path / "genes.csv"
    pd.DataFrame({"gene": ["G1", "G3", "NOT_IN_REFERENCE"]}).to_csv(
        genes, index=False
    )
    selection = tmp_path / "samples.csv"
    pd.DataFrame(
        {
            "SampleID": ["S1", "UNKNOWN"],
            "use_for_training": [False, True],
        }
    ).to_csv(selection, index=False)
    output_dir = tmp_path / "custom_model"

    main(
        [
            "train",
            "--reference",
            str(reference),
            "--output-dir",
            str(output_dir),
            "--gene-list",
            str(genes),
            "--sample-selection",
            str(selection),
            "--min-training-samples",
            "3",
            "--n-splits",
            "3",
        ]
    )

    captured = capsys.readouterr()
    assert "OPC has 1 training samples" in captured.out
    expected_outputs = {
        "age_model.pkl",
        "loess_model.pkl",
        "training_metrics.csv",
        "oof_predictions.csv",
        "selected_genes.csv",
        "unavailable_genes.csv",
        "sample_selection.csv",
        "unknown_samples.csv",
        "cell_type_summary.csv",
        "training_manifest.json",
    }
    assert expected_outputs == {path.name for path in output_dir.iterdir()}

    with (output_dir / "age_model.pkl").open("rb") as handle:
        model = pickle.load(handle)
    assert model["gene_name"].tolist() == ["G1", "G2", "G3", "G4"]
    assert model["feature_gene_name"].tolist() == ["G1", "G3"]
    assert "OPC" not in model
    assert model["Astrocyte"].n_features_in_ == 4

    status = pd.read_csv(output_dir / "sample_selection.csv")
    assert not bool(status.set_index("SampleID").loc["S1", "use_for_training"])
    assert bool(status.set_index("SampleID").loc["S2", "use_for_training"])
    assert pd.read_csv(output_dir / "unavailable_genes.csv")["gene"].tolist() == [
        "NOT_IN_REFERENCE"
    ]
    manifest = json.loads((output_dir / "training_manifest.json").read_text())
    assert "OPC" in manifest["skipped_cell_types"]
    assert manifest["unlisted_samples_are_retained"] is True

    obs = pd.DataFrame(
        {
            "SampleID": ["new"] * len(CANONICAL_CELL_TYPES),
            "cell_type": CANONICAL_CELL_TYPES,
            "Age": [50.0] * len(CANONICAL_CELL_TYPES),
        },
        index=[f"new::{cell_type}" for cell_type in CANONICAL_CELL_TYPES],
    )
    pseudobulk = ad.AnnData(
        X=np.tile(np.array([[5.0, 999.0, 2.5, -999.0]]), (6, 1)),
        obs=obs,
        var=pd.DataFrame(index=["G1", "G2", "G3", "G4"]),
    )
    predictions, metrics = predict_age(
        pseudobulk,
        age_model_path=output_dir / "age_model.pkl",
        loess_model_path=output_dir / "loess_model.pkl",
        age_column="Age",
    )
    assert len(predictions) == 5
    assert "OPC" not in set(predictions["cell_type"])
    assert metrics is not None and len(metrics) == 5
