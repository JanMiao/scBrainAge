"""Retrain cell-type-specific clocks from a trusted training reference."""

from __future__ import annotations

import json
import pickle
import warnings
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
from scipy.stats import pearsonr
from sklearn.base import BaseEstimator, TransformerMixin, clone
from sklearn.linear_model import ElasticNet
from sklearn.metrics import mean_absolute_error, mean_squared_error, r2_score
from sklearn.model_selection import GroupKFold
from sklearn.pipeline import Pipeline
from sklearn.preprocessing import StandardScaler
from statsmodels.nonparametric.smoothers_lowess import lowess

from .constants import CANONICAL_CELL_TYPES, MODEL_FEATURE_GENE_KEY, MODEL_GENE_KEY
from .utils import load_pickle


class FeatureSubset(BaseEstimator, TransformerMixin):
    """Select model features while accepting the full normalization matrix."""

    def __init__(self, indices: np.ndarray):
        self.indices = indices

    def fit(self, X: Any, y: Any = None) -> "FeatureSubset":
        array = np.asarray(X)
        if array.ndim != 2:
            raise ValueError("Training matrix must be two-dimensional.")
        self.n_features_in_ = array.shape[1]
        indices = np.asarray(self.indices, dtype=int)
        if indices.ndim != 1 or len(indices) == 0:
            raise ValueError("At least one feature index is required.")
        if np.any(indices < 0) or np.any(indices >= self.n_features_in_):
            raise ValueError("Feature index is outside the training matrix.")
        return self

    def transform(self, X: Any) -> np.ndarray:
        array = np.asarray(X)
        if array.ndim != 2 or array.shape[1] != self.n_features_in_:
            raise ValueError(
                f"Model expects {self.n_features_in_} normalized genes, "
                f"but received shape {array.shape}."
            )
        return array[:, np.asarray(self.indices, dtype=int)]


def _read_table(path: str | Path) -> pd.DataFrame:
    path = Path(path)
    if not path.is_file():
        raise FileNotFoundError(f"File does not exist: {path}")
    separator = "\t" if path.suffix.lower() in {".tsv", ".txt"} else ","
    return pd.read_csv(path, sep=separator)


def _validate_reference(
    payload: Any,
    *,
    age_column: str,
    group_column: str,
) -> tuple[np.ndarray, pd.DataFrame]:
    if not isinstance(payload, dict):
        raise ValueError("Training reference must contain a dictionary.")
    if MODEL_GENE_KEY not in payload or "metadata" not in payload:
        raise ValueError("Training reference requires 'gene_name' and 'metadata'.")
    genes = np.asarray(payload[MODEL_GENE_KEY]).astype(str)
    if genes.ndim != 1 or len(genes) == 0 or len(set(genes)) != len(genes):
        raise ValueError("Training-reference gene_name must be non-empty and unique.")
    metadata = payload["metadata"]
    if not isinstance(metadata, pd.DataFrame):
        raise ValueError("Training-reference metadata must be a pandas DataFrame.")
    required = {"SampleID", age_column, group_column}
    missing = sorted(required - set(metadata.columns))
    if missing:
        raise ValueError("Training-reference metadata is missing: " + ", ".join(missing))
    if metadata["SampleID"].isna().any():
        raise ValueError("Training-reference metadata SampleID contains missing values.")
    metadata = metadata.copy()
    metadata["SampleID"] = metadata["SampleID"].astype(str)
    if metadata["SampleID"].duplicated().any():
        duplicated = metadata.loc[
            metadata["SampleID"].duplicated(), "SampleID"
        ].unique()
        raise ValueError(
            "Training-reference metadata contains duplicate SampleID values: "
            + ", ".join(duplicated[:10])
        )
    return genes, metadata.set_index("SampleID", drop=False)


def _select_genes(
    reference_genes: np.ndarray,
    gene_list_path: str | Path | None,
) -> tuple[np.ndarray, np.ndarray, list[str]]:
    if gene_list_path is None:
        positions = np.arange(len(reference_genes), dtype=int)
        return reference_genes.copy(), positions, []
    table = _read_table(gene_list_path)
    if "gene" not in table.columns:
        raise ValueError("Gene-list file must contain a 'gene' column.")
    if table["gene"].isna().any():
        raise ValueError("Gene-list file contains missing gene values.")
    requested = list(dict.fromkeys(table["gene"].astype(str)))
    lookup = {gene: index for index, gene in enumerate(reference_genes)}
    selected = [gene for gene in requested if gene in lookup]
    unavailable = [gene for gene in requested if gene not in lookup]
    if not selected:
        raise ValueError("None of the requested genes are in the training reference.")
    positions = np.asarray([lookup[gene] for gene in selected], dtype=int)
    return np.asarray(selected), positions, unavailable


def _parse_boolean(value: Any) -> bool:
    if isinstance(value, (bool, np.bool_)):
        return bool(value)
    if isinstance(value, str) and value.strip().lower() in {"true", "false"}:
        return value.strip().lower() == "true"
    raise ValueError(
        "use_for_training must contain only Boolean true/false values; "
        f"found {value!r}."
    )


def _select_samples(
    metadata: pd.DataFrame,
    selection_path: str | Path | None,
) -> tuple[set[str], pd.DataFrame, list[str]]:
    status = pd.DataFrame(
        {"SampleID": metadata.index.astype(str), "use_for_training": True}
    )
    if selection_path is None:
        status["selection_source"] = "default_keep"
        return set(status["SampleID"]), status, []
    table = _read_table(selection_path)
    required = {"SampleID", "use_for_training"}
    if not required.issubset(table.columns):
        raise ValueError(
            "Sample-selection file must contain 'SampleID' and 'use_for_training'."
        )
    if table[list(required)].isna().any().any():
        raise ValueError("Sample-selection file contains missing required values.")
    table = table[["SampleID", "use_for_training"]].copy()
    table["SampleID"] = table["SampleID"].astype(str)
    table["use_for_training"] = table["use_for_training"].map(_parse_boolean)
    conflicts = table.groupby("SampleID")["use_for_training"].nunique()
    conflicts = conflicts[conflicts > 1]
    if not conflicts.empty:
        raise ValueError(
            "Sample-selection file has conflicting values for: "
            + ", ".join(conflicts.index[:10])
        )
    choices = table.drop_duplicates("SampleID").set_index("SampleID")[
        "use_for_training"
    ]
    unknown = sorted(set(choices.index) - set(metadata.index))
    known = choices[choices.index.isin(metadata.index)]
    status = status.set_index("SampleID")
    status.loc[known.index, "use_for_training"] = known
    status["selection_source"] = "default_keep"
    status.loc[known.index, "selection_source"] = "selection_file"
    status = status.reset_index()
    retained = set(status.loc[status["use_for_training"], "SampleID"])
    return retained, status, unknown


def _make_pipeline(
    feature_positions: np.ndarray,
    *,
    alpha: float,
    l1_ratio: float,
    max_iter: int,
    random_state: int,
) -> Pipeline:
    return Pipeline(
        [
            ("feature_subset", FeatureSubset(feature_positions)),
            ("scaler", StandardScaler()),
            (
                "elastic_net",
                ElasticNet(
                    alpha=alpha,
                    l1_ratio=l1_ratio,
                    max_iter=max_iter,
                    random_state=random_state,
                ),
            ),
        ]
    )


def _metrics(
    cell_type: str, truth: np.ndarray, prediction: np.ndarray
) -> dict[str, Any]:
    pearson_r = np.nan
    if len(truth) >= 2 and np.std(truth) > 0 and np.std(prediction) > 0:
        pearson_r = float(pearsonr(truth, prediction).statistic)
    return {
        "cell_type": cell_type,
        "n_samples": int(len(truth)),
        "Pearson_R": pearson_r,
        "R2": float(r2_score(truth, prediction)) if len(truth) >= 2 else np.nan,
        "MAE": float(mean_absolute_error(truth, prediction)),
        "RMSE": float(np.sqrt(mean_squared_error(truth, prediction))),
    }


def train_models(
    *,
    reference_path: str | Path,
    output_dir: str | Path,
    gene_list_path: str | Path | None = None,
    sample_selection_path: str | Path | None = None,
    group_column: str = "DonorID",
    age_column: str = "Age",
    min_training_samples: int = 30,
    n_splits: int = 5,
    alpha: float = 0.2,
    l1_ratio: float = 0.5,
    max_iter: int = 50_000,
    random_state: int = 42,
    loess_frac: float = 0.5,
    loess_it: int = 3,
) -> dict[str, Path]:
    """Train custom clocks from selected reference genes and samples."""
    if min_training_samples < 1:
        raise ValueError("min_training_samples must be at least 1.")
    if n_splits < 2:
        raise ValueError("n_splits must be at least 2.")
    if alpha < 0:
        raise ValueError("alpha must be non-negative.")
    if not 0 <= l1_ratio <= 1:
        raise ValueError("l1_ratio must be between 0 and 1.")
    if max_iter < 1:
        raise ValueError("max_iter must be at least 1.")
    if not 0 < loess_frac <= 1:
        raise ValueError("loess_frac must be in (0, 1].")
    if loess_it < 0:
        raise ValueError("loess_it must be zero or positive.")

    reference = load_pickle(reference_path)
    reference_genes, metadata = _validate_reference(
        reference, age_column=age_column, group_column=group_column
    )
    feature_genes, feature_positions, unavailable_genes = _select_genes(
        reference_genes, gene_list_path
    )
    retained_samples, sample_status, unknown_samples = _select_samples(
        metadata, sample_selection_path
    )
    print(
        f"[genes] normalization={len(reference_genes):,}; "
        f"selected_features={len(feature_genes):,}; "
        f"unavailable={len(unavailable_genes):,}",
        flush=True,
    )
    print(
        f"[samples] retained={len(retained_samples):,}; "
        f"excluded={len(metadata) - len(retained_samples):,}; "
        f"unknown={len(unknown_samples):,}",
        flush=True,
    )
    if unknown_samples:
        warnings.warn(
            f"{len(unknown_samples)} sample-selection IDs are absent from the reference.",
            UserWarning,
        )

    model_payload: dict[str, Any] = {
        MODEL_GENE_KEY: reference_genes,
        MODEL_FEATURE_GENE_KEY: feature_genes,
    }
    loess_payload: dict[str, Any] = {}
    metric_rows: list[dict[str, Any]] = []
    oof_rows: list[pd.DataFrame] = []
    summary_rows: list[dict[str, Any]] = []

    for cell_type in CANONICAL_CELL_TYPES:
        if cell_type not in reference:
            print(
                f"[warning] {cell_type} is absent from the training reference; skipping.",
                flush=True,
            )
            summary_rows.append(
                {
                    "cell_type": cell_type,
                    "status": "skipped",
                    "reason": "missing_reference_entry",
                    "n_samples": 0,
                    "n_groups": 0,
                }
            )
            continue
        entry = reference[cell_type]
        if isinstance(entry, pd.DataFrame):
            columns = pd.Index(entry.columns)
            if columns.has_duplicates or set(columns) != set(reference_genes):
                raise ValueError(f"Training-reference genes do not match for {cell_type}.")
            if entry.index.hasnans or entry.index.has_duplicates:
                raise ValueError(f"Invalid training-reference sample identifiers for {cell_type}.")
            X_all = entry.loc[:, reference_genes].to_numpy(dtype=float)
            sample_ids = entry.index.astype(str).to_numpy()
        elif isinstance(entry, dict) and {"X", "SampleID"}.issubset(entry):
            X_all = np.asarray(entry["X"], dtype=float)
            sample_ids = np.asarray(entry["SampleID"]).astype(str)
        else:
            raise ValueError(
                f"Training-reference entry for {cell_type} requires a DataFrame "
                "or a dictionary containing X and SampleID."
            )
        expected_shape = (len(sample_ids), len(reference_genes))
        if X_all.ndim != 2 or X_all.shape != expected_shape:
            raise ValueError(
                f"Invalid {cell_type} reference shape {X_all.shape}; "
                f"expected {expected_shape}."
            )
        if not np.all(np.isfinite(X_all)):
            raise ValueError(f"{cell_type} reference X contains non-finite values.")
        if len(set(sample_ids)) != len(sample_ids):
            raise ValueError(f"{cell_type} reference contains duplicate SampleID values.")
        keep = np.asarray([sample in retained_samples for sample in sample_ids])
        X = X_all[keep, :]
        ids = sample_ids[keep]
        n_samples = len(ids)
        if n_samples < min_training_samples:
            print(
                f"[warning] {cell_type} has {n_samples} training samples, below "
                f"--min-training-samples={min_training_samples}; skipping.",
                flush=True,
            )
            summary_rows.append(
                {
                    "cell_type": cell_type,
                    "status": "skipped",
                    "reason": f"fewer_than_{min_training_samples}_samples",
                    "n_samples": n_samples,
                    "n_groups": 0,
                }
            )
            continue
        missing_metadata = sorted(set(ids) - set(metadata.index))
        if missing_metadata:
            raise ValueError(
                f"{cell_type} samples are missing from metadata: "
                + ", ".join(missing_metadata[:10])
            )
        selected_metadata = metadata.loc[ids]
        ages = pd.to_numeric(
            selected_metadata[age_column], errors="coerce"
        ).to_numpy(float)
        if not np.all(np.isfinite(ages)):
            bad = selected_metadata.index[~np.isfinite(ages)].tolist()
            raise ValueError(
                f"{cell_type} has missing or non-numeric {age_column}: "
                + ", ".join(bad[:10])
            )
        groups_raw = selected_metadata[group_column]
        if groups_raw.isna().any():
            bad = selected_metadata.index[groups_raw.isna()].tolist()
            raise ValueError(
                f"{cell_type} has missing {group_column}: " + ", ".join(bad[:10])
            )
        groups = groups_raw.astype(str).to_numpy()
        n_groups = len(np.unique(groups))
        if n_groups < n_splits:
            print(
                f"[warning] {cell_type} has {n_groups} unique {group_column} values, "
                f"below --n-splits={n_splits}; skipping.",
                flush=True,
            )
            summary_rows.append(
                {
                    "cell_type": cell_type,
                    "status": "skipped",
                    "reason": f"fewer_than_{n_splits}_groups",
                    "n_samples": n_samples,
                    "n_groups": n_groups,
                }
            )
            continue

        estimator = _make_pipeline(
            feature_positions,
            alpha=alpha,
            l1_ratio=l1_ratio,
            max_iter=max_iter,
            random_state=random_state,
        )
        splitter = GroupKFold(
            n_splits=n_splits, shuffle=True, random_state=random_state
        )
        predictions = np.full(n_samples, np.nan)
        folds = np.full(n_samples, -1, dtype=int)
        for fold, (train_index, test_index) in enumerate(
            splitter.split(X, ages, groups), start=1
        ):
            fold_model = clone(estimator)
            fold_model.fit(X[train_index], ages[train_index])
            predictions[test_index] = fold_model.predict(X[test_index])
            folds[test_index] = fold
        if not np.all(np.isfinite(predictions)):
            raise RuntimeError(
                f"Cross-validation did not predict every {cell_type} sample."
            )

        age_diff = predictions - ages
        calibration = lowess(
            endog=age_diff,
            exog=ages,
            frac=loess_frac,
            it=loess_it,
            return_sorted=True,
        )
        model_payload[cell_type] = clone(estimator).fit(X, ages)
        loess_payload[cell_type] = {
            "Age": calibration[:, 0],
            "Expected_AgeDiff": calibration[:, 1],
        }
        metric_rows.append(_metrics(cell_type, ages, predictions))
        oof_rows.append(
            pd.DataFrame(
                {
                    "SampleID": ids,
                    "cell_type": cell_type,
                    group_column: groups,
                    age_column: ages,
                    "Age_pred": predictions,
                    "AgeDiff": age_diff,
                    "fold": folds,
                }
            )
        )
        summary_rows.append(
            {
                "cell_type": cell_type,
                "status": "trained",
                "reason": "",
                "n_samples": n_samples,
                "n_groups": n_groups,
            }
        )
        print(
            f"[trained] {cell_type}: samples={n_samples:,}; groups={n_groups:,}; "
            f"features={len(feature_genes):,}",
            flush=True,
        )

    trained_types = [
        cell_type for cell_type in CANONICAL_CELL_TYPES if cell_type in model_payload
    ]
    if not trained_types:
        raise ValueError("No cell-type model met the training requirements.")

    manifest = {
        "reference": str(reference_path),
        "normalization_gene_count": int(len(reference_genes)),
        "feature_gene_count": int(len(feature_genes)),
        "trained_cell_types": trained_types,
        "skipped_cell_types": [
            cell_type
            for cell_type in CANONICAL_CELL_TYPES
            if cell_type not in trained_types
        ],
        "age_column": age_column,
        "group_column": group_column,
        "min_training_samples": min_training_samples,
        "n_splits": n_splits,
        "alpha": alpha,
        "l1_ratio": l1_ratio,
        "max_iter": max_iter,
        "random_state": random_state,
        "loess_frac": loess_frac,
        "loess_it": loess_it,
        "unlisted_samples_are_retained": True,
    }
    model_payload["training_metadata"] = manifest

    output_dir = Path(output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)
    outputs = {
        "age_model": output_dir / "age_model.pkl",
        "loess_model": output_dir / "loess_model.pkl",
        "metrics": output_dir / "training_metrics.csv",
        "oof_predictions": output_dir / "oof_predictions.csv",
        "selected_genes": output_dir / "selected_genes.csv",
        "unavailable_genes": output_dir / "unavailable_genes.csv",
        "sample_selection": output_dir / "sample_selection.csv",
        "unknown_samples": output_dir / "unknown_samples.csv",
        "cell_type_summary": output_dir / "cell_type_summary.csv",
        "manifest": output_dir / "training_manifest.json",
    }
    with outputs["age_model"].open("wb") as handle:
        pickle.dump(model_payload, handle)
    with outputs["loess_model"].open("wb") as handle:
        pickle.dump(loess_payload, handle)
    pd.DataFrame(metric_rows).to_csv(outputs["metrics"], index=False)
    pd.concat(oof_rows, ignore_index=True).to_csv(
        outputs["oof_predictions"], index=False
    )
    pd.DataFrame({"gene": feature_genes}).to_csv(
        outputs["selected_genes"], index=False
    )
    pd.DataFrame({"gene": unavailable_genes}).to_csv(
        outputs["unavailable_genes"], index=False
    )
    sample_status.to_csv(outputs["sample_selection"], index=False)
    pd.DataFrame({"SampleID": unknown_samples}).to_csv(
        outputs["unknown_samples"], index=False
    )
    pd.DataFrame(summary_rows).to_csv(outputs["cell_type_summary"], index=False)
    outputs["manifest"].write_text(
        json.dumps(manifest, indent=2) + "\n", encoding="utf-8"
    )
    print(f"[done] trained cell types: {', '.join(trained_types)}", flush=True)
    print(f"[done] model directory: {output_dir}", flush=True)
    return outputs
