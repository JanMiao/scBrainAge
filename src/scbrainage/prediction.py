"""Lifespan clock prediction and optional performance evaluation."""

from __future__ import annotations

from pathlib import Path
from typing import Any

import anndata as ad
import numpy as np
import pandas as pd
import scanpy as sc
import scipy.sparse as sp
from scipy.stats import pearsonr
from sklearn.metrics import mean_absolute_error, mean_squared_error, r2_score

from .constants import CANONICAL_CELL_TYPES
from .pseudobulk import write_missing_genes
from .utils import (
    first_gene_positions,
    load_age_model,
    load_pickle,
    require_obs_column,
    resolve_gene_names,
)


def _align_logcpm(
    pseudobulk: ad.AnnData,
    model_genes: np.ndarray,
) -> tuple[np.ndarray, list[str]]:
    names = resolve_gene_names(pseudobulk, None)
    positions = first_gene_positions(names)
    missing = [gene for gene in model_genes if gene not in positions]
    output = np.zeros((pseudobulk.n_obs, len(model_genes)), dtype=float)
    present_model_positions = [
        index for index, gene in enumerate(model_genes) if gene in positions
    ]
    present_input_positions = [
        positions[model_genes[index]] for index in present_model_positions
    ]
    if present_input_positions:
        values = pseudobulk.X[:, present_input_positions]
        if sp.issparse(values):
            values = values.toarray()
        output[:, present_model_positions] = np.asarray(values, dtype=float)
    return output, missing


def _validate_loess(
    payload: Any, model_types: list[str]
) -> dict[str, dict[str, Any]]:
    if not isinstance(payload, dict):
        raise ValueError("LOESS calibration file must contain a dictionary.")
    for cell_type in model_types:
        if cell_type not in payload:
            raise ValueError(f"LOESS calibration is missing {cell_type}.")
        entry = payload[cell_type]
        if not isinstance(entry, dict) or not {"Age", "Expected_AgeDiff"}.issubset(entry):
            raise ValueError(
                f"LOESS calibration for {cell_type} requires Age and Expected_AgeDiff."
            )
        ages = np.asarray(entry["Age"], dtype=float)
        differences = np.asarray(entry["Expected_AgeDiff"], dtype=float)
        if ages.ndim != 1 or len(ages) == 0 or len(ages) != len(differences):
            raise ValueError(f"Invalid LOESS calibration arrays for {cell_type}.")
        if np.any(np.diff(ages) < 0):
            raise ValueError(f"LOESS Age values are not sorted for {cell_type}.")
    return payload


def _metrics_for_cell_type(
    cell_type: str,
    truth: np.ndarray,
    prediction: np.ndarray,
) -> dict[str, Any]:
    valid = np.isfinite(truth) & np.isfinite(prediction)
    y_true = truth[valid]
    y_pred = prediction[valid]
    n = len(y_true)
    pearson_r = np.nan
    r2 = np.nan
    if n >= 2 and np.std(y_true) > 0 and np.std(y_pred) > 0:
        pearson_r = float(pearsonr(y_true, y_pred).statistic)
    if n >= 2:
        r2 = float(r2_score(y_true, y_pred))
    return {
        "cell_type": cell_type,
        "n_samples": n,
        "Pearson_R": pearson_r,
        "R2": r2,
        "MAE": float(mean_absolute_error(y_true, y_pred)) if n else np.nan,
        "RMSE": float(np.sqrt(mean_squared_error(y_true, y_pred))) if n else np.nan,
    }


def predict_age(
    pseudobulk: ad.AnnData,
    *,
    age_model_path: str | Path,
    loess_model_path: str | Path,
    sample_column: str | None = None,
    cell_type_column: str = "cell_type",
    age_column: str | None = None,
    missing_genes_output: str | Path | None = None,
) -> tuple[pd.DataFrame, pd.DataFrame | None]:
    """Predict age for each retained sample-by-cell-type profile."""
    models, model_genes = load_age_model(age_model_path)
    model_types = [
        cell_type for cell_type in CANONICAL_CELL_TYPES if cell_type in models
    ]
    loess = _validate_loess(load_pickle(loess_model_path), model_types)
    if sample_column is None:
        sample_column = (
            pseudobulk.uns.get("scbrainage_pseudobulk", {}).get(
                "sample_column", "SampleID"
            )
        )
    require_obs_column(pseudobulk, sample_column)
    require_obs_column(pseudobulk, cell_type_column)
    if age_column is not None:
        require_obs_column(pseudobulk, age_column)

    matrix, missing_genes = _align_logcpm(pseudobulk, model_genes)
    print(f"[genes] prediction missing={len(missing_genes):,}", flush=True)
    if missing_genes_output is not None:
        write_missing_genes(missing_genes_output, missing_genes)

    rows: list[pd.DataFrame] = []
    metric_rows: list[dict[str, Any]] = []
    observed_types = pseudobulk.obs[cell_type_column].astype(str).to_numpy()
    for cell_type in CANONICAL_CELL_TYPES:
        if cell_type not in models:
            print(
                f"[warning] age model has no {cell_type} clock; skipping.",
                flush=True,
            )
            continue
        row_indices = np.flatnonzero(observed_types == cell_type)
        if len(row_indices) == 0:
            print(f"[warning] no prediction profiles for {cell_type}", flush=True)
            continue
        prediction = np.asarray(
            models[cell_type].predict(matrix[row_indices, :]), dtype=float
        ).reshape(-1)
        result = pd.DataFrame(
            {
                sample_column: pseudobulk.obs.iloc[row_indices][sample_column]
                .astype(str)
                .to_numpy(),
                "cell_type": cell_type,
                "Age_pred": prediction,
            }
        )
        if "n_cells" in pseudobulk.obs.columns:
            result["n_cells"] = (
                pseudobulk.obs.iloc[row_indices]["n_cells"].astype(int).to_numpy()
            )

        if age_column is not None:
            ages = pd.to_numeric(
                pseudobulk.obs.iloc[row_indices][age_column], errors="coerce"
            ).to_numpy(dtype=float)
            result[age_column] = ages
            result["AgeDiff"] = prediction - ages
            calibration = loess[cell_type]
            calibration_age = np.asarray(calibration["Age"], dtype=float)
            calibration_diff = np.asarray(
                calibration["Expected_AgeDiff"], dtype=float
            )
            expected = np.full(len(ages), np.nan, dtype=float)
            valid_age = np.isfinite(ages)
            expected[valid_age] = np.interp(
                ages[valid_age],
                calibration_age,
                calibration_diff,
                left=calibration_diff[0],
                right=calibration_diff[-1],
            )
            result["Expected_AgeDiff"] = expected
            result["cAgeDiff"] = result["AgeDiff"] - expected
            result["cAge"] = ages + result["cAgeDiff"]
            metric_rows.append(
                _metrics_for_cell_type(cell_type, ages, prediction)
            )
        rows.append(result)

    if not rows:
        raise ValueError("No canonical cell-type profiles are available for prediction.")
    predictions = pd.concat(rows, ignore_index=True)
    metrics = pd.DataFrame(metric_rows) if age_column is not None else None
    return predictions, metrics


def predict_file(
    input_h5ad: str | Path,
    predictions_output: str | Path,
    *,
    metrics_output: str | Path | None = None,
    **kwargs: Any,
) -> tuple[pd.DataFrame, pd.DataFrame | None]:
    """Read pseudobulk h5ad, predict ages, and write CSV outputs."""
    pseudobulk = sc.read_h5ad(input_h5ad)
    predictions, metrics = predict_age(pseudobulk, **kwargs)
    Path(predictions_output).parent.mkdir(parents=True, exist_ok=True)
    predictions.to_csv(predictions_output, index=False)
    print(f"[done] predictions: {predictions_output}", flush=True)
    if metrics_output is not None:
        if metrics is None:
            raise ValueError("metrics_output requires age_column.")
        Path(metrics_output).parent.mkdir(parents=True, exist_ok=True)
        metrics.to_csv(metrics_output, index=False)
        print(f"[done] metrics: {metrics_output}", flush=True)
    return predictions, metrics
