"""Validation and file helpers used across the workflow."""

from __future__ import annotations

import pickle
from pathlib import Path
from typing import Any

import anndata as ad
import numpy as np
import pandas as pd
import scipy.sparse as sp

from .constants import CANONICAL_CELL_TYPES, MODEL_GENE_KEY, OTHERS_LABEL


def load_pickle(path: str | Path) -> Any:
    """Load a trusted pickle file.

    Pickle files can execute code while loading. Callers must only use model
    files obtained from a trusted source.
    """
    path = Path(path)
    if not path.is_file():
        raise FileNotFoundError(f"File does not exist: {path}")
    with path.open("rb") as handle:
        return pickle.load(handle)


def matrix_values(matrix: Any) -> np.ndarray:
    """Return stored values for validation without densifying sparse matrices."""
    if sp.issparse(matrix):
        return np.asarray(matrix.data)
    return np.asarray(matrix).ravel()


def validate_raw_counts(adata: ad.AnnData) -> None:
    """Require a finite, non-negative, integer-valued count matrix in X."""
    values = matrix_values(adata.X)
    if values.size == 0:
        return
    if not np.all(np.isfinite(values)):
        raise ValueError("adata.X contains non-finite values; raw counts are required.")
    if np.any(values < 0):
        raise ValueError("adata.X contains negative values; raw counts are required.")
    if not np.all(np.isclose(values, np.rint(values))):
        raise ValueError("adata.X is not integer-valued; raw counts are required.")


def require_obs_column(adata: ad.AnnData, column: str) -> None:
    if column not in adata.obs.columns:
        available = ", ".join(map(str, adata.obs.columns)) or "<none>"
        raise KeyError(f"adata.obs has no column {column!r}. Available columns: {available}")


def read_label_mapping(path: str | Path) -> dict[str, str]:
    """Read a two-column CSV/TSV cell-label mapping."""
    path = Path(path)
    separator = "\t" if path.suffix.lower() in {".tsv", ".txt"} else ","
    table = pd.read_csv(path, sep=separator, dtype=str)
    required = {"source_label", "target_label"}
    if not required.issubset(table.columns):
        raise ValueError(
            "Mapping file must contain columns 'source_label' and 'target_label'."
        )
    table = table[["source_label", "target_label"]]
    if table.isna().any().any():
        raise ValueError("Mapping file contains missing source or target labels.")
    conflicts = table.groupby("source_label")["target_label"].nunique()
    conflicts = conflicts[conflicts > 1]
    if not conflicts.empty:
        raise ValueError(
            "Mapping file assigns multiple targets to: " + ", ".join(conflicts.index)
        )
    allowed = set(CANONICAL_CELL_TYPES) | {OTHERS_LABEL}
    invalid_targets = sorted(set(table["target_label"]) - allowed)
    if invalid_targets:
        raise ValueError(
            "Invalid target_label values: "
            + ", ".join(invalid_targets)
            + ". Targets must be one of the six canonical labels or 'Others'."
        )
    return dict(zip(table["source_label"], table["target_label"]))


def canonicalize_user_labels(
    labels: pd.Series, mapping_path: str | Path | None = None
) -> pd.Series:
    """Validate existing annotations and optionally apply an explicit mapping."""
    raw = labels.astype("string")
    raw_for_counts = raw.fillna("<missing>")
    allowed = set(CANONICAL_CELL_TYPES) | {OTHERS_LABEL}

    if mapping_path is None:
        unknown_mask = ~raw.isin(allowed) | raw.isna()
        if unknown_mask.any():
            counts = raw_for_counts[unknown_mask].value_counts(dropna=False)
            detail = ", ".join(f"{label}={count}" for label, count in counts.items())
            raise ValueError(
                "Unknown cell-type labels were found: "
                f"{detail}. Provide a CSV/TSV mapping file with columns "
                "'source_label' and 'target_label'."
            )
        return raw.astype(str)

    mapping = read_label_mapping(mapping_path)
    result = raw.copy()
    mapped = raw.map(mapping)
    use_mapping = mapped.notna()
    result.loc[use_mapping] = mapped.loc[use_mapping]
    result = result.where(result.isin(allowed), OTHERS_LABEL).fillna(OTHERS_LABEL)
    return result.astype(str)


def load_age_model(path: str | Path) -> tuple[dict[str, Any], np.ndarray]:
    """Load and validate the six lifespan pipelines and ordered model genes."""
    payload = load_pickle(path)
    if not isinstance(payload, dict):
        raise ValueError("Age model must be a dictionary.")
    missing_types = [cell_type for cell_type in CANONICAL_CELL_TYPES if cell_type not in payload]
    if missing_types:
        raise ValueError("Age model is missing cell types: " + ", ".join(missing_types))
    if MODEL_GENE_KEY not in payload:
        raise ValueError(f"Age model has no {MODEL_GENE_KEY!r} entry.")
    genes = np.asarray(payload[MODEL_GENE_KEY]).astype(str)
    if genes.ndim != 1 or genes.size == 0:
        raise ValueError("Age model gene_name must be a non-empty one-dimensional array.")
    if len(set(genes)) != len(genes):
        raise ValueError("Age model gene_name contains duplicate genes.")
    for cell_type in CANONICAL_CELL_TYPES:
        model = payload[cell_type]
        expected = getattr(model, "n_features_in_", len(genes))
        if expected != len(genes):
            raise ValueError(
                f"{cell_type} model expects {expected} features, "
                f"but gene_name has {len(genes)}."
            )
    return payload, genes


def resolve_gene_names(adata: ad.AnnData, gene_column: str | None) -> pd.Series:
    """Resolve gene identifiers, leaving missing identifiers as pandas NA."""
    if gene_column is None:
        return pd.Series(
            adata.var_names.astype(str), index=np.arange(adata.n_vars), dtype="string"
        )
    if gene_column not in adata.var.columns:
        available = ", ".join(map(str, adata.var.columns)) or "<none>"
        raise KeyError(
            f"adata.var has no column {gene_column!r}. Available columns: {available}"
        )
    return adata.var[gene_column].reset_index(drop=True).astype("string")


def first_gene_positions(gene_names: pd.Series) -> dict[str, int]:
    """Map each non-missing gene identifier to its first input position."""
    positions: dict[str, int] = {}
    for position, value in enumerate(gene_names):
        if pd.isna(value):
            continue
        positions.setdefault(str(value), position)
    return positions
