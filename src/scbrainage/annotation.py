"""Cell-type annotation and canonical-label validation."""

from __future__ import annotations

from pathlib import Path
from typing import Any

import anndata as ad
import numpy as np
import pandas as pd
import scanpy as sc

from .constants import CANONICAL_CELL_TYPES, DEFAULT_CELL_TYPE_COLUMN, OTHERS_LABEL
from .utils import canonicalize_user_labels, require_obs_column, validate_raw_counts


LEGACY_MICROGLIA_LABEL = "Microglia_macrophage"
MICROGLIA_LABEL = "Microglia"


def _rename_celltypist_microglia_class(model: Any) -> bool:
    """Rename the loaded classifier class before CellTypist prediction."""
    classes = np.asarray(model.classifier.classes_).astype(str)
    has_legacy = LEGACY_MICROGLIA_LABEL in classes
    has_current = MICROGLIA_LABEL in classes
    if has_legacy and has_current:
        raise ValueError(
            "CellTypist model contains both 'Microglia_macrophage' and "
            "'Microglia' classes. Use a model with only one microglia class."
        )
    if not has_legacy:
        return False
    renamed = classes.astype(object)
    renamed[renamed == LEGACY_MICROGLIA_LABEL] = MICROGLIA_LABEL
    model.classifier.classes_ = renamed
    return True


def _prediction_series(predicted: Any, index: pd.Index) -> pd.Series:
    if isinstance(predicted, pd.DataFrame):
        if "predicted_labels" in predicted.columns:
            predicted = predicted["predicted_labels"]
        else:
            predicted = predicted.iloc[:, 0]
    if isinstance(predicted, pd.Series):
        return pd.Series(predicted.to_numpy(), index=index, dtype="string")
    values = np.asarray(predicted).reshape(-1)
    if len(values) != len(index):
        raise ValueError("CellTypist returned a different number of labels than input cells.")
    return pd.Series(values, index=index, dtype="string")


def _score_series(probability: Any, index: pd.Index) -> pd.Series:
    if isinstance(probability, pd.DataFrame):
        values = probability.max(axis=1).to_numpy()
    else:
        values = np.max(np.asarray(probability), axis=1)
    if len(values) != len(index):
        raise ValueError("CellTypist returned a different number of scores than input cells.")
    return pd.Series(values, index=index, dtype=float)


def choose_celltypist_gene_names(
    adata: ad.AnnData,
    model: Any,
    gene_column: str | None = None,
) -> tuple[pd.Index, str, int]:
    """Choose gene identifiers with the greatest model-feature overlap."""
    model_features = set(map(str, model.features))
    if gene_column is not None:
        if gene_column not in adata.var.columns:
            raise KeyError(f"adata.var has no column {gene_column!r}.")
        names = pd.Index(adata.var[gene_column].astype("string").fillna("").astype(str))
        overlap = len(set(names) & model_features)
        if overlap == 0:
            raise ValueError(
                f"No genes from adata.var[{gene_column!r}] overlap the CellTypist model."
            )
        return names, f"var[{gene_column!r}]", overlap

    candidates: list[tuple[str, pd.Index]] = [
        ("var_names", pd.Index(adata.var_names.astype(str)))
    ]
    for column in ("gene_name", "feature_name", "gene_symbols", "gene_symbol", "symbol"):
        if column in adata.var.columns:
            names = pd.Index(adata.var[column].astype("string").fillna("").astype(str))
            candidates.append((f"var[{column!r}]", names))

    scored = [
        (len(set(names) & model_features), source, names)
        for source, names in candidates
    ]
    overlap, source, names = max(scored, key=lambda item: item[0])
    if overlap == 0:
        raise ValueError("No input genes overlap the CellTypist model.")
    return names, source, overlap


def annotate_adata(
    adata: ad.AnnData,
    *,
    celltypist_model: str | Path | None = None,
    cell_type_column: str | None = None,
    mapping_path: str | Path | None = None,
    celltypist_gene_column: str | None = None,
    chunk_size: int = 100_000,
    output_column: str = DEFAULT_CELL_TYPE_COLUMN,
) -> ad.AnnData:
    """Annotate cells or validate a user-supplied annotation column."""
    validate_raw_counts(adata)
    if (celltypist_model is None) == (cell_type_column is None):
        raise ValueError(
            "Specify exactly one of celltypist_model or cell_type_column."
        )
    if chunk_size <= 0:
        raise ValueError("chunk_size must be positive.")

    result_adata = adata.copy()
    if cell_type_column is not None:
        require_obs_column(result_adata, cell_type_column)
        canonical = canonicalize_user_labels(
            result_adata.obs[cell_type_column], mapping_path=mapping_path
        )
        result_adata.obs[output_column] = pd.Categorical(
            canonical, categories=[*CANONICAL_CELL_TYPES, OTHERS_LABEL]
        )
        result_adata.uns["scbrainage_annotation"] = {
            "method": "existing_column",
            "source_column": cell_type_column,
            "mapping_file": str(mapping_path) if mapping_path else None,
            "canonical_column": output_column,
        }
        return result_adata

    if mapping_path is not None:
        raise ValueError("mapping_path is only valid with cell_type_column.")

    import celltypist

    model_path = Path(celltypist_model)
    if not model_path.is_file():
        raise FileNotFoundError(f"CellTypist model does not exist: {model_path}")
    model = celltypist.models.Model.load(str(model_path))
    renamed_microglia_class = _rename_celltypist_microglia_class(model)
    gene_names, gene_source, overlap = choose_celltypist_gene_names(
        result_adata, model, gene_column=celltypist_gene_column
    )
    print(
        f"[genes] CellTypist uses {gene_source}; model overlap={overlap}",
        flush=True,
    )

    label_parts: list[pd.Series] = []
    score_parts: list[pd.Series] = []
    for start in range(0, result_adata.n_obs, chunk_size):
        end = min(start + chunk_size, result_adata.n_obs)
        chunk = result_adata[start:end, :].copy()
        chunk.var_names = gene_names.copy()
        if not chunk.var_names.is_unique:
            chunk.var_names_make_unique()
        sc.pp.normalize_total(chunk, target_sum=1e4)
        sc.pp.log1p(chunk)
        prediction = celltypist.annotate(
            chunk,
            model=model,
            majority_voting=False,
        )
        label_parts.append(_prediction_series(prediction.predicted_labels, chunk.obs_names))
        score_parts.append(_score_series(prediction.probability_matrix, chunk.obs_names))
        print(f"[CellTypist] {end:,}/{result_adata.n_obs:,}", flush=True)

    labels = pd.concat(label_parts).reindex(result_adata.obs_names)
    scores = pd.concat(score_parts).reindex(result_adata.obs_names)
    canonical = labels.where(labels.isin(CANONICAL_CELL_TYPES), OTHERS_LABEL)

    # Avoid pandas StringDtype-backed categorical categories, which AnnData
    # refuses to write unless its experimental nullable-string flag is enabled.
    result_adata.obs["celltypist_label"] = pd.Categorical(labels.astype(object))
    result_adata.obs["celltypist_score"] = scores.astype(float)
    result_adata.obs[output_column] = pd.Categorical(
        canonical, categories=[*CANONICAL_CELL_TYPES, OTHERS_LABEL]
    )
    result_adata.uns["scbrainage_annotation"] = {
        "method": "celltypist",
        "model": str(model_path),
        "gene_source": gene_source,
        "model_gene_overlap": int(overlap),
        "microglia_class_renamed_before_prediction": renamed_microglia_class,
        "canonical_column": output_column,
        "noncanonical_policy": f"map to {OTHERS_LABEL}",
    }
    return result_adata


def annotate_file(
    input_h5ad: str | Path,
    output_h5ad: str | Path,
    **kwargs: Any,
) -> ad.AnnData:
    """Read, annotate, and write an h5ad file."""
    adata = sc.read_h5ad(input_h5ad)
    annotated = annotate_adata(adata, **kwargs)
    annotated.write_h5ad(output_h5ad, compression="gzip")
    print(f"[done] annotated h5ad: {output_h5ad}", flush=True)
    return annotated
