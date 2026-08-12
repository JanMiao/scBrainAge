"""Sample-by-cell-type pseudobulk generation and TMM logCPM."""

from __future__ import annotations

from pathlib import Path
from typing import Any, Sequence

import anndata as ad
import edgepython as ep
import numpy as np
import pandas as pd
import scanpy as sc
import scipy.sparse as sp

from .constants import CANONICAL_CELL_TYPES, DEFAULT_CELL_TYPE_COLUMN
from .utils import (
    first_gene_positions,
    load_age_model,
    require_obs_column,
    resolve_gene_names,
    validate_raw_counts,
)


def _sum_selected_columns(
    matrix: Any,
    row_mask: np.ndarray,
    input_positions: np.ndarray,
) -> np.ndarray:
    subset = matrix[row_mask, :]
    subset = subset[:, input_positions]
    summed = subset.sum(axis=0)
    if sp.issparse(summed):
        summed = summed.toarray()
    return np.asarray(summed).reshape(-1)


def _sample_age_lookup(
    adata: ad.AnnData,
    sample_values: pd.Series,
    age_column: str | None,
) -> dict[str, float]:
    if age_column is None:
        return {}
    require_obs_column(adata, age_column)
    numeric_age = pd.to_numeric(adata.obs[age_column], errors="coerce")
    invalid = adata.obs[age_column].notna() & numeric_age.isna()
    if invalid.any():
        values = adata.obs.loc[invalid, age_column].astype(str).value_counts()
        detail = ", ".join(f"{value}={count}" for value, count in values.items())
        raise ValueError(f"Age column {age_column!r} contains non-numeric values: {detail}")

    table = pd.DataFrame({"sample": sample_values, "age": numeric_age.to_numpy()})
    lookup: dict[str, float] = {}
    for sample, group in table.groupby("sample", sort=False):
        observed = pd.unique(group["age"].dropna())
        if len(observed) > 1:
            raise ValueError(
                f"Sample {sample!r} has conflicting values in age column {age_column!r}: "
                + ", ".join(map(str, observed))
            )
        lookup[str(sample)] = float(observed[0]) if len(observed) == 1 else np.nan
    return lookup


def _sample_metadata_lookup(
    adata: ad.AnnData,
    sample_values: pd.Series,
    columns: Sequence[str] | None,
) -> dict[str, dict[str, Any]]:
    """Validate and collect sample-level metadata from cell-level obs."""
    requested = list(dict.fromkeys(columns or []))
    if not requested:
        return {}
    for column in requested:
        require_obs_column(adata, column)

    table = adata.obs[requested].reset_index(drop=True).copy()
    table.insert(0, "sample", sample_values.to_numpy())
    lookup: dict[str, dict[str, Any]] = {}
    for sample, group in table.groupby("sample", sort=False):
        values: dict[str, Any] = {}
        for column in requested:
            observed = pd.unique(group[column].dropna())
            has_missing = group[column].isna().any()
            if len(observed) > 1 or (len(observed) == 1 and has_missing):
                raw_counts = group[column].astype("string").fillna("<NA>").value_counts()
                detail = ", ".join(f"{value}={count}" for value, count in raw_counts.items())
                raise ValueError(
                    f"Sample {sample!r} has conflicting values in metadata column "
                    f"{column!r}: {detail}"
                )
            values[column] = observed[0] if len(observed) == 1 else np.nan
        lookup[str(sample)] = values
    return lookup


def write_missing_genes(path: str | Path, genes: list[str]) -> None:
    output = Path(path)
    output.parent.mkdir(parents=True, exist_ok=True)
    pd.DataFrame({"gene": genes}).to_csv(output, index=False)


def make_pseudobulk(
    adata: ad.AnnData,
    *,
    age_model_path: str | Path,
    sample_column: str = "SampleID",
    cell_type_column: str = DEFAULT_CELL_TYPE_COLUMN,
    gene_column: str | None = None,
    min_cells: int = 0,
    age_column: str | None = None,
    metadata_columns: Sequence[str] | None = None,
    missing_genes_output: str | Path | None = None,
) -> tuple[ad.AnnData, list[str]]:
    """Aggregate raw counts and calculate model-aligned TMM logCPM."""
    validate_raw_counts(adata)
    require_obs_column(adata, sample_column)
    require_obs_column(adata, cell_type_column)
    if min_cells < 0:
        raise ValueError("min_cells must be zero or positive.")

    sample_raw = adata.obs[sample_column]
    if sample_raw.isna().any():
        raise ValueError(f"Sample column {sample_column!r} contains missing values.")
    sample_values = sample_raw.astype(str).reset_index(drop=True)
    cell_types = adata.obs[cell_type_column].astype("string").reset_index(drop=True)
    invalid_types = sorted(
        set(cell_types.dropna().astype(str)) - set(CANONICAL_CELL_TYPES) - {"Others"}
    )
    if invalid_types:
        counts = cell_types[cell_types.isin(invalid_types)].value_counts()
        detail = ", ".join(f"{label}={count}" for label, count in counts.items())
        raise ValueError(f"Noncanonical values in {cell_type_column!r}: {detail}")

    _, model_genes = load_age_model(age_model_path)
    input_gene_names = resolve_gene_names(adata, gene_column)
    position_lookup = first_gene_positions(input_gene_names)
    existing_model_positions = np.array(
        [index for index, gene in enumerate(model_genes) if gene in position_lookup],
        dtype=int,
    )
    existing_input_positions = np.array(
        [position_lookup[model_genes[index]] for index in existing_model_positions],
        dtype=int,
    )
    missing_genes = [gene for gene in model_genes if gene not in position_lookup]

    print(f"[genes] requested={len(model_genes):,}", flush=True)
    print(f"[genes] present={len(existing_model_positions):,}", flush=True)
    print(f"[genes] missing={len(missing_genes):,}", flush=True)
    if missing_genes_output is not None:
        write_missing_genes(missing_genes_output, missing_genes)
        print(f"[genes] missing-gene file: {missing_genes_output}", flush=True)

    reserved = {sample_column, cell_type_column, "cell_type", "n_cells"}
    metadata_columns = list(dict.fromkeys(metadata_columns or []))
    invalid_metadata = sorted(set(metadata_columns) & reserved)
    if invalid_metadata:
        raise ValueError(
            "Metadata columns use reserved names: " + ", ".join(invalid_metadata)
        )
    metadata_lookup = _sample_metadata_lookup(
        adata,
        sample_values,
        [column for column in metadata_columns if column != age_column],
    )
    age_lookup = _sample_age_lookup(adata, sample_values, age_column)
    profile_counts: list[np.ndarray] = []
    profile_records: list[dict[str, Any]] = []
    skipped_records: list[dict[str, Any]] = []

    sample_array = sample_values.to_numpy()
    cell_type_array = cell_types.fillna("").astype(str).to_numpy()
    for cell_type in CANONICAL_CELL_TYPES:
        type_mask = cell_type_array == cell_type
        type_samples = pd.unique(sample_array[type_mask])
        for sample in type_samples:
            row_mask = type_mask & (sample_array == sample)
            n_cells = int(np.sum(row_mask))
            if n_cells < min_cells:
                skipped_records.append(
                    {"sample": str(sample), "cell_type": cell_type, "n_cells": n_cells}
                )
                continue
            full_counts = np.zeros(len(model_genes), dtype=np.float64)
            if len(existing_input_positions):
                full_counts[existing_model_positions] = _sum_selected_columns(
                    adata.X, row_mask, existing_input_positions
                )
            if full_counts.sum() <= 0:
                raise ValueError(
                    f"Pseudobulk profile {sample!r}/{cell_type} has zero total counts "
                    "after model-gene alignment."
                )
            record: dict[str, Any] = {
                sample_column: str(sample),
                "cell_type": cell_type,
                "n_cells": n_cells,
            }
            if age_column is not None:
                record[age_column] = age_lookup[str(sample)]
            record.update(metadata_lookup.get(str(sample), {}))
            profile_counts.append(full_counts)
            profile_records.append(record)

    if not profile_records:
        raise ValueError(
            "No pseudobulk profiles remain after cell-type selection and min_cells filtering."
        )
    if skipped_records:
        skipped = pd.DataFrame(skipped_records)
        print(
            f"[filter] skipped {len(skipped):,} sample-by-cell-type profiles "
            f"with fewer than {min_cells} cells",
            flush=True,
        )

    counts = np.vstack(profile_counts)
    obs = pd.DataFrame(profile_records)
    logcpm = np.empty_like(counts, dtype=float)
    for cell_type in CANONICAL_CELL_TYPES:
        row_indices = np.flatnonzero(obs["cell_type"].to_numpy() == cell_type)
        if len(row_indices) == 0:
            print(f"[warning] no retained profiles for {cell_type}", flush=True)
            continue
        type_counts = counts[row_indices, :]
        try:
            dge = ep.make_dgelist(counts=type_counts.T)
            dge = ep.calc_norm_factors(dge, method="TMM")
            normalized = ep.cpm(dge, log=True, prior_count=3)
        except Exception as exc:
            raise RuntimeError(
                f"TMM logCPM failed for {cell_type} with {len(row_indices)} profiles."
            ) from exc
        normalized = np.asarray(normalized, dtype=float).T
        if normalized.shape != type_counts.shape:
            raise ValueError(
                f"edgepython returned shape {normalized.shape} for {cell_type}; "
                f"expected {type_counts.shape}."
            )
        logcpm[row_indices, :] = normalized

    profile_ids = [
        f"{sample}::{cell_type}"
        for sample, cell_type in zip(obs[sample_column], obs["cell_type"])
    ]
    obs.index = pd.Index(profile_ids, name="pseudobulk_id")
    var = pd.DataFrame(index=pd.Index(model_genes, name="gene"))
    var["is_missing"] = var.index.isin(missing_genes)
    var["input_position"] = [
        position_lookup.get(gene, -1) for gene in model_genes
    ]

    pseudobulk = ad.AnnData(X=logcpm, obs=obs, var=var)
    pseudobulk.layers["counts"] = counts
    pseudobulk.uns["scbrainage_pseudobulk"] = {
        "sample_column": sample_column,
        "cell_type_column": cell_type_column,
        "gene_source": "var_names" if gene_column is None else f"var[{gene_column!r}]",
        "age_model": str(age_model_path),
        "min_cells": int(min_cells),
        "normalization": "TMM logCPM",
        "prior_count": 3,
        "edgepython_version": "0.2.6",
        "metadata_columns": metadata_columns,
        "n_missing_genes": int(len(missing_genes)),
        "n_skipped_profiles": int(len(skipped_records)),
    }
    return pseudobulk, missing_genes


def pseudobulk_file(
    input_h5ad: str | Path,
    output_h5ad: str | Path,
    **kwargs: Any,
) -> ad.AnnData:
    """Read an annotated h5ad, build pseudobulk, and write h5ad output."""
    adata = sc.read_h5ad(input_h5ad)
    pseudobulk, _ = make_pseudobulk(adata, **kwargs)
    pseudobulk.write_h5ad(output_h5ad, compression="gzip")
    print(f"[done] pseudobulk h5ad: {output_h5ad}", flush=True)
    return pseudobulk
