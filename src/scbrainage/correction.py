"""Median-shift correction for cohort-specific logCPM batches."""

from __future__ import annotations

import warnings
from pathlib import Path
from typing import Any

import anndata as ad
import numpy as np
import pandas as pd
import scanpy as sc
import scipy.sparse as sp

from .constants import CANONICAL_CELL_TYPES
from .utils import load_pickle, require_obs_column

DEFAULT_REFERENCE_REGION = "Frontal"


def _dense(matrix: Any) -> np.ndarray:
    if sp.issparse(matrix):
        matrix = matrix.toarray()
    result = np.asarray(matrix, dtype=float)
    if result.ndim != 2:
        raise ValueError("Pseudobulk expression matrix must be two-dimensional.")
    return result


def _read_region_mapping(path: str | Path | None, supported: set[str]) -> dict[str, str]:
    if path is None:
        return {}
    path = Path(path)
    separator = "\t" if path.suffix.lower() in {".tsv", ".txt"} else ","
    table = pd.read_csv(path, sep=separator, dtype=str)
    required = {"source_region", "target_region"}
    if not required.issubset(table.columns):
        raise ValueError(
            f"Region mapping {path} must contain source_region and target_region columns."
        )
    table = table[["source_region", "target_region"]].dropna()
    conflicts = table.groupby("source_region")["target_region"].nunique()
    conflicts = conflicts[conflicts > 1]
    if not conflicts.empty:
        raise ValueError(
            "Region mapping contains conflicting source_region values: "
            + ", ".join(map(str, conflicts.index))
        )
    invalid = sorted(set(table["target_region"]) - supported)
    if invalid:
        raise ValueError(
            "Unknown target_region values in region mapping: "
            + ", ".join(invalid)
            + ". Supported regions: "
            + ", ".join(sorted(supported))
        )
    return dict(zip(table["source_region"], table["target_region"]))


def _validate_boolean_column(series: pd.Series, column: str) -> np.ndarray:
    observed = series.dropna()
    invalid_type = not (
        pd.api.types.is_bool_dtype(series.dtype)
        or all(isinstance(value, (bool, np.bool_)) for value in observed)
    )
    if series.isna().any() or invalid_type:
        counts = series.astype("string").fillna("<NA>").value_counts(dropna=False)
        detail = ", ".join(f"{value}={count}" for value, count in counts.items())
        raise ValueError(
            f"Median-subset column {column!r} must contain only Boolean True/False "
            f"without missing values. Observed: {detail}"
        )
    return series.astype(bool).to_numpy()


def _load_reference(
    path: str | Path, genes: list[str]
) -> tuple[dict[str, pd.DataFrame], pd.DataFrame]:
    payload = load_pickle(path)
    if not isinstance(payload, dict):
        raise ValueError("Training reference pickle must contain a dictionary.")
    required = {"gene_name", "metadata", *CANONICAL_CELL_TYPES}
    missing = sorted(required - set(payload))
    if missing:
        raise ValueError("Training reference is missing keys: " + ", ".join(missing))

    reference_genes = pd.Index(np.asarray(payload["gene_name"]).astype(str))
    if reference_genes.has_duplicates:
        duplicated = reference_genes[reference_genes.duplicated()].unique()
        raise ValueError(
            "Training reference has duplicate genes: " + ", ".join(duplicated[:10])
        )
    test_genes = pd.Index(genes)
    absent = test_genes.difference(reference_genes)
    extra = reference_genes.difference(test_genes)
    if len(absent) or len(extra):
        raise ValueError(
            "Training-reference genes do not match pseudobulk genes "
            f"(missing={len(absent)}, extra={len(extra)})."
        )
    positions = reference_genes.get_indexer(test_genes)

    metadata = payload["metadata"]
    if not isinstance(metadata, pd.DataFrame):
        raise ValueError("Training reference metadata must be a pandas DataFrame.")
    for column in ("SampleID", "BrainDivision", "Age"):
        if column not in metadata.columns:
            raise ValueError(f"Training reference metadata lacks column {column!r}.")
    sample_ids = metadata["SampleID"].astype("string")
    if sample_ids.isna().any() or sample_ids.duplicated().any():
        raise ValueError("Training reference SampleID values must be nonmissing and unique.")
    metadata = metadata.copy()
    metadata["SampleID"] = sample_ids.astype(str)
    metadata["Age"] = pd.to_numeric(metadata["Age"], errors="coerce")
    if metadata["Age"].isna().any():
        raise ValueError("Training reference Age must be numeric and nonmissing.")
    metadata = metadata.set_index("SampleID", drop=False)

    matrices: dict[str, pd.DataFrame] = {}
    for cell_type in CANONICAL_CELL_TYPES:
        matrix = payload[cell_type]
        if isinstance(matrix, pd.DataFrame):
            columns = pd.Index(matrix.columns)
            if columns.has_duplicates or set(columns) != set(reference_genes):
                raise ValueError(f"Training-reference genes do not match for {cell_type}.")
            if matrix.index.hasnans or matrix.index.has_duplicates:
                raise ValueError(f"Invalid training-reference sample identifiers for {cell_type}.")
            ids = matrix.index.astype(str)
            values = matrix.loc[:, reference_genes].to_numpy(dtype=float)
        elif isinstance(matrix, dict) and {"X", "SampleID"}.issubset(matrix):
            values = np.asarray(matrix["X"], dtype=float)
            ids = pd.Index(np.asarray(matrix["SampleID"]).astype(str))
        else:
            raise ValueError(
                f"Training-reference matrix for {cell_type} must be a DataFrame "
                "or a dictionary containing X and SampleID."
            )
        if values.ndim != 2 or values.shape[1] != len(reference_genes):
            raise ValueError(f"Invalid training-reference matrix shape for {cell_type}.")
        if len(ids) != values.shape[0] or not pd.Index(ids).isin(metadata.index).all():
            raise ValueError(f"Training-reference sample identifiers are invalid for {cell_type}.")
        aligned_values = (
            values
            if np.array_equal(positions, np.arange(len(reference_genes)))
            else values[:, positions]
        )
        matrices[cell_type] = pd.DataFrame(
            aligned_values, index=pd.Index(ids), columns=test_genes, copy=False
        )
    return matrices, metadata


def _warn_unknown_regions(
    raw_regions: pd.Series,
    unknown_mask: pd.Series,
    supported_regions: list[str],
) -> None:
    counts = raw_regions[unknown_mask].astype("string").fillna("<NA>").value_counts()
    detail = ", ".join(f"{value}={count}" for value, count in counts.items())
    warnings.warn(
        "Unknown brain region(s): "
        + detail
        + f". Falling back to {DEFAULT_REFERENCE_REGION!r}. Supported regions: "
        + ", ".join(supported_regions)
        + ". Use --region-mapping with source_region,target_region columns to map names.",
        UserWarning,
        stacklevel=3,
    )


def correct_batch(
    pseudobulk: ad.AnnData,
    *,
    reference_path: str | Path,
    cell_type_column: str = "cell_type",
    median_subset_column: str | None = None,
    region_column: str | None = None,
    region_mapping_path: str | Path | None = None,
    age_column: str | None = None,
    min_reference_samples: int = 20,
) -> tuple[ad.AnnData, pd.DataFrame, pd.DataFrame]:
    """Subtract region/cell-type gene-wise test-minus-training median offsets."""
    if min_reference_samples < 1:
        raise ValueError("min_reference_samples must be at least 1.")
    require_obs_column(pseudobulk, cell_type_column)
    if "uncorrected_logcpm" in pseudobulk.layers:
        raise ValueError("Input already contains layers['uncorrected_logcpm'].")

    expression = _dense(pseudobulk.X)
    matrices, metadata = _load_reference(
        reference_path, pseudobulk.var_names.astype(str).tolist()
    )
    supported_regions = (
        metadata["BrainDivision"].dropna().astype(str).value_counts().index.tolist()
    )
    if DEFAULT_REFERENCE_REGION not in supported_regions:
        raise ValueError("Training reference does not contain the required Frontal region.")
    supported_set = set(supported_regions)
    mapping = _read_region_mapping(region_mapping_path, supported_set)

    if region_column is None:
        raw_regions = pd.Series(
            DEFAULT_REFERENCE_REGION, index=pseudobulk.obs_names, dtype="string"
        )
    else:
        require_obs_column(pseudobulk, region_column)
        raw_regions = pseudobulk.obs[region_column].astype("string")
    mapped_regions = raw_regions.map(mapping).fillna(raw_regions)
    unknown_mask = mapped_regions.isna() | ~mapped_regions.isin(supported_set)
    if unknown_mask.any():
        _warn_unknown_regions(raw_regions, unknown_mask, supported_regions)
        mapped_regions = mapped_regions.mask(unknown_mask, DEFAULT_REFERENCE_REGION)
    canonical_regions = mapped_regions.astype(str).to_numpy()

    if median_subset_column is None:
        median_subset = np.ones(pseudobulk.n_obs, dtype=bool)
    else:
        require_obs_column(pseudobulk, median_subset_column)
        median_subset = _validate_boolean_column(
            pseudobulk.obs[median_subset_column], median_subset_column
        )

    ages: np.ndarray | None = None
    if age_column is not None:
        require_obs_column(pseudobulk, age_column)
        numeric = pd.to_numeric(pseudobulk.obs[age_column], errors="coerce")
        invalid = pseudobulk.obs[age_column].notna() & numeric.isna()
        if invalid.any():
            counts = pseudobulk.obs.loc[invalid, age_column].astype(str).value_counts()
            detail = ", ".join(f"{value}={count}" for value, count in counts.items())
            raise ValueError(f"Age column {age_column!r} contains non-numeric values: {detail}")
        ages = numeric.to_numpy(dtype=float)

    cell_types = pseudobulk.obs[cell_type_column].astype("string")
    invalid_types = sorted(set(cell_types.dropna().astype(str)) - set(CANONICAL_CELL_TYPES))
    if invalid_types:
        counts = cell_types[cell_types.isin(invalid_types)].value_counts()
        detail = ", ".join(f"{value}={count}" for value, count in counts.items())
        raise ValueError(f"Noncanonical cell types in {cell_type_column!r}: {detail}")

    corrected = expression.copy()
    offsets_records: list[dict[str, Any]] = []
    summary_records: list[dict[str, Any]] = []
    cell_type_values = cell_types.astype(str).to_numpy()

    for cell_type in CANONICAL_CELL_TYPES:
        cell_type_mask = cell_type_values == cell_type
        for test_region in pd.unique(canonical_regions[cell_type_mask]):
            group_mask = cell_type_mask & (canonical_regions == test_region)
            test_reference_mask = group_mask & median_subset
            if not test_reference_mask.any():
                raise ValueError(
                    f"No True median-subset profiles for {cell_type}/{test_region}."
                )

            matrix = matrices[cell_type]
            available_ids = matrix.index.intersection(metadata.index)
            ct_metadata = metadata.loc[available_ids]
            requested_ids = ct_metadata.index[
                ct_metadata["BrainDivision"].astype(str) == test_region
            ]
            reference_region = test_region
            region_fallback = len(requested_ids) < min_reference_samples
            if region_fallback:
                warnings.warn(
                    f"Only {len(requested_ids)} training references for "
                    f"{cell_type}/{test_region}; falling back to Frontal "
                    f"(minimum={min_reference_samples}).",
                    UserWarning,
                    stacklevel=2,
                )
                reference_region = DEFAULT_REFERENCE_REGION
                requested_ids = ct_metadata.index[
                    ct_metadata["BrainDivision"].astype(str) == reference_region
                ]
            if len(requested_ids) == 0:
                raise ValueError(f"No Frontal training references for {cell_type}.")

            selected_ids = requested_ids
            age_min = age_max = np.nan
            age_fallback = False
            if ages is not None:
                selected_ages = ages[test_reference_mask]
                if np.isnan(selected_ages).any():
                    raise ValueError(
                        f"Age column {age_column!r} has missing values in the median subset "
                        f"for {cell_type}/{test_region}."
                    )
                age_min = float(np.min(selected_ages))
                age_max = float(np.max(selected_ages))
                matched = ct_metadata.loc[requested_ids]
                selected_ids = matched.index[
                    matched["Age"].between(age_min, age_max, inclusive="both")
                ]
                if len(selected_ids) < min_reference_samples:
                    age_fallback = True
                    warnings.warn(
                        f"Only {len(selected_ids)} age-matched training references for "
                        f"{cell_type}/{test_region} in [{age_min}, {age_max}]; "
                        f"using all {len(requested_ids)} references from {reference_region}.",
                        UserWarning,
                        stacklevel=2,
                    )
                    selected_ids = requested_ids

            test_median = np.nanmedian(expression[test_reference_mask, :], axis=0)
            reference_median = np.nanmedian(
                matrix.loc[selected_ids].to_numpy(dtype=float), axis=0
            )
            offset = test_median - reference_median
            corrected[group_mask, :] = expression[group_mask, :] - offset

            offsets_records.extend(
                {
                    "test_region": test_region,
                    "reference_region": reference_region,
                    "cell_type": cell_type,
                    "gene": gene,
                    "batch_offset": value,
                }
                for gene, value in zip(pseudobulk.var_names.astype(str), offset)
            )
            summary_records.append(
                {
                    "test_region": test_region,
                    "reference_region": reference_region,
                    "cell_type": cell_type,
                    "n_test_profiles": int(group_mask.sum()),
                    "n_test_median_profiles": int(test_reference_mask.sum()),
                    "n_reference_region": int(len(requested_ids)),
                    "n_reference_used": int(len(selected_ids)),
                    "test_age_min": age_min,
                    "test_age_max": age_max,
                    "region_fallback": region_fallback,
                    "age_fallback": age_fallback,
                    "median_abs_batch_offset": float(np.nanmedian(np.abs(offset))),
                }
            )

    result = pseudobulk.copy()
    result.layers["uncorrected_logcpm"] = expression
    result.X = corrected
    result.obs["scbrainage_reference_region"] = canonical_regions
    result.uns["scbrainage_batch_correction"] = {
        "method": "gene-wise median shift",
        "formula": "test median logCPM - training median logCPM",
        "reference": str(reference_path),
        "default_region": DEFAULT_REFERENCE_REGION,
        "region_column": region_column,
        "age_column": age_column,
        "median_subset_column": median_subset_column,
        "min_reference_samples": int(min_reference_samples),
    }
    return result, pd.DataFrame(offsets_records), pd.DataFrame(summary_records)


def correct_batch_file(
    input_h5ad: str | Path,
    output_h5ad: str | Path,
    *,
    offsets_output: str | Path,
    summary_output: str | Path,
    **kwargs: Any,
) -> ad.AnnData:
    """Read, correct, and write a pseudobulk h5ad plus audit tables."""
    pseudobulk = sc.read_h5ad(input_h5ad)
    corrected, offsets, summary = correct_batch(pseudobulk, **kwargs)
    Path(output_h5ad).parent.mkdir(parents=True, exist_ok=True)
    corrected.write_h5ad(output_h5ad, compression="gzip")
    Path(offsets_output).parent.mkdir(parents=True, exist_ok=True)
    Path(summary_output).parent.mkdir(parents=True, exist_ok=True)
    offsets.to_csv(offsets_output, index=False)
    summary.to_csv(summary_output, index=False)
    print(f"[done] corrected pseudobulk h5ad: {output_h5ad}", flush=True)
    print(f"[done] batch offsets: {offsets_output}", flush=True)
    print(f"[done] batch correction summary: {summary_output}", flush=True)
    return corrected
