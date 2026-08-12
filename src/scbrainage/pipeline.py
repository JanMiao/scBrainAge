"""End-to-end scBrainAge workflow."""

from __future__ import annotations

from pathlib import Path

import scanpy as sc

from .annotation import annotate_adata
from .correction import correct_batch
from .prediction import predict_age
from .pseudobulk import make_pseudobulk


def run_pipeline(
    *,
    input_h5ad: str | Path,
    output_dir: str | Path,
    celltypist_model: str | Path | None,
    cell_type_column: str | None,
    mapping_path: str | Path | None,
    celltypist_gene_column: str | None,
    chunk_size: int,
    age_model_path: str | Path,
    loess_model_path: str | Path,
    sample_column: str = "SampleID",
    gene_column: str | None = None,
    min_cells: int = 0,
    age_column: str | None = None,
    batch_reference_path: str | Path | None = None,
    median_subset_column: str | None = None,
    region_column: str | None = None,
    region_mapping_path: str | Path | None = None,
    min_reference_samples: int = 20,
) -> dict[str, Path]:
    """Run the complete workflow and write deterministic output names."""
    output_dir = Path(output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)
    outputs = {
        "annotated_h5ad": output_dir / "annotated.h5ad",
        "pseudobulk_h5ad": output_dir / "pseudobulk.h5ad",
        "predictions_csv": output_dir / "predictions.csv",
        "missing_genes_csv": output_dir / "missing_genes.csv",
    }
    if age_column is not None:
        outputs["metrics_csv"] = output_dir / "metrics.csv"
    if batch_reference_path is not None:
        outputs["corrected_h5ad"] = output_dir / "corrected.h5ad"
        outputs["batch_offsets_csv"] = output_dir / "batch_offsets.csv"
        outputs["batch_correction_summary_csv"] = (
            output_dir / "batch_correction_summary.csv"
        )
    elif any(
        value is not None
        for value in (median_subset_column, region_column, region_mapping_path)
    ):
        raise ValueError(
            "Batch-correction options require batch_reference_path."
        )

    adata = sc.read_h5ad(input_h5ad)
    annotated = annotate_adata(
        adata,
        celltypist_model=celltypist_model,
        cell_type_column=cell_type_column,
        mapping_path=mapping_path,
        celltypist_gene_column=celltypist_gene_column,
        chunk_size=chunk_size,
    )
    annotated.write_h5ad(outputs["annotated_h5ad"], compression="gzip")
    print(f"[done] annotated h5ad: {outputs['annotated_h5ad']}", flush=True)

    pseudobulk, _ = make_pseudobulk(
        annotated,
        age_model_path=age_model_path,
        sample_column=sample_column,
        gene_column=gene_column,
        min_cells=min_cells,
        age_column=age_column,
        metadata_columns=[
            column
            for column in (median_subset_column, region_column)
            if column is not None
        ],
        missing_genes_output=outputs["missing_genes_csv"],
    )
    pseudobulk.write_h5ad(outputs["pseudobulk_h5ad"], compression="gzip")
    print(f"[done] pseudobulk h5ad: {outputs['pseudobulk_h5ad']}", flush=True)

    prediction_input = pseudobulk
    if batch_reference_path is not None:
        corrected, offsets, summary = correct_batch(
            pseudobulk,
            reference_path=batch_reference_path,
            median_subset_column=median_subset_column,
            region_column=region_column,
            region_mapping_path=region_mapping_path,
            age_column=age_column,
            min_reference_samples=min_reference_samples,
        )
        corrected.write_h5ad(outputs["corrected_h5ad"], compression="gzip")
        offsets.to_csv(outputs["batch_offsets_csv"], index=False)
        summary.to_csv(outputs["batch_correction_summary_csv"], index=False)
        print(f"[done] corrected h5ad: {outputs['corrected_h5ad']}", flush=True)
        prediction_input = corrected

    predictions, metrics = predict_age(
        prediction_input,
        age_model_path=age_model_path,
        loess_model_path=loess_model_path,
        sample_column=sample_column,
        age_column=age_column,
    )
    predictions.to_csv(outputs["predictions_csv"], index=False)
    print(f"[done] predictions: {outputs['predictions_csv']}", flush=True)
    if metrics is not None:
        metrics_path = outputs["metrics_csv"]
        metrics.to_csv(metrics_path, index=False)
        print(f"[done] metrics: {metrics_path}", flush=True)
    return outputs
