"""Command-line interface for scBrainAge."""

from __future__ import annotations

import argparse
from pathlib import Path
from typing import Sequence

from . import __version__
from .annotation import annotate_file
from .constants import DEFAULT_CELL_TYPE_COLUMN
from .correction import correct_batch_file
from .pipeline import run_pipeline
from .prediction import predict_file
from .pseudobulk import pseudobulk_file


def _add_annotation_source(parser: argparse.ArgumentParser) -> None:
    source = parser.add_mutually_exclusive_group(required=True)
    source.add_argument(
        "--celltypist-model",
        type=Path,
        help="Trusted CellTypist model pickle.",
    )
    source.add_argument(
        "--cell-type-column",
        help="Existing adata.obs annotation column.",
    )
    parser.add_argument(
        "--mapping",
        type=Path,
        help="CSV/TSV with source_label and target_label columns.",
    )
    parser.add_argument(
        "--celltypist-gene-column",
        help="Optional adata.var column used as CellTypist gene identifiers.",
    )
    parser.add_argument("--chunk-size", type=int, default=100_000)


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="scbrainage",
        description="Cell-type-specific brain age prediction from raw-count h5ad files.",
    )
    parser.add_argument("--version", action="version", version=f"%(prog)s {__version__}")
    subparsers = parser.add_subparsers(dest="command", required=True)

    annotate = subparsers.add_parser(
        "annotate", help="Run CellTypist or validate existing cell-type annotations."
    )
    annotate.add_argument("input", type=Path)
    annotate.add_argument("-o", "--output", type=Path, required=True)
    _add_annotation_source(annotate)

    pseudobulk = subparsers.add_parser(
        "pseudobulk", help="Create model-aligned TMM logCPM pseudobulk profiles."
    )
    pseudobulk.add_argument("input", type=Path)
    pseudobulk.add_argument("-o", "--output", type=Path, required=True)
    pseudobulk.add_argument("--age-model", type=Path, required=True)
    pseudobulk.add_argument("--sample-column", default="SampleID")
    pseudobulk.add_argument("--cell-type-column", default=DEFAULT_CELL_TYPE_COLUMN)
    pseudobulk.add_argument("--gene-column")
    pseudobulk.add_argument("--min-cells", type=int, default=0)
    pseudobulk.add_argument("--age-column")
    pseudobulk.add_argument("--metadata-columns", nargs="*", default=[])
    pseudobulk.add_argument("--missing-genes-output", type=Path)

    correct = subparsers.add_parser(
        "correct-batch", help="Correct pseudobulk logCPM by gene-wise median shifts."
    )
    correct.add_argument("input", type=Path)
    correct.add_argument("-o", "--output", type=Path, required=True)
    correct.add_argument("--reference", type=Path, required=True)
    correct.add_argument("--cell-type-column", default="cell_type")
    correct.add_argument("--median-subset-column")
    correct.add_argument("--region-column")
    correct.add_argument("--region-mapping", type=Path)
    correct.add_argument("--age-column")
    correct.add_argument("--min-reference-samples", type=int, default=20)
    correct.add_argument("--offsets-output", type=Path)
    correct.add_argument("--summary-output", type=Path)

    predict = subparsers.add_parser(
        "predict", help="Apply the six lifespan clocks to pseudobulk logCPM."
    )
    predict.add_argument("input", type=Path)
    predict.add_argument("-o", "--output", type=Path, required=True)
    predict.add_argument("--age-model", type=Path, required=True)
    predict.add_argument("--loess-model", type=Path, required=True)
    predict.add_argument("--sample-column")
    predict.add_argument("--cell-type-column", default="cell_type")
    predict.add_argument("--age-column")
    predict.add_argument("--metrics-output", type=Path)
    predict.add_argument("--missing-genes-output", type=Path)

    run = subparsers.add_parser(
        "run", help="Run annotation, pseudobulk, optional batch correction, and prediction."
    )
    run.add_argument("input", type=Path)
    run.add_argument("--output-dir", type=Path, required=True)
    _add_annotation_source(run)
    run.add_argument("--age-model", type=Path, required=True)
    run.add_argument("--loess-model", type=Path, required=True)
    run.add_argument("--sample-column", default="SampleID")
    run.add_argument("--gene-column")
    run.add_argument("--min-cells", type=int, default=0)
    run.add_argument("--age-column")
    run.add_argument("--batch-reference", type=Path)
    run.add_argument("--median-subset-column")
    run.add_argument("--region-column")
    run.add_argument("--region-mapping", type=Path)
    run.add_argument("--min-reference-samples", type=int, default=20)
    return parser


def _dispatch(args: argparse.Namespace) -> None:
    if args.command == "annotate":
        annotate_file(
            args.input,
            args.output,
            celltypist_model=args.celltypist_model,
            cell_type_column=args.cell_type_column,
            mapping_path=args.mapping,
            celltypist_gene_column=args.celltypist_gene_column,
            chunk_size=args.chunk_size,
        )
        return

    if args.command == "pseudobulk":
        missing_output = args.missing_genes_output or args.output.with_name(
            f"{args.output.stem}.missing_genes.csv"
        )
        pseudobulk_file(
            args.input,
            args.output,
            age_model_path=args.age_model,
            sample_column=args.sample_column,
            cell_type_column=args.cell_type_column,
            gene_column=args.gene_column,
            min_cells=args.min_cells,
            age_column=args.age_column,
            metadata_columns=args.metadata_columns,
            missing_genes_output=missing_output,
        )
        return

    if args.command == "correct-batch":
        offsets_output = args.offsets_output or args.output.with_name(
            f"{args.output.stem}.batch_offsets.csv"
        )
        summary_output = args.summary_output or args.output.with_name(
            f"{args.output.stem}.batch_correction_summary.csv"
        )
        correct_batch_file(
            args.input,
            args.output,
            reference_path=args.reference,
            offsets_output=offsets_output,
            summary_output=summary_output,
            cell_type_column=args.cell_type_column,
            median_subset_column=args.median_subset_column,
            region_column=args.region_column,
            region_mapping_path=args.region_mapping,
            age_column=args.age_column,
            min_reference_samples=args.min_reference_samples,
        )
        return

    if args.command == "predict":
        metrics_output = args.metrics_output
        if args.age_column and metrics_output is None:
            metrics_output = args.output.with_name(f"{args.output.stem}.metrics.csv")
        missing_output = args.missing_genes_output or args.output.with_name(
            f"{args.output.stem}.missing_genes.csv"
        )
        predict_file(
            args.input,
            args.output,
            metrics_output=metrics_output,
            age_model_path=args.age_model,
            loess_model_path=args.loess_model,
            sample_column=args.sample_column,
            cell_type_column=args.cell_type_column,
            age_column=args.age_column,
            missing_genes_output=missing_output,
        )
        return

    run_pipeline(
        input_h5ad=args.input,
        output_dir=args.output_dir,
        celltypist_model=args.celltypist_model,
        cell_type_column=args.cell_type_column,
        mapping_path=args.mapping,
        celltypist_gene_column=args.celltypist_gene_column,
        chunk_size=args.chunk_size,
        age_model_path=args.age_model,
        loess_model_path=args.loess_model,
        sample_column=args.sample_column,
        gene_column=args.gene_column,
        min_cells=args.min_cells,
        age_column=args.age_column,
        batch_reference_path=args.batch_reference,
        median_subset_column=args.median_subset_column,
        region_column=args.region_column,
        region_mapping_path=args.region_mapping,
        min_reference_samples=args.min_reference_samples,
    )


def main(argv: Sequence[str] | None = None) -> None:
    parser = build_parser()
    args = parser.parse_args(argv)
    try:
        _dispatch(args)
    except (FileNotFoundError, KeyError, RuntimeError, ValueError) as exc:
        parser.exit(2, f"error: {exc}\n")


if __name__ == "__main__":
    main()
