# scBrainAge

scBrainAge predicts cell-type-specific brain age from raw-count scRNA-seq or
snRNA-seq data. It annotates cells, builds pseudobulk profiles, and applies
lifespan clocks for six major brain cell types. Batch correction and model
retraining are optional.

<p align="center">
  <img src="docs/workflow.png" alt="scBrainAge workflow" width="100%">
</p>

## Installation

Requires Python 3.10 or newer. Tested on Linux.

```bash
git clone https://github.com/JanMiao/scBrainAge.git
cd scBrainAge
python -m pip install .
```

**Model files must be obtained separately.** They are not included in the
repository or package. Prediction requires a lifespan clock (`EN_logCPM.pkl`)
and LOESS model (`EN_loess.pkl`). Supply a CellTypist model when annotating
cells, and `training_reference.pkl` for batch correction or retraining.
Use trusted model files only.

## Quick start

### Use an existing cell-type annotation

```bash
scbrainage run input.h5ad \
  --output-dir results \
  --cell-type-column author_cell_type \
  --mapping /path/to/label_mapping.csv \
  --age-model /path/to/EN_logCPM.pkl \
  --loess-model /path/to/EN_loess.pkl \
  --sample-column SampleID \
  --gene-column gene_name \
  --min-cells 30 \
  --age-column Age
```

### Run CellTypist (annotate cell type) and batch correction

```bash
scbrainage run input.h5ad \
  --output-dir results \
  --celltypist-model /path/to/celltypist_model.pkl \
  --age-model /path/to/EN_logCPM.pkl \
  --loess-model /path/to/EN_loess.pkl \
  --batch-reference /path/to/training_reference.pkl \
  --sample-column SampleID \
  --gene-column gene_name \
  --region-column BrainDivision \
  --region-mapping /path/to/region_mapping.csv \
  --age-column Age \
  --median-subset-column UseForMedian \
  --min-cells 30 \
  --min-reference-samples 20
```

The SEA-AD example below uses our custom CellTypist classifier,
`allen2020_10x_major_celltype_celltypist_model.pkl`, trained on the Allen
2020 human M1 10x reference with subclass labels grouped into major cell types.
It is provided separately from the three age-model/reference files.

The annotation source and batch correction are independent choices: either
annotation method can be used with or without batch correction. To disable
correction in the second example, omit `--batch-reference` together with
`--median-subset-column`, `--region-column`, `--region-mapping`, and
`--min-reference-samples`. The program then predicts from uncorrected
pseudobulk logCPM.

In this example, `UseForMedian` is a Boolean sample-level column. Set it to
`True` for control or normal samples used to estimate the test-data median and
to `False` for case or disease samples that should not contribute to that
estimate.

## Example: SEA-AD DFC

Download DFC data, recover counts with scDenorm, then run scBrainAge for
cell annotation, pseudobulk aggregation, batch correction, and age prediction.

### 1. Download data

The download command requires the AWS CLI. scDenorm must be installed
separately from scBrainAge for the preparation step.

```bash
aws s3 cp --no-sign-request s3://sea-ad-single-cell-profiling/PFC/RNAseq/SEAAD_DFC_RNAseq_final-nuclei.2026-06-22.h5ad .
```

### 2. Prepare scDenorm counts

With scDenorm installed, run the following Python code to recover counts
from log-normalized `X`, select Braak 0/I/II donors for correction-median
estimation, and save the input for the next command:

```python
from scDenorm.denorm import scdenorm

adata = scdenorm("SEAAD_DFC_RNAseq_final-nuclei.2026-06-22.h5ad", verbose=1)
adata.obs["UseForMedian"] = adata.obs["Braak"].isin(
    ["Braak 0", "Braak I", "Braak II"]
)
adata.write_h5ad("seaad_counts.h5ad", compression="gzip")
```

Recovered counts are stored in `X`; do not substitute the `UMIs` layer or
normalize the recovered counts again. `UseForMedian` is Boolean: correction
medians use the selected donors, and correction applies to all retained donors.

The `final-nuclei` release already excludes low-quality nuclei. No additional
cell/gene QC thresholds were used; scDenorm may remove cells whose recovery
fails. The command below requires at least 40 cells per donor/cell type.

### 3. Run scBrainAge

Place the three model/reference files and the separate CellTypist classifier
shown below in `models/`. Create the confirmed DFC → Frontal mapping and run:

```bash
printf 'source_region,target_region\nDFC,Frontal\n' > seaad_region_mapping.csv

scbrainage run seaad_counts.h5ad \
  --output-dir seaad_results \
  --celltypist-model models/allen2020_10x_major_celltype_celltypist_model.pkl \
  --age-model models/EN_logCPM.pkl \
  --loess-model models/EN_loess.pkl \
  --batch-reference models/training_reference.pkl \
  --sample-column "Donor ID" \
  --age-column "Age at Death" \
  --median-subset-column UseForMedian \
  --region-column "Brain Region" \
  --region-mapping seaad_region_mapping.csv \
  --min-cells 40
```

Predictions are written to `seaad_results/predictions.csv`. Gene alignment
and TMM logCPM are handled by scBrainAge. The standard `run` workflow loads
the full dataset into memory; this documentation revision has not rerun it
on the full DFC dataset.

## Input

Provide an `.h5ad` file with:

- Raw read/UMI counts or scDenorm-recovered counts in `adata.X` (cells × genes).
- Sample IDs in `adata.obs` (default column: `SampleID`).
- Gene identifiers in `adata.var_names`, or a column selected by `--gene-column`.

Age is optional. Provide `--age-column` to calculate age differences and
prediction metrics. Sample-level metadata must be consistent within each sample.

The six cell types are `Astrocyte`, `Excitatory_neuron`, `Inhibitory_neuron`,
`Microglia`, `OPC`, and `Oligodendrocyte`. CellTypist predictions outside these
classes become `Others` and are excluded from age prediction. With existing
annotations, unknown or missing labels require a mapping file.

When using your own cell annotations, provide `--mapping` if their names differ
from these labels; see the [cell-label mapping format](docs/usage.md#annotate).
For brain-region names that differ from the training reference, use
`--region-mapping`; see the [region mapping format](docs/usage.md#correct-batch).
Adapt the mapping contents to your annotations and regions.

## Results

The `run` command writes results to `--output-dir`:

| File | Contents |
|---|---|
| `predictions.csv` | Predicted age for each sample and cell type |
| `annotated.h5ad` | Raw counts with cell-type annotations |
| `pseudobulk.h5ad` | Sample-by-cell-type TMM logCPM profiles |
| `missing_genes.csv` | Model genes absent from the input |
| `metrics.csv` | Per-cell-type R, R², MAE, and RMSE; requires `--age-column` |

Batch correction also produces `corrected.h5ad`, `batch_offsets.csv`, and
`batch_correction_summary.csv`; `predictions.csv` then contains predictions
from the corrected expression. See the [user guide](docs/usage.md#output-files)
for output details and [prediction column definitions](docs/usage.md#predict).

## Commands

Use `run` for the complete workflow, or run individual stages:

| Command | Purpose | Documentation |
|---|---|---|
| `run` | Annotate → pseudobulk → optional correction → predict | [Arguments](docs/usage.md#run) |
| `annotate` | Run CellTypist or use existing cell labels | [Arguments and mapping format](docs/usage.md#annotate) |
| `pseudobulk` | Aggregate counts and calculate TMM logCPM | [Arguments](docs/usage.md#pseudobulk) |
| `correct-batch` | Apply reference-median batch correction | [Arguments and matching rules](docs/usage.md#correct-batch) |
| `predict` | Predict ages from pseudobulk profiles | [Arguments and output columns](docs/usage.md#predict) |
| `train` | Retrain clocks using selected reference samples and genes | [Arguments and selection formats](docs/usage.md#train) |

```bash
scbrainage --version
scbrainage --help
scbrainage run --help
```

For errors and reference details, see [Troubleshooting](docs/usage.md#troubleshooting)
and [Training reference](docs/usage.md#training-reference).

## Citation and license
A paper citation will be added when available
