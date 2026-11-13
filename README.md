# scBrainAge

scBrainAge predicts cell-type-specific brain age from raw-count scRNA-seq or
snRNA-seq data. It annotates cells, builds pseudobulk profiles, and applies
lifespan clocks for six major brain cell types. Batch correction and model
retraining are optional.

<p align="center">
  <img src="docs/images/workflow.png" alt="scBrainAge workflow" width="100%">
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
  --mapping examples/label_mapping.csv \
  --age-model /path/to/EN_logCPM.pkl \
  --loess-model /path/to/EN_loess.pkl \
  --sample-column SampleID \
  --gene-column gene_name \
  --min-cells 30 \
  --age-column Age
```

### Run CellTypist and batch correction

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
  --region-mapping examples/region_mapping.csv \
  --age-column Age \
  --median-subset-column UseForMedian \
  --min-cells 30 \
  --min-reference-samples 20
```

Batch correction is optional. If `--batch-reference` is omitted, `run`
predicts from the uncorrected pseudobulk logCPM.

In this example, `UseForMedian` is a Boolean sample-level column. Set it to
`True` for control or normal samples used to estimate the test-data median and
to `False` for case or disease samples that should not contribute to that
estimate.

## Example: SEA-AD DFC

We previously analyzed 1,357,145 nuclei from 80 SEA-AD DFC donors using
[the streaming example](examples/seaad_streaming.py). It processes 5,000 cells
at a time, then uses scBrainAge for TMM logCPM, batch correction, and prediction.

Use the prepared `SEAAD_DFC_RNAseq_final-nucleicount.Xonly.h5ad`, with
scDenorm-recovered counts in `X`. The original SEA-AD file has log-normalized
`X` and cannot be substituted directly. Model files must be provided separately.

From the cloned repository:

```bash
python examples/seaad_streaming.py \
  --input /path/to/SEAAD_DFC_RNAseq_final-nucleicount.Xonly.h5ad \
  --output-dir seaad_results \
  --min-cells 40 \
  --celltypist-model /path/to/allen2020_10x_major_celltype_celltypist_model.pkl \
  --age-model /path/to/EN_logCPM.pkl \
  --loess-model /path/to/EN_loess.pkl \
  --reference /path/to/training_reference.pkl
```

This example uses `Donor ID`, `Age at Death` (years), and at least 40 cells per
donor/cell type. DFC maps to `Frontal`; Braak 0–II donors estimate the test
median, and correction applies to all retained donors. These settings reproduce
our confirmed analysis, rather than define controls for every SEA-AD study.

The recorded run retained **479 profiles**, matched all **11,871 model genes**,
and produced `predictions_corrected.csv` and `predictions_uncorrected.csv`.
See the [SEA-AD walkthrough](docs/seaad.md) for input preparation requirements,
outputs, and the confirmed settings.

## Input

Provide an `.h5ad` file with:

- Raw read or UMI counts in `adata.X` (cells × genes).
- Sample IDs in `adata.obs` (default column: `SampleID`).
- Gene identifiers in `adata.var_names`, or a column selected by `--gene-column`.

Age is optional. Provide `--age-column` to calculate age differences and
prediction metrics. Sample-level metadata must be consistent within each sample.

The six cell types are `Astrocyte`, `Excitatory_neuron`, `Inhibitory_neuron`,
`Microglia`, `OPC`, and `Oligodendrocyte`. Other populations are assigned to
`Others` and excluded from age prediction.

When using your own cell annotations, provide `--mapping` if their names differ
from these labels; see the [cell-label mapping format](docs/usage.md#annotate).
For brain-region names that differ from the training reference, use
`--region-mapping`; see the [region mapping format](docs/usage.md#correct-batch).
The example mapping files should be adapted to your annotations and regions.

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
`batch_correction_summary.csv`. See the [user guide](docs/usage.md#output-files)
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

Use [CITATION.cff](CITATION.cff) to cite the software. A paper citation will be
added when available. Released under the [MIT License](LICENSE).

Author: JIAN MIAO
