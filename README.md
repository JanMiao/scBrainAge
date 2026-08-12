# scBrainAge

`scBrainAge` is a command-line tool for cell-type-specific brain-age
prediction from raw-count scRNA-seq or snRNA-seq data stored in AnnData
(`.h5ad`).

<p align="center">
  <img src="docs/images/workfolw.png" alt="scBrainAge workflow: cell-type annotation, pseudobulk generation, optional batch correction, and cell-type-specific brain-age prediction" width="100%">
</p>

It provides a reproducible five-command workflow:

```text
raw-count h5ad
    |
    +-- annotate --------> cell-level canonical brain-cell labels
    |
    +-- pseudobulk ------> sample × cell-type TMM logCPM
    |
    +-- correct-batch ---> optional reference-median batch correction
    |
    +-- predict ---------> cell-type-specific age estimates and metrics

run executes the complete workflow in one command.
```

> **Project status:** scBrainAge is under active development and is not yet
> published on PyPI. Model pickle files are not stored in this repository.
> Users must supply trusted model paths.

## Contents

- [Features](#features)
- [Installation](#installation)
- [Required model files](#required-model-files)
- [Input data contract](#input-data-contract)
- [Quick start](#quick-start)
- [Canonical cell types](#canonical-cell-types)
- [Command reference](#command-reference)
  - [annotate](#scbrainage-annotate)
  - [pseudobulk](#scbrainage-pseudobulk)
  - [correct-batch](#scbrainage-correct-batch)
  - [predict](#scbrainage-predict)
  - [run](#scbrainage-run)
- [Mapping-file formats](#mapping-file-formats)
- [Batch-correction reference and brain regions](#batch-correction-reference-and-brain-regions)
- [Output reference](#output-reference)
- [Common errors and warnings](#common-errors-and-warnings)
- [Development and testing](#development-and-testing)
- [Related software](#related-software)

## Features

- Accepts raw-count scRNA-seq and snRNA-seq AnnData files.
- Runs CellTypist or validates a user-provided cell-type annotation.
- Collapses predictions into six modeled brain-cell types plus `Others`.
- Aggregates raw counts by sample and cell type.
- Aligns genes to the lifespan-clock feature order and fills missing genes
  with zero.
- Calculates TMM-normalized logCPM with edgepython.
- Optionally corrects a new cohort using matched training-reference medians.
- Predicts age with six cell-type-specific lifespan clocks.
- Optionally reports Pearson R, R2, MAE, and RMSE when chronological age is
  available.
- Preserves auditable metadata, raw pseudobulk counts, uncorrected logCPM, and
  batch offsets.

## Installation

### Requirements

- Python 3.10 or newer
- Linux is currently the tested platform
- Enough memory to load the input AnnData and the supplied model files

Clone and install the current development version:

```bash
git clone https://github.com/JanMiao/scBrainAge.git
cd scBrainAge
python -m pip install .
```

Install an editable development environment:

```bash
python -m pip install -e ".[dev]"
pytest
```

Verify the installation:

```bash
scbrainage --version
scbrainage --help
scbrainage COMMAND --help
```

## Required model files

The repository deliberately excludes all `.pkl` files. Depending on the
commands used, provide the following trusted files:

| Logical name | CLI option | Required by | Purpose |
|---|---|---|---|
| CellTypist model | `--celltypist-model` | `annotate` or `run` when CellTypist is used | Cell-level type classification |
| Lifespan age model | `--age-model` | `pseudobulk`, `predict`, `run` | Defines ordered clock genes and six prediction models |
| LOESS calibration | `--loess-model` | `predict`, `run` | Expected age-difference calibration |
| Training reference | `--reference` or `--batch-reference` | Optional batch correction | Training logCPM plus sample metadata |

Pickle deserialization can execute arbitrary code. Only load model files from
a trusted source.

## Input data contract

### Raw cell-level h5ad

The `annotate`, `pseudobulk`, and `run` workflows expect:

- A readable `.h5ad` file.
- A cell-by-gene matrix in `adata.X`.
- `adata.X` must contain finite, non-negative, integer-valued raw counts.
  Data in `adata.raw` or another layer is not used as a substitute.
- A nonmissing sample identifier column in `adata.obs`. Its default name
  is `SampleID`.
- Gene identifiers in `adata.var_names` by default, or in a selected
  `adata.var` column.
- Any sample-level age, region, or median-subset value must be consistent
  across every cell belonging to the same sample.

CellTypist normalization is performed on temporary chunks. The annotated
output retains the original raw counts in `adata.X`.

### Pseudobulk h5ad

The `correct-batch` and `predict` commands expect one row per
sample-by-cell-type profile:

- `X` contains logCPM.
- `obs` contains a sample identifier and canonical cell type.
- `var_names` contains gene identifiers.
- A scBrainAge-generated pseudobulk file additionally contains summed counts
  in `layers["counts"]` and provenance in
  `uns["scbrainage_pseudobulk"]`.

## Quick start

### One-command workflow using an existing annotation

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

### One-command workflow using CellTypist and batch correction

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

Batch correction is optional. Without `--batch-reference`, `run`
predicts directly from the uncorrected pseudobulk logCPM.

## Canonical cell types

The six modeled cell types are spelled exactly as follows:

- `Astrocyte`
- `Excitatory_neuron`
- `Inhibitory_neuron`
- `Microglia_macrophage`
- `OPC`
- `Oligodendrocyte`

The seventh annotation category is `Others`. Profiles labeled
`Others` are retained in the annotated cell-level h5ad but excluded from
pseudobulk clock prediction.

## Command reference

General syntax:

```text
scbrainage [--version] COMMAND [OPTIONS]
```

| Global argument | Required | Default | Meaning |
|---|---:|---|---|
| `--version` | No | — | Print the installed scBrainAge version and exit. |
| `-h, --help` | No | — | Show top-level or subcommand help and exit. |

### `scbrainage annotate`

Assign canonical cell types using CellTypist, or validate and map an existing
annotation column.

```text
scbrainage annotate INPUT -o OUTPUT
    (--celltypist-model MODEL | --cell-type-column COLUMN)
    [--mapping FILE]
    [--celltypist-gene-column COLUMN]
    [--chunk-size INTEGER]
```

Exactly one annotation source is required:
`--celltypist-model` or `--cell-type-column`.

| Argument | Type | Required | Default | Meaning |
|---|---|---:|---|---|
| `INPUT` | path | Yes | — | Raw-count cell-level h5ad. |
| `-o, --output` | path | Yes | — | Annotated h5ad to create. |
| `--celltypist-model` | path | Conditional | — | Trusted CellTypist model pickle. Mutually exclusive with `--cell-type-column`. |
| `--cell-type-column` | string | Conditional | — | Existing `adata.obs` column containing cell-type labels. Mutually exclusive with `--celltypist-model`. |
| `--mapping` | path | No | None | CSV/TSV mapping with `source_label,target_label`. Valid only with `--cell-type-column`. |
| `--celltypist-gene-column` | string | No | Auto-detect | `adata.var` column used as CellTypist gene identifiers in CellTypist mode. If omitted, scBrainAge chooses the candidate with greatest model overlap from `var_names`, `gene_name`, `feature_name`, `gene_symbols`, `gene_symbol`, and `symbol`. |
| `--chunk-size` | integer | No | `100000` | Maximum cells processed in each CellTypist chunk. Must be positive. |

CellTypist is run with `majority_voting=False`. Each chunk is normalized
to 10,000 counts per cell and log1p transformed before annotation. CellTypist
labels outside the six canonical types are assigned to `Others`.

When an existing annotation is used:

- Without `--mapping`, every label must already match a canonical label
  or `Others`. Unknown labels cause an error showing values and counts.
- With `--mapping`, explicit mappings are applied first and all remaining
  unknown or missing labels become `Others`.

Example using CellTypist:

```bash
scbrainage annotate input.h5ad \
  --celltypist-model /path/to/celltypist_model.pkl \
  --chunk-size 100000 \
  --output annotated.h5ad
```

Example using an existing annotation:

```bash
scbrainage annotate input.h5ad \
  --cell-type-column author_cell_type \
  --mapping examples/label_mapping.csv \
  --output annotated.h5ad
```

Output additions:

| Location | Meaning |
|---|---|
| `obs["scbrainage_cell_type"]` | Canonical six-class label or `Others`. |
| `obs["celltypist_label"]` | Original CellTypist label; present only in CellTypist mode. |
| `obs["celltypist_score"]` | Maximum CellTypist probability; present only in CellTypist mode. |
| `uns["scbrainage_annotation"]` | Annotation method, source/model, gene source, and mapping provenance. |

### `scbrainage pseudobulk`

Aggregate raw counts by sample and canonical cell type, align to model genes,
then calculate TMM logCPM separately for each cell type.

```text
scbrainage pseudobulk INPUT -o OUTPUT --age-model MODEL
    [--sample-column COLUMN]
    [--cell-type-column COLUMN]
    [--gene-column COLUMN]
    [--min-cells INTEGER]
    [--age-column COLUMN]
    [--metadata-columns [COLUMN ...]]
    [--missing-genes-output FILE]
```

| Argument | Type | Required | Default | Meaning |
|---|---|---:|---|---|
| `INPUT` | path | Yes | — | Annotated raw-count cell-level h5ad. |
| `-o, --output` | path | Yes | — | Pseudobulk h5ad to create. |
| `--age-model` | path | Yes | — | Trusted lifespan-clock pickle. Its `gene_name` entry defines feature order. |
| `--sample-column` | string | No | `SampleID` | `adata.obs` column defining biological samples. Values must be nonmissing. |
| `--cell-type-column` | string | No | `scbrainage_cell_type` | `adata.obs` column containing canonical labels. |
| `--gene-column` | string | No | None | `adata.var` column containing gene identifiers. If omitted, use `adata.var_names`. |
| `--min-cells` | integer | No | `0` | Minimum cells required to retain a sample-by-cell-type profile. A profile is skipped when `n_cells < min_cells`. Must be non-negative. |
| `--age-column` | string | No | None | Numeric sample-level chronological-age column copied from cell-level `obs` into pseudobulk `obs`. |
| `--metadata-columns` | strings | No | Empty | Additional sample-level `obs` columns copied into pseudobulk `obs`. Provide column names separated by spaces. |
| `--missing-genes-output` | path | No | `<OUTPUT_STEM>.missing_genes.csv` | CSV listing model genes absent from the input. |

Each column supplied through `--metadata-columns` must have exactly one
consistent value per sample. Conflicting values, or a mixture of missing and
nonmissing values within the same sample, cause an error. The age column may
contain missing cells, but all observed ages within a sample must agree.

Gene behavior:

- Model genes are ordered exactly as in the lifespan model.
- The first occurrence is used when input gene identifiers are duplicated.
- Missing model genes are filled with zero in summed counts.
- Genes not used by the model are omitted from the pseudobulk result.
- A zero-total profile after model-gene alignment causes an error.

Normalization:

1. Sum raw counts per sample and canonical cell type.
2. Calculate TMM normalization factors separately within each cell type.
3. Calculate logCPM with `log=True` and `prior_count=3` using
   edgepython 0.2.6.

Example:

```bash
scbrainage pseudobulk annotated.h5ad \
  --age-model /path/to/EN_logCPM.pkl \
  --sample-column SampleID \
  --cell-type-column scbrainage_cell_type \
  --gene-column gene_name \
  --min-cells 30 \
  --age-column Age \
  --metadata-columns BrainDivision UseForMedian \
  --output pseudobulk.h5ad
```

### `scbrainage correct-batch`

Optionally correct a new cohort before prediction using gene-wise median
differences between test and training logCPM.

```text
scbrainage correct-batch INPUT -o OUTPUT --reference REFERENCE
    [--cell-type-column COLUMN]
    [--median-subset-column COLUMN]
    [--region-column COLUMN]
    [--region-mapping FILE]
    [--age-column COLUMN]
    [--min-reference-samples INTEGER]
    [--offsets-output FILE]
    [--summary-output FILE]
```

| Argument | Type | Required | Default | Meaning |
|---|---|---:|---|---|
| `INPUT` | path | Yes | — | Pseudobulk logCPM h5ad. |
| `-o, --output` | path | Yes | — | Corrected pseudobulk h5ad to create. |
| `--reference` | path | Yes | — | Trusted combined training-reference pickle containing logCPM, sample IDs, genes, age, and brain region. |
| `--cell-type-column` | string | No | `cell_type` | Pseudobulk `obs` column containing canonical cell types. |
| `--median-subset-column` | string | No | None | Boolean pseudobulk `obs` column. Only `True` profiles define the test median and test age range; the offset is applied to all profiles in the group. |
| `--region-column` | string | No | None | Pseudobulk `obs` column containing test brain regions. If omitted, every profile uses `Frontal`. |
| `--region-mapping` | path | No | None | CSV/TSV mapping with `source_region,target_region` columns. |
| `--age-column` | string | No | None | Numeric pseudobulk `obs` age column. If supplied, reference ages are matched to the inclusive test minimum–maximum range. If omitted, all ages in the selected reference region are eligible. |
| `--min-reference-samples` | integer | No | `20` | Minimum number of training profiles required for region and age matching. Must be at least 1. |
| `--offsets-output` | path | No | `<OUTPUT_STEM>.batch_offsets.csv` | Gene-level offset table. |
| `--summary-output` | path | No | `<OUTPUT_STEM>.batch_correction_summary.csv` | Group-level matching and fallback summary. |

For every test-region × cell-type × gene combination:

```text
batch_offset = median(test reference subset logCPM)
             - median(matched training logCPM)

corrected_logCPM = original_test_logCPM - batch_offset
```

Reference-selection rules:

1. If `--region-column` is absent, use `Frontal`.
2. Apply an explicit region mapping when supplied.
3. Unknown or missing test regions emit a warning, list supported regions,
   recommend a mapping file, and fall back to `Frontal`.
4. If the requested region has fewer than `--min-reference-samples`
   profiles for a cell type, warn and use `Frontal`.
5. If `--age-column` is supplied, select training ages within the
   inclusive minimum–maximum age range of the test median subset.
6. If the age-matched reference has fewer than the minimum, warn and use all
   training profiles from the selected or fallback region.
7. If a region-by-cell-type group has no `True` median-subset profile,
   stop with an error.

The median-subset column must contain actual Boolean values `True` and
`False` only; strings such as `yes/no` or `0/1` are rejected.
Corrected logCPM values are not clipped and may be negative.

Example:

```bash
scbrainage correct-batch pseudobulk.h5ad \
  --reference /path/to/training_reference.pkl \
  --region-column BrainDivision \
  --region-mapping examples/region_mapping.csv \
  --age-column Age \
  --median-subset-column UseForMedian \
  --min-reference-samples 20 \
  --output corrected.h5ad
```

### `scbrainage predict`

Apply the six lifespan clocks to pseudobulk logCPM. Batch correction is not
required; `predict` works with either `pseudobulk.h5ad` or
`corrected.h5ad`.

```text
scbrainage predict INPUT -o OUTPUT
    --age-model MODEL
    --loess-model MODEL
    [--sample-column COLUMN]
    [--cell-type-column COLUMN]
    [--age-column COLUMN]
    [--metrics-output FILE]
    [--missing-genes-output FILE]
```

| Argument | Type | Required | Default | Meaning |
|---|---|---:|---|---|
| `INPUT` | path | Yes | — | Uncorrected or corrected pseudobulk logCPM h5ad. |
| `-o, --output` | path | Yes | — | Prediction CSV to create. |
| `--age-model` | path | Yes | — | Trusted lifespan-clock pickle containing six models and ordered genes. |
| `--loess-model` | path | Yes | — | Trusted LOESS calibration pickle for the six cell types. |
| `--sample-column` | string | No | From pseudobulk provenance; otherwise `SampleID` | Pseudobulk `obs` sample-ID column. |
| `--cell-type-column` | string | No | `cell_type` | Pseudobulk `obs` cell-type column. |
| `--age-column` | string | No | None | Numeric chronological-age column. Enables age differences, LOESS correction, and metrics. |
| `--metrics-output` | path | No | `<OUTPUT_STEM>.metrics.csv` when age is supplied; otherwise no file | Combined per-cell-type metrics CSV. Requires `--age-column`. |
| `--missing-genes-output` | path | No | `<OUTPUT_STEM>.missing_genes.csv` | CSV listing model genes absent from pseudobulk input. |

Missing model genes are filled with zero at prediction time and reported.
Duplicate pseudobulk gene identifiers use the first occurrence.

Without `--age-column`, the prediction table contains sample ID,
`cell_type`, `Age_pred`, and `n_cells` when available.
With chronological age, it additionally contains:

| Column | Meaning |
|---|---|
| User-selected age column | Observed chronological age. |
| `AgeDiff` | `Age_pred - chronological_age`. |
| `Expected_AgeDiff` | Expected age difference interpolated from the cell-type LOESS calibration. Values outside its age range use the nearest endpoint. |
| `cAgeDiff` | `AgeDiff - Expected_AgeDiff`. |
| `cAge` | `chronological_age + cAgeDiff`. |

Metrics are calculated separately for every observed canonical cell type:

| Metric | Meaning |
|---|---|
| `n_samples` | Profiles with finite observed and predicted ages. |
| `Pearson_R` | Pearson correlation; reported as missing if fewer than two valid profiles or either vector has zero variance. |
| `R2` | Coefficient of determination; requires at least two valid profiles. |
| `MAE` | Mean absolute error. |
| `RMSE` | Root mean squared error. |

Example:

```bash
scbrainage predict corrected.h5ad \
  --age-model /path/to/EN_logCPM.pkl \
  --loess-model /path/to/EN_loess.pkl \
  --sample-column SampleID \
  --age-column Age \
  --output predictions.csv
```

### `scbrainage run`

Run annotation, pseudobulk, optional batch correction, and prediction with
deterministic output names.

```text
scbrainage run INPUT --output-dir DIRECTORY
    (--celltypist-model MODEL | --cell-type-column COLUMN)
    --age-model MODEL
    --loess-model MODEL
    [--mapping FILE]
    [--celltypist-gene-column COLUMN]
    [--chunk-size INTEGER]
    [--sample-column COLUMN]
    [--gene-column COLUMN]
    [--min-cells INTEGER]
    [--age-column COLUMN]
    [--batch-reference REFERENCE]
    [--median-subset-column COLUMN]
    [--region-column COLUMN]
    [--region-mapping FILE]
    [--min-reference-samples INTEGER]
```

Exactly one annotation source is required:
`--celltypist-model` or `--cell-type-column`.

| Argument | Type | Required | Default | Meaning |
|---|---|---:|---|---|
| `INPUT` | path | Yes | — | Raw-count cell-level h5ad. |
| `--output-dir` | path | Yes | — | Directory created or reused for all workflow outputs. |
| `--celltypist-model` | path | Conditional | — | Trusted CellTypist model pickle. Mutually exclusive with `--cell-type-column`. |
| `--cell-type-column` | string | Conditional | — | Existing cell-level `obs` annotation column. Mutually exclusive with `--celltypist-model`. |
| `--mapping` | path | No | None | Cell-type mapping CSV/TSV. Valid only with an existing annotation column. |
| `--celltypist-gene-column` | string | No | Auto-detect | `adata.var` column used for CellTypist features. |
| `--chunk-size` | integer | No | `100000` | Maximum cells per CellTypist chunk. |
| `--age-model` | path | Yes | — | Trusted lifespan age-model pickle. |
| `--loess-model` | path | Yes | — | Trusted LOESS calibration pickle. |
| `--sample-column` | string | No | `SampleID` | Cell-level `obs` sample identifier. |
| `--gene-column` | string | No | None | `adata.var` gene-identifier column; otherwise use `var_names`. |
| `--min-cells` | integer | No | `0` | Minimum cells per retained sample-by-cell-type profile. |
| `--age-column` | string | No | None | Sample-level chronological age. Enables metrics; when batch correction is active, also defines age-matched training references. |
| `--batch-reference` | path | No | None | Combined training-reference pickle. Supplying it enables batch correction. |
| `--median-subset-column` | string | No | None | Sample-level Boolean column used to define test medians and age ranges. Requires `--batch-reference`. |
| `--region-column` | string | No | None | Sample-level brain-region column. Requires `--batch-reference`. If omitted during correction, use `Frontal`. |
| `--region-mapping` | path | No | None | Brain-region mapping CSV/TSV. Requires `--batch-reference`. |
| `--min-reference-samples` | integer | No | `20` | Minimum training profiles for region and age matching. Used only when batch correction is active. |

When `--batch-reference` is absent, providing
`--median-subset-column`, `--region-column`, or
`--region-mapping` is an error.

## Mapping-file formats

### Cell-type mapping

CSV example:

```csv
source_label,target_label
astro,Astrocyte
excitatory neuron,Excitatory_neuron
unknown population,Others
```

Allowed targets are the six exact canonical names and `Others`. A source
label cannot map to multiple targets. See
[`examples/label_mapping.csv`](examples/label_mapping.csv).

### Brain-region mapping

CSV example:

```csv
source_region,target_region
prefrontal cortex,Frontal
temporal cortex,Temporal
```

Every target must exactly match a supported training-reference region. A
source region cannot map to multiple targets. See
[`examples/region_mapping.csv`](examples/region_mapping.csv).

Files ending in `.tsv` or `.txt` are read as tab-delimited; other
extensions are read as comma-delimited.

## Batch-correction reference and brain regions

The combined training-reference pickle must contain:

- `gene_name`: ordered, unique gene identifiers.
- `metadata`: a pandas DataFrame with unique `SampleID` values and
  numeric `Age` plus `BrainDivision`.
- One entry for each canonical cell type, containing `X` and
  `SampleID` arrays.

Reference genes must match the pseudobulk gene set. Gene order may differ and
is realigned internally.

The current training reference contains these `BrainDivision` values:

| Brain region | Metadata samples |
|---|---:|
| `Frontal` | 1,019 |
| `Basal ganglia` | 105 |
| `Limbic` | 55 |
| `Temporal` | 47 |
| `Occipital` | 33 |
| `Brainstem` | 19 |
| `Midbrain` | 13 |
| `Parietal` | 7 |
| `Insular` | 7 |
| `White matter` | 5 |

These are overall metadata counts. The number available for an individual
cell type can be smaller, so region fallback is evaluated separately for each
cell type.

## Output reference

### Annotated h5ad

- Original raw-count `X`.
- Canonical labels in `obs["scbrainage_cell_type"]`.
- CellTypist original labels and scores when CellTypist mode was used.
- Annotation provenance in `uns`.

### Pseudobulk h5ad

| Location | Meaning |
|---|---|
| `X` | TMM logCPM, one row per retained sample-by-cell-type profile. |
| `layers["counts"]` | Summed raw counts aligned to model genes. |
| `obs` | Sample ID, `cell_type`, `n_cells`, and requested sample metadata. |
| `var["is_missing"]` | Whether the model gene was absent from input. |
| `var["input_position"]` | Zero-based original feature position, or `-1` when absent. |
| `uns["scbrainage_pseudobulk"]` | Parameters and normalization provenance. |

### Corrected h5ad

| Location | Meaning |
|---|---|
| `X` | Batch-corrected logCPM. |
| `layers["uncorrected_logcpm"]` | Original test logCPM. |
| `layers["counts"]` | Summed raw counts, retained when present in input. |
| `obs["scbrainage_reference_region"]` | Canonicalized test-region label; unknown regions are set to `Frontal`. A low-reference-count fallback is recorded separately in the summary CSV. |
| `uns["scbrainage_batch_correction"]` | Correction method and parameter provenance. |

### Batch-offset CSV

One row per test-region × cell-type × gene:

- `test_region`
- `reference_region`
- `cell_type`
- `gene`
- `batch_offset`

### Batch-correction summary CSV

One row per test-region × cell-type group:

- `test_region`
- `reference_region`
- `cell_type`
- `n_test_profiles`
- `n_test_median_profiles`
- `n_reference_region`
- `n_reference_used`
- `test_age_min`
- `test_age_max`
- `region_fallback`
- `age_fallback`
- `median_abs_batch_offset`

### Prediction and metrics CSVs

See [`scbrainage predict`](#scbrainage-predict) for prediction columns and
metric definitions.

### Deterministic outputs from `run`

| File | Created when | Meaning |
|---|---|---|
| `annotated.h5ad` | Always | Cell-level annotated raw counts. |
| `pseudobulk.h5ad` | Always | Uncorrected TMM logCPM and summed counts. |
| `corrected.h5ad` | `--batch-reference` supplied | Corrected logCPM plus uncorrected layer. |
| `batch_offsets.csv` | `--batch-reference` supplied | Gene-level offsets. |
| `batch_correction_summary.csv` | `--batch-reference` supplied | Reference matching and fallback audit. |
| `predictions.csv` | Always | Prediction table. Uses corrected input when available. |
| `missing_genes.csv` | Always | Lifespan-model genes absent from raw input. |
| `metrics.csv` | `--age-column` supplied | Per-cell-type performance metrics. |

## Common errors and warnings

### “raw counts are required”

`adata.X` contains negative, non-finite, or non-integer values. Supply
the original count matrix rather than normalized or log-transformed data.

### Unknown cell-type labels

Without a cell-type mapping file, existing labels must exactly match the
canonical names. The error reports each unknown value and its count. Create a
`source_label,target_label` mapping and rerun.

### Unknown brain region

This is a warning, not an error. The affected profiles fall back to
`Frontal`. The warning lists valid regions. Provide a
`source_region,target_region` mapping if the input uses synonyms.

### Too few training references

A region-level warning means scBrainAge is using `Frontal` for that cell
type. An age-level warning means it is using all ages in the selected region.
Review `batch_correction_summary.csv` to audit these decisions.

### No True profiles for a correction group

Every region-by-cell-type group must contain at least one `True` profile
when `--median-subset-column` is used. Correct the Boolean metadata or
omit this option to use all profiles.

### Missing genes

Missing clock genes are filled with zero and written to a CSV. Large missing
gene counts often indicate incompatible gene identifiers, such as Ensembl IDs
when the model expects gene symbols. Check `--gene-column`.

### Pickle or scikit-learn compatibility

The lifespan model was serialized with scikit-learn 1.7.2, which is pinned by
this package. Use only trusted model files and the declared package
dependencies.

## Development and testing

Run the test suite:

```bash
python -m pip install -e ".[dev]"
pytest -q
```

Build wheel and source distribution:

```bash
python -m build
```

The package configuration excludes `models/` and all `*.pkl` files
from source control and distribution archives.

## Related software

scBrainAge builds on the AnnData/Scanpy ecosystem and uses CellTypist for
optional annotation:

- [CellTypist](https://github.com/Teichlab/celltypist)
- [Scanpy](https://github.com/scverse/scanpy)
- [AnnData](https://github.com/scverse/anndata)
- [edgeR](https://bioconductor.org/packages/edgeR/)

## Author

JIAN MIAO
