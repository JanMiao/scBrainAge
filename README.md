# scBrainAge

`scBrainAge` predicts cell-type-specific brain age from raw-count scRNA-seq or
snRNA-seq data. It accepts an AnnData (`.h5ad`) file, assigns six major brain
cell types, builds pseudobulk profiles, and applies six lifespan transcriptomic
clocks.

<p align="center">
  <img src="docs/images/workflow.png" alt="scBrainAge workflow" width="100%">
</p>

## Key features

- Cell-type annotation with CellTypist or user-provided labels
- Six brain cell types: astrocytes, excitatory neurons, inhibitory neurons,
  microglia/macrophages, OPCs, and oligodendrocytes
- Raw-count aggregation by sample and cell type
- TMM logCPM normalization
- Optional median-based batch correction matched by brain region and age
- Cell-type-specific age estimates, LOESS-calibrated age acceleration, and
  performance metrics
- Annotated h5ad, pseudobulk h5ad, prediction CSV, and audit files

> scBrainAge is under development and is not yet available from PyPI. Model
> files are not distributed in this repository.

## Installation

Python 3.10 or newer is required. Linux is the currently tested platform.

```bash
git clone https://github.com/JanMiao/scBrainAge.git
cd scBrainAge
python -m pip install .
```

For development:

```bash
python -m pip install -e ".[dev]"
pytest -q
```

Check the installation with:

```bash
scbrainage --version
scbrainage --help
scbrainage COMMAND --help
```

## Required model files

Model files must be supplied on the command line.

| File | Option | Used by |
|---|---|---|
| CellTypist model | `--celltypist-model` | `annotate`, `run` |
| Lifespan clock model | `--age-model` | `pseudobulk`, `predict`, `run` |
| LOESS calibration | `--loess-model` | `predict`, `run` |
| Training reference | `--reference` or `--batch-reference` | Optional batch correction |

All `.pkl` files are excluded from this repository. Pickle files can execute
code when loaded; use models only from a trusted source.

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

## Input data

### Cell-level h5ad

The `annotate`, `pseudobulk`, and `run` commands require:

- raw read or UMI counts in `adata.X`;
- cells in rows and genes in columns;
- finite, non-negative, integer-valued counts;
- a nonmissing sample identifier in `adata.obs` (default: `SampleID`);
- gene identifiers in `adata.var_names`, or in the column selected with
  `--gene-column`.

Age, region, and other sample metadata must be consistent among cells from the
same sample.

When CellTypist is used, scBrainAge makes a temporary copy of each cell chunk,
normalizes it to 10,000 counts per cell, and applies `log1p`. This is required
by the CellTypist AnnData interface. The temporary matrix is discarded after
annotation; the original raw counts remain in `adata.X` and are used for
pseudobulk aggregation.

### Pseudobulk h5ad

The `correct-batch` and `predict` commands take one row per sample-by-cell-type
profile. `X` contains logCPM, `obs` contains sample and cell-type labels, and
`var_names` contains gene identifiers. Files produced by scBrainAge also store
summed counts in `layers["counts"]`.

## Cell types

The clock models use these exact labels:

- `Astrocyte`
- `Excitatory_neuron`
- `Inhibitory_neuron`
- `Microglia_macrophage`
- `OPC`
- `Oligodendrocyte`

All other CellTypist labels are assigned to `Others`. These cells remain in the
annotated h5ad but are not used for clock prediction.

## Usage

scBrainAge has five subcommands:

```text
scbrainage annotate       Annotate cells or validate existing labels
scbrainage pseudobulk     Aggregate raw counts and calculate TMM logCPM
scbrainage correct-batch  Apply optional reference-median correction
scbrainage predict        Predict cell-type-specific brain age
scbrainage run            Run the complete workflow
```

### 1. `annotate`

```text
scbrainage annotate INPUT -o OUTPUT
    (--celltypist-model MODEL | --cell-type-column COLUMN)
    [--mapping FILE]
    [--celltypist-gene-column COLUMN]
    [--chunk-size INTEGER]
```

Required arguments:

- `INPUT`: Raw-count cell-level h5ad.
- `-o, --output`: Annotated h5ad to create.
- `--celltypist-model`: CellTypist model. Exactly one of this option and
  `--cell-type-column` is required.
- `--cell-type-column`: Existing annotation column in `adata.obs`. Exactly one
  of this option and `--celltypist-model` is required.

Optional arguments:

- `--mapping`: CSV/TSV with `source_label,target_label`. This option is valid
  only with `--cell-type-column` (default: `None`).
- `--celltypist-gene-column`: `adata.var` column containing CellTypist gene
  identifiers (default: auto-detect).
- `--chunk-size`: Maximum number of cells per CellTypist chunk
  (default: `100000`).

If `--celltypist-gene-column` is omitted, the program selects the identifier
set with the largest model overlap from `var_names`, `gene_name`,
`feature_name`, `gene_symbols`, `gene_symbol`, and `symbol`.

CellTypist runs with `majority_voting=False`. With an existing annotation,
labels must already match the six names above or `Others`. If a mapping file is
provided, mapped labels are used and all unmapped or missing labels become
`Others`.

Examples:

```bash
scbrainage annotate input.h5ad \
  --celltypist-model /path/to/celltypist_model.pkl \
  --output annotated.h5ad

scbrainage annotate input.h5ad \
  --cell-type-column author_cell_type \
  --mapping examples/label_mapping.csv \
  --output annotated.h5ad
```

The output contains canonical labels in `obs["scbrainage_cell_type"]`.
CellTypist runs also add `obs["celltypist_label"]`,
`obs["celltypist_score"]`, and annotation provenance in
`uns["scbrainage_annotation"]`.

### 2. `pseudobulk`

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

Required arguments:

- `INPUT`: Annotated raw-count cell-level h5ad.
- `-o, --output`: Pseudobulk h5ad to create.
- `--age-model`: Lifespan clock model. Its `gene_name` entry defines the
  feature order.

Optional arguments:

- `--sample-column`: Sample identifier in `adata.obs` (default: `SampleID`).
- `--cell-type-column`: Column containing canonical labels
  (default: `scbrainage_cell_type`).
- `--gene-column`: Gene identifier column in `adata.var`; `var_names` is used
  when this option is omitted (default: `None`).
- `--min-cells`: Minimum cells per sample-by-cell-type profile (default: `0`).
- `--age-column`: Numeric chronological-age column copied to pseudobulk `obs`
  (default: `None`).
- `--metadata-columns`: Additional sample-level columns copied to pseudobulk
  `obs` (default: empty).
- `--missing-genes-output`: Missing model-gene report
  (default: `<OUTPUT_STEM>.missing_genes.csv`).

Profiles with fewer than `--min-cells` cells are skipped. Sample-level metadata
must contain one consistent value per sample. Duplicate gene identifiers use
their first occurrence. Missing model genes are filled with zero and reported;
genes outside the model are dropped.

For each cell type, scBrainAge sums raw counts by sample, calculates TMM
normalization factors, and calculates logCPM with `prior_count=3` using
edgepython 0.2.6.

```bash
scbrainage pseudobulk annotated.h5ad \
  --age-model /path/to/EN_logCPM.pkl \
  --sample-column SampleID \
  --gene-column gene_name \
  --min-cells 30 \
  --age-column Age \
  --metadata-columns BrainDivision UseForMedian \
  --output pseudobulk.h5ad
```

### 3. `correct-batch`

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

Required arguments:

- `INPUT`: Pseudobulk logCPM h5ad.
- `-o, --output`: Corrected pseudobulk h5ad to create.
- `--reference`: Combined training-reference pickle.

Optional arguments:

- `--cell-type-column`: Canonical cell-type column in pseudobulk `obs`
  (default: `cell_type`).
- `--median-subset-column`: Boolean sample-level column selecting the profiles
  used to calculate the test median and age range. Normally use `True` for
  control/normal samples and `False` for case/disease samples (default: `None`,
  which uses all samples).
- `--region-column`: Test brain-region column (default: `None`, which uses
  `Frontal`).
- `--region-mapping`: CSV/TSV with `source_region,target_region`
  (default: `None`).
- `--age-column`: Numeric age column used to match the training age range
  (default: `None`, which uses all training ages).
- `--min-reference-samples`: Minimum number of matched training profiles
  (default: `20`).
- `--offsets-output`: Gene-level offset table
  (default: `<OUTPUT_STEM>.batch_offsets.csv`).
- `--summary-output`: Matching and fallback summary
  (default: `<OUTPUT_STEM>.batch_correction_summary.csv`).

The correction is calculated separately for each test region, cell type, and
gene:

```text
offset = median(test logCPM) - median(matched training logCPM)
corrected logCPM = original test logCPM - offset
```

If `--median-subset-column` is supplied, only samples marked with the Boolean
value `True` contribute to the test median and test age range. In a typical
case-control dataset, control or normal samples should be `True`, while case or
disease samples should be `False`. This prevents disease-associated expression
changes from being absorbed into the estimated batch offset. The offset is
still applied to all samples, including those marked `False`, within the same
region-by-cell-type group.

The program does not infer these values from a diagnosis or condition column;
the user must provide the Boolean column explicitly. Every cell from the same
sample must have the same value before pseudobulk aggregation. Only actual
Boolean values are accepted; strings such as `yes/no` and numeric values such
as `0/1` are rejected. If `--median-subset-column` is omitted, all samples are
used to calculate the test median and age range. For a cohort containing both
controls and cases, supplying this column is therefore recommended.

Example metadata:

| SampleID | Condition | UseForMedian |
|---|---|---:|
| `Control_01` | Control | `True` |
| `Control_02` | Normal | `True` |
| `Case_01` | Disease | `False` |
| `Case_02` | Case | `False` |

Reference matching follows these rules:

1. Use `Frontal` when no region column is supplied.
2. Apply `--region-mapping` before matching.
3. Warn and fall back to `Frontal` for an unknown or missing region.
4. Fall back to `Frontal` when a region has fewer than the requested number of
   training profiles for that cell type.
5. If age is supplied, use training samples within the inclusive test age
   range. If too few remain, use all ages from the selected region.

Corrected values are not clipped and may be negative.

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

### 4. `predict`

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

Required arguments:

- `INPUT`: Corrected or uncorrected pseudobulk h5ad.
- `-o, --output`: Prediction CSV to create.
- `--age-model`: Lifespan clock model.
- `--loess-model`: LOESS calibration model.

Optional arguments:

- `--sample-column`: Sample identifier column (default: value recorded in
  pseudobulk provenance, otherwise `SampleID`).
- `--cell-type-column`: Cell-type column (default: `cell_type`).
- `--age-column`: Chronological-age column; enables calibrated values and
  metrics (default: `None`).
- `--metrics-output`: Per-cell-type metrics CSV (default:
  `<OUTPUT_STEM>.metrics.csv` when age is supplied; otherwise no file).
- `--missing-genes-output`: Missing model-gene report
  (default: `<OUTPUT_STEM>.missing_genes.csv`).

Without chronological age, the output contains sample ID, `cell_type`,
`Age_pred`, and `n_cells` when available. With `--age-column`, it also contains:

| Column | Description |
|---|---|
| User-selected age column | Chronological age |
| `AgeDiff` | `Age_pred - chronological age` |
| `Expected_AgeDiff` | Expected difference from the cell-type LOESS calibration |
| `cAgeDiff` | `AgeDiff - Expected_AgeDiff` |
| `cAge` | `chronological age + cAgeDiff` |

LOESS values outside the fitted age range use the nearest endpoint. Metrics
are calculated separately for each cell type and include `n_samples`,
`Pearson_R`, `R2`, `MAE`, and `RMSE`.

```bash
scbrainage predict corrected.h5ad \
  --age-model /path/to/EN_logCPM.pkl \
  --loess-model /path/to/EN_loess.pkl \
  --sample-column SampleID \
  --age-column Age \
  --output predictions.csv
```

### 5. `run`

`run` combines annotation, pseudobulk generation, optional batch correction,
and prediction.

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

Required arguments:

- `INPUT`: Raw-count cell-level h5ad.
- `--output-dir`: Directory for all workflow outputs.
- `--age-model`: Lifespan clock model.
- `--loess-model`: LOESS calibration model.
- `--celltypist-model`: CellTypist model. Exactly one of this option and
  `--cell-type-column` is required.
- `--cell-type-column`: Existing annotation column. Exactly one of this option
  and `--celltypist-model` is required.

Optional arguments:

- `--mapping`: Cell-type mapping CSV/TSV (default: `None`).
- `--celltypist-gene-column`: Gene identifier column used by CellTypist
  (default: auto-detect).
- `--chunk-size`: Maximum cells per CellTypist chunk (default: `100000`).
- `--sample-column`: Sample identifier in cell-level `obs`
  (default: `SampleID`).
- `--gene-column`: Gene identifier column; `var_names` is used when this option
  is omitted (default: `None`).
- `--min-cells`: Minimum cells per sample-by-cell-type profile (default: `0`).
- `--age-column`: Chronological age; also used for reference matching during
  correction (default: `None`).
- `--batch-reference`: Training reference; supplying it enables batch
  correction (default: `None`).
- `--median-subset-column`: Boolean sample-level column used for correction
  medians. Normally use `True` for control/normal samples and `False` for
  case/disease samples (default: `None`, which uses all samples).
- `--region-column`: Brain-region column (default: `None`; correction uses
  `Frontal`).
- `--region-mapping`: Brain-region mapping CSV/TSV (default: `None`).
- `--min-reference-samples`: Minimum number of matched training profiles
  (default: `20`).

`--median-subset-column`, `--region-column`, and `--region-mapping` require
`--batch-reference`.

## Mapping files

Cell-type mappings use `source_label,target_label`:

```csv
source_label,target_label
astro,Astrocyte
excitatory neuron,Excitatory_neuron
unknown population,Others
```

Targets must be one of the six canonical names or `Others`. See
[`examples/label_mapping.csv`](examples/label_mapping.csv).

Brain-region mappings use `source_region,target_region`:

```csv
source_region,target_region
prefrontal cortex,Frontal
temporal cortex,Temporal
```

Targets must match a region in the training reference. See
[`examples/region_mapping.csv`](examples/region_mapping.csv). Files ending in
`.tsv` or `.txt` are treated as tab-delimited; other extensions are treated as
comma-delimited.

## Training reference

The batch-correction pickle contains:

- `gene_name`: ordered, unique gene identifiers;
- `metadata`: unique `SampleID` values with numeric `Age` and `BrainDivision`;
- one entry per canonical cell type containing `X` and `SampleID` arrays.

Reference genes must match the pseudobulk gene set. Gene order is realigned
internally.

The current reference contains the following brain regions:

| Brain region | Samples |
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

These are overall metadata counts; the number available for a particular cell
type may be smaller.

## Output files

The `run` command uses fixed output names:

| File | Created when | Contents |
|---|---|---|
| `annotated.h5ad` | Always | Raw counts, canonical labels, and annotation provenance |
| `pseudobulk.h5ad` | Always | TMM logCPM in `X`; summed counts in `layers["counts"]` |
| `corrected.h5ad` | With `--batch-reference` | Corrected logCPM; original values in `layers["uncorrected_logcpm"]` |
| `batch_offsets.csv` | With `--batch-reference` | Gene-level offsets by test region and cell type |
| `batch_correction_summary.csv` | With `--batch-reference` | Reference matching and fallback decisions |
| `predictions.csv` | Always | Cell-type-specific age estimates |
| `missing_genes.csv` | Always | Model genes absent from the raw input |
| `metrics.csv` | With `--age-column` | Per-cell-type prediction metrics |

The batch-correction summary reports the test and reference regions, cell
type, profile counts, reference counts, test age range, fallback flags, and
median absolute offset. The corrected h5ad records its parameters in
`uns["scbrainage_batch_correction"]`.

## Troubleshooting

**Raw counts are required**

`adata.X` contains negative, non-finite, or non-integer values. Supply the
original read/UMI count matrix.

**Unknown cell-type labels**

Existing labels must match the canonical names. Use a
`source_label,target_label` mapping when names differ.

**Unknown brain region**

The program warns and uses `Frontal`. Use a region mapping file for synonyms.

**Too few training references**

Region matching falls back to `Frontal`; age matching falls back to all ages in
the selected region. See `batch_correction_summary.csv` for the decision used.

**No `True` profiles for a correction group**

Each region-by-cell-type group needs at least one `True` row when
`--median-subset-column` is used.

**Many missing genes**

Check whether the model expects gene symbols while the input uses Ensembl IDs,
and select the correct `--gene-column`.

**Model compatibility errors**

The lifespan model was serialized with scikit-learn 1.7.2, which is pinned in
the package dependencies.

## Development

Run tests and build the package with:

```bash
pytest -q
python -m build
```

The repository excludes `models/` and all `*.pkl` files from source control and
distribution archives.

## Related software

- [CellTypist](https://github.com/Teichlab/celltypist)
- [Scanpy](https://github.com/scverse/scanpy)
- [AnnData](https://github.com/scverse/anndata)
- [edgeR](https://bioconductor.org/packages/edgeR/)

## Author

JIAN MIAO
