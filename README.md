# scBrainAge

`scBrainAge` predicts cell-type-specific brain age from raw-count scRNA-seq or
snRNA-seq `.h5ad` files. It supports CellTypist annotation or an existing cell
annotation, sample-by-cell-type pseudobulk aggregation, TMM logCPM
normalization, optional reference-based batch correction, and six lifespan
clocks.

## Canonical cell types

- `Astrocyte`
- `Excitatory_neuron`
- `Inhibitory_neuron`
- `Microglia_macrophage`
- `OPC`
- `Oligodendrocyte`

All other CellTypist predictions become `Others` and are not passed to an age
clock.

## Installation

Python 3.10 or newer is required.

```bash
python -m pip install .
```

For development:

```bash
python -m pip install -e ".[dev]"
pytest
```

## Input contract

- The count matrix must be in `adata.X` and contain non-negative integer raw
  counts.
- The sample column is configurable and defaults to `adata.obs["SampleID"]`.
- Gene identifiers default to `adata.var_names`; use `--gene-column` to
  select an `adata.var` column.
- Duplicate gene identifiers retain their first occurrence.
- Model genes absent from the input are filled with zero and written to a
  missing-gene CSV.
- Model pickle files must come from a trusted source because loading pickle
  files can execute code.

## Commands

### 1. Annotate cells

Run CellTypist with a user-supplied model:

```bash
scbrainage annotate input.h5ad \
  --celltypist-model celltypist_model.pkl \
  --output annotated.h5ad
```

Or validate an existing annotation:

```bash
scbrainage annotate input.h5ad \
  --cell-type-column author_cell_type \
  --mapping examples/label_mapping.csv \
  --output annotated.h5ad
```

Without a mapping file, unknown labels are printed with their counts and cause
an error. A mapping file must contain `source_label,target_label`. With a
mapping file, explicitly listed labels are mapped first and any remaining
unknown labels become `Others`.

### 2. Generate pseudobulk logCPM

```bash
scbrainage pseudobulk annotated.h5ad \
  --age-model EN_logCPM.pkl \
  --sample-column SampleID \
  --gene-column gene_name \
  --min-cells 30 \
  --age-column Age \
  --metadata-columns BrainDivision UseForMedian \
  --output pseudobulk.h5ad
```

Raw counts are summed by sample and canonical cell type. Features are aligned
to the age model, TMM factors are calculated with edgepython, and logCPM uses
`prior_count=3`. Profiles with fewer than `--min-cells` are skipped.

The pseudobulk h5ad stores logCPM in `X`, summed raw counts in
`layers["counts"]`, and sample ID, cell type, and cell count in `obs`.

### 3. Correct a new-data batch (optional)

```bash
scbrainage correct-batch pseudobulk.h5ad \
  --reference training_reference.pkl \
  --region-column BrainDivision \
  --region-mapping examples/region_mapping.csv \
  --age-column Age \
  --median-subset-column UseForMedian \
  --output corrected.h5ad
```

For each brain-region × cell-type × gene group, the correction subtracts
`median(test logCPM) - median(training logCPM)` from every test profile. If
`--median-subset-column` is supplied, it must contain only Boolean `True` and
`False`; only `True` profiles define the test median and age range, while the
calculated shift is applied to all profiles in the group. Without an age
column, all training ages are used. With an age column, the inclusive minimum
and maximum test ages select training samples.

The training reference supports these `BrainDivision` values (metadata sample
counts):

- `Frontal` (1,019)
- `Basal ganglia` (105)
- `Limbic` (55)
- `Temporal` (47)
- `Occipital` (33)
- `Brainstem` (19)
- `Midbrain` (13)
- `Parietal` (7)
- `Insular` (7)
- `White matter` (5)

If no region column is supplied, `Frontal` is used. An unknown region emits a
warning that lists the supported regions, advises using a mapping file, and
falls back to `Frontal`. A region with fewer than
`--min-reference-samples` training profiles for that cell type also falls back
to `Frontal`. Too few age-matched references causes a warning and uses all
references from the selected region. The mapping file columns are
`source_region,target_region`.

The corrected h5ad stores corrected logCPM in `X`, original logCPM in
`layers["uncorrected_logcpm"]`, and retains raw summed counts. It also writes
gene-level batch offsets and a group-level correction summary. This step is
optional; `predict` accepts the original pseudobulk h5ad unchanged.

### 4. Predict age

```bash
scbrainage predict pseudobulk.h5ad \
  --age-model EN_logCPM.pkl \
  --loess-model EN_loess.pkl \
  --age-column Age \
  --output predictions.csv
```

If `--age-column` is supplied, scBrainAge also writes one combined metrics
table containing sample count, Pearson R, R2, MAE, and RMSE for each cell type.

### 5. Run the complete workflow

```bash
scbrainage run input.h5ad \
  --celltypist-model celltypist_model.pkl \
  --sample-column SampleID \
  --gene-column gene_name \
  --min-cells 30 \
  --age-model EN_logCPM.pkl \
  --loess-model EN_loess.pkl \
  --batch-reference training_reference.pkl \
  --region-column BrainDivision \
  --median-subset-column UseForMedian \
  --age-column Age \
  --output-dir results
```

To use an existing annotation, replace `--celltypist-model` with
`--cell-type-column COLUMN` and optionally add `--mapping FILE`.

The complete workflow writes:

- `annotated.h5ad`
- `pseudobulk.h5ad`
- `corrected.h5ad`, `batch_offsets.csv`, and `batch_correction_summary.csv`
  when batch correction is requested
- `predictions.csv`
- `missing_genes.csv`
- `metrics.csv` when chronological age is supplied

Run `scbrainage COMMAND --help` for all options.

## Development model copies

The top-level `models/` directory contains local development copies of the
lifespan model, LOESS calibration, and combined training-expression/metadata
reference. They are deliberately outside `src/` and are not included in built wheels. Users must supply model paths.
