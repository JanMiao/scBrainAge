# scBrainAge design decisions

## Annotation

The canonical output column is `scbrainage_cell_type`. CellTypist predictions
outside the six modelled cell types are assigned to `Others`.

For an existing annotation without a mapping file, noncanonical values produce
an error containing the observed values and counts. Mapping files are CSV or
TSV files with columns `source_label` and `target_label`; targets must be a
canonical type or `Others`. After applying a supplied mapping, remaining
unknown values become `Others`.

## Expression processing

The authoritative implementation reference is
`07valData/valData.ipynb`:

1. Sum raw counts per sample and canonical cell type.
2. Align to the ordered genes stored in the lifespan model.
3. Retain the first occurrence of duplicate input genes.
4. Fill missing model genes with zero.
5. Calculate TMM normalization factors with edgepython 0.2.6.
6. Calculate logCPM with `log=True` and `prior_count=3`.

The pseudobulk h5ad retains summed counts in `layers["counts"]` so the
transformation remains auditable.

## Models

Age-model and LOESS paths are supplied by the user. The inspected lifespan
model contains six scikit-learn pipelines and 11,871 ordered unique genes. It
was serialized with scikit-learn 1.7.2, so the package pins that version.

## Evaluation

Chronological age is optional. When provided, age must be numeric and
consistent within every sample. Pearson R, R2, MAE, and RMSE are calculated
separately for each cell type and combined in one CSV.

## Optional batch correction

The implementation follows `09.batch/batch.ipynb`. Within each test
brain-region and cell-type group, scBrainAge calculates a gene-wise offset as
the median test logCPM minus the median matched training logCPM, then subtracts
that offset from all test profiles in the group. A Boolean median-subset column
can restrict which test profiles define the median and age range.

Training ages are selected by the inclusive minimum and maximum ages of the
test median subset. If a requested region has fewer than the configured
minimum reference profiles for a cell type, the reference region falls back to
`Frontal`. If the age-matched subset is too small, all samples in the selected
reference region are used.

Unrecognized test regions also fall back to `Frontal`, but emit a warning
containing raw values and counts, the complete supported-region list, and
instructions for supplying an explicit `source_region,target_region` mapping.
The corrected h5ad preserves uncorrected logCPM and summed raw counts in layers,
and CSV audit tables record every offset and fallback decision.
