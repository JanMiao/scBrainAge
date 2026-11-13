# SEA-AD DFC example

[Back to README](../README.md#example-sea-ad-dfc)

This example packages the driver used in our completed SEA-AD DFC analysis.
Paths and the minimum cell-count threshold are configurable; the cohort
definitions remain fixed. It is intended for
the prepared 80-donor DFC cohort, rather than arbitrary SEA-AD releases.

## Input and models

The recorded input was `SEAAD_DFC_RNAseq_final-nucleicount.Xonly.h5ad`.
Its `X` contains scDenorm-recovered counts, explicitly confirmed by the user
before the original analysis. This prepared file is not distributed here.
The example does not download data or run scDenorm.

The original SEA-AD release stores log-normalized values in `X` and raw UMIs
in `layers["UMIs"]`, according to the release README retained with the data.
Using that original file unchanged is not equivalent to this example. Prepare
the same recovered-count input to reproduce the historical workflow.

The input must have CSR counts in `X`, unique gene identifiers in `var_names`,
and the following nonmissing `obs` columns, consistent within each donor:

| Column | Meaning and use |
|---|---|
| `Donor ID` | Aggregation unit, explicitly confirmed by the user |
| `Age at Death` | Chronological age in years, explicitly confirmed by the user |
| `Brain Region` | `DFC`, mapped to training-reference `Frontal` |
| `Braak` | Original stage labels; Braak 0, I, and II select median-estimation donors |

These definitions were documented before execution in the local
`17.SEA-AD/compact_audit/scbrainage_run_settings.md`. The DFC mapping was
verified there against the Allen Institute DFC definition and the original
PFC/RNAseq download location. No statistical comparison reference level is
introduced by this example.

Use the same Allen2020 CellTypist classifier,
`allen2020_10x_major_celltype_celltypist_model.pkl`, and the existing
`EN_logCPM.pkl`, `EN_loess.pkl`, and `training_reference.pkl` files. Models
must be obtained separately. No retraining is performed.

## Run

Run the command in the [README](../README.md#example-sea-ad-dfc) from the cloned
repository, after installing scBrainAge. Choose a new or empty output directory.
`--min-cells` defaults to `40`: profiles below the threshold are skipped,
and profiles exactly at the threshold are retained.
The script rejects other regions, unknown Braak labels, and cohorts without
80 donors and six median-estimation donors; confirm definitions before adapting
it to another cohort.

The historical run used scBrainAge 0.4.0. The supplied example changes file-path
handling and input checks; it has not been rerun on the full dataset as part
of this documentation update.

## Processing

1. Reannotate cells in blocks of 5,000 using the supplied CellTypist model.
2. Sum counts across all blocks by donor and canonical cell type, excluding
   `Others`. Retain profiles meeting `--min-cells` (default: 40 biological cells).
3. Use native scBrainAge model-gene alignment and TMM logCPM. The internal
   `min_cells=0` call handles already aggregated rows; the biological threshold
   selected by `--min-cells` is applied beforehand and recorded in the output.
4. Estimate batch offsets using the six confirmed Braak 0–II donors. There
   were two Braak 0 and four Braak II donors; Braak I was absent. This subset
   selects correction medians, not a universal clinical control definition.
5. Match Frontal training references by the control age range and predict
   ages both with and without batch correction.

`min_reference_samples=20` counts training reference profiles, not test controls.
The historical run matched 194–205 reference profiles per cell type, aged
72–95 years, without region or age fallback.

## Recorded results and outputs

The completed run annotated 1,357,145 nuclei from 80 donors and retained 479
profiles. All 11,871 model genes were present. One oligodendrocyte profile
with 32 cells was excluded; 8,059 cells annotated as `Others` did not enter
age prediction. All six controls were retained for each of the six cell types.
These are historical results, not assertions that every future run must match.

| Output | Contents |
|---|---|
| `predictions_corrected.csv` | Ages after batch correction |
| `predictions_uncorrected.csv` | Ages before batch correction |
| `pseudobulk.h5ad`, `corrected.h5ad` | Uncorrected and corrected logCPM profiles |
| `annotations.tsv.gz` | Per-cell labels and scores; no duplicate expression matrix |
| `cell_counts_by_donor_type.csv` | Cell counts and retention decisions |
| `donor_metadata.csv`, `control_donors.csv` | Donor metadata and median-estimation subset |
| `region_mapping.csv` | Explicit DFC → Frontal mapping |
| `batch_offsets.csv`, `batch_correction_summary.csv` | Correction and reference-matching audit |
| `metrics_corrected.csv`, `metrics_uncorrected.csv` | Metrics across all retained donors |
| `missing_genes.csv`, `run_summary.json` | Gene coverage and run settings |

The streaming example writes annotations to TSV rather than creating a full
`annotated.h5ad`. It also saves `aggregation_checkpoint.npz` for inspection;
the script does not resume from that checkpoint.

The original analysis later added Braak, Sex, and APOE metadata to predictions
and evaluated performance specifically in the six controls. Those follow-up
steps are not part of this driver; its metrics cover all retained donors.
