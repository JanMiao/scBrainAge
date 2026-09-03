# Changelog

All notable changes to scBrainAge will be documented in this file.

## [Unreleased]

### Added

- `train` subcommand for retraining ElasticNet clocks from selected reference
  genes and samples, with grouped OOF evaluation and LOWESS calibration.
- Backward-compatible support for models containing only the cell types that
  meet user-defined training thresholds.
- CellTypist annotation and validation of user-provided cell-type labels.
- Sample-by-cell-type pseudobulk aggregation with TMM logCPM normalization.
- Optional reference-median batch correction by brain region and age range.
- Six cell-type-specific lifespan clocks with LOESS calibration and metrics.
- Command-line interfaces for individual steps and the complete workflow.
- Input validation, missing-gene reports, correction audit files, and tests.

### Changed

- Renamed the canonical `Microglia_macrophage` label to `Microglia` from the
  CellTypist classifier output through all downstream model keys and outputs.

[Unreleased]: https://github.com/JanMiao/scBrainAge/commits/main
