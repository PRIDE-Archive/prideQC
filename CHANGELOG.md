# Changelog

All notable changes to prideQC are documented here.

## [0.3.0] - 2026-12-04

### Added

- Direct raw-evidence exports and accession-scoped SDRF evidence packets.
- Archive-wide QC statistics, project summaries, run indexes, and public QC publication artifacts.
- Study-level mzQC consolidation and expanded TMT reporter/profile evidence.
- PRIDE inventory, queue construction, remote archive inspection, and PRIDE-scale Nextflow/Slurm execution tooling.
- Retry-aware production loops with download-failure classification, receipt-based recovery, and bounded batch execution.
- Broader integration and regression coverage for vendor readers, DIA isolation windows, SDRF refinement, archive workflows, and public exports.

### Improved

- DIA acquisition annotation now detects narrow isolation windows from isolation geometry.
- PRIDE archive listing and remote ZIP inspection tolerate transient HTTP, range-read, and incomplete-response failures more safely.
- Source QC handles retried downloads, analysis timeouts, resource-limit kills, and partial batch failures without aborting unrelated work.
- Documentation now covers the expanded QC metrics, evidence exports, reporting, SDRF refinement, and HPC workflows.

### Release metadata

- Python package, documentation, and local container defaults are aligned to `0.3.0`.
- The release is built from the `v0.3.0` Git tag.
