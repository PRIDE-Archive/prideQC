# Changelog

All notable changes to prideQC are documented here.

## [0.4.0] - 2026-12-08

### Added

- On-publication trigger (`publication_trigger.py`, `publication_trigger.sbatch`, `publication_trigger_submit.sh`): runs prideQC for one PXD from a request written by the PRIDE publication pipeline and publishes its QC to the production QC folder. Includes request state, retries with backoff, recovery of killed runs, scheduled wake-ups for deferred retries, and a `status` / `next-due` CLI.
- `publish_public_qc.py --project-only`: publishes one or more projects and their `stats/projects.ndjson` lines without touching the archive-wide `manifest.json` and `stats/archive-stats.json`.
- Self-chaining backfill (`production_chain.sbatch`): runs `production_loop.py` jobs back to back and resubmits only after `DONE` or `SLURM_TIME_LOW` with progress. The next job keeps this job's Slurm settings plus `sbatch-args`, reads `loop-extra-args`, and a chain `STOP` takes effect at the next batch boundary.
- Configuration example `nextflow/conf/publication_trigger.env.example` and documentation in `docs/publication-trigger.md`.

### Changed

- `publish_public_qc.py --accession` without `--project-only` is refused (it replaced the archive-wide manifest and stats with a one-project subset).
- Full and project-only publishes hold one lock from the receipt scan to the last stats write. Project-only publishing checks the hashes of public mzQC and OBO files before skipping a write, so damaged files are repaired.
- `production_loop.py --only-accession` reads only that project's receipts and caches nothing; `STOP` is checked again after waiting for another controller.

### Testing

- Tests for the trigger, the chain wrapper and the submit script (stub Slurm), run on the Codon host Python 3.9 in CI.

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
