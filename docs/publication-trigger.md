# On-publication QC trigger

prideQC runs for a dataset when PRIDE publishes it, so QC metrics are ready when the data
goes public instead of being computed later by the backfill.

```mermaid
flowchart LR
  A[pride-archive-pipelines PublicationJob] -->|TriggerPrideQcTasklet writes incoming/PXD.json| B[trigger dir]
  A -->|optional submit command| C[publication_trigger_submit.sh]
  C -->|sbatch, one pending job at most| D[publication_trigger.sbatch]
  D --> E[publication_trigger.py run]
  E -->|pride_inventory decisions on the DB file list| F[production_loop.py --only-accession PXD]
  F --> G["staging: PRIDEQC_ROOT/results/tag/PXD/.../qc/*.mzQC"]
  G --> H[publish_public_qc.py --accession PXD --project-only]
  H --> I["production: PRIDEQC_PUBLIC_QC_DEST/PXD/*.mzQC, *.obo, project.json"]
```

## Pieces

| File | Role |
|---|---|
| `nextflow/bin/publication_trigger.py` | Takes requests, builds the per-accession queue, runs the loop, checks the results, writes the state |
| `nextflow/bin/publication_trigger.sbatch` | Slurm job that runs `publication_trigger.py run` |
| `nextflow/bin/publication_trigger_submit.sh` | Submits that job unless one is already pending (called by the publication pipeline) |
| `nextflow/conf/publication_trigger.env.example` | Config template; every path is set here, none is built into the scripts |
| `nextflow/bin/production_chain.sbatch` | Backfill chain; reads `loop-extra-args` so the backfill does not stop for a trigger run |

## Request

The publication pipeline writes `<PRIDEQC_TRIGGER_DIR>/incoming/<PXD>.json` (temporary name,
then rename). The file list is the PRIDE database list at publication time, so it does not
depend on the public API being updated:

```json
{"schema_version": 1, "accession": "PXD012345", "trigger": "publication",
 "requested_utc": "2026-12-08T10:00:00Z", "publication_date": "2026-12-08",
 "public_path_fragment": "2026/12/PXD012345",
 "files": [{"fileName": "a.raw", "fileType": "RAW", "fileSizeBytes": 123}]}
```

A manual request (`publication_trigger.py submit PXD...`) has no `files`; the runner then
reads the public API and defers the request until the API list matches the file count.

## What the runner does for one request

1. Moves the request to `runs/<PXD>-<stamp>/request.json` (a newer request can arrive meanwhile).
2. Builds `inventory.tsv` and `queue.tsv` with `pride_inventory.build()`, the same decisions as
   the backfill (Thermo `.raw` first, mzML only without a readable vendor file, safe names).
3. Runs `production_loop.py` once per lane with `--only-accession`, `--min-files 1`,
   `--per-accession 1000000`, `--min-success 0` and `--max-download-failure 1`, so all files go in
   one batch and later batches retry download failures. Tag prefix:
   `<PRIDEQC_TAG_PREFIX>-<pxd>-<stamp>-<lane>`, which starts with `prideqc-prod-`, so the
   export, index and publish tools read it like a backfill tag.
4. Reads every receipt of the accession under `<PRIDEQC_ROOT>/results/*/<PXD>/` (earlier backfill
   tags count) and verifies the mzQC SHA-256 of each success.
5. Publishes the project to the production QC folder with
   `publish_public_qc.py --accession <PXD> --project-only` (from the trigger checkout), then checks
   that every QC'd file has its mzQC there with the SHA-256 of `project.json`. A failed publish is
   retried later; QC is not run again.
6. Writes `runs/.../result.json` (per-file outcome, production mzQC paths) and `state/<PXD>.json`.

Two locations, configured separately:

| | Path | Written by |
|---|---|---|
| Staging (batch area) | `<PRIDEQC_ROOT>/results/<tag>/<PXD>/_run_outputs/ready/units/<unit>/qc/<file>.mzQC` | Nextflow |
| Production | `<PRIDEQC_PUBLIC_QC_DEST>/<PXD>/<file>.mzQC`, `<file>.obo`, `project.json` | `publish_public_qc.py` |

`--project-only` writes the project folder and replaces the project's line in
`stats/projects.ndjson`. It never rewrites the archive-wide `manifest.json` or
`stats/archive-stats.json`; the next full publish updates them. `--accession` without
`--project-only` is now refused, because it replaced those archive-wide files with a one-project
subset. On Codon the production folder is mounted only on the datamover nodes, so the trigger
job must run there (`PRIDEQC_TRIGGER_SBATCH_ARGS`); `run` refuses to take requests when the folder
is not writable.

## Deployment (manual, reviewed)

1. Put a filled-in copy of `publication_trigger.env.example` outside the repository
   (`PRIDEQC_ROOT` = batch/staging area, `PRIDEQC_PUBLIC_QC_DEST` = production QC folder).
2. Backfill chain: add `--concurrent-with prideqc-prod-pub` to
   `<root>/work/chains/<chain>/loop-extra-args` (read at the next chain job), and set
   `PRIDEQC_CONCURRENT_WITH` to the backfill tag prefix in the trigger config. Without this,
   a trigger run active at a backfill batch boundary stops the backfill chain (ACTIVE_CONTROLLER).
3. Test on one public dataset: `publication_trigger.py --config <cfg> submit PXD...`, then
   `publication_trigger_submit.sh <cfg>` and `publication_trigger.py --config <cfg> status PXD...`.
4. pride-archive-pipelines: set `prideqc.trigger.enabled`, `prideqc.trigger.request-dir` and
   optionally `prideqc.trigger.submit-command` (e.g. `<code>/nextflow/bin/publication_trigger_submit.sh <cfg>`)
   in the CI/CD variables.

## Limits

- A file with an earlier success receipt is not run again, also when a resubmission replaced it
  with a different file of the same name.
- `COMPLETE` means every QC input has a verified mzQC. Spectrum files without a reader (WIFF,
  Bruker, ...) are counted in `spectrum_files_not_read`; they are not QC inputs.
- No study-level mzQC merge (`allow_complete_study` stays false) and no MongoDB write.
