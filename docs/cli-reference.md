# CLI reference

## `prideqc analyze`

Compute QC metrics and evidence from local or PRIDE-hosted mass-spectrometry files.

### Core arguments

- `files...` — local input files.
- `--output-dir PATH` — required output directory.
- `--sdrf PATH` — optional SDRF used for mapping/refinement.
- `--accession PXD...` — download selected PRIDE files before analysis.
- `--download-dir PATH` — separate download location.
- `--workers N` — independent file workers.
- `--overwrite` — clear an existing output directory.

### Evidence switches

- `--diagnostics`
- `--estimate-mass-error`
- `--estimate-mass-shifts`

### SDRF refinement switches

- `--include-inferred`
- `--overwrite-sdrf-values`
- `--refine-sdrf-qc`
- `--ptm-study-evidence PATH`
- `--project-accession PXD...`

## `prideqc raw-evidence`

Export compact per-file evidence for downstream SDRF annotation without writing mzQC,
summary artifacts, or modifying an SDRF. The command uses the same pyOpenMS reader and
streaming annotations as `analyze`, but preserves the evidence status of every value.

```bash
prideqc raw-evidence /data/run01.raw /data/run02.raw \\
  --accession PXD064499 \\
  --output raw-evidence.json
```

Centroid TMT reporter evidence and the OpenMS resolution-regime estimator are enabled by
default. The output joins on the exact input basename and includes:

- recorded or scan-derived acquisition method, with support, status, and conflicts;
- high-resolution or low-resolution fragment evidence when the estimator can classify it;
- instrument, analyzer, ionization, FAIMS, and source metadata;
- per-channel TMT reporter evidence from runtime pyOpenMS channel catalogs.

When `--accession` is supplied, each JSON record also contains the bounded SDRF-agent packet
fields `accession`, `qc_packet_version`, `qc_packet_hash`, `qc_evidence_flags`,
`evidence_profile`, `discovery_tier`, and `qc_primary_evidence`. The JSON wrapper stores these
records under `files`. JSONL output emits one packet record per line. The packet is corroborating
raw-file evidence only. It does not assert kit identity, channel occupancy, sample mapping, or
SDRF labels.

TMT reporter matches remain exploratory evidence. They do not assert kit identity, channel
occupancy, sample mapping, or SDRF labels. Use `--format jsonl` for streaming records,
`--format tsv` for a compact table, `--tmt-profile-reporter-evidence` for the separate
profile-spectrum screen, and `--continue-on-error` to preserve per-file failures.

## `prideqc refine-sdrf-qc`

Build accession/study-level refinement outputs from previously generated `*.summary.json` artifacts.

### Core arguments

- `--results-root PATH`
- `--sdrf PATH`
- `--output-dir PATH`
- `--file-map PATH`
- `--ptm-study-evidence PATH`
- `--project-accession PXD...`

This command also writes `sdrf-qc-proposals.tsv` and `.json` with proposed
PSI-MS QC measurements. The proposed columns are not added to the refined SDRF
until upstream template/term acceptance. The same sidecars are produced by
`prideqc analyze --refine-sdrf-qc` with an original SDRF.

## `prideqc check-sdrf`

Validate an SDRF via `sdrf-pipelines`.

### Core arguments

- `file`
- `--json PATH`
- `--sdrf-template TEMPLATE`
- `--validate-ontology`

## `prideqc llm`

Manage the optional local adjudication runtime.

### Subcommands

- `prideqc llm setup`
- `prideqc llm status`
- `prideqc llm adjudicate`

## Version and help

```bash
prideqc --version
prideqc --help
prideqc analyze --help
prideqc refine-sdrf-qc --help
```
