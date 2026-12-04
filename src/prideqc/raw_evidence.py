"""Compact RAW-derived evidence export for SDRF annotation workflows.

This command intentionally exposes measurements and conservative classifications without
writing mzQC, summaries, or SDRF changes. Values retain their evidence status so a
caller can join them to exact deposited data-file names and adjudicate them separately.
"""

from __future__ import annotations

import csv
import hashlib
import json
import re
from collections.abc import Iterable
from dataclasses import asdict
from pathlib import Path
from typing import Any

from prideqc.io import atomic_text, json_safe
from prideqc.models import AnalysisResult, Annotation, EvidenceCollector, EvidenceKind
from prideqc.pipeline import Analyzer
from prideqc.readers import PyOpenMSReader, vendor_format
from prideqc.tmt import TMTReporterCollector
from prideqc.tmt_profile import TMTProfileReporterCollector

_ACCESSION_RE = re.compile(r"\bPXD\d{6}\b", re.IGNORECASE)


_TARGET_FIELDS = (
    "acquisition_method",
    "acquisition_method_evidence",
    "acquisition_method_conflict",
    "acquisition_recorded_terms",
    "instrument",
    "mass_analyzers",
    "ionization",
    "instrument_details",
    "estimated_fragment_mass_error_ppm",
    "estimated_fragment_mass_error_da",
    "mass_error_estimator_diagnostics",
    "tmt_reporter_evidence",
    "tmt_profile_reporter_evidence",
    "labeling_strategy_candidates",
)


def _annotation_payload(annotation: Annotation) -> dict[str, Any]:
    return {
        "field": annotation.field,
        "value": json_safe(annotation.value),
        "status": annotation.kind.value,
        "method": annotation.method,
        "detail": annotation.detail,
        "support": annotation.support,
        "total": annotation.total,
        "sdrf_column": annotation.sdrf_column,
        "sdrf_value": annotation.sdrf_value,
    }


def _selected_annotations(result: AnalysisResult) -> dict[str, list[dict[str, Any]]]:
    selected: dict[str, list[dict[str, Any]]] = {field: [] for field in _TARGET_FIELDS}
    for annotation in result.annotations:
        if annotation.field in selected:
            selected[annotation.field].append(_annotation_payload(annotation))
    return {field: values for field, values in selected.items() if values}


def _first_annotation(result: AnalysisResult, field: str) -> Annotation | None:
    return next((item for item in result.annotations if item.field == field), None)


def _resolution_summary(result: AnalysisResult) -> dict[str, Any]:
    candidates = [
        _first_annotation(result, "estimated_fragment_mass_error_ppm"),
        _first_annotation(result, "estimated_fragment_mass_error_da"),
    ]
    payloads = [item.value for item in candidates if item and isinstance(item.value, dict)]
    regimes = sorted({str(payload["resolution_regime"]) for payload in payloads if payload.get("resolution_regime")})
    status = "unavailable"
    if len(regimes) == 1 and regimes[0] != "unavailable":
        status = "inferred"
    elif len(regimes) > 1:
        status = "conflict"
    return {
        "regime": regimes[0] if len(regimes) == 1 else None,
        "status": status,
        "evidence": payloads,
    }


def _acquisition_summary(result: AnalysisResult) -> dict[str, Any]:
    annotation = _first_annotation(result, "acquisition_method")
    evidence = _first_annotation(result, "acquisition_method_evidence")
    conflict = _first_annotation(result, "acquisition_method_conflict")
    return {
        "value": json_safe(annotation.value) if annotation else None,
        "status": annotation.kind.value if annotation else EvidenceKind.UNAVAILABLE.value,
        "sdrf_value": annotation.sdrf_value if annotation else None,
        "support": annotation.support if annotation else None,
        "total": annotation.total if annotation else None,
        "evidence": json_safe(evidence.value) if evidence else None,
        "conflict": json_safe(conflict.value) if conflict else None,
    }


def _accession_for(path: Path, accession: str | None) -> str | None:
    if accession:
        return accession.strip().upper()
    match = _ACCESSION_RE.search(str(path))
    return match.group(0).upper() if match else None


def _packet_hash(packet: dict[str, Any]) -> str:
    copy = dict(packet)
    copy.pop("qc_packet_hash", None)
    encoded = json.dumps(copy, sort_keys=True, ensure_ascii=False, separators=(",", ":"))
    return hashlib.sha256(encoded.encode("utf-8")).hexdigest()


def _packet_fields(record: dict[str, Any], accession: str | None) -> dict[str, Any]:
    flags: list[str] = []
    acquisition = record["acquisition"]
    if acquisition["value"] and acquisition["status"] in {"observed", "inferred"}:
        flags.append("acquisition_method_raw_evidence")
    resolution = record["resolution"]
    if resolution["regime"] and resolution["status"] == "inferred":
        flags.append("resolution_regime_raw_evidence")
    if "tmt_reporter_evidence" in record["evidence"]:
        flags.append("tmt_reporter_raw_evidence")
    primary = {
        "source": "prideqc_raw_evidence",
        "file": record["input"]["basename"],
        "text": json.dumps(
            {
                "acquisition": acquisition,
                "resolution": resolution,
                "metadata": record["metadata"],
                "tmt": record["evidence"].get("tmt_reporter_evidence"),
                "tmt_profile": record["evidence"].get("tmt_profile_reporter_evidence"),
            },
            sort_keys=True,
            ensure_ascii=False,
        ),
        "flags": flags,
    }
    packet = {
        "accession": accession,
        "qc_packet_version": "prideqc-raw-evidence-v1",
        "qc_evidence_flags": flags,
        "evidence_profile": "raw_spectrum_measurements",
        "discovery_tier": "raw_file",
        "qc_primary_evidence": [primary],
    }
    packet["qc_packet_hash"] = _packet_hash(packet)
    return packet


def compact_result(result: AnalysisResult, *, accession: str | None = None) -> dict[str, Any]:
    """Return the stable, row-joinable evidence contract for one input file."""
    record = {
        "schema_version": 1,
        "input": {
            "path": str(result.input_path),
            "source_path": str(result.source_path) if result.source_path else None,
            "basename": result.input_path.name,
        },
        "engine": result.engine_version,
        "metadata": {
            "instruments": [asdict(term) for term in result.metadata.instruments],
            "analyzers": [asdict(term) for term in result.metadata.analyzers],
            "ionization": [asdict(term) for term in result.metadata.ionization],
            "acquisition_methods": [asdict(term) for term in result.metadata.acquisition_methods],
            "serial_numbers": list(result.metadata.serial_numbers),
            "source_files": list(result.metadata.source_files),
            "faims_compensation_voltages": list(result.metadata.faims_compensation_voltages),
            "instrument_details": dict(result.metadata.instrument_details),
        },
        "acquisition": _acquisition_summary(result),
        "resolution": _resolution_summary(result),
        "evidence": _selected_annotations(result),
        "metrics": [{"key": metric.key, "value": json_safe(metric.value)} for metric in result.metrics],
        "warnings": list(result.warnings),
    }
    record.update(_packet_fields(record, _accession_for(result.input_path, accession)))
    return record


def _analyze_one(
    path: Path,
    *,
    tmt_reporter: bool,
    tmt_profile: bool,
    resolution: bool,
    accession: str | None,
) -> dict[str, Any]:
    reader = PyOpenMSReader(estimate_peak_type=resolution)
    if not path.name.casefold().endswith((".mzml", ".mzml.gz")) and not reader.supports_direct(path):
        detected = vendor_format(path)
        raise ValueError(
            f"{detected or 'vendor'} input requires a native pyOpenMS reader or prior conversion: {path}"
        )
    collectors: list[EvidenceCollector] = []
    if tmt_reporter:
        collectors.append(TMTReporterCollector())
    if tmt_profile:
        collectors.append(TMTProfileReporterCollector())
    if resolution:
        from prideqc.mass_error import (
            NativeOpenMSMassErrorCollector,
            RepeatSpectrumMassErrorCollector,
        )

        mass_error = NativeOpenMSMassErrorCollector.create_if_available() or RepeatSpectrumMassErrorCollector()
        collectors.append(mass_error)
    return compact_result(Analyzer(reader=reader).analyze(path, collectors=collectors), accession=accession)


def collect(
    paths: Iterable[Path],
    *,
    tmt_reporter: bool = True,
    tmt_profile: bool = False,
    resolution: bool = True,
    accession: str | None = None,
    continue_on_error: bool = False,
) -> dict[str, Any]:
    records: list[dict[str, Any]] = []
    errors: list[dict[str, str]] = []
    for path in paths:
        try:
            records.append(
                _analyze_one(
                    path.resolve(),
                    tmt_reporter=tmt_reporter,
                    tmt_profile=tmt_profile,
                    resolution=resolution,
                    accession=accession,
                )
            )
        except Exception as exc:
            error = {"input": str(path), "error": f"{type(exc).__name__}: {exc}"}
            errors.append(error)
            if not continue_on_error:
                raise
    return {"schema_version": 1, "files": records, "errors": errors, "success": not errors}


def write_output(payload: dict[str, Any], destination: Path, output_format: str) -> None:
    destination.parent.mkdir(parents=True, exist_ok=True)
    if output_format == "json":
        with atomic_text(destination) as handle:
            json.dump(json_safe(payload), handle, indent=2, allow_nan=False, ensure_ascii=False)
            handle.write("\n")
        return
    if output_format == "jsonl":
        with atomic_text(destination) as handle:
            for record in payload["files"]:
                handle.write(json.dumps(json_safe(record), allow_nan=False, ensure_ascii=False) + "\n")
            for error in payload["errors"]:
                handle.write(json.dumps({"status": "error", **error}, ensure_ascii=False) + "\n")
        return
    if output_format == "tsv":
        fields = ("input", "status", "acquisition", "acquisition_status", "resolution", "resolution_status", "tmt")
        with atomic_text(destination) as handle:
            writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t", lineterminator="\n")
            writer.writeheader()
            for record in payload["files"]:
                writer.writerow({
                    "input": record["input"]["path"],
                    "status": "ok",
                    "acquisition": record["acquisition"]["value"] or "",
                    "acquisition_status": record["acquisition"]["status"],
                    "resolution": record["resolution"]["regime"] or "",
                    "resolution_status": record["resolution"]["status"],
                    "tmt": json.dumps(record["evidence"].get("tmt_reporter_evidence", []), ensure_ascii=False),
                })
            for error in payload["errors"]:
                writer.writerow({"input": error["input"], "status": "error", "tmt": error["error"]})
        return
    raise ValueError(f"Unsupported raw-evidence format: {output_format}")
