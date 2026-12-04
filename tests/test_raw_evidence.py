"""Tests for the compact RAW evidence contract."""

import tempfile
import unittest
from pathlib import Path

from prideqc.cli import parser
from prideqc.models import AnalysisResult, Annotation, CVTerm, EvidenceKind, Metric, RunMetadata
from prideqc.raw_evidence import compact_result, write_output


class RawEvidenceTests(unittest.TestCase):
    def test_cli_defaults_to_centroid_tmt_and_resolution_evidence(self):
        arguments = parser().parse_args(["raw-evidence", "run.raw", "-o", "evidence.json"])
        self.assertTrue(arguments.tmt_reporter_evidence)
        self.assertTrue(arguments.resolution)
        self.assertFalse(arguments.tmt_profile_reporter_evidence)

    def test_compact_result_preserves_status_and_row_join_key(self):
        result = AnalysisResult(
            input_path=Path("/data/PXD123/run01.raw"),
            metadata=RunMetadata(
                instruments=[CVTerm("MS:1003377", "Orbitrap Astral")],
                acquisition_methods=[],
            ),
            metrics=[Metric("MS2_Count", 100)],
            annotations=[
                Annotation(
                    "acquisition_method",
                    "Data-independent acquisition",
                    EvidenceKind.INFERRED,
                    "test classifier",
                    support=95,
                    total=100,
                    sdrf_value="NT=Data-independent acquisition;AC=PRIDE:0000450",
                ),
                Annotation(
                    "acquisition_method_evidence",
                    {
                        "distinct_complete_isolation_windows": 20,
                        "isolation_window_widths_th": [4.0, 4.0],
                        "classifier": "acquisition heuristic v3",
                    },
                    EvidenceKind.INFERRED,
                    "test classifier",
                ),
                Annotation(
                    "estimated_fragment_mass_error_ppm",
                    {"resolution_regime": "high-resolution", "suggested_tolerance": 5.0},
                    EvidenceKind.INFERRED,
                    "test estimator",
                ),
                Annotation(
                    "tmt_reporter_evidence",
                    {"levels": {"MS2": {"methods": {"TMTpro16": {"channels": []}}}}},
                    EvidenceKind.INFERRED,
                    "test reporter screen",
                ),
            ],
            warnings=[],
            engine_version="pyopenms-test",
            elapsed_seconds=0.1,
        )

        payload = compact_result(result, accession="PXD123456")
        self.assertEqual(payload["input"]["basename"], "run01.raw")
        self.assertEqual(payload["accession"], "PXD123456")
        self.assertEqual(payload["qc_packet_version"], "prideqc-raw-evidence-v1")
        self.assertIn("acquisition_method_raw_evidence", payload["qc_evidence_flags"])
        self.assertEqual(payload["evidence_profile"], "raw_spectrum_measurements")
        self.assertEqual(payload["discovery_tier"], "raw_file")
        self.assertEqual(payload["qc_primary_evidence"][0]["file"], "run01.raw")
        self.assertEqual(len(payload["qc_packet_hash"]), 64)
        self.assertEqual(payload["acquisition"]["status"], "inferred")
        self.assertEqual(payload["acquisition"]["sdrf_value"], "NT=Data-independent acquisition;AC=PRIDE:0000450")
        self.assertEqual(
            payload["acquisition"]["evidence"]["distinct_complete_isolation_windows"],
            20,
        )
        self.assertIn("distinct_complete_isolation_windows", payload["qc_primary_evidence"][0]["text"])
        self.assertEqual(payload["resolution"], {
            "regime": "high-resolution",
            "status": "inferred",
            "evidence": [{"resolution_regime": "high-resolution", "suggested_tolerance": 5.0}],
        })
        self.assertIn("tmt_reporter_evidence", payload["evidence"])

    def test_tsv_output_is_compact_and_does_not_drop_errors(self):
        payload = {
            "files": [],
            "errors": [{"input": "bad.raw", "error": "reader unavailable"}],
            "success": False,
        }
        with tempfile.TemporaryDirectory() as tmp:
            destination = Path(tmp) / "evidence.tsv"
            write_output(payload, destination, "tsv")
            text = destination.read_text(encoding="utf-8")
        self.assertIn("input\tstatus\tacquisition", text)
        self.assertIn("bad.raw\terror", text)


if __name__ == "__main__":
    unittest.main()
