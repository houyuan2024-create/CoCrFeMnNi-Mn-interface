#!/usr/bin/env python3
"""Functional contract for the Python-2.7.5-compatible source gate."""

import hashlib
import json
import shutil
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path


PACKAGE = Path(__file__).resolve().parents[1]
GATE = PACKAGE / "legacy_source_gate.py"


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


class SourceGateTests(unittest.TestCase):
    def setUp(self):
        self.temp = Path(tempfile.mkdtemp(prefix="mn_source_gate_"))
        self.run_dir = self.temp / "replica_01"
        self.compact = self.run_dir / "postprocess_production_v1"
        self.compact.mkdir(parents=True)
        records = {
            "prepare_qc.json": {"status": "PASS"},
            "production_qc.json": {
                "status": "PASS_PRODUCTION_RUNTIME_QC",
                "full_postprocessing_authorized": True,
            },
            "RUN_EXIT.json": {"exit_code": 0},
            "RUN_COMPLETE.json": {"status": "MD_PRODUCTION_COMPLETE_RUNTIME_QC_RECORDED"},
        }
        for name, value in records.items():
            (self.run_dir / name).write_text(json.dumps(value) + "\n", encoding="utf-8")
        compact_records = {
            "postrun_qc.json": {
                "status": "PASS", "replica": "replica_01", "frames": 805,
                "expected_frames": 805, "capture_persistence_steps": 10000,
                "invoked_lammps": False,
            },
            "POSTPROCESS_EXIT.json": {"exit_code": 0, "invoked_lammps": False},
            "POSTPROCESS_COMPLETE.json": {
                "status": "POSTPROCESS_COMPLETE", "invoked_lammps": False,
            },
        }
        for name, value in compact_records.items():
            (self.compact / name).write_text(json.dumps(value) + "\n", encoding="utf-8")
        (self.compact / "frame_metrics.csv").write_text("step\n0\n", encoding="utf-8")
        (self.compact / "event_summary.csv").write_text("front,element\nlower,Mn\n", encoding="utf-8")
        self.trajectory_sha = "1" * 64
        (self.compact / "trajectory.sha256").write_text(
            self.trajectory_sha + "  directional_production.lammpstrj\n", encoding="utf-8"
        )

    def tearDown(self):
        shutil.rmtree(self.temp, ignore_errors=True)

    def command(self, receipt):
        return [
            sys.executable, str(GATE),
            "--run-dir", str(self.run_dir),
            "--compact-dir", str(self.compact),
            "--replica", "replica_01",
            "--trajectory-sha", self.trajectory_sha,
            "--interfaces-sha", digest(self.compact / "frame_metrics.csv"),
            "--events-sha", digest(self.compact / "event_summary.csv"),
            "--parser-sha", "2" * 64,
            "--trajectory-verified-by-sha256sum",
            "--receipt", str(receipt),
        ]

    def test_pass_writes_hash_bound_receipt(self):
        receipt_path = self.temp / "input_receipt.json"
        result = subprocess.run(self.command(receipt_path), text=True,
                                stdout=subprocess.PIPE, stderr=subprocess.PIPE)
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertIn("SOURCE_GATE_PASS", result.stdout)
        receipt = json.loads(receipt_path.read_text(encoding="utf-8"))
        self.assertEqual(receipt["schema_version"], "mn_event_input_receipt_v1")
        self.assertEqual(receipt["replica"], "replica_01")
        self.assertEqual(receipt["inputs"]["trajectory"]["sha256"], self.trajectory_sha)
        self.assertEqual(receipt["parser_sha256"], "2" * 64)
        self.assertEqual(receipt["runtime_roles"]["aggregation"], "Python 3.12")
        self.assertEqual(receipt["runtime_roles"]["source_gate"], "Python 2.7.5 compatible")
        self.assertEqual(set(receipt["source_record_sha256"]), {
            "prepare_qc.json", "production_qc.json", "RUN_EXIT.json", "RUN_COMPLETE.json",
            "postrun_qc.json", "POSTPROCESS_EXIT.json", "POSTPROCESS_COMPLETE.json",
            "trajectory.sha256",
        })

    def test_failed_upstream_qc_blocks_receipt(self):
        (self.run_dir / "production_qc.json").write_text(
            '{"status":"FAIL_PRODUCTION_RUNTIME_QC","full_postprocessing_authorized":false}\n',
            encoding="utf-8",
        )
        receipt_path = self.temp / "blocked.json"
        result = subprocess.run(self.command(receipt_path), text=True,
                                stdout=subprocess.PIPE, stderr=subprocess.PIPE)
        self.assertNotEqual(result.returncode, 0)
        self.assertFalse(receipt_path.exists())
        self.assertIn("production_qc", result.stderr)


if __name__ == "__main__":
    unittest.main()
