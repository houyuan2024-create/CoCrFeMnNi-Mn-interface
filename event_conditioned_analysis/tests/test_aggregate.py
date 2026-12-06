#!/usr/bin/env python3
"""Three-replica statistical and provenance contract for aggregate.py."""

import csv
import hashlib
import json
import shutil
import subprocess
import sys
import tempfile
import unittest
from collections import Counter
from pathlib import Path


PACKAGE = Path(__file__).resolve().parents[1]
AGGREGATE = PACKAGE / "aggregate.py"
ELEMENTS = ("Co", "Cr", "Fe", "Mn", "Ni")
CUTOFFS = ("3p0", "3p2", "3p5")
OFFSETS = (-10.0, -5.0, 0.0, 5.0, 10.0)


def write_csv(path, fields, rows):
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def sha256(path):
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def make_replica(root, replica, lower_outcomes, qc_status="PASS", corrupt_hash=False):
    directory = root / replica
    directory.mkdir()
    attempts = []
    features = []
    contexts = []
    atom_id = 100
    attempt_id = 0
    all_outcomes = [("lower", value) for value in lower_outcomes]
    all_outcomes.append(("upper", "FAILED_BEFORE_CONFIRMATION"))
    for front, outcome in all_outcomes:
        attempt_id += 1
        atom_id += 1
        anchor = 10000 + attempt_id * 50000
        attempts.append({
            "replica": replica,
            "attempt_id": attempt_id,
            "atom_id": atom_id,
            "front": front,
            "anchor_step": anchor,
            "anchor_time_ps": anchor * 0.001,
            "crossing_step": anchor - 5000,
            "confirmed_step": anchor + 10000 if outcome != "FAILED_BEFORE_CONFIRMATION" else "",
            "first_loss_step": "",
            "liquid_return_step": anchor + 20000 if outcome == "REMELTED_AFTER_CONFIRMATION" else "",
            "end_step": anchor + 20000,
            "end_time_ps": (anchor + 20000) * 0.001,
            "outcome": outcome,
            "terminal_state": 2 if outcome == "RETAINED_AT_TERMINAL" else 0,
            "feature_rows": 5,
            "available_feature_rows": 5,
            "feature_complete": 1,
        })
        for offset in OFFSETS:
            step = anchor + int(offset / 0.001)
            row = {
                "replica": replica,
                "attempt_id": attempt_id,
                "atom_id": atom_id,
                "front": front,
                "anchor_step": anchor,
                "feature_step": step,
                "offset_ps": offset,
                "available": 1,
                "signed_distance_x50_A": offset / 5.0,
                "state": 2 if offset >= 0 else 1,
                "ptm": 1 if offset >= 0 else 4,
                "cna": 1 if offset >= 0 else 5,
                "q4": 0.19 if offset >= 0 else 0.05,
                "q6": 0.57 if offset >= 0 else 0.10,
            }
            for cutoff in CUTOFFS:
                counts = {"Co": 1, "Cr": 2, "Fe": 1, "Mn": 0, "Ni": 1}
                row["coord_" + cutoff] = sum(counts.values())
                for element in ELEMENTS:
                    row["n_%s_%s" % (element, cutoff)] = counts[element]
            features.append(row)
            contexts.append((step, front))

    attempts_fields = list(attempts[0])
    feature_fields = list(features[0])
    write_csv(directory / "mn_solid_attempts.csv", attempts_fields, attempts)
    write_csv(directory / "mn_attempt_features.csv", feature_fields, features)

    context_rows = []
    for step in range(0, 4020001, 5000):
        for front in ("lower", "upper"):
            context_rows.append({
            "replica": replica,
            "step": step,
            "time_ps": step * 0.001,
            "front": front,
            "x10_A": 30.0 if front == "lower" else 70.0,
            "x50_A": 40.0 if front == "lower" else 60.0,
            "band_half_width_A": 30.0,
            "band_total": 100,
            "band_Co": 20,
            "band_Cr": 20,
            "band_Fe": 20,
            "band_Mn": 20,
            "band_Ni": 20,
            })
    write_csv(directory / "mn_frame_context.csv", list(context_rows[0]), context_rows)

    qc = {
        "schema_version": "mn_event_conditioned_qc_v1",
        "status": qc_status,
        "replica": replica,
        "frames_processed": 805,
        "expected_frames": 805,
        "step_increment": 5000,
        "timestep_ps": 0.001,
        "attempts_total": len(attempts),
        "feature_rows_expected": len(features),
        "feature_rows_available": len(features),
        "event_reconciliation_pass": qc_status == "PASS",
        "outcome_counts": dict(Counter(row["outcome"] for row in attempts)),
        "observed_events": {},
        "errors": [] if qc_status == "PASS" else ["synthetic failure"],
    }
    (directory / "postrun_qc.json").write_text(
        json.dumps(qc, indent=2, sort_keys=True) + "\n", encoding="utf-8"
    )
    (directory / "POSTPROCESS_COMPLETE.json").write_text(
        '{"status":"POSTPROCESS_COMPLETE","invoked_lammps":false}\n', encoding="utf-8"
    )
    (directory / "POSTPROCESS_EXIT.json").write_text(
        '{"exit_code":0,"invoked_lammps":false}\n', encoding="utf-8"
    )
    ordinal = int(replica[1:])
    receipt = {
        "schema_version": "mn_event_input_receipt_v1",
        "replica": replica,
        "inputs": {
            "trajectory": {"path": "/server/%s/traj.dump" % replica, "sha256": ("%x" % ordinal) * 64},
            "interfaces": {"path": "/server/%s/frame_metrics.csv" % replica, "sha256": "a" * 64},
            "reference_events": {"path": "/server/%s/event_summary.csv" % replica, "sha256": "b" * 64},
        },
        "parser_sha256": "c" * 64,
    }
    # Keep every synthetic digest exactly 64 hexadecimal characters.
    receipt["inputs"]["trajectory"]["sha256"] = (str(ordinal) * 64)[:64]
    (directory / "input_receipt.json").write_text(
        json.dumps(receipt, indent=2, sort_keys=True) + "\n", encoding="utf-8"
    )

    protected = [
        "input_receipt.json", "postrun_qc.json", "mn_solid_attempts.csv",
        "mn_attempt_features.csv", "mn_frame_context.csv",
        "POSTPROCESS_COMPLETE.json", "POSTPROCESS_EXIT.json",
    ]
    with (directory / "postprocess_outputs.sha256").open("w", encoding="utf-8", newline="\n") as handle:
        for name in protected:
            digest = sha256(directory / name)
            if corrupt_hash and name == "mn_attempt_features.csv":
                digest = "0" * 64
            handle.write("%s  %s\n" % (digest, name))
    return directory


class AggregateTests(unittest.TestCase):
    def setUp(self):
        self.temp = Path(tempfile.mkdtemp(prefix="mn_aggregate_test_"))
        self.inputs = self.temp / "inputs"
        self.inputs.mkdir()

    def tearDown(self):
        shutil.rmtree(self.temp, ignore_errors=True)

    def run_aggregate(self, directories, output):
        command = [sys.executable, str(AGGREGATE), "--output", str(output)]
        for replica, directory in directories:
            command.extend(["--replica", "%s=%s" % (replica, directory)])
        return subprocess.run(command, text=True, stdout=subprocess.PIPE, stderr=subprocess.PIPE)

    def valid_directories(self):
        return [
            ("r1", make_replica(self.inputs, "r1", ["RETAINED_AT_TERMINAL", "REMELTED_AFTER_CONFIRMATION"])),
            ("r2", make_replica(self.inputs, "r2", ["RETAINED_AT_TERMINAL", "RETAINED_AT_TERMINAL", "REMELTED_AFTER_CONFIRMATION"])),
            ("r3", make_replica(self.inputs, "r3", ["RETAINED_AT_TERMINAL", "REMELTED_AFTER_CONFIRMATION", "REMELTED_AFTER_CONFIRMATION"])),
        ]

    def test_three_replicas_are_aggregated_as_independent_units(self):
        directories = self.valid_directories()
        output = self.temp / "ensemble"
        result = self.run_aggregate(directories, output)
        self.assertEqual(result.returncode, 0, result.stderr)
        qc = json.loads((output / "ensemble_qc.json").read_text(encoding="utf-8"))
        self.assertEqual(qc["status"], "PASS")
        self.assertEqual(qc["replicas"], ["r1", "r2", "r3"])
        self.assertEqual(qc["statistical_unit"], "replica")

        with (output / "mn_outcome_ensemble.csv").open(newline="", encoding="utf-8") as handle:
            rows = list(csv.DictReader(handle))
        retained = next(row for row in rows if row["front"] == "lower" and row["outcome"] == "RETAINED_AT_TERMINAL")
        self.assertEqual(int(retained["n_replicas"]), 3)
        self.assertAlmostEqual(float(retained["mean_fraction"]), 0.5, places=9)
        self.assertGreater(float(retained["sd_fraction"]), 0.0)

        with (output / "mn_event_conditioned_neighbors_by_replica.csv").open(newline="", encoding="utf-8") as handle:
            neighbor_rows = list(csv.DictReader(handle))
        cr = next(
            row for row in neighbor_rows
            if row["replica"] == "r1" and row["front"] == "lower"
            and row["outcome"] == "RETAINED_AT_TERMINAL"
            and float(row["offset_ps"]) == 0.0 and row["cutoff_A"] == "3.0"
            and row["neighbor_element"] == "Cr"
        )
        self.assertAlmostEqual(float(cr["matched_band_fraction"]), 0.2, places=12)
        self.assertAlmostEqual(float(cr["warren_cowley_alpha"]), -1.0, places=12)

        with (output / "mn_neighbor_contrasts_ensemble.csv").open(newline="", encoding="utf-8") as handle:
            contrast_rows = list(csv.DictReader(handle))
        contrast = next(
            row for row in contrast_rows
            if row["front"] == "lower"
            and row["contrast"] == "RETAINED_AT_TERMINAL-minus-REMELTED_AFTER_CONFIRMATION"
            and float(row["offset_ps"]) == 0.0 and row["cutoff_A"] == "3.0"
            and row["neighbor_element"] == "Cr"
        )
        self.assertEqual(int(contrast["n_replicas"]), 3)
        self.assertEqual(contrast["qualification"], "THREE_REPLICA")
        self.assertAlmostEqual(float(contrast["mean_delta_warren_cowley_alpha"]), 0.0, places=12)

        with (output / "replica_provenance.csv").open(newline="", encoding="utf-8") as handle:
            provenance = list(csv.DictReader(handle))
        self.assertEqual(len(provenance), 3)
        self.assertEqual(len({row["trajectory_sha256"] for row in provenance}), 3)

    def test_failed_replica_qc_blocks_ensemble(self):
        directories = [
            ("r1", make_replica(self.inputs, "r1", ["RETAINED_AT_TERMINAL"])),
            ("r2", make_replica(self.inputs, "r2", ["RETAINED_AT_TERMINAL"], qc_status="FAIL")),
            ("r3", make_replica(self.inputs, "r3", ["RETAINED_AT_TERMINAL"])),
        ]
        output = self.temp / "blocked"
        result = self.run_aggregate(directories, output)
        self.assertNotEqual(result.returncode, 0)
        qc = json.loads((output / "ensemble_qc.json").read_text(encoding="utf-8"))
        self.assertEqual(qc["status"], "FAIL")
        self.assertTrue(any("r2" in error and "QC" in error for error in qc["errors"]))

    def test_checksum_mismatch_blocks_ensemble(self):
        directories = [
            ("r1", make_replica(self.inputs, "r1", ["RETAINED_AT_TERMINAL"])),
            ("r2", make_replica(self.inputs, "r2", ["RETAINED_AT_TERMINAL"], corrupt_hash=True)),
            ("r3", make_replica(self.inputs, "r3", ["RETAINED_AT_TERMINAL"])),
        ]
        output = self.temp / "bad_hash"
        result = self.run_aggregate(directories, output)
        self.assertNotEqual(result.returncode, 0)
        qc = json.loads((output / "ensemble_qc.json").read_text(encoding="utf-8"))
        self.assertEqual(qc["status"], "FAIL")
        self.assertTrue(any("checksum" in error.lower() for error in qc["errors"]))

    def test_existing_output_directory_is_not_overwritten(self):
        directories = self.valid_directories()
        output = self.temp / "existing"
        output.mkdir()
        sentinel = output / "user_data.txt"
        sentinel.write_text("preserve\n", encoding="utf-8")
        result = self.run_aggregate(directories, output)
        self.assertNotEqual(result.returncode, 0)
        self.assertEqual(sentinel.read_text(encoding="utf-8"), "preserve\n")


if __name__ == "__main__":
    unittest.main()
