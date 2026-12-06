#!/usr/bin/env python3
"""Integration contract for the Mn event-conditioned trajectory parser."""

import csv
import json
import shutil
import subprocess
import tempfile
import unittest
from pathlib import Path


PACKAGE = Path(__file__).resolve().parents[1]
SOURCE = PACKAGE / "src" / "mn_event_conditioned.cpp"


def atom_type(atom_id):
    return ((atom_id - 1) % 5) + 1


def state_path(atom_id, frame_index):
    """Return z, PTM, CNA, q4, q6 for the four wing Mn probes."""
    if atom_id == 4:  # confirmed at 20 ps, returns to liquid at 30 ps
        z = [2.0, 3.5, 4.5, 4.5, 4.5, 3.5, 2.0][frame_index]
        ordered = frame_index in (2, 3, 4)
    elif atom_id == 9:  # solid attempt at 10 ps, fails before confirmation
        z = [2.0, 3.5, 4.5, 3.5, 2.0, 2.0, 2.0][frame_index]
        ordered = frame_index == 2
    elif atom_id == 24:  # confirmed at 20 ps and retained at terminal
        z = [8.0, 6.5, 5.5, 5.5, 5.5, 5.5, 5.5][frame_index]
        ordered = frame_index >= 2
    elif atom_id == 29:  # never reaches the interface
        z = 8.0
        ordered = False
    else:
        raise AssertionError(atom_id)
    if ordered:
        return z, 1, 1, 0.19, 0.57
    return z, 4, 5, 0.05, 0.10


def cluster_xy(atom_id):
    group = (atom_id - 1) // 5
    position = (atom_id - 1) % 5
    centers = [(5.0, 5.0), (5.0, 15.0), (10.0, 10.0),
               (10.0, 0.0), (15.0, 5.0), (15.0, 15.0)]
    cx, cy = centers[group]
    # The Mn atom is fourth in every five-atom group.  Around it: Co at
    # 1 A, Cr at 2 A, Fe at 3.4 A, and Ni outside the largest cutoff.
    dx = [1.0, 2.0, 3.4, 0.0, -5.0][position]
    return cx + dx, cy


def write_trajectory(path, terminal_attempt=False, unmatched_ptm_rmsd_inf=False,
                     matched_ptm_rmsd_inf=False):
    steps = list(range(0, 30001, 5000))
    with path.open("w", encoding="utf-8", newline="\n") as handle:
        for frame_index, step in enumerate(steps):
            handle.write("ITEM: TIMESTEP\n%d\n" % step)
            handle.write("ITEM: NUMBER OF ATOMS\n30\n")
            handle.write("ITEM: BOX BOUNDS pp pp pp\n")
            handle.write("0 20\n0 20\n0 10\n")
            handle.write(
                "ITEM: ATOMS id type xu yu zu c_ptm[1] c_ptm[2] c_cna "
                "c_q46[1] c_q46[2] v_is_cold v_is_hot "
                "f_bath_contact[1] f_bath_contact[2]\n"
            )
            probe_values = {}
            for probe in (4, 9, 24, 29):
                probe_values[probe] = state_path(probe, frame_index)
            if terminal_attempt:
                z = [8.0, 8.0, 8.0, 8.0, 8.0, 6.5, 5.5][frame_index]
                ordered = frame_index == 6
                probe_values[29] = (
                    z, 1 if ordered else 4, 1 if ordered else 5,
                    0.19 if ordered else 0.05, 0.57 if ordered else 0.10,
                )
            for atom_id in range(1, 31):
                x, y = cluster_xy(atom_id)
                group_probe = ((atom_id - 1) // 5) * 5 + 4
                if group_probe in probe_values:
                    z, probe_ptm, probe_cna, probe_q4, probe_q6 = probe_values[group_probe]
                else:
                    z, probe_ptm, probe_cna, probe_q4, probe_q6 = (5.0, 1, 1, 0.19, 0.57)
                if atom_id in probe_values:
                    ptm, cna, q4, q6 = probe_ptm, probe_cna, probe_q4, probe_q6
                else:
                    # Neighbours follow the probe position but remain structurally ordered.
                    ptm, cna, q4, q6 = 1, 1, 0.19, 0.57
                ptm_rmsd = "0.0"
                if atom_id == 1 and unmatched_ptm_rmsd_inf:
                    ptm, cna, ptm_rmsd = 0, 5, "inf"
                elif atom_id == 1 and matched_ptm_rmsd_inf:
                    ptm, ptm_rmsd = 1, "inf"
                handle.write(
                    "%d %d %.6f %.6f %.6f %d %s %d %.6f %.6f 0 0 0 0\n"
                    % (atom_id, atom_type(atom_id), x, y, z, ptm, ptm_rmsd,
                       cna, q4, q6)
                )


def write_interfaces(path, omit_last=False):
    steps = list(range(0, 30001, 5000))
    if omit_last:
        steps = steps[:-1]
    with path.open("w", encoding="utf-8", newline="\n") as handle:
        writer = csv.writer(handle, lineterminator="\n")
        writer.writerow([
            "replica", "step", "time_ps", "lz_A", "lower_x10_A", "lower_x50_A",
            "lower_x90_A", "upper_x90_A", "upper_x50_A", "upper_x10_A",
            "seed_connected",
        ])
        for step in steps:
            writer.writerow(["r1", step, step * 0.001, 10.0, 3.0, 4.0, 5.0,
                             5.0, 6.0, 7.0, 1])


def write_reference_events(path, lower_captures=1, upper_crossings=1):
    with path.open("w", encoding="utf-8", newline="\n") as handle:
        writer = csv.writer(handle, lineterminator="\n")
        writer.writerow([
            "replica", "front", "element", "crossings", "backjumps",
            "capture_confirmed", "remelts", "residence_count", "mean_residence_ps",
        ])
        writer.writerow(["r1", "lower", "Mn", 2, 1, lower_captures, 1, 1, 15])
        writer.writerow(["r1", "upper", "Mn", upper_crossings, 0, 1, 0, 0, ""])


class MnEventConditionedTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.temp_build = Path(tempfile.mkdtemp(prefix="mn_event_build_"))
        cls.binary = cls.temp_build / "mn_event_conditioned"
        compile_result = subprocess.run(
            ["g++", "-std=c++11", "-O2", "-Wall", "-Wextra", "-pedantic",
             str(SOURCE), "-o", str(cls.binary)],
            text=True,
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE,
        )
        if compile_result.returncode != 0:
            raise AssertionError("parser compilation failed:\n" + compile_result.stderr)

    @classmethod
    def tearDownClass(cls):
        shutil.rmtree(cls.temp_build, ignore_errors=True)

    def setUp(self):
        self.temp = Path(tempfile.mkdtemp(prefix="mn_event_test_"))
        self.trajectory = self.temp / "traj.dump"
        self.interfaces = self.temp / "frame_metrics.csv"
        self.reference = self.temp / "event_summary.csv"
        write_trajectory(self.trajectory)
        write_interfaces(self.interfaces)
        write_reference_events(self.reference)

    def tearDown(self):
        shutil.rmtree(self.temp, ignore_errors=True)

    def run_parser(self, output, interfaces=None, reference=None):
        command = [
            str(self.binary),
            "--trajectory", str(self.trajectory),
            "--interfaces", str(interfaces or self.interfaces),
            "--reference-events", str(reference or self.reference),
            "--output", str(output),
            "--replica", "r1",
            "--expected-atoms", "30",
            "--expected-frames", "7",
            "--step-increment", "5000",
            "--timestep-ps", "0.001",
            "--lower-wing-max-id", "10",
            "--seed-max-id", "20",
            "--capture-persistence-ps", "10.0",
            "--interface-band-half-width-A", "6.0",
        ]
        return subprocess.run(command, text=True, stdout=subprocess.PIPE, stderr=subprocess.PIPE)

    def test_valid_run_reconciles_events_and_extracts_all_offsets(self):
        output = self.temp / "valid"
        result = self.run_parser(output)
        self.assertEqual(result.returncode, 0, result.stderr)

        qc = json.loads((output / "postrun_qc.json").read_text(encoding="utf-8"))
        self.assertEqual(qc["status"], "PASS")
        self.assertTrue(qc["event_reconciliation_pass"])
        self.assertEqual(qc["frames_processed"], 7)
        self.assertEqual(qc["attempts_total"], 3)
        self.assertEqual(qc["feature_rows_expected"], 15)
        self.assertEqual(qc["feature_rows_available"], 15)
        self.assertEqual(qc["outcome_counts"], {
            "FAILED_BEFORE_CONFIRMATION": 1,
            "REMELTED_AFTER_CONFIRMATION": 1,
            "RETAINED_AT_TERMINAL": 1,
        })

        with (output / "mn_solid_attempts.csv").open(newline="", encoding="utf-8") as handle:
            attempts = list(csv.DictReader(handle))
        outcome_by_id = {int(row["atom_id"]): row["outcome"] for row in attempts}
        self.assertEqual(outcome_by_id[4], "REMELTED_AFTER_CONFIRMATION")
        self.assertEqual(outcome_by_id[9], "FAILED_BEFORE_CONFIRMATION")
        self.assertEqual(outcome_by_id[24], "RETAINED_AT_TERMINAL")

        with (output / "mn_attempt_features.csv").open(newline="", encoding="utf-8") as handle:
            features = list(csv.DictReader(handle))
        id4 = [row for row in features if int(row["atom_id"]) == 4]
        self.assertEqual([float(row["offset_ps"]) for row in id4], [-10.0, -5.0, 0.0, 5.0, 10.0])
        anchor = next(row for row in id4 if float(row["offset_ps"]) == 0.0)
        self.assertEqual(anchor["available"], "1")
        self.assertEqual(int(anchor["n_Co_3p0"]), 1)
        self.assertEqual(int(anchor["n_Cr_3p0"]), 1)
        self.assertEqual(int(anchor["n_Fe_3p5"]), 1)
        self.assertEqual(int(anchor["n_Ni_3p5"]), 0)

        with (output / "mn_frame_context.csv").open(newline="", encoding="utf-8") as handle:
            context = list(csv.DictReader(handle))
        self.assertEqual(len(context), 14)  # two fronts for seven frames

    def test_unmatched_ptm_infinite_rmsd_is_valid_missing_value(self):
        write_trajectory(self.trajectory, unmatched_ptm_rmsd_inf=True)
        output = self.temp / "unmatched_ptm_inf"
        result = self.run_parser(output)
        self.assertEqual(result.returncode, 0, result.stderr)
        qc = json.loads((output / "postrun_qc.json").read_text(encoding="utf-8"))
        self.assertEqual(qc["status"], "PASS")
        self.assertEqual(qc["frames_processed"], 7)

    def test_matched_ptm_infinite_rmsd_remains_a_hard_failure(self):
        write_trajectory(self.trajectory, matched_ptm_rmsd_inf=True)
        output = self.temp / "matched_ptm_inf"
        result = self.run_parser(output)
        self.assertNotEqual(result.returncode, 0)
        qc = json.loads((output / "postrun_qc.json").read_text(encoding="utf-8"))
        self.assertEqual(qc["status"], "FAIL")

    def test_reference_event_mismatch_is_a_hard_failure_with_qc_receipt(self):
        bad_reference = self.temp / "bad_event_summary.csv"
        write_reference_events(bad_reference, lower_captures=2)
        output = self.temp / "mismatch"
        result = self.run_parser(output, reference=bad_reference)
        self.assertNotEqual(result.returncode, 0)
        qc = json.loads((output / "postrun_qc.json").read_text(encoding="utf-8"))
        self.assertEqual(qc["status"], "FAIL")
        self.assertFalse(qc["event_reconciliation_pass"])
        self.assertIn("lower Mn captures", " ".join(qc["errors"]))

    def test_missing_interface_frame_is_a_hard_failure(self):
        incomplete = self.temp / "incomplete_frame_metrics.csv"
        write_interfaces(incomplete, omit_last=True)
        output = self.temp / "missing_interface"
        result = self.run_parser(output, interfaces=incomplete)
        self.assertNotEqual(result.returncode, 0)
        qc = json.loads((output / "postrun_qc.json").read_text(encoding="utf-8"))
        self.assertEqual(qc["status"], "FAIL")
        self.assertTrue(any("interface" in error.lower() for error in qc["errors"]))

    def test_terminal_solid_attempt_is_right_censored_not_a_parser_failure(self):
        write_trajectory(self.trajectory, terminal_attempt=True)
        write_reference_events(self.reference, upper_crossings=2)
        output = self.temp / "right_censored"
        result = self.run_parser(output)
        self.assertEqual(result.returncode, 0, result.stderr)
        qc = json.loads((output / "postrun_qc.json").read_text(encoding="utf-8"))
        self.assertEqual(qc["status"], "PASS")
        self.assertEqual(qc["outcome_counts"]["CENSORED_AT_TERMINAL"], 1)
        self.assertEqual(qc["feature_rows_expected"], 20)
        self.assertEqual(qc["feature_rows_available"], 18)
        with (output / "mn_attempt_features.csv").open(newline="", encoding="utf-8") as handle:
            rows = [row for row in csv.DictReader(handle) if int(row["atom_id"]) == 29]
        self.assertEqual(len(rows), 5)
        self.assertEqual([row["available"] for row in rows], ["1", "1", "1", "0", "0"])

    def test_existing_output_directory_is_not_overwritten(self):
        output = self.temp / "existing"
        output.mkdir()
        sentinel = output / "user_data.txt"
        sentinel.write_text("preserve\n", encoding="utf-8")
        result = self.run_parser(output)
        self.assertNotEqual(result.returncode, 0)
        self.assertEqual(sentinel.read_text(encoding="utf-8"), "preserve\n")
        self.assertEqual(sorted(path.name for path in output.iterdir()), ["user_data.txt"])


if __name__ == "__main__":
    unittest.main()
