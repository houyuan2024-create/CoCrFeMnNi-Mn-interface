#!/usr/bin/env python3
"""Static safety and reproducibility contract for the server package."""

import hashlib
import json
import re
import subprocess
import unittest
from pathlib import Path


PACKAGE = Path(__file__).resolve().parents[1]


def sha256(path):
    digest = hashlib.sha256()
    digest.update(path.read_bytes())
    return digest.hexdigest()


def is_static_package_file(relative):
    if "__pycache__" in relative.parts or relative.parts[0] == "bin":
        return False
    if any(part.startswith("._") for part in relative.parts):
        return False
    if relative.suffix in (".pyc", ".tar", ".gz"):
        return False
    if relative.name in ("BUILD_COMPLETE.json", "SUBMISSION_RECORD.json"):
        return False
    if relative.name.startswith("mn-event-") and relative.suffix in (".out", ".err"):
        return False
    return True


class PackageContractTests(unittest.TestCase):
    def test_runtime_artifacts_are_not_static_package_sources(self):
        runtime_artifacts = (
            Path("mn-event-build-123.out"),
            Path("mn-event-build-123.err"),
            Path("._README.md"),
            Path("tests/._test_source_gate.py"),
        )
        for relative in runtime_artifacts:
            self.assertFalse(is_static_package_file(relative), str(relative))

        self.assertTrue(is_static_package_file(Path("README.md")))
        self.assertTrue(is_static_package_file(Path("src/mn_event_conditioned.cpp")))

    def test_manifest_binds_science_runtime_and_no_md_execution(self):
        manifest = json.loads((PACKAGE / "manifest.json").read_text(encoding="utf-8"))
        self.assertEqual(manifest["package"], "cocrfemnni_articleP1_mn_event_conditioned_v1r2")
        revision = manifest["packaging_revision"]
        self.assertFalse(revision["scientific_algorithm_changed"])
        self.assertFalse(revision["trajectory_processing_started"])
        self.assertFalse(revision["invoked_lammps"])
        self.assertFalse(revision["automatic_retry"])
        parser_revision = manifest["parser_revision"]
        self.assertFalse(parser_revision["scientific_algorithm_changed"])
        self.assertTrue(parser_revision["input_parser_contract_changed"])
        self.assertTrue(parser_revision["failed_outputs_preserved"])
        self.assertFalse(parser_revision["invoked_lammps"])
        self.assertFalse(parser_revision["automatic_retry"])
        self.assertEqual(
            manifest["output_namespaces"]["per_replica"],
            "replica_0X/postprocess_mn_event_conditioned_v1r2",
        )
        self.assertEqual(
            manifest["output_namespaces"]["ensemble"],
            "postprocess_mn_event_conditioned_ensemble_v1r2",
        )
        self.assertEqual(manifest["source_trajectory"]["expected_frames"], 805)
        self.assertEqual(manifest["source_trajectory"]["expected_atoms_per_frame"], 576000)
        self.assertEqual(manifest["analysis_contract"]["feature_offsets_ps"], [-10, -5, 0, 5, 10])
        self.assertEqual(manifest["analysis_contract"]["sro_cutoffs_A"], [3.0, 3.2, 3.5])
        self.assertEqual(manifest["analysis_contract"]["independent_statistical_unit"], "replica")
        self.assertEqual(manifest["execution"]["primary_python"], "3.12")
        self.assertEqual(manifest["execution"]["legacy_gate_python"], "2.7.5-compatible")
        self.assertFalse(manifest["execution"]["invokes_lammps"])
        self.assertFalse(manifest["execution"]["automatic_retry"])
        self.assertFalse(manifest["execution"]["overwrite_existing_outputs"])

    def test_shell_scripts_are_valid_and_contain_no_md_launcher(self):
        scripts = [
            PACKAGE / "submit_postprocess.sh",
            PACKAGE / "slurm_compile.sh",
            PACKAGE / "slurm_postprocess.sh",
            PACKAGE / "slurm_aggregate.sh",
        ]
        for script in scripts:
            result = subprocess.run(["bash", "-n", str(script)], text=True,
                                    stdout=subprocess.PIPE, stderr=subprocess.PIPE)
            self.assertEqual(result.returncode, 0, "%s: %s" % (script, result.stderr))
            text = script.read_text(encoding="utf-8")
            # Python's re does not implement POSIX character classes; retain a
            # direct token check after normalising shell punctuation.
            normalized = re.sub(r"[;&|()]", " ", text)
            self.assertIsNone(re.search(r"(^|\s)(lmp|lmp_mpi|mpirun|mpiexec)(\s|$)", normalized), script)
            self.assertNotIn(".lmp", text)
            self.assertNotIn("--requeue", text)
        submit = (PACKAGE / "submit_postprocess.sh").read_text(encoding="utf-8")
        self.assertEqual(submit.count("sbatch --parsable"), 3)
        self.assertIn("afterany", submit)

    def test_python_roles_are_explicit_and_legacy_gate_stays_python2_compatible(self):
        compile_script = (PACKAGE / "slurm_compile.sh").read_text(encoding="utf-8")
        aggregate_script = (PACKAGE / "slurm_aggregate.sh").read_text(encoding="utf-8")
        post_script = (PACKAGE / "slurm_postprocess.sh").read_text(encoding="utf-8")
        self.assertIn("python3.12", compile_script)
        self.assertIn("python3.12", aggregate_script)
        self.assertIn("python2.7", post_script)
        legacy = (PACKAGE / "legacy_source_gate.py").read_text(encoding="utf-8")
        for forbidden in ("pathlib", "subprocess.run", "exist_ok=", "encoding=\"locale\""):
            self.assertNotIn(forbidden, legacy)
        self.assertNotRegex(legacy, r"(^|\W)f['\"]")

    def test_static_package_checksum_covers_every_static_file(self):
        receipt = PACKAGE / "postprocess_package.sha256"
        listed = {}
        for raw in receipt.read_text(encoding="utf-8").splitlines():
            digest, name = raw.split(None, 1)
            name = name.lstrip(" *")
            self.assertRegex(digest, r"^[0-9a-f]{64}$")
            self.assertNotIn(name, listed)
            listed[name] = digest
        static_files = set()
        for path in PACKAGE.rglob("*"):
            if not path.is_file() or path == receipt:
                continue
            relative = path.relative_to(PACKAGE)
            if not is_static_package_file(relative):
                continue
            static_files.add(str(relative))
        self.assertEqual(set(listed), static_files)
        for name, expected in listed.items():
            self.assertEqual(sha256(PACKAGE / name), expected, name)


if __name__ == "__main__":
    unittest.main()
