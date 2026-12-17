"""Run with python tests/run_profile_tests.py <oneMKL-enabled bp_fem_solver>."""

import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest


class RunProfileTests(unittest.TestCase):
    def solve(self, strategy, output, *options):
        fixture = Path(__file__).resolve().parent / "fixtures" / "rectangular-waveguide"
        with tempfile.TemporaryDirectory() as root:
            # The archived guide requests two modes. Matrix output needs one.
            project = Path(root) / "single.aedt"
            project.write_text((fixture / "waveguide.aedt").read_text().replace("NumModes=2", "NumModes=1"))
            run = subprocess.run(
                [solver, "--aedt", project, "--mesh", fixture / "waveguide.ngmesh",
                 "--out", root, "--sweep", strategy, "--s-output", output,
                 "--linear-solver", "direct", "--sweep-points", "3", *options],
                capture_output=True, env=dict(os.environ, MKL_NUM_THREADS="1", OMP_NUM_THREADS="1"))
            self.assertEqual(run.returncode, 0, run.stdout + run.stderr)
            report, = Path(root).glob("result_*/run.json")
            full = json.loads(report.read_bytes())
            timing = json.loads(report.with_name("timing.json").read_bytes())
        self.assertIn("profile", full)
        for key in ("profile", "orthogonalization_s", "rom_projection_s", "offline_build_s", "online_sweep_s"):
            self.assertEqual(full[key], timing[key])
        profile = full["profile"]
        for name in ("project_import", "mesh_import", "edge_topology", "element_integration"):
            self.assertGreater(profile[name]["calls"], 0, name)
        self.assertEqual(profile["port_eigensolve"]["calls"], 2)
        self.assertGreaterEqual(profile["sparse_multiply"]["calls"], profile["linear_residual"]["calls"])
        for name, item in profile.items():
            if isinstance(item, dict) and "elapsed_s" in item:
                self.assertGreaterEqual(item["elapsed_s"], 0, name)
                self.assertLessEqual(item["elapsed_s"], full["total_elapsed_s"], name)
        return profile

    def test_wcawe_counts_and_inclusive_scopes(self):
        for output, columns in (("matrix", 2), ("legacy", 1)):
            with self.subTest(output=output):
                p = self.solve("wcawe", output, "--wcawe-order", "3", "--wcawe-residual-diagnostics")
                self.assertEqual(p["affine_assembly"]["calls"], 1)
                self.assertEqual(p["frequency_assembly"]["calls"], 1)
                self.assertEqual(p["wcawe_taylor"]["calls"], columns)
                self.assertEqual(p["wcawe_corrected_rhs"]["calls"], 3 * columns)
                self.assertEqual(p["wcawe_recurrence_residual"]["calls"], 3 * columns)
                self.assertEqual(p["linear_residual"]["calls"], 3 * columns)
                self.assertEqual(p["wcawe_sample_residual"]["calls"], 3 * columns)
                self.assertEqual(p["wcawe_triangular_action"]["calls"], 4 * columns)
                self.assertLessEqual(p["wcawe_triangular_action"]["elapsed_s"],
                                     p["wcawe_corrected_rhs"]["elapsed_s"])
                self.assertGreater(p["wcawe_mgs_candidate_copy_bytes"], 0)

    def test_direct_reports_unused_wcawe_as_null(self):
        p = self.solve("direct", "matrix")
        self.assertEqual(p["frequency_assembly"]["calls"], 3)
        self.assertEqual(p["linear_residual"]["calls"], 6)
        self.assertIsNone(p["affine_assembly"])
        self.assertIsNone(p["wcawe_corrected_rhs"])
        self.assertIsNone(p["wcawe_mgs_candidate_copy_bytes"])

    def test_modal_and_conventional_assembly_are_distinct(self):
        p = self.solve("direct", "matrix", "--port-method", "tfe", "--tfe-formulation", "modal")
        self.assertEqual(p["modal_element_assembly"]["calls"], 1)
        self.assertEqual(p["modal_matrix"]["calls"], 3)
        self.assertIsNone(p["frequency_assembly"])


if __name__ == "__main__":
    solver = Path(sys.argv.pop(1)).resolve()
    unittest.main()
