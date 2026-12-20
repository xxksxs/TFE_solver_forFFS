"""Check residual diagnostics one hertz above the computed TE10 cutoff."""
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

FIXTURE = Path(__file__).resolve().parents[1] / "tests" / "fixtures" / "rectangular-waveguide"


class NearCutoff(unittest.TestCase):
    def solve(self, name, low_hz, high_hz, method, modal):
        model = self.root / (name + ".aedt")
        # Only the small textual test project is edited, never a binary AEDT.
        model.write_bytes((FIXTURE / "waveguide.aedt").read_bytes()
                          .replace(b"NumModes=2", b"NumModes=1")
                          .replace(b"9GHz", f"{low_hz:.17g}Hz".encode("ascii"))
                          .replace(b"10GHz", f"{high_hz:.17g}Hz".encode("ascii"))
                          .replace(b"9.5GHz", f"{(low_hz+high_hz)/2:.17g}Hz".encode("ascii")))
        port = (["--port-method", "tfe", "--tfe-formulation", "modal", "--tfe-modes-per-port", "1"]
                if modal else ["--port-method", "numerical"])
        output = self.root / name
        command = [self.solver, "--aedt", model, "--mesh", FIXTURE / "waveguide.ngmesh",
                   "--no-write-all-fields", "--basis-order", "0", "--sweep-points", "9",
                   "--linear-solver", "direct", "--s-output", "matrix", "--out", output,
                   "--sweep", *method.split(), *port]
        run = subprocess.run(command, cwd=self.root, capture_output=True, timeout=60,
                             env={**os.environ, "MKL_NUM_THREADS": "1", "OMP_NUM_THREADS": "1"})
        self.assertEqual(run.returncode, 0, (run.stderr+run.stdout)[-1600:])
        result, = output.glob("result_*")
        return result

    def test_consistent_margin_across_fem_and_modal_tfe(self):
        with tempfile.TemporaryDirectory(prefix="bpfem-cutoff-") as work:
            self.root = Path(work)
            normal = self.solve("normal", 9e9, 10e9, "direct", False)
            ports = json.loads((normal / "s_matrix_ports.json").read_bytes())["channels"]
            fc = max(p["cutoff_hz"] for p in ports)
            self.assertTrue(7e9 < fc < 8e9)
            methods = ["direct",
                       "mgawe --mgawe-model paper --mgawe-points 3 --mgawe-order 12",
                       "wcawe --wcawe-order 16", "alps --alps-model block --alps-order 12"]
            for modal in (False, True):
                for method in methods:
                    name = ("modal_" if modal else "ordinary_") + method.split()[0]
                    with self.subTest(name=name):
                        if method != "direct":
                            method += " --report-true-residual 1e-3"
                        result = self.solve(name, fc+1., 9e9, method, modal)
                        for path in (result, result / "incident_1", result / "incident_2"):
                            report = json.loads((path / "diagnostics.json").read_bytes())
                            samples = report["residual_samples"]
                            self.assertEqual(len(samples), 9)
                            self.assertAlmostEqual(samples[0]["frequency_hz"] - fc, 1., delta=1.e-4)
                            self.assertEqual([s["near_cutoff"] for s in samples], [True] + [False]*8)
                            self.assertIsNotNone(samples[0]["true_relative_residual"])


if __name__ == "__main__":
    NearCutoff.solver = Path(sys.argv[1]).resolve(strict=True)
    unittest.main(argv=[sys.argv[0]])
