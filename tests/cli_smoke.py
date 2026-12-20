"""Exercise the actual application, including path, backend and publication contracts."""

import argparse
import hashlib
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

ROOT = Path(__file__).resolve().parents[1]
FIXTURE = ROOT / "tests" / "fixtures" / "rectangular-waveguide"
sys.path.insert(0, str(ROOT / "scripts"))
from run_output_identity import read_s_matrix  # noqa: E402


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


class CliSmoke(unittest.TestCase):
    def setUp(self):
        temporary = tempfile.TemporaryDirectory(prefix="bp-fem cli ")
        self.addCleanup(temporary.cleanup)
        self.work = Path(temporary.name).resolve() / "波导 Ω"
        self.work.mkdir()
        self.aedt = self.work / "单模.aedt"
        self.mesh = self.work / "网格.ngmesh"
        # Only this small text fixture is deliberately changed. Preserve the original bytes.
        self.aedt.write_bytes((FIXTURE / "waveguide.aedt").read_bytes().replace(b"NumModes=2", b"NumModes=1"))
        self.mesh.write_bytes((FIXTURE / "waveguide.ngmesh").read_bytes())
        self.out = self.work / "结果 01"

    def run_cli(self, *args, success=True, output="matrix", sweep="direct", points=3):
        before = set(self.out.glob("result_*"))
        cmd = [str(self.exe), "--aedt", str(self.aedt), "--mesh", str(self.mesh),
               "--basis-order", "0", "--sweep", sweep, *(["--s-output", output] if output else []),
               "--no-write-all-fields", "--sweep-points", str(points), "--out", str(self.out), *args]
        result = subprocess.run(cmd, cwd=self.work, env={**os.environ, "MKL_NUM_THREADS": "1",
                                "OMP_NUM_THREADS": "1"}, capture_output=True, timeout=90)
        console = (result.stdout + result.stderr).decode("utf-8", errors="replace")
        new = set(self.out.glob("result_*")) - before
        self.assertEqual(result.returncode, 0 if success else 1, console[-1600:])
        self.assertEqual(len(new), int(success))
        if not success:
            return console
        published = new.pop()
        report = json.loads((published / "run.json").read_text(encoding="utf-8"))
        self.assertEqual(Path(report["result_directory"]), published)
        self.assertEqual(Path(report["cwd"]), self.work)
        self.assertIn(str(self.aedt), report["cmdline"])
        self.assertEqual(report["inputs"]["aedt_sha256"], digest(self.aedt))
        self.assertEqual(report["inputs"]["mesh_sha256"], digest(self.mesh))
        for key in ("MKL_CBWR", "MKL_DOMAIN_NUM_THREADS", "OMP_THREAD_LIMIT"):
            self.assertEqual(report["threads"]["environment"].get(key), os.environ.get(key, ""), key)
        if output == "legacy":
            return published, report
        self.assertEqual(report["provenance"]["executable_sha256"], digest(self.exe))
        frequencies, ports, matrices, _ = read_s_matrix(report, published)
        self.assertEqual(frequencies, [9e9, 9.5e9, 10e9])
        self.assertEqual([c["face_id"] for c in ports["channels"]], [1, 2])
        for matrix in matrices:
            self.assertEqual(len(matrix), 4)
            self.assertLess(abs(matrix[1] - matrix[2]), 1e-7)
            for j in (0, 2):
                self.assertAlmostEqual(sum(abs(s)**2 for s in matrix[j:j+2]), 1.0, delta=1e-7)
        timing = json.loads((published / "timing.json").read_text(encoding="utf-8"))
        diag = json.loads((published / "diagnostics.json").read_bytes())
        powers = [sum(abs(value)**2 for value in col)
                  for m in matrices for col in (m[:2], m[2:])]
        self.assertAlmostEqual(diag["max_power_deviation"], max(abs(v - 1) for v in powers), delta=1e-14)
        self.assertAlmostEqual(diag["max_passivity_error"], max(0, max(powers) - 1), delta=1e-14)
        self.assertEqual(timing["preconditioner"], "jacobi")
        self.assertEqual(timing["effective_preconditioner"], "jacobi" if self.backend == "gmres" else "none")
        self.assertFalse(list(self.out.glob(".bpfem-pending-*")))
        self.assertEqual(report["argv"], cmd)
        self.assertEqual(report["threads"]["omp_num_threads_env"], "1")
        self.assertIn("BPFEM_USE_MUMPS=", report["build"])
        self.assertEqual(report["problem"], timing["problem"])
        problem = report["problem"]
        self.assertEqual((problem["mesh_points"], problem["active_tetrahedra"], problem["ports"]), (80, 216, 2))
        self.assertEqual((problem["geometric_edges"], problem["nedelec_dofs"]), (361, 361))
        self.assertEqual(problem["system_rows_min"], 361)
        self.assertEqual(problem["system_rows_max"], 361)
        self.assertGreater(problem["stored_upper_entries_max"], 361)
        self.assertEqual(problem["system_count"], 3)
        for name in ["timing.json", "diagnostics.json", "incident_1/diagnostics.json", "incident_2/diagnostics.json"]:
            self.assertEqual(report["sidecars_sha256"][name], digest(published / name))
        return published, matrices

    def test_port_metadata_must_be_utf8(self):
        original = self.aedt.read_bytes()
        def with_name(name):
            return original.replace(b"ID=1", b"Name='" + name + b"'\nID=1", 1)
        args = ["--linear-solver", self.backend, "--precon", "jacobi"]
        if self.backend == "gmres":
            args += ["--gmres-restart", "300"]
        self.aedt.write_bytes(with_name("端口 Ω 🎯".encode("utf-8")))
        folder, _ = self.run_cli(*args)
        table = json.loads((folder / "s_matrix_ports.json").read_bytes())
        self.assertEqual(table["channels"][0]["port_name"], "端口 Ω 🎯")
        invalid = with_name(b"\xb6\xcb\xbf\xda")
        self.aedt.write_bytes(invalid)
        console = self.run_cli(*args, success=False)
        self.assertIn("UTF-8", console)
        self.assertIn("port ID 1", console)
        self.assertEqual(self.aedt.read_bytes(), invalid)

    def test_complete_matrix_and_clean_republication(self):
        args = ["--linear-solver", self.backend, "--precon", "jacobi"]
        if self.backend == "gmres":
            args += ["--gmres-restart", "300"]
        first, reference = self.run_cli(*args)
        files = {p: digest(p) for p in first.iterdir() if p.is_file()}
        second, current = self.run_cli(*args)
        self.assertNotEqual(first, second)
        self.assertEqual(files, {p: digest(p) for p in first.iterdir() if p.is_file()})
        for a, b in zip(reference, current):
            self.assertLess(max(abs(x - y) for x, y in zip(a, b)), 1e-9)

    def test_invalid_options_do_not_publish(self):
        for name, value in [("--max-iterations", "0"), ("--tolerance", "-1")]:
            with self.subTest(option=name):
                self.assertIn(name, self.run_cli(name, value, success=False))

    def test_empty_port_must_not_publish_a_zero_solution(self):
        data = self.mesh.read_bytes()
        # Keep only the first triangle on port 1. At order 0 its three
        # perimeter edges are constrained, so there is no free port trace.
        offset = data.index(b"seid 2 ")
        self.mesh.write_bytes(data[:offset] + b"facet_id 4 face_ids 4\n" +
                              data[offset:].replace(b" facet_id 1 vert_ids", b" facet_id 4 vert_ids"))
        for output in (None, "legacy", "matrix"):
            with self.subTest(output=output):
                message = self.run_cli("--linear-solver", self.backend, success=False, output=output)
                self.assertIn("port AEDT ID 1 has no mode coupling", message)

    def test_pec_removes_the_last_free_mode_dof(self):
        data = self.mesh.read_bytes()
        offset = data.index(b"seid 3 ")
        # The two triangles of face 1 share edge (1,26). Face 5 is the
        # common interior face of tetrahedra 1 and 3 and constrains this edge.
        self.mesh.write_bytes(data[:offset] + b"facet_id 5 face_ids 5\nseid 999 facet_id 5 vert_ids 1 26 27\n"
                              + b"facet_id 4 face_ids 4\n"
                              + data[offset:].replace(b" facet_id 1 vert_ids", b" facet_id 4 vert_ids"))
        # Place the band above both modal cutoffs to isolate the PEC effect.
        guide = self.aedt.read_bytes().replace(b"9.5GHz", b"95GHz").replace(b"9GHz", b"90GHz").replace(b"10GHz", b"100GHz")
        self.aedt.write_bytes(guide + b"\n$begin '5'\nID=5\nBoundType='Perfect E'\nFaces(5)\n$end '5'\n")
        for output in ("legacy", "matrix"):
            with self.subTest(output=output):
                message = self.run_cli("--linear-solver", self.backend, success=False, output=output)
                self.assertIn("port AEDT ID 1", message)
                self.assertIn("fully constrained by PEC", message)

    def test_sub_hertz_fields_have_distinct_files(self):
        self.aedt.write_bytes(self.aedt.read_bytes().replace(b"RangeEnd='10GHz'", b"RangeEnd='9.0000000004GHz'"))
        args = ["--linear-solver", self.backend, "--write-all-fields"]
        if self.backend == "gmres":
            args += ["--gmres-restart", "300", "--precon", "jacobi"]
        output, report = self.run_cli(*args, output="legacy")
        self.assertEqual(len(list(output.glob("field_*Hz*.vtu"))), 3)
        self.assertTrue((output / "field_9000000000Hz.vtu").is_file())
        self.assertEqual(report["legacy_last_field"], "field_last.vtu")
        self.assertGreater((output / report["legacy_last_field"]).stat().st_size, 0)
        self.assertEqual([s["freq_hz"] for s in report["sweep"]], [s["freq_hz"] for s in report["legacy_fields"]])
        self.assertEqual(len({s["path"] for s in report["legacy_fields"]}), 3)
        for item in report["legacy_fields"]:
            self.assertTrue((output / item["path"]).is_file())

    def test_awe_cannot_extrapolate_an_inactive_incident_port(self):
        # The numerical TE10 cutoff is near 7.485 GHz. A zero drive at
        # expansion cannot predict transmission on the propagating branch.
        args = ["--linear-solver", self.backend, "--port-method", "numerical"]
        single = self.aedt.read_bytes()
        for external in (False, True):
            with self.subTest(external_expansion=external):
                if external:
                    self.aedt.write_bytes(single)
                    extra = ["--awe-expansion", "7450000000"]
                else:
                    self.aedt.write_bytes(single.replace(b"9GHz", b"7.3GHz")
                                          .replace(b"10GHz", b"7.6GHz")
                                          .replace(b"9.5GHz", b"7.45GHz"))
                    extra = []
                message = self.run_cli(*args, *extra, success=False, output="legacy", sweep="awe", points=5)
                self.assertIn("AWE", message)
                self.assertIn("cutoff", message)
                self.assertIn("7450000000", message)

    def test_failure_preserves_completed_factorization_work(self):
        if self.backend == "gmres":
            self.skipTest("No global factorization counters for GMRES")
        # Force a true-residual failure *after* the numerical factorization.
        output = self.run_cli("--linear-solver", self.backend, "--tolerance", "1e-30", success=False)
        self.assertIn("residual", output)
        failure = json.loads(next(self.out.rglob("run.json")).read_bytes())
        self.assertEqual(failure["status"], "fatal")
        self.assertGreaterEqual(failure["numeric_factorization_count"], 1)
        self.assertGreaterEqual(failure["factorized_rhs_solve_count"], 1)
        self.assertGreaterEqual(failure["factorized_solve_call_count"], 1)
        timing = json.loads(next(self.out.rglob("timing.json")).read_bytes())
        for name in ("status", "numeric_factorization_count",
                     "factorized_rhs_solve_count", "factorized_solve_call_count"):
            self.assertEqual(timing[name], failure[name])
        # The legacy path records the failed linear solve before extracting S.
        # A numeric 0 dB would assert a physical unit-amplitude measurement.
        self.run_cli("--linear-solver", self.backend, "--tolerance", "1e-30",
                     output="legacy", success=False)
        reports = [json.loads(p.read_bytes()) for p in self.out.rglob("run.json")]
        legacy, = [r for r in reports if r["schema"] == 3]
        self.assertEqual(legacy["status"], "fatal")
        self.assertEqual(len(legacy["sweep"]), 1)
        point = legacy["sweep"][0]
        self.assertEqual(point["linear_solve_status"], "residual_too_large")
        self.assertGreater(point["residual"], 1e-30)
        self.assertIsNone(point["s11_db"])
        self.assertIsNone(point["s21_db"])

    def test_missing_input_leaves_failure_evidence(self):
        self.mesh.unlink()
        self.run_cli(success=False)
        self.assertTrue(list(self.out.rglob("run.log")))
        self.assertTrue(list(self.out.rglob("run.crash.log")))
        failure = json.loads(next(self.out.rglob("run.json")).read_text(encoding="utf-8"))
        self.assertEqual(failure["status"], "fatal")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("exe", type=Path)
    parser.add_argument("--backend", choices=("direct", "mumps", "gmres"), required=True)
    options = parser.parse_args()
    CliSmoke.exe = options.exe.resolve(strict=True)
    CliSmoke.backend = options.backend
    unittest.main(argv=[sys.argv[0]], verbosity=2)
