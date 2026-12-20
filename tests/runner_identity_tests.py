"""Exercise the identities used for native matrix and exp46 benchmark results."""
from contextlib import redirect_stdout
import io
import json
from pathlib import Path
import sys
from types import SimpleNamespace
import tempfile
import unittest
from unittest.mock import patch

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
from compare_runs_tests import fixture
from s_matrix_io_smoke import put
import run_native_matrix as native
import verify_modal_tfe as modal


THREADS = dict(mkl_max_threads=4, mkl_pardiso_max_threads=4, omp_num_threads_env="4")


def read(path):
    return json.loads(path.read_bytes())


class NativeMatrixIdentity(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.args = SimpleNamespace(method="ALPS", points=2, out=Path(tmp.name))
        self.hashes = dict(exe="e"*64, aedt="a"*64, mesh="1"*64, input_pairing="2"*64)
        self.folder = p = self.args.out / "result_ALPS_MATRIX"
        self.report = r = fixture(p)
        stats = dict(linear_solver_backend="PARDISO", numeric_factorization_count=1,
                     factorized_rhs_solve_count=24)
        r.update(sweep_strategy="alps", threads=THREADS, provenance=dict(executable_sha256="e"*64),
                 input_pairing=dict(status="matched_manifest", manifest_sha256="2"*64,
                                    start_hz=1000, end_hz=2000), **stats)
        r["options"].update(sweepPoints="2", writeAllFields="false", sweepStrategy="alps",
                            linearSolver="direct", wavePortExtraModes="0", portMethod="tfe",
                            tfeFormulation="modal", tfeModesPerPort="1", pardisoMode="incore",
                            alpsOrder="12", alpsModel="block", alpsAdaptive="false")
        ports = read(p / "s_matrix_ports.json")
        for channel in ports["channels"]:
            channel["port_type"] = "wave"
        r["outputs"]["s_matrix_ports_sha256"] = put(p, "s_matrix_ports.json", ports)
        r["outputs"]["s_parameters_sha256"] = put(p, "s_parameters.csv",
            "freq_Hz,S11_real,S11_imag,S21_real,S21_imag\n1000,0,0,1,0\n2000,0,0,1,0\n")
        r["sidecars_sha256"] = {
            "timing.json": put(p, "timing.json", dict(status="ok", algorithm="alps",
                frequency_points=2, linear_solver="direct", peak_memory_mb=64, **stats)),
            "diagnostics.json": put(p, "diagnostics.json", dict(algorithm="alps",
                model="symmetric_block_lanczos_full_projection", requested_order=12,
                reduced_solve_succeeded=True, expansion_frequencies_hz=[1500], rom_dimension=24))}
        for incident in ("incident_1", "incident_2"):
            r["sidecars_sha256"][incident + "/diagnostics.json"] = put(
                p / incident, "diagnostics.json", dict(algorithm="alps", reduced_solve_succeeded=True))
        put(p, "run.json", r)

    def verify(self):
        return native.verify(self.args, self.hashes)

    def test_bound_and_historical_matrix(self):
        self.assertEqual(self.verify()["complex_samples"], 8)
        del self.report["sidecars_sha256"]
        put(self.folder, "run.json", self.report)
        self.assertEqual(self.verify()["rhs"], 24)

    def test_replaced_timing_or_diagnostics(self):
        for name, key in (("timing.json", "peak_memory_mb"), ("diagnostics.json", "rom_dimension")):
            with self.subTest(name=name):
                original = read(self.folder / name)
                put(self.folder, name, {**original, key: 1})
                try:
                    with self.assertRaisesRegex(ValueError, "SHA-256"):
                        self.verify()
                finally:
                    put(self.folder, name, original)

    def test_self_consistent_csv_digest_but_wrong_first_column(self):
        self.report["outputs"]["s_parameters_sha256"] = put(self.folder, "s_parameters.csv",
            "freq_Hz,S11_real,S11_imag,S21_real,S21_imag\n1000,0,0,-1,0\n2000,0,0,1,0\n")
        put(self.folder, "run.json", self.report)
        with self.assertRaisesRegex(ValueError, "first S-matrix column"):
            self.verify()

    def test_fixed_order_rejects_adaptive_alps_even_if_all_steps_used(self):
        self.report["options"]["alpsEigenAdaptive"] = "true"
        put(self.folder, "run.json", self.report)
        with self.assertRaises(ValueError):
            self.verify()

    def test_mismatched_dynamic_thread_settings(self):
        self.report["threads"] = {**THREADS, "environment": dict(MKL_NUM_THREADS="4",
            MKL_DYNAMIC="TRUE", OMP_DYNAMIC="FALSE")}
        put(self.folder, "run.json", self.report)
        with self.assertRaises(ValueError):
            self.verify()

    def test_unpublished_or_unbound_modern_report(self):
        put(self.folder, "run.json.pending", "")
        with self.assertRaisesRegex(ValueError, "unfinished"):
            self.verify()
        (self.folder/"run.json.pending").unlink()
        self.report.update(argv=["solver"], problem={})
        del self.report["sidecars_sha256"]
        put(self.folder, "run.json", self.report)
        with self.assertRaisesRegex(ValueError, "SHA-256"):
            self.verify()


class ModalTfeIdentity(unittest.TestCase):
    """Only the external numerical solve is replaced by a small two-port publication."""

    grid = list(range(9_000_000_000, 11_000_000_001, 100_000_000))

    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        base = Path(tmp.name)
        self.args = SimpleNamespace(method="direct", inputs=base/"inputs", out=base/"out",
                                    solver=base/"solver")
        self.exe_hash = put(base, "solver", "test solver")
        self.case = self.args.inputs/"Ridge"
        self.out = self.args.out/"Ridge"
        src = self.case/"Full_inputs"
        src.mkdir(parents=True)
        self.inputs = dict(aedt_sha256=put(src, "ridge.aedt", "test aedt"),
                           mesh_sha256=put(src, "current.ngmesh", "test mesh"))
        self.pairing = dict(status="matched_manifest", manifest_sha256=put(src, "pairing.txt", "pair"),
                            start_hz=self.grid[0], end_hz=self.grid[-1], setup="Adaptive", sweep="Full")
        self.reference = self.case/"rep1/mgawe/result_MGAWE"
        self.reference.mkdir(parents=True)
        put(self.reference, "run.json", dict(status="ok", sweep_strategy="mgawe", inputs=self.inputs,
            input_pairing=self.pairing, sweep=[dict(freq_hz=f) for f in self.grid]))
        self.hfss = self.case/"Full.s2p"
        self.header = ("! Modal data exported via HFSS ReportSetup Adaptive : Full\n"
                       "! Data is not renormalized\n! Port[1] = 1\n! Port[2] = 2\n# Hz S RI\n")
        self.rows = [f"{f} 0 0 0 1 0 1 0 0\n" for f in self.grid]
        put(self.case, "Full.s2p", self.header + "".join(self.rows))

    def publish(self, cmd, **kwargs):
        method = cmd[cmd.index("--sweep") + 1]
        folder = Path(cmd[cmd.index("--out") + 1]) / ("result_" + method.upper())
        folder.mkdir()
        full = method == "mgawe"
        freqs = self.grid if full else self.grid[::5]
        options = dict(basisOrder="0", portMethod="tfe", tfeFormulation="modal", tfeModesPerPort="1",
                       wavePortExtraModes="0", sweepPoints=str(len(freqs)), sweepStrategy=method,
                       linearSolver="direct", pardisoMode="incore", writeAllFields="false", tolerance="1e-7")
        diag = dict(algorithm=method, reduced_solve_succeeded=True, model="tfe_modal_6_139",
                    expansion_frequencies_hz=[], requested_order=0, local_orders=[], rom_dimension=12,
                    residual_samples=[dict(frequency_hz=f, true_relative_residual=1e-12, zero_rhs=False)
                                      for f in freqs])
        if full:
            options.update(mgaweModel="paper", mgaweOrder="12", mgawePointCount="3", mgaweAdaptive="false",
                           mgaweMatrixDegree="8", mgaweRhsDegree="8", reportedTrueResidualTolerance="0.001")
            diag.update(model="tfe_modal_6_139_chebyshev_lobatto_residual_hermitian",
                        requested_order=12, local_orders=[12]*3, expansion_frequencies_hz=self.grid[::10],
                        true_residual_acceptance="met", true_residual_tolerance=0.001)
        stats = dict(status="ok", numeric_factorization_count=3 if full else 5,
                     factorized_rhs_solve_count=36 if full else 5, linear_solver_backend="PARDISO",
                     total_elapsed_s=2, peak_memory_mb=32)
        timing = dict(algorithm=method, linear_solver="direct", frequency_points=len(freqs), **stats)
        csv = "freq_Hz,S11_real,S11_imag,S21_real,S21_imag\n" + "".join(
            f"{f},0,0,0,{'-1' if full else '1'}\n" for f in freqs)
        report = dict(schema=3, sweep_strategy=method, options=options, threads=THREADS,
            inputs=self.inputs, input_pairing=self.pairing, provenance=dict(executable_sha256=self.exe_hash),
            sweep=[dict(freq_hz=f, linear_solve_status="converged", residual=1e-12) for f in freqs],
            outputs=dict(s_parameters_sha256=put(folder, "s_parameters.csv", csv)),
            sidecars_sha256={"diagnostics.json": put(folder, "diagnostics.json", diag),
                             "timing.json": put(folder, "timing.json", timing)}, **stats)
        put(folder, "run.json", report)
        if getattr(self, "post_publish", None):
            self.post_publish(folder, report, diag)

    def execute(self, method="direct"):
        self.args.method = method
        with patch.object(modal.subprocess, "run", side_effect=self.publish), redirect_stdout(io.StringIO()):
            modal.run(self.args, "Ridge")
        return read(self.out/method/"check.json")

    def test_magnitude_reference_does_not_hide_complex_difference(self):
        self.assertEqual(self.execute()["points"], 5)
        check = self.execute("mgawe")
        self.assertEqual(check["S21"]["max_abs_magnitude"], 0)
        self.assertEqual(check["direct_max_complex"], 2)

    def test_invalid_hfss_rows_even_outside_direct_spots(self):
        for name, rows in (("duplicate", self.rows[:2] + self.rows[1:]),
                           ("missing", self.rows[:1] + self.rows[2:]),
                           ("shift", [self.rows[0].replace("9000000000", "9000000000.1"), *self.rows[1:]]),
                           ("incomplete", [self.rows[0][:-4] + "\n", *self.rows[1:]]),
                           ("nonfinite", [self.rows[0].replace("0 1", "NaN 1"), *self.rows[1:]])):
            with self.subTest(name=name):
                self.args.out = self.args.inputs.parent/name
                self.out = self.args.out/"Ridge"
                put(self.case, "Full.s2p", self.header + "".join(rows))
                with self.assertRaises(ValueError):
                    self.execute()

    def test_hfss_port_order_and_reference_are_required(self):
        put(self.case, "Full.s2p", self.header.replace("Port[1] = 1", "Port[1] = 2") + "".join(self.rows))
        with self.assertRaises(ValueError):
            self.execute()

    def test_changed_hfss_from_archived_manifest(self):
        put(self.args.inputs, "SHA256SUMS.sha256",
            f"{'0'*64}  Ridge/Full.s2p\n{native.sha(self.reference/'run.json')}  Ridge/rep1/mgawe/result_MGAWE/run.json\n")
        with self.assertRaises(ValueError):
            self.execute()

    def test_changed_pairing(self):
        put(self.case/"Full_inputs", "pairing.txt", "different orientation")
        with self.assertRaises(ValueError):
            self.execute()

    def test_mixed_direct_report_even_with_matching_csv_and_launch(self):
        self.execute()
        directory = self.out/"direct/result_DIRECT"
        report = read(directory/"run.json")
        report["inputs"]["mesh_sha256"] = "0"*64
        put(directory, "run.json", report)
        with self.assertRaises(ValueError):
            self.execute("mgawe")

    def test_replaced_direct_sidecar(self):
        self.execute()
        directory = self.out/"direct/result_DIRECT"
        diag = read(directory/"diagnostics.json")
        diag["rom_dimension"] = 99
        put(directory, "diagnostics.json", diag)
        with self.assertRaisesRegex(ValueError, "SHA-256"):
            self.execute("mgawe")

    def test_substituted_direct_csv_and_report_from_same_problem(self):
        self.execute()
        p = self.out/"direct/result_DIRECT"
        report = read(p/"run.json")
        csv = (p/"s_parameters.csv").read_text().replace(",0,0,0,1", ",0,0,0,-1")
        report["outputs"]["s_parameters_sha256"] = put(p, "s_parameters.csv", csv)
        put(p, "run.json", report)
        with self.assertRaises(ValueError):
            self.execute("mgawe")

    def test_incomplete_direct_or_foreign_options(self):
        for key, value in (("basisOrder", "1"), ("portMethod", "numerical"), ("sweepStrategy", "mgawe")):
            with self.subTest(key=key):
                self.args.out = self.args.inputs.parent/key
                self.out = self.args.out/"Ridge"
                def replace(folder, report, diag):
                    report["options"][key] = value
                    put(folder, "run.json", report)
                self.post_publish = replace
                with self.assertRaises(ValueError):
                    self.execute()

    def test_repeated_mgawe_residual_frequency(self):
        self.execute()

        def replace(folder, report, diag):
            diag["residual_samples"][1] = diag["residual_samples"][0]
            report["sidecars_sha256"]["diagnostics.json"] = put(folder, "diagnostics.json", diag)
            put(folder, "run.json", report)

        self.post_publish = replace
        with self.assertRaises(ValueError):
            self.execute("mgawe")

    def test_over_limit_mgawe_must_report_unmet(self):
        def over_limit(folder, report, diag):
            diag["residual_samples"][0]["true_relative_residual"] = 0.1
            diag["true_residual_acceptance"] = status
            report["sidecars_sha256"]["diagnostics.json"] = put(folder, "diagnostics.json", diag)
            put(folder, "run.json", report)

        for status in ("met", "unmet"):
            with self.subTest(status=status):
                self.args.out = self.args.inputs.parent/status
                self.out = self.args.out/"Ridge"
                self.post_publish = None
                self.execute()
                self.post_publish = over_limit
                if status == "met":
                    with self.assertRaises(ValueError):
                        self.execute("mgawe")
                else:
                    self.assertEqual(self.execute("mgawe")["true_max"], 0.1)

    def test_direct_tolerance_must_be_finite(self):
        def replace(folder, report, diag):
            report["options"]["tolerance"] = "nan"
            put(folder, "run.json", report)

        self.post_publish = replace
        with self.assertRaises(ValueError):
            self.execute()


if __name__ == "__main__":
    unittest.main()
