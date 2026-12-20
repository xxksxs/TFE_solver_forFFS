"""Small tests of matrix order, result identity and reference permutation."""

import hashlib
import json
import math
import tempfile
import unittest
from pathlib import Path

from archive_run import archive
from compare_s_matrix import compare, read_touchstone
from run_output_identity import read_s_matrix


def put(directory, name, content):
    path = directory / name
    path.write_text(content if isinstance(content, str) else json.dumps(content), encoding="utf-8")
    return hashlib.sha256(path.read_bytes()).hexdigest()


def write_run(directory, count):
    directory.mkdir()
    ports = {"schema": 1, "normalization": "modal_power_wave", "reference_plane": "ngmesh_port_face",
             "incident_power_w": 1, "incident_phase_deg": 0, "channels": [
                 {"channel": index, "aedt_port_id": 10 * index, "face_id": 20 * index,
                  "mode_index": 1, "port_name": f"Port {index}", "cutoff_hz": 1}
                 for index in range(1, count + 1)]}
    matrix = "freq_Hz,receive_channel,incident_channel,S_real,S_imag\n" + "".join(
        f"1000,{receive},{incident},{receive}.{incident},0\n"
        for incident in range(1, count + 1) for receive in range(1, count + 1))
    report = {"schema": 4, "status": "ok", "s_output": "matrix", "s_matrix_port_count": count,
              "sweep_strategy": "direct", "sweep": [{"freq_hz": 1000}], "outputs": {
                  "s_matrix_sha256": put(directory, "s_matrix.csv", matrix),
                  "s_matrix_ports_sha256": put(directory, "s_matrix_ports.json", ports)}}
    put(directory, "run.json", report)
    return report, matrix


def write_vf_archive_fixture(root, probes):
    run = root / "result_VF_MATRIX"
    report, _ = write_run(run, 1)
    case = root / "case"
    project = case / "project"
    project.mkdir(parents=True)
    (case / "results").mkdir()
    aedt = project / "test.aedt"
    mesh = project / "test.ngmesh"
    report["inputs"] = {"aedt_sha256": put(project, aedt.name, "test"),
                        "mesh_sha256": put(project, mesh.name, "mesh")}
    report["sweep_strategy"] = "vf"
    diagnostics = {"algorithm": "vf", "reduced_solve_succeeded": True,
                   "fit_training_frequencies_hz": [900, 1100], "fit_validation_frequencies_hz": [1000]}
    if probes is not None:
        diagnostics.update(fit_sampling_mode="adaptive-probe", fit_probe_frequencies_hz=probes)
    report["outputs"]["vf_diagnostics_sha256"] = put(run, "diagnostics.json", diagnostics)
    for kind, frequencies in (("training", [900, 1100]), ("validation", [1000]), ("probe", probes)):
        if frequencies:
            data = "freq_Hz,receive_channel,incident_channel,S_real,S_imag\n" + "".join(
                f"{frequency},1,1,0.3,0.4\n" for frequency in frequencies)
            report["outputs"][f"fit_{kind}_matrix_sha256"] = put(run, f"fit_{kind}_matrix.csv", data)
    put(run, "run.json", report)
    put(run, "run.log", "test")
    put(run, "timing.json", {"status": "ok"})
    return run, case, aedt, mesh, report


class SMatrixIoTests(unittest.TestCase):
    def test_full_matrix_passivity_uses_combined_excitations(self):
        from compare_s_matrix import max_singular_value

        self.assertAlmostEqual(max_singular_value([0, 1j, 1, 0], 2), 1.0, places=10)
        self.assertAlmostEqual(max_singular_value([0.9, 0, 0.9j, 0], 2),
                               0.9 * math.sqrt(2), places=10)

    def test_matrix_amplitude_excess_is_not_single_column_or_power_excess(self):
        # Both unit incident columns have power 0.64, yet a coherent pair gives 1.28.
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            run = root / "result_DIRECT_MATRIX"
            report, matrix = write_run(run, 2)
            matrix = matrix.splitlines()[0] + "\n" + "".join(
                f"1000,{i},{j},{0.8 if i == 1 else 0},0\n" for j in (1, 2) for i in (1, 2))
            report["outputs"]["s_matrix_sha256"] = put(run, "s_matrix.csv", matrix)
            put(run, "run.json", report)
            reference = root / "coherent.s2p"
            put(root, reference.name, "!Data is not renormalized\n# Hz S RI\n! Modal data exported\n"
                "1000 0.8 0 0 0 0.8 0 0 0\n")
            summary = compare(run, reference, [1, 2], root / "comparison", False)
            self.assertAlmostEqual(summary["bp_fem_max_singular_value"] ** 2 - 1, 0.28, places=10)
            self.assertAlmostEqual(summary["bp_fem_passivity_excess"], math.sqrt(1.28) - 1, places=10)
            self.assertEqual(summary["worst_channel"]["max_absolute_magnitude_error"], 0)

    def test_touchstone_two_port_and_three_port_orders(self):
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            put(root, "two.s2p", "# GHz S RI R 50\n1 11 0 21 1 12 2 22 0\n")
            frequencies, two, meta = read_touchstone(root / "two.s2p")
            self.assertEqual(frequencies, [1e9])
            self.assertEqual(two, [[11, 21+1j, 12+2j, 22]])
            self.assertEqual(meta["header_reference_impedance_ohm"], 50)
            put(root, "three.s3p", "# MHz S MA\n1 11 0 12 0 13 0\n21 0 22 0 23 0\n31 0 32 0 33 0\n")
            frequencies, three, _ = read_touchstone(root / "three.s3p")
            self.assertEqual(frequencies, [1e6])
            self.assertEqual(three, [[11, 21, 31, 12, 22, 32, 13, 23, 33]])

    def test_reject_tampering_and_authenticated_incomplete_matrix(self):
        with tempfile.TemporaryDirectory() as temporary:
            run = Path(temporary) / "result_DIRECT_MATRIX"
            report, matrix = write_run(run, 3)
            _, _, matrices, _ = read_s_matrix(report, run)
            self.assertEqual(matrices[0], [1.1, 2.1, 3.1, 1.2, 2.2, 3.2, 1.3, 2.3, 3.3])
            damaged = matrix.replace("1000,3,2,3.2,0\n", "")
            digest = put(run, "s_matrix.csv", damaged)
            with self.assertRaisesRegex(ValueError, "SHA-256"):
                read_s_matrix(report, run)
            report["outputs"]["s_matrix_sha256"] = digest
            with self.assertRaisesRegex(ValueError, r"missing or misordered S\(3,2\)"):
                read_s_matrix(report, run)

    def test_explicit_nonidentity_hfss_port_map(self):
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            run = root / "result_DIRECT_MATRIX"
            write_run(run, 3)
            reference = root / "permuted.s3p"
            put(root, reference.name, "!Data is not renormalized\n# kHz S MA\n! Modal data exported\n"
                "1 3.3 0 3.1 0 3.2 0\n1.3 0 1.1 0 1.2 0\n2.3 0 2.1 0 2.2 0\n")
            summary = compare(run, reference, [3, 1, 2], root / "matched", False)
            self.assertEqual(summary["comparison_mode"], "modal_magnitude")
            self.assertEqual(summary["worst_channel"]["max_absolute_magnitude_error"], 0)
            wrong = compare(run, reference, [1, 2, 3], root / "wrong", False)
            self.assertGreater(wrong["worst_channel"]["max_absolute_magnitude_error"], 0)

    def test_terminal_and_unknown_headers_require_descriptive_mode(self):
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            run = root / "result_DIRECT_MATRIX"
            write_run(run, 1)
            for mode, marker in (("terminal", "! Terminal data exported\n"), ("unknown", "")):
                with self.subTest(mode=mode):
                    reference = root / f"{mode}.s1p"
                    put(root, reference.name, "!Data is not renormalized\n# kHz S RI\n" + marker + "1 1.1 0\n")
                    rejected = root / f"{mode}-rejected"
                    with self.assertRaisesRegex(ValueError, mode):
                        compare(run, reference, [1], rejected, False)
                    self.assertFalse(rejected.exists())
                    descriptive = root / f"{mode}-descriptive"
                    summary = compare(run, reference, [1], descriptive, True)
                    self.assertEqual(summary["comparison_mode"], "descriptive")
                    self.assertEqual(summary["hfss"]["data_type"], mode)
                    self.assertTrue(summary["reference_limitations"])
                    self.assertEqual(summary["worst_channel"]["max_absolute_magnitude_error"], 0)
                    self.assertEqual(json.loads((descriptive / "s_matrix_comparison.json").read_bytes()), summary)
                    self.assertIn("comparison_mode", (descriptive / "s_matrix_comparison.csv")
                                  .read_text(encoding="utf-8").splitlines()[0])

    def test_conflicting_touchstone_modal_and_terminal_markers_are_rejected(self):
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            reference = root / "conflicting.s1p"
            put(root, reference.name, "!Modal data exported\n# kHz S RI\n! Terminal data exported\n1 1.1 0\n")
            with self.assertRaisesRegex(ValueError, "Conflicting HFSS"):
                read_touchstone(reference)

    def test_fixed_reference_impedance_remains_descriptive_only(self):
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            run = root / "result_DIRECT_MATRIX"
            write_run(run, 1)
            reference = root / "fixed.s1p"
            put(root, reference.name, "# kHz S RI R 50\n! ModAl  data exported\n1 1.1 0\n")
            with self.assertRaisesRegex(ValueError, "fixed reference impedance"):
                compare(run, reference, [1], root / "rejected", False)
            summary = compare(run, reference, [1], root / "descriptive", True)
            self.assertEqual(summary["comparison_mode"], "descriptive")
            self.assertEqual(summary["hfss"]["data_type"], "modal")

    def test_archive_valid_one_port_and_reject_fake_s21(self):
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            run = root / "result_DIRECT_MATRIX"
            report, _ = write_run(run, 1)
            case = root / "case"
            project = case / "project"
            project.mkdir(parents=True)
            (case / "results").mkdir()
            report["inputs"] = {"aedt_sha256": put(project, "test.aedt", "test"),
                                "mesh_sha256": put(project, "test.ngmesh", "mesh")}
            put(run, "run.json", report)
            put(run, "run.log", "test")
            put(run, "timing.json", {"status": "ok"})
            put(run, "diagnostics.json", {"algorithm": "direct", "reduced_solve_succeeded": True})
            calibrated = "s_matrix_calibrated.csv"
            report["outputs"]["s_matrix_calibrated_sha256"] = put(run, calibrated, "verified bytes")
            put(run, "run.json", report)
            result = archive(run, case, "genuine", project / "test.aedt", project / "test.ngmesh")
            self.assertTrue((result / "SHA256SUMS.txt").is_file())
            self.assertEqual((result / calibrated).read_text(encoding="utf-8"), "verified bytes")
            put(run, calibrated, "replaced bytes")
            with self.assertRaisesRegex(ValueError, "calibrated S-matrix SHA-256"):
                archive(run, case, "tampered", project / "test.aedt", project / "test.ngmesh")
            put(run, calibrated, "verified bytes")
            put(run, "s_parameters.csv", "made-up S21")
            with self.assertRaisesRegex(ValueError, "One-port"):
                archive(run, case, "invalid", project / "test.aedt", project / "test.ngmesh")

    def test_archive_sidecars_must_match_the_run(self):
        with tempfile.TemporaryDirectory() as root:
            run, case, aedt, mesh, report = write_vf_archive_fixture(Path(root), [])
            files = ("timing.json", "diagnostics.json")
            hashes = {name: hashlib.sha256((run / name).read_bytes()).hexdigest() for name in files}
            report["sidecars_sha256"] = dict(hashes)
            put(run, "run.json", report)
            archive(run, case, "genuine", aedt, mesh)
            for i, name in enumerate(files):
                with self.subTest(file=name):
                    old = (run / name).read_bytes()
                    (run / name).write_bytes(old + b" ")
                    with self.assertRaisesRegex(ValueError, "SHA-256"):
                        archive(run, case, f"tampered{i}", aedt, mesh)
                    (run / name).write_bytes(old)
            for i, key in enumerate(["../timing.json", "incident_0/diagnostics.json", "incident_2/diagnostics.json"]):
                report["sidecars_sha256"] = {**hashes, key: hashes["timing.json"]}
                put(run, "run.json", report)
                with self.assertRaisesRegex(ValueError, "sidecar"):
                    archive(run, case, f"outside{i}", aedt, mesh)
            report["sidecars_sha256"] = {k: v for k, v in hashes.items() if k != files[-1]}
            put(run, "run.json", report)
            with self.assertRaisesRegex(ValueError, "sidecar"):
                archive(run, case, "incomplete", aedt, mesh)
            incident = run / "incident_1"
            incident.mkdir()
            digest = put(incident, "diagnostics.json", {"algorithm": "vf", "reduced_solve_succeeded": True})
            report["sidecars_sha256"] = {**hashes, "incident_1/diagnostics.json": digest}
            put(run, "run.json", report)
            with self.assertRaisesRegex(ValueError, "sidecar"):
                archive(run, case, "spurious", aedt, mesh)

    def test_vf_sample_bytes_must_also_match_diagnostics_and_port_grid(self):
        header = "freq_Hz,receive_channel,incident_channel,S_real,S_imag\n"
        for column in ("950,1,1,NaN,0", "950,2,1,1,0", "949,1,1,1,0", "950,1,1,1,0\n950,1,1,1,0"):
            with self.subTest(column=column), tempfile.TemporaryDirectory() as temporary:
                run, case, aedt, mesh, report = write_vf_archive_fixture(Path(temporary), [950])
                report["outputs"]["fit_probe_matrix_sha256"] = put(
                    run, "fit_probe_matrix.csv", header + column + "\n")
                put(run, "run.json", report)
                with self.assertRaisesRegex(ValueError, "fit_probe_matrix.csv"):
                    archive(run, case, "wrong_probe", aedt, mesh)

    def test_archive_attests_vf_probe_matrix_and_rejects_replacement(self):
        with tempfile.TemporaryDirectory() as temporary:
            run, case, aedt, mesh, report = write_vf_archive_fixture(Path(temporary), [950])
            probe = "fit_probe_matrix.csv"
            archived = archive(run, case, "genuine", aedt, mesh)
            expected = report["outputs"]["fit_probe_matrix_sha256"]
            self.assertIn(f"{expected}  {probe}", (archived / "SHA256SUMS.txt").read_text().splitlines())
            put(run, probe, (run / probe).read_text() + "\n")
            with self.assertRaisesRegex(ValueError, "VF probe matrix SHA-256"):
                archive(run, case, "tampered", aedt, mesh)
            self.assertFalse((case / "results" / "tampered").exists())
            (run / probe).unlink()
            with self.assertRaisesRegex(ValueError, "missing VF sample matrix"):
                archive(run, case, "missing", aedt, mesh)
            self.assertFalse((case / "results" / "missing").exists())

    def test_archive_vf_allows_absent_or_empty_probe_history(self):
        for probes in (None, []):
            with self.subTest(probes=probes), tempfile.TemporaryDirectory() as temporary:
                run, case, aedt, mesh, report = write_vf_archive_fixture(Path(temporary), probes)
                archived = archive(run, case, "no-probes", aedt, mesh)
                probe = "fit_probe_matrix.csv"
                self.assertFalse((archived / probe).exists())
                digest = put(run, probe, "unexpected")
                with self.assertRaisesRegex(ValueError, "VF samples present without"):
                    archive(run, case, "unexpected-file", aedt, mesh)
                (run / probe).unlink()
                report["outputs"]["fit_probe_matrix_sha256"] = digest
                put(run, "run.json", report)
                with self.assertRaisesRegex(ValueError, "VF samples present without"):
                    archive(run, case, "unexpected-digest", aedt, mesh)

    def test_archive_attests_vf_slope_and_model(self):
        with tempfile.TemporaryDirectory() as temporary:
            run, case, aedt, mesh, report = write_vf_archive_fixture(Path(temporary), [950])
            diagnostics = json.loads((run / "diagnostics.json").read_text())
            diagnostics["fit_slope_mode"] = "all"
            report["outputs"]["vf_diagnostics_sha256"] = put(run, "diagnostics.json", diagnostics)
            files = (
                ("vf_model.json", "vf_model_sha256", {"poles": []}),
                ("fit_slope_matrix.csv", "fit_slope_matrix_sha256", "950,1,1,0,0\n"),
                ("vf_slope_stats.csv", "vf_slope_stats_sha256", "950,available,0.001\n"),
            )
            for filename, key, contents in files:
                report["outputs"][key] = put(run, filename, contents)
            put(run, "run.json", report)
            archived = archive(run, case, "slope", aedt, mesh)
            for filename, _, _ in files:
                self.assertEqual((run / filename).read_bytes(), (archived / filename).read_bytes())
            put(run, "fit_slope_matrix.csv", "replaced")
            with self.assertRaisesRegex(ValueError, "VF experimental output SHA-256"):
                archive(run, case, "replaced", aedt, mesh)


if __name__ == "__main__":
    unittest.main()
