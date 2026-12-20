"""Archive only complete, unambiguous declarations of published VTU fields."""
from pathlib import Path
import sys
import tempfile
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
from archive_run import archive
from compare_runs_tests import fixture
from s_matrix_io_smoke import put


class ArchiveFields(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        root = Path(tmp.name)
        self.run_dir = root / "run"
        self.case = root / "case"
        self.project = self.case / "project"
        self.project.mkdir(parents=True)
        (self.case / "results").mkdir()
        self.report = fixture(self.run_dir, grids=(1000, 1000.1))
        self.report["inputs"] = {"aedt_sha256": put(self.project, "a.aedt", "project"),
                                 "mesh_sha256": put(self.project, "m.ngmesh", "mesh")}
        put(self.run_dir, "run.log", "completed")
        self.compat = put(self.run_dir, "s_parameters.csv",
                          "freq_Hz,S11_real,S11_imag,S21_real,S21_imag\n1000,0,0,1,0\n1000.1,0,0,1,0\n")
        self.report["outputs"]["s_parameters_sha256"] = self.compat
        self.serial = 0

    def legacy(self):
        for key in ("s_output", "s_matrix_port_count"):
            del self.report[key]
        for file in ("s_matrix.csv", "s_matrix_ports.json"):
            (self.run_dir / file).unlink()
        for incident in ("incident_1", "incident_2"):
            name = incident + "/diagnostics.json"
            (self.run_dir / name).unlink()
            del self.report["sidecars_sha256"][name]
        self.report.update(schema=3, outputs={"s_parameters_sha256": self.compat})

    def publish(self):
        self.serial += 1
        put(self.run_dir, "run.json", self.report)
        return archive(self.run_dir, self.case, f"trial-{self.serial}",
                       self.project / "a.aedt", self.project / "m.ngmesh")

    def reject(self):
        before = set((self.case / "results").iterdir())
        with self.assertRaisesRegex(ValueError, "field"):
            self.publish()
        self.assertEqual(set((self.case / "results").iterdir()), before)

    def test_optional_lists_do_not_force_fields_on_old_or_scattering_only_runs(self):
        self.assertTrue((self.publish() / "SHA256SUMS.txt").is_file())
        self.legacy()
        del self.report["sidecars_sha256"]
        self.assertTrue((self.publish() / "s_parameters.csv").is_file())

    def test_last_field_requires_declared_legacy_file(self):
        name = "field_last.vtu"
        self.report["legacy_last_field"] = name
        self.reject()
        self.legacy()
        self.reject()
        put(self.run_dir, name, "")
        self.reject()
        put(self.run_dir, name, "<VTKFile/>")
        self.report["legacy_last_field"] = "../" + name
        self.reject()
        self.report["legacy_last_field"] = name
        self.assertTrue((self.publish() / name).is_file())

    def test_legacy_sub_hertz_fields_must_exist_and_be_nonempty(self):
        self.legacy()
        first, second = "field_1000Hz.vtu", "field_1000Hz_2.vtu"
        self.report["legacy_fields"] = [dict(freq_hz=1000, path=first), dict(freq_hz=1000.1, path=second)]
        put(self.run_dir, first, "<VTKFile/>")
        with self.subTest(case="missing"):
            self.reject()
        put(self.run_dir, second, "")
        with self.subTest(case="empty"):
            self.reject()
        digest = put(self.run_dir, second, "<VTKFile/>")
        self.assertIn(f"{digest}  {second}", (self.publish() / "SHA256SUMS.txt").read_text())

    def test_last_frequency_matrix_field_must_exist_and_be_nonempty(self):
        path = "fields/incident_2/field_1.vtu"
        self.report["matrix_fields"] = [dict(incident_channel=2, freq_hz=1000.1, path=path)]
        with self.subTest(case="missing"):
            self.reject()
        (self.run_dir / path).parent.mkdir(parents=True)
        put(self.run_dir, path, "")
        with self.subTest(case="empty"):
            self.reject()
        put(self.run_dir, path, "<VTKFile/>")
        self.assertEqual((self.publish() / path).read_bytes(), b"<VTKFile/>")

    def test_field_paths_cannot_alias_existing_outputs_or_leave_the_run(self):
        self.legacy()
        valid = "field_1000Hz.vtu"
        put(self.run_dir, valid, "<VTKFile/>")
        put(self.run_dir.parent, valid, "foreign field")
        put(self.run_dir, "field_1000Hz_2.vtu", "<VTKFile/>")
        for path in ("../" + valid, str(self.run_dir / valid), "./" + valid,
                     "nested/../" + valid, r"C:\field_1000Hz.vtu", r"..\field_1000Hz.vtu",
                     "s_parameters.csv", "", None):
            with self.subTest(path=path):
                self.report["legacy_fields"] = [dict(freq_hz=1000, path=path),
                                                dict(freq_hz=1000.1, path="field_1000Hz_2.vtu")]
                self.reject()

    def test_same_legacy_file_cannot_pretend_to_be_two_samples(self):
        self.legacy()
        path = "field_1000Hz.vtu"
        put(self.run_dir, path, "<VTKFile/>")
        self.report["legacy_fields"] = [dict(freq_hz=f, path=path) for f in (1000, 1000.1)]
        self.reject()

    def test_matrix_fields_must_identify_actual_incident_and_frequency(self):
        paths = ["fields/incident_2/field_1.vtu", "fields/incident_2/field_2.vtu"]
        (self.run_dir / paths[0]).parent.mkdir(parents=True)
        for path in paths:
            put(self.run_dir, path, "<VTKFile/>")
        first = dict(incident_channel=2, freq_hz=1000, path=paths[0])
        last = dict(incident_channel=2, freq_hz=1000.1, path=paths[1])
        self.report["matrix_fields"] = [first, last]
        self.assertTrue((self.publish() / paths[1]).is_file())
        for edit in (dict(path=paths[0]), dict(freq_hz=1000), dict(incident_channel=1),
                     dict(incident_channel=3), dict(path="./" + paths[1])):
            with self.subTest(edit=edit):
                self.report["matrix_fields"] = [first, {**last, **edit}]
                self.reject()

    def test_malformed_and_wrong_schema_declarations_are_not_ignored(self):
        for value in (None, {}, [None], [{}]):
            with self.subTest(value=value):
                self.report["matrix_fields"] = value
                self.reject()
        del self.report["matrix_fields"]
        self.report["legacy_fields"] = [dict(freq_hz=1000, path="field_1000Hz.vtu")]
        self.reject()


if __name__ == "__main__":
    unittest.main()
