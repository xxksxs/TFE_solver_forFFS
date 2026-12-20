"""HFSS ReportSetup Touchstone headers, using a synthetic two-port run."""
from pathlib import Path
import sys
import tempfile
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
from compare_s_matrix import compare, read_touchstone
from s_matrix_io_smoke import put, write_run


REPORT = "! Modal data exported via HFSS ReportSetup Adaptive : FastBand"


class ReportSetupTests(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        self.run = self.root / "result_DIRECT_MATRIX"
        write_run(self.run, 2)

    def reference(self, marker, original=True, impedance=""):
        path = self.root / "sample.s2p"
        note = "! Data is not renormalized\n" if original else ""
        put(self.root, path.name, f"{marker}\n{note}! Port[1] = 1\n! Port[2] = 2\n"
            f"# Hz S RI{impedance}\n1000 1.1 0 2.1 0 1.2 0 2.2 0\n")
        return path

    def test_explicit_reportsetup_modal_export(self):
        for sweep in ("FastBand", "Full", "Band"):
            with self.subTest(sweep=sweep):
                ref = self.reference(REPORT.replace("FastBand", sweep))
                self.assertEqual(read_touchstone(ref)[2]["data_type"], "modal")
                result = compare(self.run, ref, [1, 2], self.root / sweep, False)
                self.assertEqual(result["comparison_mode"], "modal_magnitude")
                self.assertEqual(result["reference_limitations"], [])
                self.assertEqual(result["worst_channel"]["max_absolute_magnitude_error"], 0.0)

    def test_metadata_is_a_complete_declaration(self):
        for marker in ("", "! ReportSetup Modal Solution Data", "! Modal data exported via HFSS",
                       REPORT.split(" : ")[0], REPORT.replace("Adaptive", ""),
                       REPORT.replace("FastBand", ""), REPORT.replace("FastBand", "..."),
                       REPORT.replace("Adaptive", "-"), REPORT + " (terminal conversion)",
                       REPORT.replace("HFSS", "other"), "! note: " + REPORT):
            with self.subTest(marker=marker):
                ref = self.reference(marker)
                self.assertEqual(read_touchstone(ref)[2]["data_type"], "unknown")
                with self.assertRaisesRegex(ValueError, "explicit modal marker"):
                    compare(self.run, ref, [1, 2], self.root / "rejected", False)

    def test_conflicting_markers_in_either_order(self):
        for marker in (REPORT + "\n! Terminal data exported",
                       "! Terminal data exported\n" + REPORT,
                       "! Modal data exported\n" + REPORT.replace("Modal", "Terminal")):
            with self.subTest(marker=marker):
                with self.assertRaisesRegex(ValueError, "Conflicting HFSS"):
                    read_touchstone(self.reference(marker))

    def test_independent_reference_checks(self):
        for marker, original, impedance, reason in (
            (REPORT.replace("Modal", "Terminal"), True, "", "data type is terminal"),
            (REPORT, False, "", "unrenormalized"),
            (REPORT, True, " R 50", "fixed reference impedance"),
        ):
            with self.subTest(reason=reason):
                ref = self.reference(marker, original, impedance)
                with self.assertRaisesRegex(ValueError, reason):
                    compare(self.run, ref, [1, 2], self.root / "rejected", False)


if __name__ == "__main__":
    unittest.main()
