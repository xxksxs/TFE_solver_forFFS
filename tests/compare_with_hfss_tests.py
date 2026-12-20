"""Linear HFSS export, column identity and sampled 3 dB band checks."""
import sys
from pathlib import Path
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
import compare_with_hfss as hfss


HEAD = '"Freq [GHz]","mag(S(1,1)) []","mag(S(2,1)) []"'


class HfssCsvTests(unittest.TestCase):
    def test_linear_exports_use_declared_units_and_channel_order(self):
        for unit, f in (("Hz", 9500000000), ("kHz", 9500000), ("MHz", 9500), ("GHz", 9.5)):
            with self.subTest(unit=unit):
                text = HEAD.replace("GHz", unit) + f"\n{f},0,1.1\n"
                self.assertEqual(hfss.hfss_samples(text.encode("utf-8-sig")), [(9.5, 0., 1.1)])
        # Archived Pillbox summary columns, reordered. Preserve the exact samples.
        data = b"S21_mag,Freq_GHz,S11_mag\n0.4,9.5,0.1\n0.6,9,0.2\n"
        self.assertEqual(hfss.hfss_samples(data), [(9., .2, .6), (9.5, .1, .4)])

    def test_db_phase_signed_real_unknown_units_or_duplicate_headers_are_ambiguous(self):
        for header in (HEAD.replace("mag", "dB"), HEAD.replace("mag", "re"),
                       HEAD.replace("mag", "ang_deg"), HEAD.replace("GHz", "mHz"),
                       HEAD.replace(" [GHz]", ""), HEAD.replace(" []", " [dB]"),
                       HEAD + ",S11_mag", HEAD + ',"Freq [GHz]"', HEAD + ',"mag(S(2,1)) []"'):
            with self.subTest(header=header), self.assertRaises(ValueError):
                # Even a positive dB value cannot be interpreted as a linear magnitude.
                row = "9,.1,.9" + (",1" if header.startswith(HEAD + ",") else "")
                hfss.hfss_samples((header + "\n" + row).encode())

    def test_invalid_samples_are_not_dropped_clipped_or_inferred(self):
        for data in ("", "9,.5", "9,.5,.5,3", "9,-.5,.5", "9,.5,inf", "9,.5,NaN", "9,,.5",
                     "0,.5,.5", "-1,.5,.5", "9,.5,.5\n9,.4,.4"):
            with self.subTest(data=data), self.assertRaises(ValueError):
                hfss.hfss_samples((HEAD + "\n" + data).encode())

    def test_reference_and_error_columns_cannot_be_overwritten(self):
        for labels in (["hfss"], ["A", "diff_dB_A"], ["diff_lin_B", "B"], ["X", "X"], [""]):
            with self.subTest(labels=labels), self.assertRaises(ValueError):
                hfss.validate_labels(labels, [])
        with self.assertRaises(ValueError):
            hfss.validate_labels(["Direct"], ["unpaired"])
        hfss.validate_labels(["Direct", "MGAWE"], ["MGAWE"])

    def test_band_does_not_bridge_a_notch_or_invent_a_crossing(self):
        f = [8, 9, 10, 11, 12]
        self.assertEqual(hfss.three_db_band(f, [.8, .9, 0, 1, .8]), (11, 11, 12, 2))
        self.assertEqual(hfss.three_db_band(f, [1, .1, .1, 1, .9]), (8, 8, 8, 2))
        self.assertEqual(hfss.three_db_band(f, [0, .8, 1, .8, .6]), (10, 9, 11, 1))
        self.assertEqual(hfss.three_db_band([9], [0]), (None, None, None, 0))


if __name__ == "__main__":
    unittest.main()
