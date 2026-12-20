"""Analytic two-port and tamper tests for the run comparator. No solver needed."""
import json
import math
from pathlib import Path
import sys
import tempfile
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
from s_matrix_io_smoke import put, write_run
from compare_runs import compare, point_errors, physical_metrics, save_comparison


def fixture(folder, grids=(1000, 2000), value=1.0, *, fit=None):
    report, _ = write_run(folder, 2)
    report["sweep"] = [{"freq_hz": f} for f in grids]
    text = "freq_Hz,receive_channel,incident_channel,S_real,S_imag\n"
    for f in grids:
        for j in (1, 2):
            for i in (1, 2):
                text += f"{f},{i},{j},{value if i != j else 0},0\n"
    report["outputs"]["s_matrix_sha256"] = put(folder, "s_matrix.csv", text)
    report["outputs"]["s_parameters_sha256"] = put(folder, "s_parameters.csv",
        "freq_Hz,S11_real,S11_imag,S21_real,S21_imag\n" + "".join(f"{f},0,0,{value},0\n" for f in grids))
    report.update(inputs={"mesh_sha256": "1"*64, "aedt_sha256": "a"*64},
                  options={"basisOrder": "0", "portMethod": "numerical", "sweepStrategy": "direct"},
                  threads={"omp_num_threads_env": "1"}, linear_solver_backend="direct",
                  host="test", cpu="test", build="test / Release", os="test", runtime="native",
                  effective_preconditioner="none", solver_version="solver 2026",
                  provenance={"source_sha256": "b"*64, "executable_sha256": "e"*64})
    report["sidecars_sha256"] = {
        "timing.json": put(folder, "timing.json", {"status": "ok", "peak_memory_mb": 1024, "total_elapsed_s": 3,
                                                   "phases": [{"name": "Frequency-domain solve", "elapsed_s": 2}]}),
        "diagnostics.json": put(folder, "diagnostics.json", {"algorithm": "direct",
                                                              "reduced_solve_succeeded": True})}
    if fit is not None:
        report["sweep_strategy"] = report["options"]["sweepStrategy"] = "vf"
        d = {"algorithm": "vf", "reduced_solve_succeeded": True, "fit_training_frequencies_hz": list(grids),
             "fit_validation_frequencies_hz": [], "fit_probe_frequencies_hz": [], **fit}
        report["outputs"]["fit_training_matrix_sha256"] = put(folder, "fit_training_matrix.csv", text)
        if fit.get("fit_accuracy") in ("met", "unmet"):
            d["fit_validation_frequencies_hz"] = [1500]
            lines = text.splitlines()
            validation = [lines[0], *(line.replace("1000,", "1500,", 1) for line in lines[1:5])]
            report["outputs"]["fit_validation_matrix_sha256"] = put(
                folder, "fit_validation_matrix.csv", "\n".join(validation) + "\n")
        digest = put(folder, "diagnostics.json", d)
        report["outputs"]["vf_diagnostics_sha256"] = report["sidecars_sha256"]["diagnostics.json"] = digest
        put(folder, "run.json", report)
        return report
    for incident in ("incident_1", "incident_2"):
        (folder / incident).mkdir()
        report["sidecars_sha256"][incident + "/diagnostics.json"] = put(
            folder / incident, "diagnostics.json", dict(algorithm="direct", reduced_solve_succeeded=True))
    put(folder, "run.json", report)
    return report


class CompareRunsTests(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        self.a, self.b = self.root / "a", self.root / "b"
        fixture(self.a)
        self.report = fixture(self.b, value=0.5)

    def update(self):
        put(self.b, "run.json", self.report)

    def sidecar(self, name, **changes):
        data = json.loads((self.b / name).read_bytes())
        self.report["sidecars_sha256"][name] = put(self.b, name, {**data, **changes})
        self.update()

    def test_missing_declared_field_excludes_ratios_but_keeps_s(self):
        field = "fields/incident_2/field_1.vtu"
        self.report["matrix_fields"] = [dict(path=field, freq_hz=2000, incident_channel=2)]
        self.update()
        for content in (None, b"", b"<VTKFile/>"):
            if content is not None:
                (self.b / field).parent.mkdir(exist_ok=True, parents=True)
                (self.b / field).write_bytes(content)
            summary, rows = compare(self.b, self.b)
            self.assertTrue(rows)
            self.assertEqual(summary["overall"]["maxima"]["complex_abs"]["value"], 0.)
            if content:
                self.assertFalse(summary["timing_exclusions"])
            else:
                self.assertIsNone(summary["ratios"])
                self.assertIn("missing or empty", str(summary["timing_exclusions"]))

    def test_bound_timing_disagrees_with_report_or_expanded_options(self):
        # A correct digest cannot make contradictory phase records comparable.
        self.report["phases"] = [{"name": "Frequency-domain solve", "elapsed_s": 20}]
        self.update()
        with self.assertRaisesRegex(ValueError, "phases"):
            compare(self.a, self.b)
        del self.report["phases"]
        self.sidecar("timing.json", basis_order="1")
        with self.assertRaisesRegex(ValueError, "basis_order"):
            compare(self.a, self.b)

    def test_removing_modern_sidecar_table_is_not_historical(self):
        del self.report["sidecars_sha256"]
        self.report["argv"] = ["solver"]
        self.update()
        with self.assertRaisesRegex(ValueError, "sidecar"):
            compare(self.a, self.b)

    def test_historical_without_binding_retains_absolute_results_only(self):
        del self.report["sidecars_sha256"]
        self.update()
        summary, rows = compare(self.a, self.b)
        self.assertFalse(summary["candidate"]["sidecars_bound"])
        self.assertEqual(summary["candidate"]["frequency_domain_s"], 2)
        self.assertEqual(len(rows), 8)
        self.assertIsNone(summary["ratios"])
        self.assertTrue(any("SHA-256" in reason for reason in summary["timing_exclusions"]))

    def test_negative_or_boolean_timing_rejected_even_when_bound(self):
        for field, value in (("peak_memory_mb", -1), ("total_elapsed_s", True),
                             ("numeric_factorization_count", 0.5), ("numeric_factorization_count", -1)):
            with self.subTest(field=field, value=value):
                self.sidecar("timing.json", **{field: value})
                with self.assertRaisesRegex(ValueError, field):
                    compare(self.a, self.b)
                self.sidecar("timing.json", **{field: 1})
        self.sidecar("timing.json", phases=[{"name": "Frequency-domain solve", "elapsed_s": -1}])
        with self.assertRaisesRegex(ValueError, "elapsed_s"):
            compare(self.a, self.b)

    def test_failed_linear_solve_not_accepted_as_success(self):
        self.report["sweep"][0].update(linear_solve_status="iteration-limit", residual=1.0)
        self.update()
        with self.assertRaisesRegex(ValueError, "1000"):
            compare(self.a, self.b)

    def test_missing_incident_and_digest_together_are_not_a_successful_matrix(self):
        self.report["sidecars_sha256"].pop("incident_1/diagnostics.json")
        (self.b / "incident_1/diagnostics.json").unlink()
        self.update()
        with self.assertRaisesRegex(ValueError, "sidecar"):
            compare(self.a, self.b)

    def test_bound_incident_without_solve_status(self):
        self.report["sidecars_sha256"]["incident_2/diagnostics.json"] = put(
            self.b / "incident_2", "diagnostics.json", dict(algorithm="direct"))
        self.update()
        with self.assertRaisesRegex(ValueError, "incident_2"):
            compare(self.a, self.b)

    def test_wcawe_requires_condition_reports_for_every_incident(self):
        self.report["sweep_strategy"] = self.report["options"]["sweepStrategy"] = "wcawe"
        for path in ("diagnostics.json", "incident_1/diagnostics.json", "incident_2/diagnostics.json"):
            self.sidecar(path, algorithm="wcawe")
        self.update()
        with self.assertRaisesRegex(ValueError, "sidecar"):
            compare(self.a, self.b)

    def test_bound_failed_incident_is_not_a_successful_matrix(self):
        directory = self.b / "incident_2"
        self.report["sidecars_sha256"]["incident_2/diagnostics.json"] = put(
            directory, "diagnostics.json", dict(algorithm="direct", reduced_solve_succeeded=False))
        self.update()
        with self.assertRaisesRegex(ValueError, "incident_2"):
            compare(self.a, self.b)

    def test_renaming_matrix_schema_does_not_turn_it_into_a_legacy_solve(self):
        self.report["schema"] = 3
        self.update()
        with self.assertRaisesRegex(ValueError, "schema-3"):
            compare(self.a, self.b, first_column=True)

    def test_nan_in_compatibility_csv_invalidates_the_publication(self):
        data = (self.b / "s_parameters.csv").read_text().replace(",0.5,0", ",NaN,0")
        self.report["outputs"]["s_parameters_sha256"] = put(self.b, "s_parameters.csv", data)
        self.update()
        with self.assertRaisesRegex(ValueError, "non-finite"):
            compare(self.a, self.b)

    def test_contradictory_algorithm_or_grid_request_rejected(self):
        for key, value in (("sweepStrategy", "alps"), ("sweepPoints", "3")):
            with self.subTest(key=key):
                self.report["options"][key] = value
                self.update()
                with self.assertRaisesRegex(ValueError, key):
                    compare(self.a, self.b)
                del self.report["options"][key]

    def test_phase_branch_cut_and_null_policy(self):
        def unit(d):
            return complex(math.cos(math.radians(d)), math.sin(math.radians(d)))
        errors = point_errors(unit(179), unit(-179), 1e-6)
        self.assertAlmostEqual(errors["phase_abs_deg"], 2.0)
        tiny = point_errors(1e-8, 1.0, 1e-6)
        self.assertTrue(tiny["near_zero_reference"])
        self.assertAlmostEqual(tiny["magnitude_rel_percent"], 9999999900.0, delta=1e-4)
        self.assertIsNone(tiny["phase_abs_deg"])
        zero = point_errors(0j, 1.0, 1e-6)
        self.assertEqual(zero["complex_abs"], 1.)
        for key in ("complex_rel_percent", "magnitude_rel_percent", "db_abs", "phase_abs_deg"):
            self.assertIsNone(zero[key])

    def test_combined_passivity_and_reciprocity(self):
        lossless = physical_metrics([0., 1j, 1j, 0.], 2)
        self.assertAlmostEqual(lossless["sigma_max"], 1.)
        self.assertEqual(lossless["power_defect_max"], 0.)
        self.assertEqual(lossless["reciprocity_max"], 0.)
        coherent = physical_metrics([.9, 0., .9j, 0.], 2)
        self.assertAlmostEqual(coherent["sigma_max"], .9*math.sqrt(2))
        self.assertAlmostEqual(coherent["reciprocity_max"], .9)
        self.assertAlmostEqual(coherent["unitarity_defect_max"], .81)

    def test_analytic_matrix_and_no_overwrite(self):
        summary, rows = compare(self.a, self.b)
        self.assertEqual(len(rows), 8)
        self.assertEqual(summary["overall"]["complex_rel_l2"], .5)
        self.assertEqual(summary["overall"]["zero_reference_count"], 4)
        self.assertTrue(summary["same_output_scope"])
        self.assertIsNone(summary["channels"][0]["complex_rel_l2"])
        self.assertEqual(summary["candidate"]["peak_working_set_gb"], 1.073741824)
        self.assertEqual(summary["candidate"]["frequency_domain_s"], 2)
        self.assertEqual(summary["ratios"]["frequency_domain_s"], 1.)
        peak = summary["overall"]["maxima"]["magnitude_abs"]
        self.assertEqual([peak[k] for k in ("value", "frequency_hz", "receive", "incident")], [.5, 1000, 2, 1])
        dest = self.root / "out"
        save_comparison(dest, summary, rows)
        self.assertEqual(json.loads((dest / "summary.json").read_bytes()), summary)
        with self.assertRaises(FileExistsError):
            save_comparison(dest, summary, rows)

    def test_vf_error_and_timing_have_distinct_acceptance(self):
        cases = (("adaptive", "unmet", None, False),
                 ("fixed", "not_evaluated", None, False),
                 ("adaptive-probe", "met", "unmet", False),
                 ("adaptive-probe", "met", None, False),
                 ("adaptive-probe", "met", "met", True),
                 ("adaptive", "met", None, True))
        for i, (mode, accuracy, assessment, eligible) in enumerate(cases):
            with self.subTest(mode=mode, accuracy=accuracy, assessment=assessment):
                folder = self.root / f"vf{i}"
                fit = dict(fit_sampling_mode=mode, fit_accuracy=accuracy, fit_poles_converged=False)
                if assessment is not None:
                    fit.update(fit_assessment=assessment, fit_rank_satisfied=True,
                               fit_controls_satisfied=True, fit_coverage_satisfied=eligible)
                fixture(folder, fit=fit)
                result, rows = compare(folder, folder)
                self.assertEqual(len(rows), 8)
                self.assertEqual(result["overall"]["maxima"]["complex_abs"]["value"], 0)
                self.assertEqual(result["ratios"] is not None, eligible)
                self.assertEqual(result["candidate"]["fit_accuracy"], accuracy)
                self.assertFalse(result["candidate"]["fit_poles_converged"])
                if not eligible:
                    self.assertTrue(any("VF" in item for item in result["timing_exclusions"]))

    def test_vf_probe_assessment_cannot_override_a_failed_control(self):
        for key in ("fit_rank_satisfied", "fit_controls_satisfied", "fit_coverage_satisfied"):
            folder = self.root / key
            fit = dict(fit_sampling_mode="adaptive-probe", fit_accuracy="met", fit_assessment="met",
                       fit_rank_satisfied=True, fit_controls_satisfied=True, fit_coverage_satisfied=True)
            fit[key] = False
            fixture(folder, fit=fit)
            result, _ = compare(folder, folder)
            self.assertIsNone(result["ratios"])
            self.assertTrue(any("VF" in item for item in result["timing_exclusions"]))

    def test_unmet_residual_keeps_complex_errors_but_excludes_ratios(self):
        self.sidecar("diagnostics.json", true_residual_acceptance="unmet", true_residual_tolerance=.001,
                     maximum_sampled_true_relative_residual=.01, unmet_frequencies_hz=[2000])
        summary, rows = compare(self.a, self.b)
        self.assertEqual(len(rows), 8)
        self.assertIsNone(summary["ratios"])
        self.assertEqual(summary["candidate"].get("true_residual_acceptance"), "unmet")
        self.assertEqual(summary["candidate"].get("unmet_frequencies_hz"), [2000])
        self.assertTrue(any("unmet" in reason for reason in summary["timing_exclusions"]))

    def test_default_no_residual_threshold_is_not_a_failure(self):
        for status in ("not_evaluated", "diagnostic_only"):
            with self.subTest(status=status):
                self.sidecar("diagnostics.json", true_residual_acceptance=status)
                summary, _ = compare(self.a, self.b)
                self.assertEqual(summary["ratios"]["total_elapsed_s"], 1.)

    def test_met_claim_is_checked_against_actual_residuals(self):
        samples = [dict(frequency_hz=1000, zero_rhs=False, true_relative_residual=.001),
                   dict(frequency_hz=2000, zero_rhs=False, true_relative_residual=.0001)]
        self.sidecar("diagnostics.json", true_residual_acceptance="met", true_residual_tolerance=.001,
                     residual_samples=samples)
        self.assertEqual(compare(self.a, self.b)[0]["ratios"]["frequency_domain_s"], 1.)
        samples[0]["true_relative_residual"] = .01
        self.sidecar("diagnostics.json", residual_samples=samples)
        with self.assertRaisesRegex(ValueError, "residual"):
            compare(self.a, self.b)

    def test_repeated_residual_frequency_is_not_full_coverage(self):
        self.sidecar("diagnostics.json", true_residual_acceptance="met", true_residual_tolerance=.001,
                     residual_samples=[dict(frequency_hz=1000, zero_rhs=False, true_relative_residual=.0001)] * 2)
        with self.assertRaisesRegex(ValueError, "residual"):
            compare(self.a, self.b)

    def test_met_claim_cannot_substitute_a_looser_tolerance(self):
        self.report["options"]["reportedTrueResidualTolerance"] = "1e-4"
        self.sidecar("diagnostics.json", true_residual_acceptance="met", true_residual_tolerance=.001,
                     residual_samples=[dict(frequency_hz=f, zero_rhs=False, true_relative_residual=.0005)
                                       for f in (1000, 2000)])
        with self.assertRaisesRegex(ValueError, "tolerance"):
            compare(self.a, self.b)

    def test_equal_but_unspecified_thread_caps_do_not_enable_ratios(self):
        for p in (self.a, self.b):
            r = json.loads((p / "run.json").read_bytes())
            put(p, "run.json", dict(r, threads=dict(mkl_max_threads=None, omp_num_threads_env="")))
        self.assertIsNone(compare(self.a, self.b)[0]["ratios"])

    def test_extra_residual_work_is_visible_even_when_target_is_met(self):
        self.report["options"]["reportedTrueResidualTolerance"] = "1e-3"
        self.sidecar("diagnostics.json", true_residual_acceptance="met", true_residual_tolerance=.001,
                     residual_samples=[dict(frequency_hz=f, zero_rhs=False, true_relative_residual=.0005)
                                       for f in (1000, 2000)])
        summary, _ = compare(self.a, self.b)
        self.assertIsNone(summary["ratios"])
        self.assertTrue(any("diagnostic" in reason for reason in summary["timing_exclusions"]))

    def test_different_accuracy_budgets_keep_s_but_exclude_ratios(self):
        for key in ("tolerance", "maxIterations", "mumpsBlrTolerance", "alpsSTolerance"):
            with self.subTest(key=key):
                left = json.loads((self.a / "run.json").read_bytes())
                left["options"][key] = "40" if key == "maxIterations" else "1e-7"
                put(self.a, "run.json", left)
                self.report["options"] = {**left["options"], key: "10" if key == "maxIterations" else "1e-2"}
                self.update()
                summary, _ = compare(self.a, self.b)
                self.assertIsNone(summary["ratios"])
                self.assertIn(key, str(summary["timing_exclusions"]))
                self.assertEqual(summary["overall"]["complex_rel_l2"], .5)

    def test_different_build_is_numeric_only_unless_paired_explicitly(self):
        self.report["provenance"].update(executable_sha256="f"*64, source_sha256="c"*64)
        self.update()
        summary, _ = compare(self.a, self.b)
        self.assertIsNone(summary["ratios"])
        self.assertEqual(summary["overall"]["complex_rel_l2"], .5)
        paired = ("e"*64, "f"*64)
        summary, _ = compare(self.a, self.b, planned_executables=paired)
        self.assertEqual(summary["ratios"]["total_elapsed_s"], 1.)
        with self.assertRaisesRegex(ValueError, "executable"):
            compare(self.a, self.b, planned_executables=paired[::-1])

    def test_runtime_identity_or_actual_field_scope_difference_blocks_ratios(self):
        for field, value in (("linear_solver_backend", "MUMPS"), ("effective_preconditioner", "jacobi"),
                             ("solver_version", "solver 2025"), ("runtime", "MKL"),
                             ("matrix_fields", [{"freq_hz": 2000, "incident_channel": 1}])):
            with self.subTest(field=field):
                put(self.b, "run.json", dict(self.report, **{field: value}))
                summary, _ = compare(self.a, self.b)
                self.assertIsNone(summary["ratios"])
                self.assertTrue(any(field in reason for reason in summary["timing_exclusions"]))

    def test_missing_legacy_formulation_is_normalized_for_tfe_only(self):
        for p in (self.a, self.b):
            r = json.loads((p / "run.json").read_bytes())
            r["options"]["portMethod"] = "tfe"
            if p == self.a:
                del r["sidecars_sha256"]
            else:
                r["options"]["tfeFormulation"] = "legacy"
            put(p, "run.json", r)
        summary, _ = compare(self.a, self.b)
        self.assertEqual(summary["overall"]["complex_rel_l2"], .5)
        self.assertIsNone(summary["ratios"])
        r["options"]["tfeFormulation"] = "modal"
        put(self.b, "run.json", r)
        with self.assertRaisesRegex(ValueError, "tfeFormulation"):
            compare(self.a, self.b)

    def test_mismatched_inputs_and_forged_timings(self):
        self.report["inputs"]["mesh_sha256"] = "b"*64
        self.update()
        with self.assertRaisesRegex(ValueError, "mesh"):
            compare(self.a, self.b)
        self.report["inputs"]["mesh_sha256"] = "1"*64
        self.update()
        put(self.b, "timing.json", {"status":"ok", "peak_memory_mb":0})
        with self.assertRaisesRegex(ValueError, "SHA-256"):
            compare(self.a, self.b)

    def test_mismatched_polarity(self):
        ports = json.loads((self.b / "s_matrix_ports.json").read_bytes())
        ports["channels"][1]["polarity"] = "other"
        self.report["outputs"]["s_matrix_ports_sha256"] = put(self.b, "s_matrix_ports.json", ports)
        self.update()
        with self.assertRaisesRegex(ValueError, "polarity"):
            compare(self.a, self.b)

    def test_grid_subset_is_explicit_and_excludes_timing_ratios(self):
        case = self.root / "partial"
        fixture(case, grids=(1000,))
        with self.assertRaisesRegex(ValueError, "grid"):
            compare(self.a, case)
        summary, rows = compare(self.a, case, shared_only=True)
        self.assertFalse(summary["same_output_scope"])
        self.assertIsNone(summary["ratios"])
        self.assertEqual(len(rows), 4)
        self.assertEqual(summary["frequencies_hz"], [1000])

    def test_model_discretization_is_explicit(self):
        self.report["options"]["basisOrder"] = "1"
        self.update()
        with self.assertRaisesRegex(ValueError, "basisOrder"):
            compare(self.a, self.b)
        summary, _ = compare(self.a, self.b, allow_discretization=True)
        self.assertIsNone(summary["ratios"])
        self.assertIn("basisOrder", summary["configuration_differences"])

    def test_missing_both_first_column_and_digest_in_current_output(self):
        del self.report["outputs"]["s_parameters_sha256"]
        (self.b / "s_parameters.csv").unlink()
        self.update()
        with self.assertRaisesRegex(ValueError, "compatibility"):
            compare(self.a, self.b)

    def test_matched_manifest_cannot_describe_a_different_frequency_grid(self):
        pairing = dict(status="matched_manifest", manifest_sha256="c"*64, start_hz=1000, end_hz=3000)
        for p in (self.a, self.b):
            r = json.loads((p / "run.json").read_bytes())
            r["options"]["sweepPoints"] = "2"
            put(p, "run.json", dict(r, input_pairing=pairing))
        with self.assertRaisesRegex(ValueError, "grid"):
            compare(self.a, self.b)
        del r["options"]["sweepPoints"]
        put(self.b, "run.json", dict(r, input_pairing=pairing))
        with self.assertRaisesRegex(ValueError, "grid"):
            compare(self.b, self.b)

    def test_invalid_bound_port_reference_is_rejected_for_identical_inputs(self):
        ports = json.loads((self.b / "s_matrix_ports.json").read_bytes())
        ports["channels"][0].update(port_type="lumped", native_reference_ohm=-50, polarity="integration_line")
        self.report["outputs"]["s_matrix_ports_sha256"] = put(self.b, "s_matrix_ports.json", ports)
        self.update()
        with self.assertRaisesRegex(ValueError, "reference"):
            compare(self.b, self.b)

    def test_calibration_is_verified_but_native_waves_are_compared(self):
        data = (self.b / "s_matrix.csv").read_text().replace("0.5,0", "0.25,0")
        self.report["s_matrix_calibration"] = [dict(channel=i, shift_toward_device_m=0,
                                                    target_reference_ohm=50) for i in (1, 2)]
        key, name = "s_matrix_calibrated_sha256", "s_matrix_calibrated.csv"
        self.report["outputs"][key] = put(self.b, name, data)
        self.update()
        summary, _ = compare(self.a, self.b)
        self.assertEqual(summary["overall"]["complex_rel_l2"], .5)
        self.assertIsNone(summary["ratios"])
        self.assertEqual(summary["candidate"].get("s_matrix_calibration"), self.report["s_matrix_calibration"])
        put(self.b, name, data + " ")
        with self.assertRaisesRegex(ValueError, "SHA-256"):
            compare(self.a, self.b)

    def test_modern_calibration_requires_a_declared_physical_transform(self):
        data = (self.b / "s_matrix.csv").read_text()
        self.report["outputs"]["s_matrix_calibrated_sha256"] = put(self.b, "s_matrix_calibrated.csv", data)
        calibration = [dict(channel=i, shift_toward_device_m=0, target_reference_ohm=None) for i in (1, 2)]
        self.report["s_matrix_calibration"] = calibration
        self.update()
        with self.assertRaisesRegex(ValueError, "no active"):
            compare(self.a, self.b)
        calibration[0]["shift_toward_device_m"] = .001
        del calibration[1]["target_reference_ohm"]
        self.update()
        with self.assertRaisesRegex(ValueError, "target_reference_ohm"):
            compare(self.a, self.b)
        calibration[1]["target_reference_ohm"] = None
        for path in (self.a, self.b):
            ports = json.loads((path / "s_matrix_ports.json").read_bytes())
            ports["channels"][0].update(port_type="lumped", native_reference_ohm=50)
            r = self.report if path == self.b else json.loads((path / "run.json").read_bytes())
            r["outputs"]["s_matrix_ports_sha256"] = put(path, "s_matrix_ports.json", ports)
            put(path, "run.json", r)
        with self.assertRaisesRegex(ValueError, "lumped"):
            compare(self.a, self.b)

    def test_calibration_rejects_bad_rows_even_when_digest_matches(self):
        self.report["s_matrix_calibration"] = [dict(channel=i, shift_toward_device_m=0,
                                                    target_reference_ohm=50) for i in (1, 2)]
        data = (self.b / "s_matrix.csv").read_text()
        for replacement in ("NaN,0", "inf,0"):
            with self.subTest(replacement=replacement):
                self.report["outputs"]["s_matrix_calibrated_sha256"] = put(
                    self.b, "s_matrix_calibrated.csv", data.replace("0.5,0", replacement))
                self.update()
                with self.assertRaisesRegex(ValueError, "non-finite"):
                    compare(self.a, self.b)

    def test_legacy_first_column_requires_opt_in_and_flags_possible_placeholders(self):
        p = self.root / "legacy"
        p.mkdir()
        csv = "freq_Hz,S11_real,S11_imag,S21_real,S21_imag\n1000,0,0,0,0\n2000,0,0,1,0\n"
        for name in ("timing.json", "diagnostics.json"):
            (p / name).write_bytes((self.b / name).read_bytes())
        r = {k: v for k, v in self.report.items() if k not in ("s_matrix_port_count", "s_output")}
        r.update(schema=3, outputs={"s_parameters_sha256": put(p, "s_parameters.csv", csv)})
        r["sidecars_sha256"] = {k: v for k, v in r["sidecars_sha256"].items() if "/" not in k}
        put(p, "run.json", r)
        with self.assertRaisesRegex(ValueError, "first-column"):
            compare(self.a, p)
        summary, rows = compare(self.a, p, first_column=True)
        self.assertEqual([r["receive"] for r in rows], [1, 2, 1, 2])
        self.assertEqual(summary["candidate"].get("legacy_zero_pair_hz"), [1000])
        self.assertEqual(summary["overall"]["maxima"]["complex_abs"]["value"], 1)
        self.assertIsNone(summary["ratios"])


if __name__ == "__main__":
    unittest.main()
