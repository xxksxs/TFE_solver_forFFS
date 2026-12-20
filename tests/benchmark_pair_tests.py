"""Functional checks for the paired benchmark. No performance thresholds in CTest."""
from contextlib import redirect_stdout
import csv
import hashlib
import io
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile
from types import SimpleNamespace
import unittest
from unittest.mock import patch

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
from benchmark_pair import benchmark, evaluate, validate_flags, order
from compare_runs_tests import fixture
from s_matrix_io_smoke import put

REPRO_ENV = {"MKL_CBWR": "COMPATIBLE", "MKL_DOMAIN_NUM_THREADS": "MKL_DOMAIN_BLAS=1",
             "OMP_THREAD_LIMIT": "1"}


class PairTests(unittest.TestCase):
    def test_medians_and_rejection(self):
        rows = [{"round": i, "variant": v, "frequency_domain_s": f, "peak_working_set_gb": 3,
                 "total_elapsed_s": 102, "wall_s": 104}
                for i, ab in enumerate(((1, 3), (2, 100), (20, 2)), 1)
                for v, f in zip(("reference", "candidate"), ab)]
        self.assertEqual(order(1), order(3))
        self.assertEqual(order(2), order(1)[::-1])
        out = evaluate(rows, [.25, .5, .125], .49, 1.49, 1.0)
        self.assertEqual(out["ratios"]["frequency_domain_s"], 1.5)
        self.assertEqual(out["reference"]["frequency_domain_s"], {"median": 2, "min": 1, "max": 20})
        self.assertEqual(set(out["failed_limits"]), {"frequency_domain_s", "complex_abs"})
        self.assertEqual(out.get("status"), "limits_failed")
        self.assertEqual(evaluate(rows, [0]*3, None, None, None).get("status"), "observations_only")
        self.assertFalse(evaluate(rows, [.25, .5, .125], .5, 1.5, 1.)["failed_limits"])
        self.assertIn("peak_working_set_gb", evaluate(rows, [0]*3, None, None, .99)["failed_limits"])
        for missing in (0, -1, None, float("nan")):
            bad = [dict(rows[0], peak_working_set_gb=missing), *rows[1:]]
            with self.assertRaises(ValueError):
                evaluate(bad, [0]*3, None, None, 1.)
        with self.assertRaises(ValueError):
            evaluate(rows[:-1], [0]*3, None, None, None)

    def test_owned_output_and_absolute_inputs(self):
        source = str(ROOT / "tests/fixtures/rectangular-waveguide/waveguide.aedt")
        mesh = str(Path(source).with_suffix(".ngmesh"))
        flags = ["--aedt", source, "--mesh", mesh, "--s-output", "matrix"]
        for bad in (flags+["--out", source], flags+["--mesh", mesh], flags[:-1]+["legacy"], flags[2:], flags+["-h"]):
            with self.assertRaises(ValueError):
                validate_flags(bad)
        self.assertEqual(validate_flags(flags), flags)

    def test_pair_reopens_every_result(self):
        with tempfile.TemporaryDirectory() as tmp:
            inputs = ROOT / "tests/fixtures/rectangular-waveguide"
            # Only this fixture is all-text. Real AEDT files may contain binary data.
            source = Path(tmp) / "单模 输入.aedt"
            source.write_text((inputs / "waveguide.aedt").read_text().replace("NumModes=2", "NumModes=1"))
            dest = Path(tmp) / "trial"
            cmd = [sys.executable, "-B", "-X", "utf8", str(ROOT / "scripts/benchmark_pair.py"),
                   str(solver), str(solver), "--out", str(dest), "--threads", "1", "--rounds", "2",
                   "--max-s-error", "1e-11", "--", "--aedt", str(source), "--mesh", str(inputs / "waveguide.ngmesh"),
                   "--port-method", "numerical", "--linear-solver", backend, "--basis-order", "0",
                   "--no-write-all-fields", "--sweep-points", "3", "--s-output", "matrix"]
            if backend == "gmres":
                cmd.extend(["--gmres-restart", "300", "--precon", "jacobi"])
            result = subprocess.run(cmd, cwd=tmp, capture_output=True, env={**os.environ, **REPRO_ENV})
            self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
            original = (dest / "summary.json").read_bytes()
            summary = json.loads(original)
            plan = json.loads((dest / "plan.json").read_bytes())
            for record in [plan, *(json.loads(p.read_bytes()) for p in dest.glob("*/*/launch.json")),
                           *(json.loads(p.read_bytes()) for p in dest.glob("*/*/process.json"))]:
                self.assertEqual({k: record["environment"].get(k) for k in REPRO_ENV}, REPRO_ENV)
            for task in summary["tasks"].values():
                self.assertEqual({k: task["threads"]["environment"].get(k) for k in REPRO_ENV}, REPRO_ENV)
            for key in ("MKL_DOMAIN_NUM_THREADS", "OMP_THREAD_LIMIT"):
                self.assertTrue(any(key in w and "--threads" in w for w in plan["thread_warnings"]))
            self.assertEqual(summary["thread_warnings"], plan["thread_warnings"])
            self.assertEqual(plan.get("inputs"), {"aedt_sha256": hashlib.sha256(source.read_bytes()).hexdigest(),
                "mesh_sha256": hashlib.sha256((inputs / "waveguide.ngmesh").read_bytes()).hexdigest()})
            self.assertEqual(summary["timing_exclusions"], [])
            self.assertGreater(summary["ratios"]["frequency_domain_s"], 0)
            self.assertEqual(summary["rounds"], 2)
            self.assertEqual(summary["failed_limits"], [])
            self.assertEqual([r["variant"] for r in summary["runs"]],
                             ["reference", "candidate", "candidate", "reference"])
            self.assertEqual(len(list(dest.glob("*/*/process.json"))), 4)
            self.assertEqual(len(list(dest.glob("*/comparison/errors.csv"))), 2)
            self.assertNotEqual(subprocess.run(cmd, cwd=tmp, capture_output=True).returncode, 0)
            self.assertEqual((dest / "summary.json").read_bytes(), original)


class PublishedPairTests(unittest.TestCase):
    """Substitute only the external binary to exercise changed or stale publications."""

    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = p = Path(tmp.name)
        self.exe_hash = put(p, "solver", "solver")
        self.inputs = {k+"_sha256": put(p, k, k) for k in ("aedt", "mesh")}
        self.pair_hash = put(p, "pair", "manifest")
        self.args = SimpleNamespace(reference=p/"solver", candidate=p/"solver", rounds=1, threads=1,
                                    out=p/"trial", max_s_error=0., max_time_ratio=None, max_peak_ratio=None)
        self.flags = ["--aedt", str(p/"aedt"), "--mesh", str(p/"mesh"), "--input-pairing", str(p/"pair"),
                      "--s-output", "matrix", "--sweep", "direct", "--basis-order", "0", "--linear-solver", "direct"]

    def execute(self, edit):
        def publish(command, *, cwd, env, **kwargs):
            path = cwd / "result_DIRECT_MATRIX"
            report = fixture(path)
            report["options"].update(aedt=str(self.root/"aedt"), mesh=str(self.root/"mesh"), linearSolver="direct")
            report["provenance"]["executable_sha256"] = self.exe_hash
            report.update(argv=command, inputs=dict(self.inputs), linear_solver_backend="PARDISO",
                          input_pairing=dict(status="matched_manifest", manifest_sha256=self.pair_hash,
                                             start_hz=1000, end_hz=2000),
                          problem=dict(active_tetrahedra=8, ports=2))
            report["threads"].update(mkl_max_threads=1, mkl_pardiso_max_threads=1,
                environment={k: env.get(k, "") for k in ("MKL_NUM_THREADS", "MKL_DYNAMIC", "OMP_DYNAMIC",
                                                        "BPFEM_WCAWE_BATCH_WIDTH", *REPRO_ENV)})
            edit(report, path)
            put(path, "run.json", report)
            return subprocess.CompletedProcess(command, 0)

        with patch("benchmark_pair.subprocess.run", side_effect=publish), redirect_stdout(io.StringIO()):
            return benchmark(self.args, self.flags)

    def test_alps_fallback_is_distinct_from_compression_in_both_summaries(self):
        self.flags[self.flags.index("--sweep") + 1] = "alps"

        def alps(r, path):
            r["sweep_strategy"] = r["options"]["sweepStrategy"] = "alps"
            chosen = path.parent.name == "candidate"
            data = dict(algorithm="alps", reduced_solve_succeeded=True, lanczos_block_steps=12,
                        stopping_reason="band_selected" if chosen else "band_limit_full_basis",
                        alps_port_fit=dict(degree=7), rom_dimension=8 if chosen else 24,
                        alps_eigen_selection=dict(accepted=chosen, status="selected" if chosen else "no_in_band_root",
                                                  selected_count=3 if chosen else 0, background_count=5 if chosen else 0))
            for key in r["sidecars_sha256"]:
                if key.endswith("diagnostics.json"):
                    r["sidecars_sha256"][key] = put((path / key).parent, "diagnostics.json", data)

        self.assertEqual(self.execute(alps), 0)
        pair = json.loads((self.args.out / "round_01/comparison/summary.json").read_bytes())
        summary = json.loads((self.args.out / "summary.json").read_bytes())
        with (self.args.out / "runs.csv").open(newline="", encoding="utf-8") as f:
            rows = {row["variant"]: row for row in csv.DictReader(f)}
        for entry in summary["runs"]:
            variant = entry["variant"]
            chosen = variant == "candidate"
            expected = dict(alps_port_degree=7, lanczos_block_steps=12,
                            stopping_reason="band_selected" if chosen else "band_limit_full_basis",
                            alps_selection_status="selected" if chosen else "no_in_band_root",
                            alps_selection_accepted=chosen, alps_selected_count=3 if chosen else 0,
                            alps_background_count=5 if chosen else 0)
            for key, value in expected.items():
                self.assertEqual(entry[key], value)
                self.assertEqual(pair[variant][key], value)
                self.assertEqual(rows[variant][key], str(value))

    def test_a_launched_benchmark_must_deliver_its_declared_field(self):
        def declare(r, path):
            r["matrix_fields"] = [dict(path="fields/incident_2/field_1.vtu", freq_hz=2000, incident_channel=2)]
        with self.assertRaisesRegex(ValueError, "missing or empty"):
            self.execute(declare)

    def test_identical_wrong_inputs_or_manifest_cannot_validly_pair(self):
        for key in ("aedt_sha256", "mesh_sha256", "manifest_sha256"):
            with self.subTest(key=key):
                def replace(r, path):
                    r["input_pairing" if key == "manifest_sha256" else "inputs"][key] = "0"*64
                self.args.out = self.root / key
                with self.assertRaisesRegex(ValueError, key):
                    self.execute(replace)

    def test_identical_wrong_thread_caps_cannot_validly_pair(self):
        for key, value in (("omp_num_threads_env", "8"), ("mkl_max_threads", 8), ("mkl_pardiso_max_threads", 8),
                           ("MKL_DYNAMIC", "TRUE"), ("BPFEM_WCAWE_BATCH_WIDTH", "changed")):
            with self.subTest(key=key):
                def replace(r, path):
                    threads = r["threads"]
                    (threads if key in threads else threads["environment"])[key] = value
                self.args.out = self.root / key
                with self.assertRaisesRegex(ValueError, key):
                    self.execute(replace)

    def test_identical_wrong_or_partial_reproducibility_environment_rejected(self):
        for key in REPRO_ENV:
            for missing in (True, False):
                with self.subTest(key=key, missing=missing), patch.dict(os.environ, REPRO_ENV):
                    def replace(r, path):
                        env = r["threads"]["environment"]
                        if missing:
                            del env[key]
                        else:
                            env[key] = ""
                    self.args.out = self.root / f"{key}-{missing}"
                    with self.assertRaisesRegex(ValueError, key):
                        self.execute(replace)

    def test_unset_reproducibility_controls_are_not_enabled_by_the_plan(self):
        with patch.dict(os.environ):
            for key in REPRO_ENV:
                os.environ.pop(key, None)
            self.assertEqual(self.execute(lambda r, path: None), 0)
        plan = json.loads((self.args.out / "plan.json").read_bytes())
        self.assertEqual({k: plan["environment"].get(k) for k in REPRO_ENV}, dict.fromkeys(REPRO_ENV, ""))
        self.assertEqual(plan["thread_warnings"], [])
        summary = json.loads((self.args.out / "summary.json").read_bytes())
        self.assertEqual(summary["timing_exclusions"], [])

    def test_earlier_bound_report_does_not_prove_planned_cbwr(self):
        def earlier(r, path):
            for key in REPRO_ENV:
                del r["threads"]["environment"][key]
        with patch.dict(os.environ, REPRO_ENV):
            self.assertEqual(self.execute(earlier), 0)
        summary = json.loads((self.args.out / "summary.json").read_bytes())
        self.assertEqual(summary["max_complex_abs"], 0.)
        self.assertEqual(summary["ratios"], {})
        self.assertTrue(any("MKL_CBWR" in reason for reason in summary["timing_exclusions"]))
        for task in summary["tasks"].values():
            self.assertNotIn("MKL_CBWR", task["threads"]["environment"])
        pair = json.loads((self.args.out / "round_01/comparison/summary.json").read_bytes())
        self.assertIsNone(pair["ratios"])

    def test_backend_disagrees_with_explicit_requested_solver(self):
        with self.assertRaisesRegex(ValueError, "backend"):
            self.execute(lambda r, path: r.update(linear_solver_backend="MUMPS"))

    def test_explicit_port_discretization_must_match_published_task(self):
        self.flags.extend(["--port-method", "tfe", "--tfe-formulation", "modal"])
        with self.assertRaisesRegex(ValueError, "portMethod"):
            self.execute(lambda r, path: None)

    def test_changed_options_in_both_variants_across_rounds_are_not_pooled(self):
        self.args.rounds = 2
        def replace(r, path):
            if path.parent.parent.name == "round_02":
                r["options"]["tolerance"] = "0.05"
        with self.assertRaisesRegex(ValueError, "round 2"):
            self.execute(replace)

    def test_replacing_first_report_while_second_is_running_is_detected(self):
        def replace(r, path):
            if path.parent.name == "candidate":
                first = path.parent.parent / "reference" / path.name
                report = json.loads((first / "run.json").read_bytes())
                report["inputs"]["aedt_sha256"] = self.inputs["aedt_sha256"]
                report["argv"] = ["some", "other", "launch"]
                put(first, "run.json", report)
        with self.assertRaisesRegex(ValueError, "changed"):
            self.execute(replace)

    def test_missing_argv_is_not_accepted_as_the_launch_command(self):
        with self.assertRaisesRegex(ValueError, "argv"):
            self.execute(lambda r, path: r.pop("argv"))

    def test_older_unbound_outputs_remain_readable_without_a_timing_pass(self):
        def historical(r, path):
            for key in ("argv", "problem", "sidecars_sha256"):
                del r[key]
            del r["threads"]["environment"]
        self.args.max_time_ratio = 2.
        self.assertEqual(self.execute(historical), 1)
        summary = json.loads((self.args.out / "summary.json").read_bytes())
        self.assertEqual(summary["max_complex_abs"], 0.)
        self.assertEqual(summary["ratios"], {})
        self.assertEqual(summary["failed_limits"], ["frequency_domain_s"])
        self.assertTrue(any("SHA-256" in reason for reason in summary["timing_exclusions"]))

    def test_timing_unavailable_is_explicit_even_when_there_is_no_time_limit(self):
        def replace(r, path):
            r["sidecars_sha256"]["diagnostics.json"] = put(path, "diagnostics.json",
                dict(algorithm="direct", reduced_solve_succeeded=True, true_residual_acceptance="unmet"))
        self.assertEqual(self.execute(replace), 0)
        summary = json.loads((self.args.out / "summary.json").read_bytes())
        self.assertEqual(summary.get("status"), "timing_excluded")
        self.assertEqual(summary["ratios"], {})


if __name__ == "__main__":
    solver, backend = Path(sys.argv.pop(1)).resolve(), sys.argv.pop(1)
    unittest.main()
