"""Compare two published BP-FEM runs on matched frequency/channel samples.

Native modal-power data only. No interpolation, phase flipping, reconstruction
by reciprocity, or automatic thresholds for judging physical correctness.
"""
import argparse
import cmath
import csv
from dataclasses import dataclass
import hashlib
import json
import math
from pathlib import Path
import re

from archive_run import regular_outputs, verify_field_paths
from compare_s_matrix import max_singular_value
from run_output_identity import (read_compatibility_csv, read_run_metadata,
                                 read_s_matrix, verify_calibrated_matrix, verify_vf_outputs)


def point_errors(reference, candidate, floor):
    a, b = abs(reference), abs(candidate)
    diff, magnitude = abs(candidate - reference), abs(b - a)
    return {
        "reference_abs": a, "candidate_abs": b,
        "near_zero_reference": a <= floor,
        "complex_abs": diff, "complex_rel_percent": 100 * (diff / a) if a else None,
        "magnitude_abs": magnitude, "magnitude_rel_percent": 100 * (magnitude / a) if a else None,
        "db_abs": 20 * abs(math.log10(b) - math.log10(a)) if a and b else None,
        "phase_abs_deg": abs(math.degrees(math.remainder(cmath.phase(candidate) - cmath.phase(reference),
                                                        math.tau))) if min(a, b) > floor else None,
    }


def physical_metrics(matrix, count):
    """Squared column powers, reciprocity, and largest entry of S^H S-I."""
    columns = [matrix[j*count:(j+1)*count] for j in range(count)]
    gram = [[sum(x.conjugate() * y for x, y in zip(u, v)) for v in columns] for u in columns]
    return {
        "sigma_max": max_singular_value(matrix, count),
        "reciprocity_max": max(abs(columns[j][i] - columns[i][j]) for i in range(count) for j in range(count)),
        "power_defect_max": max(abs(gram[i][i].real - 1) for i in range(count)),
        "unitarity_defect_max": max(abs(gram[i][j] - int(i == j)) for i in range(count) for j in range(count)),
    }


@dataclass
class Run:
    path: Path
    report: dict
    timing: dict
    diagnostics: dict
    ports: list
    samples: dict
    report_hash: str

    @property
    def options(self):
        return self.report["options"]


def check_paired_grid(report, frequencies, path):
    pairing = report.get("input_pairing")
    if pairing is None or pairing == {"status": "unverified"}:
        return
    if not isinstance(pairing, dict) or pairing.get("status") != "matched_manifest":
        raise ValueError(f"{path}: invalid input pairing")
    digest = pairing.get("manifest_sha256")
    if not isinstance(digest, str) or not re.fullmatch(r"[0-9a-fA-F]{64}", digest):
        raise ValueError(f"{path}: missing or invalid pairing manifest SHA-256")
    lo, hi = pairing.get("start_hz"), pairing.get("end_hz")
    if any(type(f) not in (int, float) or not math.isfinite(f) or f <= 0 for f in (lo, hi)) or hi < lo:
        raise ValueError(f"{path}: invalid pairing frequency grid")
    # Explicit --sweep-points uses the paired sweep band, including a
    # midpoint for N=1. An implicit single point can be the setup frequency.
    options, n = report["options"], len(frequencies)
    if "sweepPoints" in options or (n > 1 and not options.get("vfDiagnostic")):
        for i, f in enumerate(frequencies):
            t = i / (n - 1) if n > 1 else .5
            if not math.isclose(f, (1-t)*lo + t*hi, rel_tol=1e-12):
                raise ValueError(f"{path}: frequency grid differs from the paired sweep at {f} Hz")


def check_residual_acceptance(diagnostics, frequencies, options, path):
    # An unmet diagnostic is a useful published result. A claim of meeting a
    # tolerance, however, must agree with the samples used to establish it.
    if diagnostics.get("true_residual_acceptance") != "met":
        return
    samples = diagnostics.get("residual_samples")
    tolerance = diagnostics.get("true_residual_tolerance")
    if (not isinstance(samples, list) or any(not isinstance(p, dict) for p in samples)
            or [p.get("frequency_hz") for p in samples] != frequencies or diagnostics.get("unmet_frequencies_hz")
            or type(tolerance) not in (int, float) or not math.isfinite(tolerance) or tolerance < 0):
        raise ValueError(f"{path}: incomplete true residual acceptance evidence")
    if "reportedTrueResidualTolerance" in options and float(options["reportedTrueResidualTolerance"]) != tolerance:
        raise ValueError(f"{path}: diagnostic tolerance differs from requested true residual tolerance")
    values = [p.get("true_relative_residual") for p in samples if p.get("zero_rhs") is not True]
    if not values or any(type(x) not in (int, float) or not 0 <= x <= tolerance for x in values):
        raise ValueError(f"{path}: true residual samples contradict acceptance")


def load_run(path):
    path = Path(path).resolve(strict=True)
    if path.name.startswith(".bpfem-pending-") or (path / "run.json.pending").exists():
        raise ValueError(f"{path}: unfinished run")
    raw = (path / "run.json").read_bytes()
    report = json.loads(raw.decode("utf-8-sig"))
    if not isinstance(report, dict) or report.get("status") != "ok" or report.get("schema") not in (3, 4):
        raise ValueError(f"{path}: expected a published schema-3 or schema-4 run")
    for key in ("inputs", "outputs", "threads", "provenance"):
        if key in report and not isinstance(report[key], dict):
            raise ValueError(f"{path}: invalid {key} metadata")
    for key in ("aedt_sha256", "mesh_sha256"):
        value = report.get("inputs", {}).get(key)
        if not isinstance(value, str) or not re.fullmatch(r"[0-9a-fA-F]{64}", value):
            raise ValueError(f"{path}: missing or invalid {key}")
    options = report.get("options")
    if not isinstance(options, dict) or not options.get("basisOrder"):
        raise ValueError(f"{path}: missing basisOrder")
    if "sweepStrategy" in options and options["sweepStrategy"] != report.get("sweep_strategy"):
        raise ValueError(f"{path}: inconsistent sweepStrategy")
    sweep = report.get("sweep")
    if not isinstance(sweep, list) or not sweep or any(not isinstance(p, dict) for p in sweep):
        raise ValueError(f"{path}: missing sweep data")
    if "sweepPoints" in options and str(options["sweepPoints"]) != str(len(sweep)):
        raise ValueError(f"{path}: inconsistent sweepPoints")
    for point in sweep:
        status = point.get("linear_solve_status")
        residual = point.get("residual")
        reported = status is not None
        if (point.get("has_linear_solve_statistics", reported) is not reported
                or status is not None and (status != "converged" or type(residual) not in (int, float)
                                           or not math.isfinite(residual) or residual < 0)):
            raise ValueError(f"{path}: failed or inconsistent linear solve at {point.get('freq_hz')} Hz")
    timing, diagnostics, diagnostic_bytes, _ = read_run_metadata(report, path)
    if report["schema"] == 4:
        frequencies, ports, values, _ = read_s_matrix(report, path)
        channels = ports["channels"]
        verify_calibrated_matrix(report, path, ports)
        if report["sweep_strategy"] == "vf":
            verify_vf_outputs(report, path, diagnostics, diagnostic_bytes)
        if len(channels) >= 2 and "sidecars_sha256" in report and "s_parameters_sha256" not in report["outputs"]:
            raise ValueError(f"{path}: missing first-column compatibility CSV digest")
        if (path / "s_parameters.csv").exists() or "s_parameters_sha256" in report["outputs"]:
            if len(channels) < 2:
                raise ValueError(f"{path}: unexpected one-port compatibility file")
            read_compatibility_csv(path, report, values)
    else:
        if (report.get("s_output", "legacy") != "legacy" or "s_matrix_port_count" in report
                or any(k.startswith("s_matrix_") for k in report.get("outputs", {}))):
            raise ValueError(f"{path}: unexpected matrix metadata in schema-3 report")
        channels = []
        frequencies, values, _ = read_compatibility_csv(path, report)
    if timing.get("frequency_points", len(values)) != len(values):
        raise ValueError(f"{path}: inconsistent frequency count")
    check_paired_grid(report, frequencies, path)
    check_residual_acceptance(diagnostics, frequencies, options, path)
    return Run(path, report, timing, diagnostics, channels, dict(zip(frequencies, values)),
               hashlib.sha256(raw).hexdigest())


def run_metrics(run, shared):
    t, d, r = run.timing, run.diagnostics, run.report
    phases = [p for p in t.get("phases", []) if p.get("name") == "Frequency-domain solve"]
    peak = t.get("peak_memory_mb")
    result = {
        "directory": str(run.path), "schema": r["schema"], "algorithm": r["sweep_strategy"],
        "run_sha256": run.report_hash, "inputs": r["inputs"], "input_pairing": r.get("input_pairing"),
        "provenance": r.get("provenance"), "s_matrix_calibration": r.get("s_matrix_calibration"),
        "legacy_zero_pair_hz": None if run.ports else [f for f, v in run.samples.items() if not any(v)],
        "host": r.get("host"), "threads": r.get("threads"), "problem": r.get("problem"),
        **{key: r.get(key) for key in ("cpu", "os", "solver_version", "build", "runtime",
                                       "effective_preconditioner", "matrix_fields")},
        "backend": r.get("linear_solver_backend"), "options": run.options, "ports": run.ports,
        "grid_points": len(run.samples), "sidecars_bound": "sidecars_sha256" in r,
        "frequency_domain_s": phases[0]["elapsed_s"] if len(phases) == 1 else None,
        "peak_working_set_gb": peak * 2**20 / 1e9 if peak else None,
        "rom_dimension": d.get("rom_dimension"),
        **{key: d.get(key) for key in ("model", "stopping_reason", "true_residual_acceptance",
                                       "true_residual_tolerance", "unmet_frequencies_hz")},
        "max_sampled_true_relative_residual": d.get("maximum_sampled_true_relative_residual"),
        "diagnostic_maximum_relative_residual": d.get("maximum_relative_residual"),
        "physical_observations": None,
    }
    for key in ("offline_build_s", "online_sweep_s", "total_elapsed_s", "numeric_factorization_s",
                "factorized_rhs_solve_s", "symbolic_analysis_count", "numeric_factorization_count",
                "factorized_rhs_solve_count", "factorized_solve_call_count", "batch_rhs_max"):
        result[key] = t.get(key)
    # Only use points with an actual linear solve. Older legacy reports can
    # also have residual=0 placeholders at output samples that were not solved.
    result["max_linear_solve_residual"] = max(
        (p["residual"] for p in r["sweep"] if p.get("linear_solve_status") and p.get("residual") is not None),
        default=None)
    if r["sweep_strategy"] == "alps":
        selection = d.get("alps_eigen_selection", {})
        fit = d.get("alps_port_fit", {})
        if not isinstance(selection, dict) or not isinstance(fit, dict):
            raise ValueError(f"{run.path}: invalid ALPS diagnostics")
        # The final dimension can describe the full fallback basis. Keep the
        # candidate counts, acceptance decision and actual block steps separate.
        result.update(lanczos_block_steps=d.get("lanczos_block_steps"), alps_port_degree=fit.get("degree"),
                      alps_selection_status=selection.get("status"), alps_selection_accepted=selection.get("accepted"),
                      alps_selected_count=selection.get("selected_count"),
                      alps_background_count=selection.get("background_count"))
    if r["sweep_strategy"] == "vf":
        result.update({key: d.get(key) for key in ("fit_sampling_mode", "fit_accuracy", "fit_assessment",
                       "fit_poles_converged", "fit_iterations", "fit_sampling_stop_reason", "fit_full_solve_count",
                       "fit_coverage_satisfied", "fit_rank_satisfied", "fit_controls_satisfied")})
    if run.ports:
        stats = {f: physical_metrics(run.samples[f], len(run.ports)) for f in shared}
        observations = {}
        for name in next(iter(stats.values())):
            f = max(stats, key=lambda point: stats[point][name])
            observations[name] = {"value": stats[f][name], "frequency_hz": f}
        result["physical_observations"] = observations
    return result


def summarize(rows):
    names = ("complex_abs", "complex_rel_percent", "magnitude_abs", "magnitude_rel_percent",
             "db_abs", "phase_abs_deg")
    denominator = math.hypot(*(x["reference_abs"] for x in rows))
    out = {"samples": len(rows),
           "zero_reference_count": sum(x["reference_abs"] == 0 for x in rows),
           "near_zero_reference_count": sum(x["near_zero_reference"] for x in rows),
           "maxima": {}, "rms": {}, "defined_samples": {}}
    for name in names:
        valid = [x for x in rows if x[name] is not None]
        point = max(valid, key=lambda x: x[name]) if valid else None
        out["defined_samples"][name] = len(valid)
        out["rms"][name] = math.hypot(*(x[name] for x in valid)) / math.sqrt(len(valid)) if valid else None
        out["maxima"][name] = None if point is None else {
            "value": point[name], **{k: point[k] for k in ("frequency_hz", "receive", "incident",
                                                         "reference_abs", "candidate_abs", "near_zero_reference")}}
    for name in ("complex", "magnitude"):
        out[name + "_rel_l2"] = (math.hypot(*(x[name + "_abs"] for x in rows)) / denominator
                                 if denominator else None)
    return out


def channel_metrics(rows):
    result = summarize(rows)
    result.update(receive=rows[0]["receive"], incident=rows[0]["incident"])
    for name, select in (("grid_peak", max), ("grid_minimum", min)):
        points = [select(rows, key=lambda r: r[k]) for k in ("reference_abs", "candidate_abs")]
        a, b = [p["frequency_hz"] for p in points]
        result[name] = {"reference_hz": a, "candidate_hz": b, "shift_hz": b - a}
    return result


def comparison_options(run):
    result = {k: v for k, v in run.options.items() if k not in {"aedt", "mesh", "inputPairing", "outDir"}}
    # Pre-modal TFE only had the outer-product implementation.
    if result.get("portMethod") == "tfe" and "sidecars_sha256" not in run.report:
        result.setdefault("tfeFormulation", "legacy")
    return result


def timing_exclusions(a, b, planned_executables):
    reasons = []
    for key in ("host", "cpu", "os", "threads", "build", "solver_version", "runtime",
                "linear_solver_backend", "effective_preconditioner"):
        if not a.report.get(key) or a.report[key] == "unknown" or a.report[key] != b.report.get(key):
            reasons.append(f"Different or unrecorded {key}")
    if not all(run.report.get("threads", {}).get("omp_num_threads_env") for run in (a, b)):
        reasons.append("Unrecorded OpenMP thread budget")
    for key in ("matrix_fields", "legacy_fields", "legacy_last_field"):
        if a.report.get(key) != b.report.get(key):
            reasons.append(f"Different {key} output")
    if not all("sidecars_sha256" in run.report for run in (a, b)):
        reasons.append("Historical timing or diagnostics not bound by SHA-256")
    for key in ("executable_sha256", "source_sha256"):
        values = tuple(run.report.get("provenance", {}).get(key) for run in (a, b))
        if not all(isinstance(x, str) and re.fullmatch(r"[0-9a-fA-F]{64}", x) for x in values):
            reasons.append(f"Missing or invalid {key}")
        elif planned_executables is None:
            if values[0].lower() != values[1].lower():
                reasons.append(f"Different {key} outside an explicit paired benchmark")
        elif key == "executable_sha256" and tuple(x.lower() for x in values) != planned_executables:
            raise ValueError("Published executable identity differs from the paired benchmark plan")
    for name, run in (("reference", a), ("candidate", b)):
        # S-only copies remain useful, but cannot certify the output workload.
        # A fresh benchmark and an archive hash the VTUs in their own inventories.
        if any(k in run.report for k in ("matrix_fields", "legacy_fields", "legacy_last_field")):
            try:
                present = {p.as_posix() for p in regular_outputs(run.path)
                           if p.suffix == ".vtu" and (run.path / p).stat().st_size}
                verify_field_paths(run.report, present)
            except (ValueError, OSError) as error:
                reasons.append(f"{name}: {error}")
        d = run.diagnostics
        # Full-order derivative/reference jobs do not fit a model. For a fit,
        # pole stabilization alone cannot establish response accuracy.
        if run.report["sweep_strategy"] == "vf" and d.get("model") not in (
                "full_order_frequency_derivative", "full_order_frequency_reference"):
            if d.get("fit_accuracy") != "met" or not d.get("fit_validation_frequencies_hz"):
                reasons.append(f"{name}: VF validation accuracy unmet or not established")
            if d.get("fit_sampling_mode") == "adaptive-probe" and (
                    d.get("fit_assessment") != "met" or not all(
                        d.get(key) is True for key in ("fit_coverage_satisfied", "fit_rank_satisfied",
                                                       "fit_controls_satisfied"))):
                reasons.append(f"{name}: VF adaptive-probe assessment unmet or not established")
        status = d.get("true_residual_acceptance")
        if status == "unmet":
            reasons.append(f"{name}: true residual target unmet")
        elif "reportedTrueResidualTolerance" in run.options and status != "met":
            reasons.append(f"{name}: requested true residual acceptance not established")
    return reasons


def check_pair(a, b, shared_only, allow_discretization, first_column, *, planned_executables=None):
    for key in ("mesh_sha256", "aedt_sha256"):
        if a.report["inputs"][key].lower() != b.report["inputs"][key].lower():
            raise ValueError(f"Different {key}. Explicitly align engineering inputs before comparing.")
    if a.report.get("input_pairing") != b.report.get("input_pairing"):
        raise ValueError("Different input pairing or CAD orientation evidence")
    left, right = comparison_options(a), comparison_options(b)
    changes = {key: [left.get(key), right.get(key)] for key in sorted(left.keys() | right.keys())
               if left.get(key) != right.get(key)}
    if a.ports and b.ports:
        if len(a.ports) != len(b.ports):
            raise ValueError("Different S-matrix channel counts")
        for index, (x, y) in enumerate(zip(a.ports, b.ports), 1):
            for key in sorted(x.keys() | y.keys()):
                if x.get(key) == y.get(key):
                    continue
                if key == "cutoff_hz":
                    if not math.isclose(x[key], y[key], rel_tol=1e-10):
                        changes[f"cutoff_hz[{index}]"] = [x[key], y[key]]
                else:
                    raise ValueError(f"Different channel {index} {key}. No port permutation or sign correction.")
    elif bool(a.ports) != bool(b.ports) and not first_column:
        raise ValueError("Comparing matrix and legacy outputs requires --first-column and verified port mapping")
    if first_column and any(run.ports and len(run.ports) < 2 for run in (a, b)):
        raise ValueError("Cannot extract S11/S21 from a one-port run")
    discretization = [k for k in changes if k in {"basisOrder", "portMethod", "tfeFormulation",
                                                  "tfeModesPerPort", "wavePortExtraModes"} or k.startswith("cutoff_hz[")]
    if discretization and not allow_discretization:
        raise ValueError(f"Different {discretization}. Use --allow-discretization only for a controlled contrast.")
    shared = sorted(a.samples.keys() & b.samples.keys())
    if not shared or (a.samples.keys() != b.samples.keys() and not shared_only):
        raise ValueError("Different frequency grid. --shared-only selects exact common points without interpolation.")
    scope = a.samples.keys() == b.samples.keys() and len(a.ports) == len(b.ports)
    reasons = [] if scope else ["Different frequency or port workloads"]
    if not (a.ports and b.ports):
        reasons.append("Legacy S11/S21 lacks matrix metadata. Verify port identity and excitation separately.")
    if a.report.get("s_matrix_calibration") != b.report.get("s_matrix_calibration"):
        reasons.append("Different calibrated output work. Only native S parameters compared.")
    if discretization:
        reasons.append("Different discretization or port operators")
    if any(k in changes for k in ("writeAllFields", "fieldIncidentChannel", "fieldOutputOrder", "matrixFieldsRequested")):
        reasons.append("Different field output choices")
    if any(k in changes for k in ("reportedTrueResidualTolerance", "wcaweResidualDiagnostics", "wcaweCheckMoments")):
        reasons.append("Different requested residual or moment diagnostics")
    budgets = sorted(k for k in changes if k.endswith("Tolerance")
                     or k in {"tolerance", "maxIterations", "vfMaxIterations", "vfSolveBudget"})
    if budgets:
        reasons.append("Different tolerances or iteration budgets: " + ", ".join(budgets))
    reasons.extend(timing_exclusions(a, b, planned_executables))
    if planned_executables is not None:
        if changes or a.report["sweep_strategy"] != b.report["sweep_strategy"]:
            reasons.append("Different expanded options in paired benchmark")
        if a.diagnostics.get("model") != b.diagnostics.get("model"):
            reasons.append("Different diagnostic model in paired benchmark")
        if a.report.get("problem") != b.report.get("problem"):
            reasons.append("Different problem or system dimensions in paired benchmark")
    return shared, scope, changes, reasons


def compare(reference, candidate, *, floor=1e-8, shared_only=False, allow_discretization=False,
            first_column=False, planned_executables=None):
    if not math.isfinite(floor) or floor < 0:
        raise ValueError("Expected a finite nonnegative magnitude floor")
    a, b = load_run(reference), load_run(candidate)
    shared, scope, changes, reasons = check_pair(a, b, shared_only, allow_discretization, first_column,
                                                planned_executables=planned_executables)
    n = len(a.ports) if a.ports and b.ports and not first_column else 0
    columns = n*n if n else 2
    rows = []
    for frequency in shared:
        for k in range(columns):
            x, y = a.samples[frequency][k], b.samples[frequency][k]
            rows.append({"frequency_hz": frequency, "receive": k % n + 1 if n else k + 1,
                         "incident": k // n + 1 if n else 1, "reference_real": x.real, "reference_imag": x.imag,
                         "candidate_real": y.real, "candidate_imag": y.imag, **point_errors(x, y, floor)})
    ra, rb = (run_metrics(run, shared) for run in (a, b))
    measures = ("frequency_domain_s", "total_elapsed_s", "peak_working_set_gb")
    if any(not run[k] for run in (ra, rb) for k in measures):
        reasons.append("Incomplete or zero timing or memory observations")
    ratios = None
    if not reasons:
        ratios = {name: rb[name]/ra[name] for name in measures}
    summary = {
        "schema": 1, "frequencies_hz": shared, "magnitude_floor": floor, "same_output_scope": scope,
        "compared_channels": "native_matrix" if n else "S11_S21", "configuration_differences": changes,
        "timing_exclusions": reasons, "ratios": ratios, "reference": ra, "candidate": rb,
        "overall": summarize(rows), "channels": [channel_metrics(rows[k::columns]) for k in range(columns)],
        "definitions": {
            "complex_rel_l2": "||candidate-reference||_2 / ||reference||_2, not percent",
            "magnitude_rel_percent": "100*abs(abs(candidate)-abs(reference))/abs(reference)",
            "near_zero": "abs(reference) <= floor. Relative errors include all positive denominators.",
            "legacy_zero_pair_hz": "Both legacy responses are zero. Check propagation and excitation before use.",
            "s_matrix_calibration": "Separate export only. Errors and physical observations use native waves.",
            "phase_abs_deg": "Absolute wrapped phase difference when both magnitudes exceed the floor",
            "undefined": "null or empty field; excluded from RMS. Each metric has its own sample count.",
            "grid_extrema": "First sampled maximum and minimum on the shared grid, without resonance fitting",
            "physical_observations": "Full raw matrix on shared points. Interpret only for appropriate media and ports.",
            "ratios": "Candidate/reference for complete runs. Configuration and convergence must still be reviewed.",
            "timing": "Per-run, not restricted to the shared frequencies. BP-FEM peak_memory_mb is MiB.",
        }}
    # Guard against an overflow becoming non-standard JSON or an ambiguous CSV infinity.
    json.dumps(summary, allow_nan=False)
    return summary, rows


def save_comparison(directory, summary, rows):
    directory = Path(directory)
    directory.mkdir(parents=True, exist_ok=False)
    with (directory / "summary.json").open("x", encoding="utf-8") as out:
        json.dump(summary, out, indent=2, ensure_ascii=False, allow_nan=False)
    with (directory / "errors.csv").open("x", newline="", encoding="utf-8") as out:
        writer = csv.DictWriter(out, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("reference", type=Path)
    parser.add_argument("candidate", type=Path)
    parser.add_argument("--out", required=True, type=Path, help="New directory for summary.json and errors.csv")
    parser.add_argument("--floor", type=float, default=1e-8, help="Magnitude threshold for near-zero flags and phase")
    parser.add_argument("--shared-only", action="store_true", help="Use exact grid intersection")
    parser.add_argument("--first-column", action="store_true", help="Compare only S11/S21 after checking port identity")
    parser.add_argument("--allow-discretization", action="store_true", help="Allow a basis or port method contrast")
    args = vars(parser.parse_args())
    directory = args.pop("out")
    try:
        summary, rows = compare(**args)
        save_comparison(directory, summary, rows)
    except (KeyError, OSError, ValueError, TypeError, OverflowError) as error:
        parser.error(str(error))
    print(json.dumps({"matched_samples": len(rows), "summary": str(directory / "summary.json"),
                      "complex_rel_l2": summary["overall"]["complex_rel_l2"],
                      "max_complex_error": summary["overall"]["maxima"]["complex_abs"],
                      "timing_exclusions": summary["timing_exclusions"]}, ensure_ascii=False))


if __name__ == "__main__":
    main()
