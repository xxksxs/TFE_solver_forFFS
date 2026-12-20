"""Alternate two solver builds on one matrix-output task in new process directories.

Pass the shared solver flags after --. Run in a quiet environment. The first
round is retained, never silently treated as warm-up. Limits are opt-in.
"""
import argparse
import csv
import datetime as dt
import hashlib
import json
import math
import os
from pathlib import Path
from statistics import median
import subprocess
import sys
import time

from archive_run import inventory, sha256, verify_declared_fields
from compare_runs import compare, save_comparison

VARIANTS = ("reference", "candidate")
TIMES = ("frequency_domain_s", "total_elapsed_s", "peak_working_set_gb", "wall_s")
REPRO_ENV = ("MKL_CBWR", "MKL_DOMAIN_NUM_THREADS", "OMP_THREAD_LIMIT")


def order(index):
    return VARIANTS if index % 2 else VARIANTS[::-1]


def validate_flags(flags):
    flags = list(flags)
    if any(flag in flags for flag in ("--out", "--help", "-h")):
        raise ValueError("The benchmark owns --out and requires an actual solve")
    for flag in ("--aedt", "--mesh", "--input-pairing", "--s-output"):
        if flag == "--input-pairing" and flag not in flags:
            continue
        if flags.count(flag) != 1 or flags[-1] == flag:
            raise ValueError(f"Specify {flag} exactly once")
        i = flags.index(flag) + 1
        if flag == "--s-output":
            if flags[i] != "matrix":
                raise ValueError("A full matrix is required")
        else:
            path = Path(flags[i]).resolve(strict=True)
            if not path.is_file():
                raise ValueError(f"Expected file at {path}")
            flags[i] = str(path)
    return flags


def evaluate(rows, errors, max_s_error, max_time_ratio, max_peak_ratio, exclusions=()):
    n = len(errors)
    if not n or sorted((r["round"], r["variant"]) for r in rows) != sorted(
            (i, v) for i in range(1, n + 1) for v in VARIANTS):
        raise ValueError("Missing or duplicated paired run")
    if any(type(e) not in (int, float) or not math.isfinite(e) or e < 0 for e in errors):
        raise ValueError("Invalid S error")
    summary = {"rounds": n, "max_complex_abs": max(errors), "failed_limits": [],
               "timing_exclusions": sorted(set(exclusions)), "ratios": {}}
    for v in VARIANTS:
        summary[v] = {}
        for key in TIMES:
            data = [row[key] for row in rows if row["variant"] == v]
            if not all(type(x) in (float, int) and math.isfinite(x) and x > 0 for x in data):
                raise ValueError(f"{v}: missing or invalid {key}")
            summary[v][key] = {"median": median(data), "min": min(data), "max": max(data)}
    limits = {"frequency_domain_s": max_time_ratio, "peak_working_set_gb": max_peak_ratio,
              "complex_abs": max_s_error}
    if not exclusions:
        summary["ratios"] = {k: summary["candidate"][k]["median"] / summary["reference"][k]["median"]
                             for k in TIMES}
    for name, limit in limits.items():
        if limit is None:
            continue
        if not math.isfinite(limit) or limit < 0:
            raise ValueError(f"Invalid {name} limit")
        value = max(errors) if name == "complex_abs" else summary["ratios"].get(name)
        if value is None or value > limit:
            summary["failed_limits"].append(name)
    summary["limits"] = {k: v for k, v in limits.items() if v is not None}
    summary["status"] = ("limits_failed" if summary["failed_limits"] else
                         "timing_excluded" if summary["timing_exclusions"] else
                         "limits_met" if summary["limits"] else "observations_only")
    return summary


def save(path, data):
    with path.open("x", encoding="utf-8") as f:
        json.dump(data, f, ensure_ascii=False, indent=2, allow_nan=False)


def verify_launch(report, command, digest, inputs, environment, result):
    """Check each producer against the plan, even if both producers agree."""
    def expect(record, key, expected):
        value = record.get(key) if isinstance(record, dict) else None
        if type(value) is not type(expected) or value != expected:
            raise ValueError(f"{result}: {key} differs from the benchmark plan")

    expect(report, "status", "ok")
    expect(report, "schema", 4)
    expect(report, "s_output", "matrix")
    expect(report.get("provenance"), "executable_sha256", digest)
    current = "sidecars_sha256" in report
    if current or "argv" in report:
        expect(report, "argv", command)
    for key in ("aedt_sha256", "mesh_sha256"):
        expect(report.get("inputs"), key, inputs[key])
    if "manifest_sha256" in inputs:
        expect(report.get("input_pairing"), "status", "matched_manifest")
        expect(report.get("input_pairing"), "manifest_sha256", inputs["manifest_sha256"])
    elif report.get("input_pairing", {"status": "unverified"}) != {"status": "unverified"}:
        raise ValueError(f"{result}: unexpected pairing manifest")

    threads = report.get("threads", {})
    expect(threads, "omp_num_threads_env", environment["OMP_NUM_THREADS"])
    for key in ("mkl_max_threads", "mkl_pardiso_max_threads"):
        # Native builds have no MKL domains and serialize these fields as null.
        if threads.get(key) is not None or "BPFEM_USE_MKL=ON" in report.get("build", ""):
            expect(threads, key, int(environment["MKL_NUM_THREADS"]))
    if current or "environment" in threads:
        recorded = threads.get("environment")
        for key in ("MKL_NUM_THREADS", "MKL_DYNAMIC", "OMP_DYNAMIC", "BPFEM_WCAWE_BATCH_WIDTH"):
            expect(recorded, key, environment.get(key, ""))
        # Earlier schema 4 builds omitted the entire group. Reject a partial record.
        if any(key in recorded for key in REPRO_ENV):
            for key in REPRO_ENV:
                expect(recorded, key, environment.get(key, ""))

    options = report.get("options", {})
    # Match the solver's last value for repeated switches.
    following = dict(zip(command, command[1:]))
    if "--port-method" in following:
        method = following["--port-method"]
        expect(options, "portMethod", {"npm": "numerical", "transfinite": "tfe"}.get(method, method))
    for flag, key in (("--sweep", "sweepStrategy"), ("--linear-solver", "linearSolver"),
                      ("--tfe-formulation", "tfeFormulation"), ("--mgawe-model", "mgaweModel"),
                      ("--alps-model", "alpsModel"), ("--mumps-mode", "mumpsMode"), ("--pardiso-mode", "pardisoMode")):
        if flag in following:
            expect(options, key, following[flag])
    for flag, key in (("--basis-order", "basisOrder"), ("--sweep-points", "sweepPoints"),
                      ("--tfe-modes-per-port", "tfeModesPerPort"), ("--wave-port-extra-modes", "wavePortExtraModes"),
                      ("--alps-order", "alpsOrder"), ("--alps-krylov-order", "alpsOrder"),
                      ("--wcawe-order", "wcaweOrder"), ("--mgawe-order", "mgaweOrder"),
                      ("--mgawe-points", "mgawePointCount")):
        if flag in following:
            expect(options, key, str(int(following[flag])))
    direct = "PARDISO OOC" if options.get("pardisoMode") == "ooc" else "PARDISO"
    backend = {"direct": direct, "mumps": "MUMPS", "gmres": "GMRES", "bicgstab": "BiCGSTAB"}
    if options.get("linearSolver") in backend:
        expect(report, "linear_solver_backend", backend[options["linearSolver"]])


def launch(executable, digest, folder, flags, environment, inputs):
    folder.mkdir()
    command = [str(executable), *flags, "--out", str(folder)]
    record = {"argv": command, "environment": environment, "inputs": inputs,
              "started_utc": dt.datetime.now(dt.timezone.utc).isoformat(),
              "executable_sha256": digest}
    save(folder / "launch.json", record)
    # Empty strings denote unset controls in the report. Do not introduce
    # empty environment variables into a process which would not inherit them.
    child_env = os.environ.copy()
    child_env.update({k: v for k, v in environment.items() if v or k in child_env})
    with (folder / "console.log").open("xb") as log:
        start = time.perf_counter()
        proc = subprocess.run(command, cwd=folder, env=child_env,
                              stdout=log, stderr=subprocess.STDOUT, check=False)
        record.update(wall_s=time.perf_counter()-start, exit_code=proc.returncode)
    save(folder / "process.json", record)
    if proc.returncode:
        raise ValueError(f"Solver exited with {proc.returncode}. See {folder / 'console.log'}")
    result, = folder.glob("result_*")
    raw = (result / "run.json").read_bytes()
    report = json.loads(raw)
    verify_launch(report, command, digest, inputs, environment, result)
    manifest = inventory(result)
    verify_declared_fields(report, manifest)
    hashes = {p.as_posix(): value for p, value in manifest.items()}
    if hashes["run.json"] != hashlib.sha256(raw).hexdigest():
        raise ValueError(f"Run changed during inventory at {result}")
    save(folder / "outputs.json", hashes)
    return result, record["wall_s"], hashes


def task_identity(metrics):
    """Within one variant only observations and the output directory may vary."""
    keys = ("inputs", "input_pairing", "ports", "problem", "matrix_fields", "s_matrix_calibration",
            "algorithm", "model", "backend", "effective_preconditioner", "host", "os", "cpu", "threads",
            "solver_version", "build", "runtime", "provenance", "sidecars_bound")
    return {**{k: metrics[k] for k in keys}, "options": {k: v for k, v in metrics["options"].items()
                                                        if k != "outDir"}}


def benchmark(args, flags):
    flags = validate_flags(flags)
    if args.threads < 1 or args.rounds < 1:
        raise ValueError("A positive thread budget and round count are required")
    for value in (args.max_s_error, args.max_time_ratio, args.max_peak_ratio):
        if value is not None and (not math.isfinite(value) or value < 0):
            raise ValueError("Limits must be finite and nonnegative")
    exes = {v: getattr(args, v).resolve(strict=True) for v in VARIANTS}
    digests = {v: sha256(p) for v, p in exes.items()}
    sources = {"--aedt": "aedt_sha256", "--mesh": "mesh_sha256", "--input-pairing": "manifest_sha256"}
    inputs = {key: sha256(Path(flags[flags.index(flag)+1])) for flag, key in sources.items() if flag in flags}
    environment = {"OMP_NUM_THREADS": str(args.threads), "MKL_NUM_THREADS": str(args.threads),
                   "OMP_DYNAMIC": "FALSE", "MKL_DYNAMIC": "FALSE"}
    if "BPFEM_WCAWE_BATCH_WIDTH" in os.environ:
        environment["BPFEM_WCAWE_BATCH_WIDTH"] = os.environ["BPFEM_WCAWE_BATCH_WIDTH"]
    environment.update({key: os.environ.get(key, "") for key in REPRO_ENV})
    warnings = [f"Inherited {key} may change the effective --threads budget"
                for key in ("MKL_DOMAIN_NUM_THREADS", "OMP_THREAD_LIMIT") if environment[key]]
    dest = args.out.resolve()
    dest.mkdir(parents=True)
    save(dest / "plan.json", {"variants": {v: str(p) for v, p in exes.items()},
                              "executables": digests, "inputs": inputs, "flags": flags, "rounds": args.rounds,
                              "environment": environment, "thread_warnings": warnings,
                              "max_s_error": args.max_s_error,
                              "max_time_ratio": args.max_time_ratio, "max_peak_ratio": args.max_peak_ratio})
    rows, errors, exclusions = [], [], set()
    first = None
    tasks = {}
    for index in range(1, args.rounds + 1):
        directory = dest / f"round_{index:02}"
        directory.mkdir()
        results, elapsed, hashes = {}, {}, {}
        for v in order(index):
            print(f"{index}/{args.rounds} {v}", flush=True)
            results[v], elapsed[v], hashes[v] = launch(exes[v], digests[v], directory / v, flags, environment, inputs)
        report, points = compare(results["reference"], results["candidate"],
                                 planned_executables=tuple(digests[v] for v in VARIANTS))
        for v in VARIANTS:
            if "MKL_CBWR" not in report[v]["threads"].get("environment", {}):
                report["timing_exclusions"].append(f"{v}: unrecorded " + ", ".join(REPRO_ENV))
                report["ratios"] = None
        exclusions.update(report["timing_exclusions"])
        error = report["overall"]["maxima"]["complex_abs"]["value"]
        errors.append(error)
        for v in order(index):
            m = report[v]
            if not m["ports"] or m["schema"] != 4:
                raise ValueError("Benchmark requires full S matrices")
            if m["run_sha256"] != hashes[v]["run.json"] or any(
                    sha256(results[v] / k) != hashes[v][k] for k in ("timing.json", "diagnostics.json")):
                raise ValueError(f"{v} publication changed after launch in round {index}")
            task = task_identity(m)
            if tasks.setdefault(v, task) != task:
                raise ValueError(f"{v} task changed during round {index}")
            if first is None:
                first = m["inputs"], report["frequencies_hz"], m["ports"]
            if first != (m["inputs"], report["frequencies_hz"], m["ports"]):
                raise ValueError(f"Problem changed during round {index}")
            rows.append({"round": index, "variant": v, "wall_s": elapsed[v], "pair_max_complex_abs": error,
                         **{k: m[k] for k in ("directory", "run_sha256", "backend", "algorithm", *TIMES[:3],
                                              "offline_build_s", "online_sweep_s", "rom_dimension", "model",
                                              "sidecars_bound", "true_residual_acceptance",
                                              "numeric_factorization_count", "factorized_rhs_solve_count",
                                              "stopping_reason")},
                         **{k: m.get(k) for k in ("lanczos_block_steps", "alps_port_degree", "alps_selection_status",
                                                  "alps_selection_accepted", "alps_selected_count",
                                                  "alps_background_count")}})
        save_comparison(directory / "comparison", report, points)
    summary = evaluate(rows, errors, args.max_s_error, args.max_time_ratio, args.max_peak_ratio, exclusions)
    summary["runs"] = rows
    summary["tasks"] = tasks
    summary["thread_warnings"] = warnings
    with (dest / "runs.csv").open("x", encoding="utf-8", newline="") as f:
        table = csv.DictWriter(f, fieldnames=list(rows[0]))
        table.writeheader()
        table.writerows(rows)
    save(dest / "summary.json", summary)
    print(dest / "summary.json")
    return 1 if summary["failed_limits"] else 0


def main():
    parser = argparse.ArgumentParser(description=__doc__, allow_abbrev=False)
    parser.add_argument("reference", type=Path)
    parser.add_argument("candidate", type=Path)
    parser.add_argument("--rounds", type=int, default=3)
    parser.add_argument("--threads", type=int, required=True)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--max-s-error", type=float, help="Limit the largest absolute complex difference")
    parser.add_argument("--max-time-ratio", type=float, help="Limit the ratio of median frequency-domain times")
    parser.add_argument("--max-peak-ratio", type=float, help="Limit the ratio of median peak working sets")
    argv = sys.argv[1:]
    if "--" not in argv:
        parser.parse_args(argv)
        parser.error("Expected common solver flags after --")
    divider = argv.index("--")
    try:
        return benchmark(parser.parse_args(argv[:divider]), argv[divider + 1:])
    except (OSError, ValueError, KeyError, TypeError, OverflowError) as error:
        parser.error(str(error))


if __name__ == "__main__":
    sys.exit(main())
