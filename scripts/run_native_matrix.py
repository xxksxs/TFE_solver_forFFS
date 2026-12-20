"""Run one fixed-order native N-port benchmark in a new directory and verify its outputs."""

import argparse
import hashlib
import json
import math
import os
from pathlib import Path
import subprocess
import sys
import time

from compare_runs import load_run


WCAWE_MODEL = "tfe_modal_electric_trace_wavenumber_taylor_polynomial"
MODELS = {
    "MGAWE": "chebyshev_lobatto_residual_hermitian",
    "TFE-MGAWE": "tfe_modal_6_139_chebyshev_lobatto_residual_hermitian",
    "PARDISO-WCAWE": WCAWE_MODEL,
    "MUMPS-WCAWE": WCAWE_MODEL,
    "ALPS": "symmetric_block_lanczos_full_projection",
}
THREADS = dict(MKL_NUM_THREADS="4", OMP_NUM_THREADS="4", MKL_DYNAMIC="FALSE", OMP_DYNAMIC="FALSE")


def sha(path):
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for chunk in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def save(path, record):
    with path.open("x", encoding="utf-8") as stream:
        json.dump(record, stream, indent=2, allow_nan=False)
        stream.write("\n")


def command(args):
    cmd = [str(args.exe), "--aedt", str(args.aedt), "--mesh", str(args.mesh),
           "--input-pairing", str(args.input_pairing), "--out", str(args.out),
           "--basis-order", "0", "--sweep-points", str(args.points),
           "--s-output", "matrix", "--no-write-all-fields"]
    if args.method == "MGAWE":
        cmd += ["--port-method", "numerical"]
    else:
        cmd += ["--port-method", "tfe", "--tfe-formulation", "modal", "--tfe-modes-per-port", "1"]
    if args.method.endswith("MGAWE"):
        cmd += ["--sweep", "mgawe", "--mgawe-model", "paper", "--mgawe-points", "3",
                "--mgawe-order", "12", "--mgawe-matrix-degree", "8", "--mgawe-rhs-degree", "8"]
    elif args.method == "ALPS":
        cmd += ["--sweep", "alps", "--alps-model", "block", "--alps-order", "12"]
    else:
        cmd += ["--sweep", "wcawe", "--wcawe-order", "16"]
    if args.method == "MUMPS-WCAWE":
        return cmd + ["--linear-solver", "mumps", "--mumps-mode", "incore"]
    return cmd + ["--linear-solver", "direct", "--pardiso-mode", "incore"]


def expect(record, **fields):
    for key, expected in fields.items():
        actual = record.get(key)
        if type(actual) is not type(expected) or actual != expected:
            raise ValueError(f"{key}: expected {expected!r}, got {actual!r}")


def verify_threads(record):
    expect(record, mkl_max_threads=4, mkl_pardiso_max_threads=4, omp_num_threads_env="4")
    if "environment" in record:  # Older reports only recorded the three limits.
        expect(record["environment"], **{k: THREADS[k] for k in ("MKL_NUM_THREADS", "MKL_DYNAMIC", "OMP_DYNAMIC")})


def verify_wcawe(diag, backend, count, order):
    logical = count * order
    limit = 1e-10
    expect(diag, local_orders=[order] * count, rom_dimension=logical, retained_columns=logical,
           wcawe_breakdown_order=0, wcawe_termination_reason="reached_requested_order",
           wcawe_logical_rhs_count=logical)
    recurrence = diag["wcawe_recurrence_residual_max"]
    if type(recurrence) not in (int, float) or not 0 <= recurrence <= limit:
        raise ValueError(f"{backend}: invalid maximum WCAWE recurrence residual {recurrence!r}")
    solves = diag["wcawe_linear_solves"]
    if not isinstance(solves, list) or len(solves) != logical:
        raise ValueError(f"{backend}: expected {logical} checked WCAWE right-hand sides")
    corrections = 0
    for k, row in enumerate(solves):
        expect(row, incident_channel=k // order + 1, rhs_index=k % order + 1, moment_check=False)
        steps = row["refinement_steps"]
        initial, final = row["initial_relative_residual"], row["final_relative_residual"]
        if (type(steps) is not int or not 0 <= steps <= (2 if backend == "MUMPS" else 0)
                or type(initial) not in (int, float) or not math.isfinite(initial) or initial < 0
                or type(final) not in (int, float) or not 0 <= final <= limit
                or (initial <= limit if steps else initial != final)):
            raise ValueError(f"{backend}: invalid WCAWE correction or residual for RHS {k + 1}")
        corrections += steps
    expect(diag, wcawe_refinement_rhs_count=corrections, factorized_rhs_solve_count=logical + corrections)
    return logical + corrections


def verify(args, hashes):
    folder, = args.out.glob("result_*")
    run = load_run(folder)
    report, timing, diag = run.report, run.timing, run.diagnostics
    expect(report, schema=4, s_output="matrix")
    expect(report["provenance"], executable_sha256=hashes["exe"])
    expect(report["inputs"], aedt_sha256=hashes["aedt"], mesh_sha256=hashes["mesh"])
    pairing = report["input_pairing"]
    expect(pairing, status="matched_manifest", manifest_sha256=hashes["input_pairing"])
    verify_threads(report["threads"])
    frequencies, count = list(run.samples), len(run.ports)
    # load_run verifies all declared digests and compares the compatibility
    # CSV with the first native column. This benchmark also requires that CSV.
    outputs = report["outputs"]
    digests = {"s_matrix.csv": outputs["s_matrix_sha256"],
               "s_matrix_ports.json": outputs["s_matrix_ports_sha256"]}
    if count >= 2:
        if "s_parameters_sha256" not in outputs:
            raise ValueError("Missing first-column compatibility CSV")
        digests["s_parameters.csv"] = outputs["s_parameters_sha256"]
    if any(channel.get("port_type") != "wave" for channel in run.ports):
        raise ValueError("Expected wave ports")
    lo, hi = pairing["start_hz"], pairing["end_hz"]
    if len(frequencies) != args.points or any(
            not math.isclose(f, lo + (hi - lo) * i / (args.points - 1), rel_tol=1e-12)
            for i, f in enumerate(frequencies)):
        raise ValueError("Output grid does not match the paired sweep")

    algorithm = args.method.split("-")[-1].lower()
    backend = "MUMPS" if args.method == "MUMPS-WCAWE" else "PARDISO"
    solver = "mumps" if backend == "MUMPS" else "direct"
    order = 16 if algorithm == "wcawe" else 12
    expansions = [lo, (lo + hi) / 2, hi] if algorithm == "mgawe" else [(lo + hi) / 2]
    expect(diag, algorithm=algorithm, model=MODELS[args.method], requested_order=order)
    actual = diag["expansion_frequencies_hz"]
    if len(actual) != len(expansions) or any(
            not math.isclose(a, b, rel_tol=1e-12) for a, b in zip(actual, expansions)):
        raise ValueError("Unexpected expansion frequencies")
    options = report["options"]
    expect(options, basisOrder="0", sweepPoints=str(args.points), writeAllFields="false",
           sweepStrategy=algorithm, linearSolver=solver, wavePortExtraModes="0",
           portMethod="numerical" if args.method == "MGAWE" else "tfe",
           **{backend.lower() + "Mode": "incore"})
    if args.method != "MGAWE":
        expect(options, tfeFormulation="modal", tfeModesPerPort="1")
    rhs = count * order * len(expansions)
    if algorithm == "mgawe":
        expect(options, mgaweModel="paper", mgaweOrder="12", mgawePointCount="3",
               mgaweMatrixDegree="8", mgaweRhsDegree="8", mgaweAdaptive="false")
        expect(diag, local_orders=[12 * count] * 3)
    elif algorithm == "alps":
        expect(options, alpsModel="block", alpsOrder="12", alpsAdaptive="false")
        if any(options.get(k, "false") != "false" for k in ("alpsPortAdaptive", "alpsEigenAdaptive")):
            raise ValueError("Expected fixed-order ALPS without port or eigenvector adaptation")
    else:
        expect(options, wcaweOrder="16", wcaweCheckMoments="false")
        rhs = verify_wcawe(diag, backend, count, order)
    expect(report, sweep_strategy=algorithm)
    expect(timing, status="ok", algorithm=algorithm, frequency_points=args.points, linear_solver=solver)
    for record in (report, timing):
        expect(record, linear_solver_backend=backend, numeric_factorization_count=len(expansions),
               factorized_rhs_solve_count=rhs)
    return dict(method=args.method, backend=backend, result=str(folder), points=args.points, ports=count,
                complex_samples=args.points * count * count, outputs=digests,
                factorizations=len(expansions), rhs=rhs, rom_dimension=diag["rom_dimension"])


def main():
    parser = argparse.ArgumentParser(description=__doc__, allow_abbrev=False)
    for name in ("exe", "aedt", "mesh", "input-pairing", "out"):
        parser.add_argument("--" + name, type=lambda path: Path(path).resolve(), required=True)
    parser.add_argument("--points", type=int, required=True)
    parser.add_argument("--method", choices=MODELS, required=True)
    args = parser.parse_args()
    if args.points < 2:
        parser.error("--points must be at least 2")
    try:
        args.out.mkdir(parents=True, exist_ok=False)
    except OSError as error:
        parser.error(str(error))
    try:
        hashes = {name: sha(getattr(args, name)) for name in ("exe", "aedt", "mesh", "input_pairing")}
        cmd = command(args)
        env = {k: v for k, v in os.environ.items()
               if not k.upper().startswith(("TEST_", "BPFEM_", "STOP_REFINE_"))}
        env.update(THREADS)
        save(args.out / "launch.json", dict(method=args.method, cmd=cmd, env=THREADS, sha256=hashes))
        with (args.out / "console.log").open("xb") as log:
            start = time.perf_counter()
            process = subprocess.run(cmd, cwd=args.out, env=env, stdout=log, stderr=subprocess.STDOUT)
            elapsed = time.perf_counter() - start
        save(args.out / "process.json", dict(exit=process.returncode, wall_s=elapsed))
        process.check_returncode()
        result = verify(args, hashes)
        save(args.out / "verified.json", result)
    except (OSError, subprocess.SubprocessError, ValueError, KeyError, TypeError, AttributeError) as error:
        save(args.out / "failure.json", dict(error=str(error)))
        print(f"{args.out}: {error}", file=sys.stderr)
        return 1
    print(json.dumps(result))
    return 0


if __name__ == "__main__":
    sys.exit(main())
