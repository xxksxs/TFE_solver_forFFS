"""Independent small-matrix oracle for BP-FEM's rectangular waveguide fixture.

Run with --solver EXE --backend direct (oneMKL) or --backend gmres (native).
Each invocation writes a fresh directory below --out. --reuse accepts a saved
run directory instead of launching any process. Exit 77 if NumPy is absent.
See docs/validation/numerical-stability.md for equations, limits and scope.
"""
import argparse
import csv
import hashlib
import json
import math
import os
import subprocess
import sys
import tempfile
from collections import Counter, defaultdict
from itertools import combinations
from pathlib import Path

# Bound only this process and its children. No persistent environment changes.
for key in ("MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "BLIS_NUM_THREADS"):
    os.environ[key] = "1"
os.environ.update(MKL_DYNAMIC="FALSE", OMP_DYNAMIC="FALSE")

try:
    import numpy as np
except ModuleNotFoundError as exc:
    if exc.name != "numpy":
        raise
    print("SKIP: dense waveguide verification requires optional NumPy", file=sys.stderr)
    sys.exit(77)

FIXTURE = Path(__file__).resolve().parents[1] / "tests/fixtures/rectangular-waveguide"
MESH = FIXTURE / "waveguide.ngmesh"
PROJECT = FIXTURE / "waveguide.aedt"
C0, MU0 = 299792458., 4e-7 * np.pi
# The last band starts 1 Hz above this discrete fixture's first cutoff.
BANDS = {"far": (9e9, 10e9), "offset": (7.5e9, 9e9), "edge": (7484566338.851185, 9e9)}
SWEEPS = {
    "D": "direct",
    "W": "wcawe --wcawe-order 16 --report-true-residual 1e-3 --wcawe-residual-diagnostics",
    "M": "mgawe --mgawe-model paper --mgawe-order 12 --mgawe-points 3 --report-true-residual 1e-3",
    "B": "alps --alps-model block --alps-order 12 --report-true-residual 1e-3",
    "P": "alps --alps-model block --alps-order 12 --report-true-residual 1e-3 --alps-port-adaptive",
    "C": ("alps --alps-model block --alps-order 12 --report-true-residual 1e-3 "
          "--alps-eigen-adaptive --alps-port-adaptive"),
}


def check(ok, message):
    # Active even with python -O.
    if not ok:
        raise ValueError(message)


def maxabs(array):
    result = float(np.max(np.abs(array)))
    check(math.isfinite(result), "nonfinite comparison")
    return result


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def read(path):
    return json.loads(path.read_bytes())


def save(path, data):
    with path.open("x", encoding="utf-8") as stream:
        json.dump(data, stream, indent=2, allow_nan=False, ensure_ascii=False)


def edges(cells):
    return Counter(edge for cell in cells for edge in combinations(cell, 2))


def assemble(vertices, cells, unknowns):
    """Integrate Whitney forms analytically on affine simplices in 2D or 3D."""
    index = {edge: i for i, edge in enumerate(unknowns)}
    stiff = np.zeros((len(index), len(index)))
    mass = np.zeros_like(stiff)
    for ids in cells:
        d = len(ids) - 1
        xyz = np.array([vertices[i][:d] for i in ids])
        if d == 2:
            check(len({vertices[i][2] for i in ids}) == 1, "expected constant-z end faces")
        volume = abs(np.linalg.det(xyz[1:] - xyz[0])) / math.factorial(d)
        gradients = np.zeros((d + 1, 3))
        gradients[:, :d] = np.linalg.inv(np.column_stack([np.ones(d + 1), xyz]))[1:].T
        terms = []
        for i, j in combinations(range(d + 1), 2):
            k = index.get((ids[i], ids[j]))
            if k is None:
                continue
            # W_ij = L_i grad(L_j) - L_j grad(L_i). IDs increase along every edge.
            coeff = np.zeros_like(gradients)
            coeff[i], coeff[j] = gradients[j], -gradients[i]
            terms.append((k, coeff, 2 * np.cross(gradients[i], gradients[j])))
        # Integral of L_i L_j = volume * (1 + delta_ij) / ((d+1)(d+2)).
        weight = volume * (1 + np.eye(d + 1)) / ((d + 1) * (d + 2))
        for i, wi, ci in terms:
            for j, wj, cj in terms:
                stiff[i, j] += volume * (ci @ cj)
                mass[i, j] += np.sum((weight @ wi) * wj)
    return stiff, mass


def first_mode(vertices, faces):
    free = sorted(edge for edge, count in edges(faces).items() if count == 2)
    stiff, mass = assemble(vertices, faces, free)
    inv = np.linalg.inv(np.linalg.cholesky(mass))
    vals, basis = np.linalg.eigh(inv @ stiff @ inv.T)
    # Four interior nodes generate this mesh's four gradient null modes.
    check(len(free) == 21 and maxabs(vals[:4]) < 1e-7 and vals[4] > 1e3, "port spectrum")
    modes = inv.T @ basis[:, 4:]
    check(maxabs(modes.T @ mass @ modes - np.eye(17)) < 1e-12, "port mass orthogonality")
    u = modes[:, 0]
    a, b = stiff @ u, vals[4] * (mass @ u)
    residual = np.linalg.norm(a - b) / (np.linalg.norm(a) + np.linalg.norm(b))
    check(residual < 1e-12, f"port eigen residual {residual}")
    return free, u, mass @ u, vals[4], float(residual)


def system():
    text = MESH.read_text(encoding="ascii")
    # Limit the dense work to this exact tiny geometry, independent of LF/CRLF.
    check(hashlib.sha256(text.encode()).hexdigest() ==
          "e70ad8659591d942f1be668922b1d17dd51687005382fae017789f651031efed",
          "unexpected mesh, only the repository 216-tetrahedron fixture is supported")
    vertices, volume, faces = {}, [], defaultdict(list)
    for line in text.splitlines():
        row = line.split()
        if row[0] == "pid":
            vertices[int(row[1])] = list(map(float, row[-3:]))  # stored in metres
        elif row[0] == "seid":
            faces[int(row[3])].append(tuple(sorted(map(int, row[-3:]))))
        elif row[0] == "veid":
            volume.append(tuple(sorted(map(int, row[-4:]))))
    # Eliminate PEC exactly instead of retaining rows with a unit diagonal.
    active = sorted(set(edges(volume)) - set(edges(faces[3])))
    check(len(volume) == 216 and len(active) == 205, "unexpected PEC/free edges")
    stiff, mass = assemble(vertices, volume, active)
    modes, traces = np.zeros((205, 2)), np.zeros((205, 2))
    trace_rows, kc2, residuals = [], [], []
    for i in range(2):
        dofs, u, b, value, residual = first_mode(vertices, faces[i + 1])
        ix = [active.index(edge) for edge in dofs]
        trace_rows.append(ix)
        modes[ix, i], traces[ix, i] = u, b
        kc2.append(value)
        residuals.append(residual)
    # Both end meshes are identically oriented, so their arbitrary eigenvector
    # signs must agree. Never infer a sign from the solver S parameters.
    check(maxabs(modes[trace_rows[0], 0] - modes[trace_rows[1], 1]) < 1e-12, "port signs")
    check(maxabs(traces.T @ modes - np.eye(2)) < 1e-12, "trace normalization")
    interior = sorted(set(range(205)) - set(trace_rows[0] + trace_rows[1]))
    transform = np.column_stack([np.eye(205)[:, interior], modes])
    check(transform.shape == (205, 165), "modal TFE dimension")
    blocks = {"num": (stiff, mass, traces),
              "tfe": (transform.T @ stiff @ transform, transform.T @ mass @ transform,
                      np.eye(165)[:, -2:])}
    return blocks, np.array(kc2), residuals


def waves(f, kc2):
    omega = 2 * np.pi * f
    beta = np.sqrt((omega / C0)**2 - kc2)
    return beta, np.sqrt(omega * MU0 / beta), 1j * omega * MU0


def electric(f, block, kc2):
    stiff, mass, trace = block
    beta, scale, _ = waves(f, kc2)
    norm = np.sqrt(2) * scale
    matrix = stiff - (2 * np.pi * f / C0)**2 * mass + 1j * (trace * beta) @ trace.T
    rhs = trace * (2j * beta * norm)
    return matrix, rhs, trace.T / norm[:, None]


def compact(f, block, kc2, fitted=None):
    stiff, mass, _ = block
    _, scale, load = waves(f, kc2)
    diag = np.r_[np.ones(len(stiff) - 2), scale if fitted is None else fitted]
    matrix = (stiff - (2 * np.pi * f / C0)**2 * mass) * diag[:, None] * diag[None, :]
    matrix = matrix.astype(complex)
    matrix[-2:, -2:] += np.eye(2) * load
    rhs = np.zeros((len(stiff), 2), complex)
    rhs[-2:] = np.eye(2) * 2 * load
    return matrix, rhs, np.eye(len(stiff))[-2:]


def chebyshev(grid, block, kc2, fit_scale):
    # Full-order interpolation via a Chebyshev-Vandermonde solve, independent
    # of the production DCT-I. Drop T8 for adaptive ALPS's degree-7 port fit.
    degree = 7 if fit_scale else 8
    xi = np.cos(np.pi * np.arange(9) / 8)
    center, half = (grid[0] + grid[-1]) / 2, (grid[-1] - grid[0]) / 2
    nodes = center + half * xi
    vand = np.polynomial.chebyshev.chebvander(xi, 8)
    basis = np.polynomial.chebyshev.chebvander((grid - center) / half, 8)
    basis[:, degree + 1:] = 0
    weights = np.linalg.solve(vand.T, basis.T).T
    check(maxabs(weights.sum(axis=1) - 1) < 1e-12, "interpolation of constants")
    if fit_scale:
        fit = weights @ np.array([waves(f, kc2)[1] for f in nodes])
        check(np.all(fit > 0), "nonpositive port scale")
        return [compact(f, block, kc2, d) for f, d in zip(grid, fit)]
    # Interpolate the full matrix. The RHS is linear in frequency here.
    samples = np.array([compact(f, block, kc2)[0] for f in nodes])
    matrices = np.tensordot(weights, samples, axes=1)
    return [(a, *compact(f, block, kc2)[1:]) for f, a in zip(grid, matrices)]


def taylor(grid, block, kc2):
    """Full electric system, independent binomial expansion through t^15."""
    stiff, mass, trace = block
    f0 = (grid[0] + grid[-1]) / 2
    beta0, scale0, _ = waves(f0, kc2)

    def series(ratio, exponent):
        return np.r_[1., np.cumprod([ratio * (exponent - j + 1) / j for j in range(1, 16)])]

    def product(left, right):
        return np.convolve(left, right)[:16]

    # beta ~ [(f-fc)(f+fc)]^1/2. The excitation is proportional to sqrt(f*beta).
    cutoff = C0 * np.sqrt(kc2) / (2 * np.pi)

    def factor(fc, exponent):
        return product(series(f0 / (f0 - fc), exponent), series(f0 / (f0 + fc), exponent))

    y = beta0[:, None] * np.array([factor(fc, .5) for fc in cutoff])
    b = (2j * beta0 * np.sqrt(2) * scale0)[:, None] * np.array(
        [product(series(1., .5), factor(fc, .25)) for fc in cutoff])
    models = []
    for f in grid:
        powers = ((f - f0) / f0)**np.arange(16)
        a = stiff - (2 * np.pi * f / C0)**2 * mass + 1j * (trace * (y @ powers)) @ trace.T
        models.append((a, trace * (b @ powers), electric(f, block, kc2)[2]))
    return models


def project_text(band):
    start, stop = BANDS[band]
    source = PROJECT.read_text(encoding="ascii")
    check(source.count("NumModes=2") == 2, "unexpected input port mode count")
    source = source.replace("NumModes=2", "NumModes=1")
    for token, hz in zip(("9.5GHz", "9GHz", "10GHz"), ((start + stop) / 2, start, stop)):
        check(source.count(token) == 1, f"missing project field {token}")
        source = source.replace(token, f"{hz:.17g}Hz")
    check(source.count("RangeCount=5") == 1, "missing frequency count")
    return source.replace("RangeCount=5", "RangeCount=9")


def load_matrix(directory, grid):
    values = np.full((9, 2, 2), np.nan, complex)
    positions = {f: idx for idx, f in enumerate(grid)}
    seen = set()
    with (directory / "s_matrix.csv").open(encoding="utf-8", newline="") as stream:
        for row in csv.DictReader(stream):
            freq = float(row["freq_Hz"])
            i, j = int(row["receive_channel"]), int(row["incident_channel"])
            check(freq in positions and i in (1, 2) and j in (1, 2), f"invalid channel {row}")
            key = positions[freq], i - 1, j - 1
            check(key not in seen, f"duplicate {key}")
            seen.add(key)
            values[key] = complex(float(row["S_real"]), float(row["S_imag"]))
    check(np.isfinite(values).all(), f"nonfinite or missing S values in {directory}")
    return values


def run_case(args, root, tag, project, mode, method, grid, cutoff, binary_hash):
    folder = root / tag
    port = ["numerical"] if mode == "num" else [
        "tfe", "--tfe-formulation", "modal", "--tfe-modes-per-port", "1"]
    flags = ["--basis-order", "0", "--s-output", "matrix", "--no-write-all-fields",
             "--linear-solver", args.backend, "--tolerance", "1e-10",
             "--port-method", *port, "--sweep", *SWEEPS[method].split()]
    if args.backend == "gmres":
        flags += ["--gmres-restart", "300", "--precon", "jacobi"]
    if args.solver:
        folder.mkdir()
        cmd = [str(args.solver), "--aedt", str(project), "--mesh", str(MESH),
               "--out", str(folder), *flags]
        save(folder / "command.json", cmd)
        with (folder / "cli.log").open("xb") as log:
            result = subprocess.run(cmd, cwd=folder, stdout=log, stderr=subprocess.STDOUT,
                                    timeout=120, check=False)
        check(result.returncode == 0, f"solver exit {result.returncode} in {folder / 'cli.log'}")
    directory, = folder.glob("result_*")
    run = read(directory / "run.json")
    check(run["status"] == "ok" and run["s_output"] == "matrix" and
          run["s_matrix_port_count"] == 2 and run["argv"][7:] == flags, f"{tag} options")
    check(run["inputs"]["aedt_sha256"] == digest(project) and
          run["inputs"]["mesh_sha256"] == digest(MESH), f"{tag} input identity")
    provenance = run["provenance"]
    executable = provenance["executable_sha256"].lower()
    check(len(executable) == 64 and (not binary_hash or executable == binary_hash), f"{tag} executable")
    expected = "PARDISO" if args.backend == "direct" else "GMRES"
    check(run["linear_solver_backend"] == expected and
          run["sweep_strategy"] == SWEEPS[method].split()[0], f"{tag} strategy/backend")
    problem = run["problem"]
    check(problem["active_tetrahedra"] == 216 and problem["local_dofs"] == 6 and
          problem["system_rows_min"] == problem["system_rows_max"] == (361 if mode == "num" else 165),
          f"{tag} mesh and dimension")
    for file, key in (("s_matrix.csv", "s_matrix_sha256"),
                      ("s_matrix_ports.json", "s_matrix_ports_sha256")):
        check(digest(directory / file) == run["outputs"][key], f"{tag} hash mismatch for {file}")
    ports = read(directory / "s_matrix_ports.json")
    check(ports["normalization"] == "modal_power_wave" and
          ports["reference_plane"] == "ngmesh_port_face" and
          ports["incident_power_w"] == 1 and ports["incident_phase_deg"] == 0 and
          len(ports["channels"]) == 2, f"{tag} wave convention")
    for i, channel in enumerate(ports["channels"], 1):
        check(channel["channel"] == channel["aedt_port_id"] == channel["face_id"] == i and
              channel["mode_index"] == 1 and channel["polarity"] == "solver_native" and
              abs(channel["cutoff_hz"] - cutoff[i - 1]) < 1e-3, f"{tag} port {i}")
    check(run["sidecars_sha256"]["diagnostics.json"] == digest(directory / "diagnostics.json"),
          f"{tag} diagnostic identity")
    diag = read(directory / "diagnostics.json")
    if method == "D":
        statistics = run["sweep"]
        check(len(statistics) == 9 and all(
            r["freq_hz"] == f and r["linear_solve_status"] == "converged" and
            0 <= r["residual"] <= 1e-10 for r, f in zip(statistics, grid)), f"{tag} linear solve")
        samples = diag.get("residual_samples")
        if samples or not args.legacy_diagnostics:
            check(isinstance(samples, list), f"{tag} missing aggregate Direct diagnostics")
            check(len(samples) == len(grid), f"{tag} missing aggregate Direct diagnostics")
            for row, sample in zip(statistics, samples):
                f = row["freq_hz"]
                near = any(abs(f**2 - fc**2) <= 1e-8 * max(f**2, fc**2) for fc in cutoff)
                check(sample["frequency_hz"] == f and sample["near_cutoff"] == near and
                      sample["true_relative_residual"] == row["residual"], f"{tag} Direct at {f:g} Hz")
    return load_matrix(directory, grid), diag, executable


def reduced(method, grid, block, kc2, diag):
    exact = electric if method == "W" else compact
    full = [exact(f, block, kc2) for f in grid]
    if method == "W":
        check(diag["local_orders"] == [16, 16], "WCAWE order per excitation")
        models = taylor(grid, block, kc2)
    elif method == "B":
        models = full
    else:
        if method in ("P", "C"):
            check(diag["alps_port_fit"]["degree"] == 7, "unexpected ALPS port fit degree")
        if method == "C":
            check(diag["alps_eigen_selection"]["status"] == "selected",
                  "this fixture expects adaptive selection, check for fallback")
        models = chebyshev(grid, block, kc2, method in ("P", "C"))
    check(len(diag["residual_samples"]) == 9, "missing ROM diagnostics")
    rows, reference = [], []
    for f, model, original, sample in zip(grid, models, full, diag["residual_samples"]):
        a, b, readout = model
        solution = np.linalg.solve(a, b)
        reference.append(readout @ solution - np.eye(2))
        residual = []
        for matrix, rhs, _ in (model, original):
            residual.append(float(np.max(np.max(abs(matrix @ solution - rhs), axis=0)
                                         / np.max(abs(rhs), axis=0))))
        reported = sample["true_relative_residual"]
        # C also compresses the basis. Its internal field can differ even if
        # the response agrees. P isolates the port fit at fixed block order.
        bound = 1e-3 * max(1e-3, residual[1]) if method == "C" else 1e-8
        check(sample["frequency_hz"] == f and not sample["zero_rhs"] and
              not sample["near_cutoff"] and 0 <= reported and abs(reported - residual[1]) < bound
              and (reported <= 1e-3) == (residual[1] <= 1e-3),
              f"{method} exact-system residual at {f} Hz, {reported} vs {residual[1]}")
        check(residual[0] < 1e-10, f"{method} dense solve at {f} Hz")
        if method == "W":
            check(0 <= sample["taylor_relative_residual"] < 1e-8, f"WCAWE model at {f} Hz")
        rows.append({"model_residual": residual[0], "exact_residual": residual[1],
                     "reported_exact": reported, "reported_taylor": sample["taylor_relative_residual"]})
    status = "met" if method == "B" else "unmet"
    check(diag["true_residual_acceptance"] == status and diag["true_residual_tolerance"] == 1e-3,
          f"{method} expected {status} at 1e-3")
    return np.array(reference), rows


def verify(args, out):
    root = args.reuse or out
    binary_hash = digest(args.solver) if args.solver else None
    blocks, kc2, residuals = system()
    cutoff = C0 * np.sqrt(kc2) / (2 * np.pi)
    records, summary = [], {}
    for band, endpoints in BANDS.items():
        if args.backend == "gmres" and band != "far":
            continue
        grid = np.linspace(*endpoints, 9)
        project = root / (band + ".aedt")
        if not args.reuse:
            project.write_text(project_text(band), encoding="ascii")
        check(project.read_text(encoding="ascii") == project_text(band), f"{band} input mismatch")
        for mode, block in blocks.items():
            if args.backend == "gmres" and mode != "num":
                continue
            exact = electric if mode == "num" else compact
            dense = np.array([r @ np.linalg.solve(a, b) - np.eye(2)
                              for a, b, r in (exact(f, block, kc2) for f in grid)])
            methods = "DWMBPC" if (band, mode) == ("offset", "tfe") else "D"
            for method in methods:
                tag = band + mode + method
                actual, diag, binary_hash = run_case(args, root, tag, project, mode, method,
                                                     grid, cutoff, binary_hash)
                if method == "D":
                    expected, samples = dense, [{} for _ in grid]
                    limit = 1e-8 if args.backend == "gmres" else (2e-6 if band == "edge" else 1e-10)
                else:
                    expected, samples = reduced(method, grid, block, kc2, diag)
                    limit = 1e-7 if method == "C" else 1e-8
                error = maxabs(actual - expected)
                model_error = maxabs(expected - dense)
                print(f"{tag}: solver vs model {error:.6g}, model vs exact {model_error:.6g}")
                check(error <= limit, f"{tag} max complex S difference {error} > {limit}")
                summary[tag] = {"solver_vs_model": error, "limit": limit,
                                "model_vs_exact": model_error, "solver_vs_exact": maxabs(actual - dense)}
                for n, freq in enumerate(grid):
                    for i, j in np.ndindex(2, 2):
                        records.append({"case": tag, "freq_Hz": freq, "receive": i + 1, "incident": j + 1,
                                        **{f"{label}_{part}": getattr(array[n, i, j], part)
                                           for label, array in (("solver", actual), ("model", expected),
                                                                ("exact", dense)) for part in ("real", "imag")},
                                        **samples[n]})
    with (out / "aligned.csv").open("x", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, list(dict.fromkeys(key for row in records for key in row)))
        writer.writeheader()
        writer.writerows(records)
    return {"status": "ok", "backend": args.backend, "legacy_diagnostics": args.legacy_diagnostics,
            "inputs": str(root), "mesh_sha256": digest(MESH), "executable_sha256": binary_hash,
            "python": sys.version, "numpy": np.__version__, "cutoff_hz": cutoff.tolist(),
            "eigen_residuals": residuals, "cases": summary, "rows": len(records),
            "aligned_sha256": digest(out / "aligned.csv")}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    source = parser.add_mutually_exclusive_group(required=True)
    source.add_argument("--solver", type=Path)
    source.add_argument("--reuse", type=Path, help="read-only run directory from a previous invocation")
    parser.add_argument("--backend", choices=("direct", "gmres"), default="direct")
    parser.add_argument("--out", type=Path, required=True, help="parent for a new directory")
    parser.add_argument("--legacy-diagnostics", action="store_true",
                        help="only for --reuse with pre-aggregate Direct diagnostics")
    args = parser.parse_args()
    if args.legacy_diagnostics and not args.reuse:
        parser.error("--legacy-diagnostics requires --reuse")
    if args.solver:
        args.solver = args.solver.resolve(strict=True)
    if args.reuse:
        args.reuse = args.reuse.resolve(strict=True)
        if args.out.resolve().is_relative_to(args.reuse):
            parser.error("--out must stay outside the read-only --reuse tree")
    args.out.mkdir(parents=True, exist_ok=True)
    out = Path(tempfile.mkdtemp(dir=args.out.resolve(), prefix="dense-"))
    print(f"Output: {out}", flush=True)
    try:
        with np.errstate(divide="raise", invalid="raise", over="raise"):
            report = verify(args, out)
    except Exception as exc:
        save(out / "failure.json", {"status": "failed", "error": str(exc)})
        raise
    save(out / "summary.json", report)


if __name__ == "__main__":
    main()
