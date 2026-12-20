"""Check the S-parameter bytes against their producing run report."""

import csv
import hashlib
import io
import json
import math
import re


def _verify_output_hash(report, key, data, path, label):
    outputs = report.get("outputs")
    expected = outputs.get(key) if isinstance(outputs, dict) else None
    if not isinstance(expected, str) or not re.fullmatch("[0-9a-fA-F]{64}", expected):
        raise ValueError(f"{path}: missing or invalid recorded {label} SHA-256")
    digest = hashlib.sha256(data).hexdigest()
    if digest != expected.lower():
        raise ValueError(f"{path}: {label} SHA-256 differs from run.json")
    return digest


def read_run_metadata(report, directory):
    """Read the very bytes that are verified. Older run reports did not bind sidecars."""
    algorithm = report.get("sweep_strategy")
    required = {"timing.json", "diagnostics.json"}
    paths = {name: directory / name for name in required}
    if "sidecars_sha256" in report:
        # Derive paths from known outputs, never use a name supplied in a report as a path.
        hashes = report["sidecars_sha256"]
        if (directory / "basis_condition.csv").exists():
            paths["basis_condition.csv"] = directory / "basis_condition.csv"
        count = report.get("s_matrix_port_count", 0)
        if type(count) is not int or count < 0:
            raise ValueError(f"{directory}: invalid sidecar port count")
        for entry in directory.iterdir():
            if not entry.name.startswith("incident_"):
                continue
            for file in ("diagnostics.json", "basis_condition.csv"):
                path = entry / file
                if path.exists():
                    match = re.fullmatch(r"incident_([1-9][0-9]*)", entry.name)
                    if not match or int(match.group(1)) > count:
                        raise ValueError(f"{path}: invalid incident sidecar")
                    paths[f"{entry.name}/{file}"] = path
        # Mirror captureRunSidecars. Removing a file and its digest together must
        # not silently turn a partial solve into a complete matrix publication.
        # Check the count before building any range from an untrusted report.
        if (not isinstance(hashes, dict) or set(hashes) != set(paths)
                or (count > len(paths) and algorithm != "vf")):
            raise ValueError(f"{directory}: missing or unexpected sidecar SHA-256 entry")
        expected = set(required)
        if algorithm != "vf":
            expected.update(f"incident_{i}/diagnostics.json" for i in range(1, count + 1))
        if algorithm == "wcawe":
            if count:
                expected.update(f"incident_{i}/basis_condition.csv" for i in range(1, count + 1))
            else:
                expected.add("basis_condition.csv")
        if set(paths) != expected:
            raise ValueError(f"{directory}: missing or unexpected sidecar {sorted(set(paths) ^ expected)}")
    elif "argv" in report or "problem" in report:
        raise ValueError(f"{directory}: missing sidecar SHA-256 table")
    else:
        hashes = None

    raw, digests = {}, {}
    for name, path in paths.items():
        if path.is_symlink() or (path.parent != directory and path.parent.is_symlink()):
            raise ValueError(f"{path}: symbolic link is not a regular sidecar")
        data = path.read_bytes()
        if not data:
            raise ValueError(f"{path}: empty sidecar")
        if hashes is not None:
            digests[name] = _verify_output_hash({"outputs": hashes}, name, data, path, "sidecar")
        if name in required:
            raw[name] = data
        elif name.endswith("/diagnostics.json"):
            incident = json.loads(data)
            if (not isinstance(incident, dict) or incident.get("algorithm") != algorithm
                    or incident.get("reduced_solve_succeeded") is not True):
                raise ValueError(f"{path}: incident diagnostics disagree with the successful run")
    timing = json.loads(raw["timing.json"].decode("utf-8"))
    diagnostics = json.loads(raw["diagnostics.json"].decode("utf-8"))
    if (not isinstance(timing, dict) or not isinstance(diagnostics, dict) or not algorithm
            or timing.get("status") != "ok" or timing.get("algorithm", algorithm) != algorithm
            or diagnostics.get("algorithm") != algorithm or diagnostics.get("reduced_solve_succeeded") is not True):
        raise ValueError("Timing or solver diagnostics disagree with the successful run")
    # RunReportJson writes the same phases and solve counters to both files.
    # The two documents have independent schema numbers, including in old runs.
    for key in sorted((timing.keys() & report.keys()) - {"schema"}):
        if timing[key] != report[key]:
            raise ValueError(f"{directory}: inconsistent {key} in run.json and timing.json")
    options = report.get("options", {})
    for key, option in (("basis_order", "basisOrder"), ("max_sweep_points", "maxSweepPoints"),
                        ("linear_solver", "linearSolver"), ("pardiso_mode", "pardisoMode"),
                        ("mumps_mode", "mumpsMode"), ("iterative_spmv", "iterativeSpmv"),
                        ("preconditioner", "preconditioner"), ("schwarz_local_solver", "schwarzLocalSolver")):
        if key in timing and option in options and timing[key] != options[option]:
            raise ValueError(f"{directory}: inconsistent timing {key} and option {option}")
    for key, value in timing.items():
        if key.endswith(("_count", "_max")) or key in ("frequency_points", "estimated_solver_peak_kib"):
            if type(value) is not int or value < 0:
                raise ValueError(f"{directory}: invalid timing {key}")
        elif key.endswith(("_s", "_mb")) and not _finite_nonnegative(value):
            raise ValueError(f"{directory}: invalid timing {key}")
    phases = timing.get("phases", [])
    if not isinstance(phases, list) or any(not isinstance(p, dict) or not _finite_nonnegative(p.get("elapsed_s"))
                                           for p in phases):
        raise ValueError(f"{directory}: invalid phase or elapsed_s")
    return timing, diagnostics, raw["diagnostics.json"], digests


def _finite_nonnegative(value):
    return type(value) in (float, int) and math.isfinite(value) and value >= 0


def verify_s_parameters(report, data, path, *, allow_legacy=False):
    schema = report.get("schema", 1)
    if type(schema) is not int or schema not in (1, 2, 3, 4):
        raise ValueError(f"{path}: unsupported run report schema")
    if schema < 3:
        if "outputs" in report:
            raise ValueError(f"{path}: output hashes require run report schema 3")
        if allow_legacy:
            return None
        raise ValueError(f"{path}: legacy report has no output hash; use --allow-legacy")

    if schema == 4 and report.get("s_output") != "matrix":
        raise ValueError(f"{path}: invalid schema-4 output kind")
    return _verify_output_hash(report, "s_parameters_sha256", data, path, "S-parameter")


def verify_calibrated_matrix(report, directory, ports=None):
    name = "s_matrix_calibrated.csv"
    key = "s_matrix_calibrated_sha256"
    path = directory / name
    calibration = report.get("s_matrix_calibration")
    if key not in report["outputs"] and not path.exists() and calibration is None:
        return {}
    if not path.is_file():
        raise ValueError(f"{path}: missing calibrated S-matrix")
    data = path.read_bytes()
    digest = _verify_output_hash(report, key, data, path, "calibrated S-matrix")
    if calibration is not None or "sidecars_sha256" in report:
        count = report["s_matrix_port_count"]
        if not isinstance(calibration, list) or len(calibration) != count:
            raise ValueError(f"{path}: incomplete S-matrix calibration")
        modern = "sidecars_sha256" in report
        if ports is None:
            _, ports, _, _ = read_s_matrix(report, directory)
        active = False
        for i, entry in enumerate(calibration, 1):
            if not isinstance(entry, dict) or type(entry.get("channel")) is not int or entry["channel"] != i:
                raise ValueError(f"{path}: invalid calibration channel {i}")
            if modern and "target_reference_ohm" not in entry:
                raise ValueError(f"{path}: missing target_reference_ohm for channel {i}")
            shift, target = entry.get("shift_toward_device_m"), entry.get("target_reference_ohm")
            if (type(shift) not in (int, float) or not math.isfinite(shift)
                    or target is not None and (not _finite_nonnegative(target) or target == 0)):
                raise ValueError(f"{path}: invalid calibration reference for channel {i}")
            if shift and ports["channels"][i - 1].get("port_type") == "lumped":
                raise ValueError(f"{path}: reference plane shift at lumped channel {i}")
            active |= bool(shift) or target is not None
        if modern and not active:
            raise ValueError(f"{path}: calibrated export with no active reference transform")
        _read_matrix_rows(path, data, [point["freq_hz"] for point in report["sweep"]], count)
    return {name: digest}


def verify_vf_outputs(report, directory, diagnostics, diagnostics_bytes):
    diagnostics_path = directory / "diagnostics.json"
    digests = {"diagnostics.json": _verify_output_hash(
        report, "vf_diagnostics_sha256", diagnostics_bytes, diagnostics_path, "VF diagnostics")}
    experiment_files = {
        "vf_full_order_samples.csv": "vf_full_order_samples_sha256",
        "vf_full_order_sample_timing.csv": "vf_full_order_sample_timing_sha256",
        "vf_derivative_check.csv": "vf_derivative_check_sha256",
        "vf_model.json": "vf_model_sha256",
        "fit_slope_matrix.csv": "fit_slope_matrix_sha256",
        "vf_slope_stats.csv": "vf_slope_stats_sha256",
    }
    model = diagnostics.get("model")
    is_diagnostic = model in ("full_order_frequency_derivative", "full_order_frequency_reference")
    required = set()
    if is_diagnostic:
        required.update(("vf_full_order_samples.csv", "vf_full_order_sample_timing.csv"))
        if model == "full_order_frequency_derivative":
            required.add("vf_derivative_check.csv")
    slope_mode = diagnostics.get("fit_slope_mode")
    if slope_mode is not None:
        required.add("vf_model.json")
        if slope_mode in ("all", "cost"):
            required.update(("fit_slope_matrix.csv", "vf_slope_stats.csv"))
    for name, key in experiment_files.items():
        path = directory / name
        if name in required or key in report["outputs"] or path.exists():
            if not path.is_file():
                raise ValueError(f"{path}: missing VF experimental output")
            digests[name] = _verify_output_hash(report, key, path.read_bytes(), path, "VF experimental output")
    if is_diagnostic:
        return digests
    for kind in ("training", "validation", "probe"):
        name = f"fit_{kind}_matrix.csv"
        key = f"fit_{kind}_matrix_sha256"
        path = directory / name
        legacy_probe = kind == "probe" and diagnostics.get("fit_sampling_mode") != "adaptive-probe"
        frequencies = diagnostics.get(f"fit_{kind}_frequencies_hz", [] if legacy_probe else None)
        if not isinstance(frequencies, list) or (kind == "training" and not frequencies):
            raise ValueError(f"{directory}: invalid VF {kind} frequencies")
        if frequencies:
            if not path.is_file():
                raise ValueError(f"{path}: missing VF sample matrix")
            if any(type(f) not in (int, float) or not math.isfinite(f) or f <= 0
                   or (i > 0 and f <= frequencies[i - 1]) for i, f in enumerate(frequencies)):
                raise ValueError(f"{path}: invalid VF {kind} frequencies")
            data = path.read_bytes()
            digests[name] = _verify_output_hash(report, key, data, path, f"VF {kind} matrix")
            _read_matrix_rows(path, data, frequencies, report["s_matrix_port_count"])
        elif key in report["outputs"] or path.exists():
            raise ValueError(f"{path}: VF samples present without corresponding frequency diagnostics")
    return digests


def read_compatibility_csv(run, report, matrices=None):
    required = ("freq_Hz", "S11_real", "S11_imag", "S21_real", "S21_imag")
    csv_path = run / "s_parameters.csv"
    csv_bytes = csv_path.read_bytes()
    digest = verify_s_parameters(report, csv_bytes, csv_path)
    with io.TextIOWrapper(io.BytesIO(csv_bytes), encoding="utf-8", newline="") as stream:
        reader = csv.DictReader(stream)
        headers = reader.fieldnames or []
        if len(headers) != len(set(headers)) or not set(required).issubset(headers):
            raise ValueError("S-parameter CSV is missing required complex columns or has duplicate headers")
        checked = (*required, *(key for key in ("S11_dB", "S21_dB") if key in headers))
        frequencies, samples = [], []
        for number, row in enumerate(reader, 2):
            try:
                values = [float(row[key]) for key in checked]
            except (TypeError, ValueError) as error:
                raise ValueError(f"Incomplete or invalid S-parameter values at CSV line {number}") from error
            if None in row or not all(math.isfinite(value) for value in values):
                raise ValueError(f"Invalid or non-finite S-parameter values at CSV line {number}")
            frequency = values[0]
            if frequency <= 0 or (frequencies and frequency <= frequencies[-1]):
                raise ValueError("S-parameter frequencies must be positive and strictly increasing")
            sample = [complex(*values[1:3]), complex(*values[3:5])]
            if matrices is not None:
                i = len(frequencies)
                if i >= len(matrices) or sample != matrices[i][:2]:
                    raise ValueError("Compatibility CSV differs from the first S-matrix column")
            frequencies.append(frequency)
            samples.append(sample)
    grid = [point["freq_hz"] for point in report["sweep"]]
    if not frequencies or frequencies != grid or any(type(f) not in (int, float) for f in grid):
        raise ValueError("S-parameter frequency samples differ from the successful report")
    return frequencies, samples, digest


def read_s_matrix(report, directory):
    """Verify the schema-4 port table and matrix and return each column-major sample."""
    if (type(report.get("schema")) is not int or report["schema"] != 4
            or report.get("s_output") != "matrix" or report.get("status") != "ok"):
        raise ValueError(f"{directory}: expected a successful schema-4 S-matrix run")
    count = report.get("s_matrix_port_count")
    if type(count) is not int or count <= 0:
        raise ValueError(f"{directory}: invalid S-matrix port count")

    digests = {}
    data = {}
    for name, key in (("s_matrix.csv", "s_matrix_sha256"), ("s_matrix_ports.json", "s_matrix_ports_sha256")):
        file = directory / name
        data[name] = file.read_bytes()
        digests[name] = _verify_output_hash(report, key, data[name], file, "S-matrix")

    ports = json.loads(data["s_matrix_ports.json"])
    if not isinstance(ports, dict):
        raise ValueError(f"{directory}: invalid S-matrix port table")
    channels = ports.get("channels")
    if (type(ports.get("schema")) is not int or ports["schema"] != 1 or ports.get("normalization") != "modal_power_wave"
            or ports.get("reference_plane") != "ngmesh_port_face"
            or type(ports.get("incident_power_w")) not in (int, float) or ports["incident_power_w"] != 1
            or type(ports.get("incident_phase_deg")) not in (int, float) or ports["incident_phase_deg"] != 0
            or not isinstance(channels, list) or len(channels) != count):
        raise ValueError(f"{directory}: invalid S-matrix port table")
    previous_id = -1
    faces = set()
    for index, channel in enumerate(channels, 1):
        if not isinstance(channel, dict):
            raise ValueError(f"{directory}: invalid S-matrix metadata for channel {index}")
        port_id = channel.get("aedt_port_id")
        face = channel.get("face_id")
        cutoff = channel.get("cutoff_hz")
        if (type(channel.get("channel")) is not int or channel["channel"] != index
                or type(port_id) is not int or port_id <= previous_id
                or type(face) is not int or face < 0 or face in faces
                or type(channel.get("mode_index")) is not int or channel["mode_index"] != 1
                or not isinstance(channel.get("port_name"), str)
                or type(cutoff) not in (int, float) or not math.isfinite(cutoff) or cutoff < 0):
            raise ValueError(f"{directory}: invalid S-matrix metadata for channel {index}")
        if channel.get("port_type", "wave") not in ("wave", "lumped"):
            raise ValueError(f"{directory}: invalid port_type for channel {index}")
        if channel.get("polarity", "solver_native") not in ("solver_native", "integration_line"):
            raise ValueError(f"{directory}: invalid polarity for channel {index}")
        if channel.get("port_type") == "lumped":
            reference = channel.get("native_reference_ohm")
            if not _finite_nonnegative(reference) or reference == 0:
                raise ValueError(f"{directory}: invalid native reference for channel {index}")
        previous_id = port_id
        faces.add(face)

    frequencies = [point["freq_hz"] for point in report.get("sweep", [])]
    cutoff_max = max(channel["cutoff_hz"] for channel in channels)
    if not frequencies or any(type(f) not in (int, float) or not math.isfinite(f) or f <= cutoff_max
                              or (i > 0 and f <= frequencies[i - 1]) for i, f in enumerate(frequencies)):
        raise ValueError(f"{directory}: invalid S-matrix frequency grid")
    matrices = _read_matrix_rows(directory / "s_matrix.csv", data["s_matrix.csv"], frequencies, count)
    return frequencies, ports, matrices, digests


def _read_matrix_rows(path, data, frequencies, count):
    matrices = []
    with io.TextIOWrapper(io.BytesIO(data), encoding="utf-8", newline="") as stream:
        reader = csv.reader(stream)
        if next(reader, None) != ["freq_Hz", "receive_channel", "incident_channel", "S_real", "S_imag"]:
            raise ValueError(f"{path}: invalid S-matrix CSV header")
        for frequency in frequencies:
            matrix = []
            for incident in range(1, count + 1):
                for receive in range(1, count + 1):
                    row = next(reader, [])
                    if len(row) != 5 or row[1:3] != [str(receive), str(incident)] or float(row[0]) != frequency:
                        raise ValueError(f"{path}: missing or misordered S({receive},{incident}) at {frequency} Hz")
                    real, imag = float(row[3]), float(row[4])
                    if not math.isfinite(real) or not math.isfinite(imag):
                        raise ValueError(f"{path}: non-finite S-matrix element")
                    matrix.append(complex(real, imag))
            matrices.append(matrix)
        if next(reader, None) is not None:
            raise ValueError(f"{path}: extra S-matrix rows")
    return matrices
