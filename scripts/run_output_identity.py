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


def verify_calibrated_matrix(report, directory):
    name = "s_matrix_calibrated.csv"
    key = "s_matrix_calibrated_sha256"
    path = directory / name
    if key not in report["outputs"] and not path.exists():
        return {}
    if not path.is_file():
        raise ValueError(f"{path}: missing calibrated S-matrix")
    return {name: _verify_output_hash(report, key, path.read_bytes(), path, "calibrated S-matrix")}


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
            digests[name] = _verify_output_hash(report, key, path.read_bytes(), path, f"VF {kind} matrix")
        elif key in report["outputs"] or path.exists():
            raise ValueError(f"{path}: VF samples present without corresponding frequency diagnostics")
    return digests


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
    if (ports.get("schema") != 1 or ports.get("normalization") != "modal_power_wave"
            or ports.get("reference_plane") != "ngmesh_port_face"
            or ports.get("incident_power_w") != 1 or ports.get("incident_phase_deg") != 0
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
        if (channel.get("channel") != index or type(port_id) is not int or port_id <= previous_id
                or type(face) is not int or face < 0 or face in faces or channel.get("mode_index") != 1
                or not isinstance(channel.get("port_name"), str)
                or type(cutoff) not in (int, float) or not math.isfinite(cutoff) or cutoff < 0):
            raise ValueError(f"{directory}: invalid S-matrix metadata for channel {index}")
        previous_id = port_id
        faces.add(face)

    frequencies = [point["freq_hz"] for point in report.get("sweep", [])]
    cutoff_max = max(channel["cutoff_hz"] for channel in channels)
    if not frequencies or any(type(f) not in (int, float) or not math.isfinite(f) or f <= cutoff_max
                              or (i > 0 and f <= frequencies[i - 1]) for i, f in enumerate(frequencies)):
        raise ValueError(f"{directory}: invalid S-matrix frequency grid")
    matrices = []
    with io.TextIOWrapper(io.BytesIO(data["s_matrix.csv"]), encoding="utf-8", newline="") as stream:
        reader = csv.reader(stream)
        if next(reader, None) != ["freq_Hz", "receive_channel", "incident_channel", "S_real", "S_imag"]:
            raise ValueError(f"{directory}: invalid S-matrix CSV header")
        for frequency in frequencies:
            matrix = []
            for incident in range(1, count + 1):
                for receive in range(1, count + 1):
                    row = next(reader, [])
                    if len(row) != 5 or row[1:3] != [str(receive), str(incident)] or float(row[0]) != frequency:
                        raise ValueError(f"{directory}: missing or misordered S({receive},{incident}) at {frequency} Hz")
                    real, imag = float(row[3]), float(row[4])
                    if not math.isfinite(real) or not math.isfinite(imag):
                        raise ValueError(f"{directory}: non-finite S-matrix element")
                    matrix.append(complex(real, imag))
            matrices.append(matrix)
        if next(reader, None) is not None:
            raise ValueError(f"{directory}: extra S-matrix rows")
    return frequencies, ports, matrices, digests
