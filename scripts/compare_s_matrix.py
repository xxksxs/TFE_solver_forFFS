"""Compare a published BP-FEM S matrix with HFSS Touchstone, using magnitudes only."""

import argparse
import cmath
import csv
import hashlib
import json
import math
import re
from pathlib import Path

from run_output_identity import read_s_matrix


# ReportSetup exports may append the HFSS solution identifier to the marker.
# Match the whole declaration so narrative comments cannot select a wave type.
HFSS_DATA_TYPE = re.compile(
    r"\s*!\s*(modal|terminal)\s+data\s+exported"
    r"(?:\s+via\s+HFSS\s+ReportSetup\s+\w+\s*:\s*\w+)?\s*",
    re.IGNORECASE,
)


def read_touchstone(path):
    extension = re.fullmatch(r"\.s([1-9]\d*)p", path.suffix, re.IGNORECASE)
    if not extension:
        raise ValueError("Expected a Touchstone .sNp filename with a positive port count")
    size = int(extension[1])
    document = path.read_bytes()
    options = None
    names = {}
    values = []
    original = False
    data_type = "unknown"
    unit_scale = {"HZ": 1, "KHZ": 10**3, "MHZ": 10**6, "GHZ": 10**9}
    for line in document.decode("utf-8-sig").splitlines():
        label = re.fullmatch(r"\s*!\s*Port\[(\d+)\]\s*=\s*(.+?)\s*", line, re.IGNORECASE)
        if label:
            index = int(label[1])
            if index in names or not 1 <= index <= size:
                raise ValueError("Duplicate or out-of-range HFSS port annotation")
            names[index] = label[2]
        marker = HFSS_DATA_TYPE.fullmatch(line)
        if marker:
            declared_type = marker[1].lower()
            if data_type not in ("unknown", declared_type):
                raise ValueError("Conflicting HFSS modal and terminal data markers")
            data_type = declared_type
        comment = line.strip()
        original |= comment.startswith("!") and comment[1:].strip().lower() == "data is not renormalized"
        data = line.partition("!")[0].strip()
        if data.startswith("["):
            raise ValueError("Touchstone 2.x keywords are unsupported in this HFSS 1.x reader")
        if data.startswith("#"):
            if options is not None or values:
                raise ValueError("Expected one Touchstone option line before the samples")
            options = data[1:].upper().split()
        else:
            values.extend(data.split())

    if (options is None or len(options) not in (3, 5) or options[0] not in unit_scale
            or options[1] != "S" or options[2] not in ("RI", "MA", "DB")
            or (len(options) == 5 and options[3] != "R")):
        raise ValueError("Expected # Hz|kHz|MHz|GHz S RI|MA|DB [R impedance]")
    impedance = float(options[4]) if len(options) == 5 else None
    if impedance is not None and (not math.isfinite(impedance) or impedance <= 0):
        raise ValueError("Invalid Touchstone reference impedance")
    if names and len(names) != size:
        raise ValueError("Incomplete HFSS port annotations")
    record_length = 1 + 2 * size * size
    if not values or len(values) % record_length:
        raise ValueError("Incomplete Touchstone S-matrix data")

    frequencies, matrix = [], []
    for start in range(0, len(values), record_length):
        point = [float(value) for value in values[start:start + record_length]]
        frequency = point[0] * unit_scale[options[0]]
        if not all(map(math.isfinite, point)) or not math.isfinite(frequency) or frequency <= 0 or (
                frequencies and frequency <= frequencies[-1]):
            raise ValueError("Invalid S data or nonincreasing Touchstone frequencies")
        frequencies.append(frequency)
        pairs = list(zip(point[1::2], point[2::2]))
        if options[2] == "RI":
            elements = [complex(real, imag) for real, imag in pairs]
        else:
            magnitudes = [left if options[2] == "MA" else 10.0 ** (left / 20.0) for left, _ in pairs]
            if any(not math.isfinite(magnitude) or magnitude < 0 for magnitude in magnitudes):
                raise ValueError("Invalid Touchstone S magnitude")
            elements = [cmath.rect(magnitude, math.radians(pair[1])) for magnitude, pair in zip(magnitudes, pairs)]
        # Two-port Touchstone 1.x has S11, S21, S12, S22. Higher port counts
        # use receiving-port rows. Return BP-FEM's incident-column order.
        matrix.append(elements if size <= 2 else [elements[i * size + j] for j in range(size) for i in range(size)])

    return frequencies, matrix, {
        "path": str(path.resolve()), "sha256": hashlib.sha256(document).hexdigest(),
        "channels": size, "port_labels": names, "header_reference_impedance_ohm": impedance,
        "data_type": data_type, "hfss_declares_no_renormalization": original,
    }


def max_singular_value(matrix, count):
    """Find the upper eigenvalue of SᴴS by testing shifted positive definiteness."""
    scale = max(abs(value) for value in matrix)
    if scale == 0.0:
        return 0.0
    columns = [[value / scale for value in matrix[j:j + count]]
               for j in range(0, count * count, count)]
    gram = [[sum(left.conjugate() * right for left, right in zip(a, b))
             for b in columns] for a in columns]
    diagonals = [gram[i][i].real for i in range(count)]

    def is_above_spectrum(shift):
        factor = [[0j] * (i + 1) for i in range(count)]
        for i, row in enumerate(factor):
            for j in range(i + 1):
                entry = -gram[i][j] - sum(row[k] * factor[j][k].conjugate() for k in range(j))
                if i == j:
                    pivot = shift + entry.real
                    if pivot <= 0.0:
                        return False
                    row[j] = math.sqrt(pivot)
                else:
                    row[j] = entry / factor[j][j]
        return True

    lower, upper = max(diagonals), math.fsum(diagonals)
    while upper - lower > 1.0e-12 * upper:
        midpoint = (lower + upper) / 2
        if is_above_spectrum(midpoint):
            upper = midpoint
        else:
            lower = midpoint
    return scale * math.sqrt(upper)


def compare(run, reference, port_map, output, allow_different_reference):
    if run.name.startswith(".bpfem-pending-") or (run / "run.json.pending").exists():
        raise ValueError("The BP-FEM run has not been published")
    report = json.loads((run / "run.json").read_bytes())
    frequencies, ports, matrices, digests = read_s_matrix(report, run)
    hfss_frequencies, hfss_matrices, hfss = read_touchstone(reference)
    count = len(ports["channels"])
    if hfss["channels"] != count or sorted(port_map) != list(range(1, count + 1)):
        raise ValueError("Port map must give one BP-FEM channel for each HFSS file position")
    reference_limitations = []
    if hfss["data_type"] != "modal":
        reference_limitations.append(f"HFSS data type is {hfss['data_type']}; an explicit modal marker is required")
    if not hfss["hfss_declares_no_renormalization"]:
        reference_limitations.append("HFSS does not explicitly declare unrenormalized data")
    if hfss["header_reference_impedance_ohm"] is not None:
        reference_limitations.append("HFSS declares a fixed reference impedance")
    if reference_limitations and not allow_different_reference:
        details = "; ".join(reference_limitations)
        raise ValueError(f"HFSS reference does not establish native modal-wave data ({details}). "
                         "Use --descriptive-only to report magnitude differences without a native-modal reference.")
    comparison_mode = "descriptive" if allow_different_reference else "modal_magnitude"
    if len(frequencies) != len(hfss_frequencies) or any(
            abs(a - b) > 8 * max(math.ulp(a), math.ulp(b)) for a, b in zip(frequencies, hfss_frequencies)):
        raise ValueError("HFSS and BP-FEM frequency grids differ")
    ref_index = [port_map.index(channel) for channel in range(1, count + 1)]
    ref_entries = [ref_index[j] * count + ref_index[i] for j in range(count) for i in range(count)]

    peak = [0.0] * (count * count)
    peak_at = [frequencies[0]] * (count * count)
    error_norm = peak.copy()
    reference_norm = peak.copy()
    worst_reciprocity = 0.0
    peak_sigma = 0.0
    peak_sigma_at = frequencies[0]
    output.mkdir()
    with (output / "s_matrix_comparison.csv").open("w", encoding="utf-8", newline="") as stream:
        writer = csv.writer(stream)
        descriptive_column = (comparison_mode,) if allow_different_reference else ()
        writer.writerow(("freq_Hz", "receive_channel", "incident_channel", "bpfem_mag", "hfss_mag",
                         "absolute_mag_error", "relative_mag_error")
                        + (("comparison_mode",) if allow_different_reference else ()))
        for frequency, actual, expected in zip(frequencies, matrices, hfss_matrices):
            sigma = max_singular_value(actual, count)
            if sigma > peak_sigma:
                peak_sigma, peak_sigma_at = sigma, frequency
            for index, ref in enumerate(ref_entries):
                incident, receive = divmod(index, count)
                solver_mag = abs(actual[index])
                hfss_mag = abs(expected[ref])
                error = abs(solver_mag - hfss_mag)
                if not all(map(math.isfinite, (solver_mag, hfss_mag, error))):
                    raise ValueError("Non-finite magnitude in matrix comparison")
                if error > peak[index]:
                    peak[index], peak_at[index] = error, frequency
                error_norm[index] = math.hypot(error_norm[index], error)
                reference_norm[index] = math.hypot(reference_norm[index], hfss_mag)
                worst_reciprocity = max(worst_reciprocity, abs(actual[index] - actual[receive * count + incident]))
                writer.writerow((frequency, receive + 1, incident + 1, solver_mag, hfss_mag, error,
                                 error / hfss_mag if hfss_mag > 0 else None) + descriptive_column)

    channels = [{"receive_channel": i % count + 1, "incident_channel": i // count + 1,
                 "max_absolute_magnitude_error": peak[i], "max_error_frequency_hz": peak_at[i],
                 "magnitude_relative_l2": error_norm[i] / reference_norm[i] if reference_norm[i] > 0 else None}
                for i in range(count * count)]
    summary = {
        "comparison": "magnitude_only", "bp_fem_run": str(run.resolve()), "bp_fem_output_sha256": digests,
        "comparison_mode": comparison_mode, "reference_limitations": reference_limitations,
        "reference_check": "file_header_only",
        "bp_fem_channels": ports["channels"], "hfss": hfss, "hfss_file_port_to_bp_fem_channel": port_map,
        "allow_different_reference": allow_different_reference, "frequencies": len(frequencies),
        "maximum_frequency_rounding_offset_hz": max(abs(a - b) for a, b in zip(frequencies, hfss_frequencies)),
        "bp_fem_max_complex_reciprocity_error": worst_reciprocity,
        "bp_fem_max_singular_value": peak_sigma, "bp_fem_max_singular_value_frequency_hz": peak_sigma_at,
        "bp_fem_passivity_excess": max(0.0, peak_sigma - 1.0),
        "worst_channel": max(channels, key=lambda item: item["max_absolute_magnitude_error"]),
        "channel_errors": channels,
    }
    (output / "s_matrix_comparison.json").write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    return summary


if __name__ == "__main__":
    parser = argparse.ArgumentParser(
        description=__doc__,
        epilog="Default comparison requires an explicit HFSS modal marker and unrenormalized data "
               "without a fixed reference impedance header. The header check does not establish "
               "reference-plane equivalence or validate modal phase.")
    parser.add_argument("--solver-run", type=Path, required=True)
    parser.add_argument("--hfss", type=Path, required=True)
    parser.add_argument("--port-map", required=True, help="Comma-separated BP-FEM channel numbers in HFSS file order")
    parser.add_argument("--out", type=Path, required=True, help="New output directory")
    parser.add_argument("--descriptive-only", "--allow-different-reference", dest="allow_different_reference",
                        action="store_true", help="Label magnitude differences as descriptive, including terminal, "
                                                "unknown or differing reference conventions")
    args = parser.parse_args()
    try:
        compare(args.solver_run, args.hfss, [int(value) for value in args.port_map.split(",")],
                args.out, args.allow_different_reference)
    except (OSError, ValueError, OverflowError) as error:
        parser.exit(1, f"{error}\n")
    print(args.out / "s_matrix_comparison.json")
