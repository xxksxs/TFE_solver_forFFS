"""Archive a completed BP-FEM run in an existing benchmark case."""

import argparse
import hashlib
import json
import os
import re
import shutil
from pathlib import Path
from uuid import uuid4

from run_output_identity import (read_run_metadata, read_s_matrix, verify_calibrated_matrix,
                                 read_compatibility_csv, verify_vf_outputs)


def sha256(path):
    digest = hashlib.sha256()
    with path.open("rb") as source:
        for block in iter(lambda: source.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def is_link(path):
    info = path.lstat()
    return path.is_symlink() or bool(getattr(info, "st_file_attributes", 0) & 0x400)


def regular_outputs(root):
    def fail(error):
        raise error

    for directory, subdirs, files in os.walk(root, onerror=fail):
        for name in (*subdirs, *files):
            path = Path(directory) / name
            if is_link(path):
                raise ValueError(f"Symbolic link or reparse point in run: {path}")
            if path.is_file():
                yield path.relative_to(root)


def inventory(root):
    return {p: sha256(root / p) for p in sorted(regular_outputs(root))}


def verify_compatibility_csv(run, report, matrices=None):
    return read_compatibility_csv(run, report, matrices)[2]


def verify_declared_fields(report, manifest):
    empty = hashlib.sha256(b"").hexdigest()
    verify_field_paths(report, {p.as_posix() for p, digest in manifest.items()
                                if p.suffix == ".vtu" and digest != empty})


def verify_field_paths(report, present):
    """Check declared VTUs against a set of nonempty, link-free output names."""
    matrix = report["schema"] == 4
    key, other = ("matrix_fields", "legacy_fields") if matrix else ("legacy_fields", "matrix_fields")
    fields = report.get(key, [])
    if other in report or not isinstance(fields, list):
        raise ValueError(f"Invalid field list for schema {report['schema']}")
    if "legacy_last_field" in report:
        name = "field_last.vtu"
        if matrix or report["legacy_last_field"] != name:
            raise ValueError("Invalid legacy_last_field declaration")
        if name not in present:
            raise ValueError("Declared field_last.vtu is missing or empty")
    if not fields:
        return

    grid = report["sweep"]
    if matrix and len(fields) == 1:
        grid = grid[-1:]  # A last-only export still uses field_1.vtu.
    if len(fields) != len(grid):
        raise ValueError(f"Incomplete {key} frequency list")

    # Only look up literal, relative names in the link-free inventory. Never
    # open a path taken from run.json, including on a different host OS.
    seen = set()
    incident = None
    for index, (field, point) in enumerate(zip(fields, grid), 1):
        if not isinstance(field, dict) or not isinstance(field.get("path"), str):
            raise ValueError(f"Invalid {key} entry {index}")
        path = field["path"]
        if path in seen:
            raise ValueError(f"Duplicate field path: {path}")
        seen.add(path)
        if type(field.get("freq_hz")) not in (int, float) or field["freq_hz"] != point["freq_hz"]:
            raise ValueError(f"Unexpected field frequency for {path}")
        if matrix:
            channel = field.get("incident_channel")
            if (type(channel) is not int or not 1 <= channel <= report["s_matrix_port_count"]
                    or (incident is not None and channel != incident)
                    or path != f"fields/incident_{channel}/field_{index}.vtu"):
                raise ValueError(f"Invalid matrix field channel or path: {path}")
            incident = channel
        elif not re.fullmatch(r"field_(?:[0-9]+Hz(?:_[1-9][0-9]*)?|sample_[1-9][0-9]*)\.vtu", path):
            raise ValueError(f"Invalid legacy field path: {path}")
        if path not in present:
            raise ValueError(f"Declared field is missing or empty: {path}")


def archive(run, case, label, aedt, mesh):
    if not label or label in (".", "..") or Path(label).name != label or label.startswith("."):
        raise ValueError("Archive label must be a single visible directory name")
    for folder in (run, case, case / "project", case / "results"):
        if not folder.is_dir() or is_link(folder):
            raise ValueError(f"Expected a regular directory: {folder}")
    if run.name.startswith(".bpfem-pending-") or os.path.lexists(run / "run.json.pending"):
        raise ValueError("The run has not been published")
    report_path = run / "run.json"
    report_bytes = report_path.read_bytes()
    report = json.loads(report_bytes.decode("utf-8"))
    if report.get("status") != "ok" or report.get("schema") not in (3, 4):
        raise ValueError("Expected a successful schema-3 or schema-4 run with recorded input and output SHA-256")
    matrix_run = report["schema"] == 4
    algorithm = report.get("sweep_strategy")
    required_outputs = ["run.log", "timing.json", "diagnostics.json"]
    if matrix_run:
        required_outputs.extend(("s_matrix.csv", "s_matrix_ports.json"))
    else:
        required_outputs.append("s_parameters.csv")
    if algorithm == "wcawe" and not matrix_run:
        required_outputs.append("basis_condition.csv")
    for filename in required_outputs:
        output = run / filename
        if not output.is_file() or output.stat().st_size == 0:
            raise ValueError(f"Required output is missing or empty: {filename}")
    _, diagnostics, diagnostics_bytes, sidecars = read_run_metadata(report, run)
    if matrix_run:
        _, ports, matrices, digests = read_s_matrix(report, run)
        digests.update(verify_calibrated_matrix(report, run, ports))
        if algorithm == "vf":
            digests.update(verify_vf_outputs(report, run, diagnostics, diagnostics_bytes))
        if len(ports["channels"]) >= 2:
            digests["s_parameters.csv"] = verify_compatibility_csv(run, report, matrices)
        elif (run / "s_parameters.csv").exists() or "s_parameters_sha256" in report["outputs"]:
            raise ValueError("One-port S-matrix run must not publish a two-port compatibility CSV")
    else:
        digests = {"s_parameters.csv": verify_compatibility_csv(run, report)}
    digests.update(sidecars)
    for name, input_file in (("aedt", aedt), ("mesh", mesh)):
        if not input_file.is_file() or is_link(input_file) or report.get("inputs", {}).get(f"{name}_sha256") != sha256(input_file):
            raise ValueError(f"Archived project {name} differs from the run input: {input_file}")
    dest = case / "results" / label
    if os.path.lexists(dest):
        raise FileExistsError(f"Archive already exists: {dest}")
    manifest = inventory(run)
    if (manifest.get(Path("run.json")) != hashlib.sha256(report_bytes).hexdigest()
            or any(manifest.get(Path(name)) != digest for name, digest in digests.items())):
        raise ValueError("Run report or S-parameter outputs changed during archival")
    if Path("SHA256SUMS.txt") in manifest:
        raise ValueError("Run already contains an archive manifest")
    verify_declared_fields(report, manifest)
    # Keep the rename on the same volume and inherit the benchmark directory's access policy.
    staged = dest.parent / f".bpfem-archive-pending-{uuid4().hex}"
    staged.mkdir()
    for relative in manifest:
        target = staged / relative
        target.parent.mkdir(parents=True, exist_ok=True)
        shutil.copyfile(run / relative, target)
    if inventory(staged) != manifest or inventory(run) != manifest:
        raise ValueError(f"Input changed during archival. Inspect {staged}")
    checksum = "\n".join(f"{digest}  {relative.as_posix()}" for relative, digest in manifest.items()) + "\n"
    (staged / "SHA256SUMS.txt").write_text(checksum, encoding="utf-8", newline="\n")
    staged.rename(dest)
    return dest


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("run", type=Path, help="Published run directory reported by the solver")
    parser.add_argument("case", type=Path, help="Existing benchmark case with project/ and results/")
    parser.add_argument("--label", required=True, help="New directory name under results/")
    parser.add_argument("--aedt", required=True, type=Path, help="AEDT filename relative to the case project/")
    parser.add_argument("--mesh", default=Path("current.ngmesh"), type=Path, help="Mesh filename relative to the case project/")
    args = parser.parse_args()
    chosen = (args.aedt, args.mesh)
    if any(path.name != str(path) for path in chosen):
        parser.error("AEDT and mesh must be direct children of the benchmark project directory")
    project = (args.case / "project").absolute()
    paths = [project / path for path in chosen]
    print(archive(args.run.absolute(), args.case.absolute(), args.label, *paths))
