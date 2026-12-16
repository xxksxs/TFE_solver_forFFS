"""Static checks on direct includes and file IO. Run with Python 3, no build required.

This is a source-level guard, not a preprocessor or a transitive dependency checker.
The public fastsweep headers still forward diagnostic data types from post. Algorithms
also need the computational ResultExtractor. File writers belong in post or app.
"""

import argparse
import posixpath
import re
import sys
from pathlib import Path


ALGORITHMS = {"sweep", "fastsweep", "mor"}
ALLOWED = {
    "core": {"core"},
    "linalg": {"core", "linalg"},
    "fem": {"core", "linalg", "bc", "fem"},
    "post": {"core", "fem", "post"},
}
INCLUDE = re.compile(r'^\s*#\s*include\s*[<"]([^>"]+)[>"]')
FILE_IO = re.compile(
    r"\b(?:[io]?fstream|fopen|freopen|fwrite|writeDiagnosticsJson)\b"
    r"|\bfilesystem\s*::\s*(?!path\b)\w+"
    r"|\bpost\s*::\s*(?:SweepOutput|VfOutput|OutputWriter)\b"
)


def project_include(source, name):
    name = name.replace("\\", "/")
    if name.startswith("bpfem/"):
        return posixpath.normpath(name)[len("bpfem/"):]
    resolved = posixpath.normpath(posixpath.join(posixpath.dirname(source), name))
    for prefix in ("include/bpfem/", "src/"):
        if resolved.startswith(prefix):
            return resolved[len(prefix):]
    return ""


def check(source, module, text):
    text = re.sub(r"/\*.*?\*/", lambda m: "\n" * m[0].count("\n"), text, flags=re.S)
    for number, raw in enumerate(text.splitlines(), 1):
        line = raw.partition("//")[0]
        match = INCLUDE.match(line)
        if match:
            name = match[1]
            if not name.startswith(("bpfem/", ".")) and "/" not in name and "." not in name:
                if module in ALGORITHMS and name == "fstream":
                    yield number, "algorithm includes <fstream>"
                continue
            target = project_include(source, name)
            dependency = target.partition("/")[0]
            if module in ALLOWED and target and dependency not in ALLOWED[module]:
                yield number, f"{module} must not include {target}"
            if module in ALGORITHMS and dependency == "post":
                if target == "post/ResultExtractor.hpp":
                    continue
                if (source.startswith("include/bpfem/fastsweep/") and
                        target == "post/" + posixpath.basename(source) and
                        target in {"post/FastSweepDiagnostics.hpp", "post/MomentDiagnostics.hpp",
                                   "post/VectorFitDiagnostics.hpp"}):
                    continue
                yield number, f"algorithm must not include {target}"
        elif module in ALGORITHMS and FILE_IO.search(line):
            yield number, "algorithm must route output through SweepContext"


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", nargs="?", type=Path, default=Path(__file__).resolve().parents[1])
    root = parser.parse_args().root
    checked = failures = 0
    for base in (root / "include" / "bpfem", root / "src"):
        if not base.is_dir():
            parser.error(f"missing source tree {base}")
        for path in sorted(base.rglob("*")):
            if path.suffix not in {".h", ".hpp", ".cpp", ".cc", ".inl"}:
                continue
            module = path.relative_to(base).parts[0]
            if module not in ALGORITHMS and module not in ALLOWED:
                continue
            checked += 1
            source = path.relative_to(root).as_posix()
            for line, message in check(source, module, path.read_text(encoding="utf-8-sig")):
                print(f"{source}:{line}: {message}", file=sys.stderr)
                failures += 1
    print(f"Checked {checked} source files, {failures} dependency violations")
    return int(failures != 0 or checked == 0)


if __name__ == "__main__":
    sys.exit(main())
